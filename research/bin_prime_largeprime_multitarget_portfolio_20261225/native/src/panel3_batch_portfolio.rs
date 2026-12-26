//! Panel 3: Multi-Target Batch IC (L in {1, 4, 16, 64}) & IC+Rho Restart Portfolios
//! vs Batch Kuhn-Struik Pollard Rho (resolving LEAD-ICB-multi-target-and-portfolio).

use std::collections::HashMap;

use crate::arith::{add_mod, inv_mod, mul_mod, sub_mod};
use crate::curves::{generate_prime_order_ep_curve, EllipticGroup, KoblitzCurve};
use crate::la::{solve_sparse_system, BaseExpr, FullRel};
use crate::rng::{mean, ols_fit, OlsFit, SeedsConfig, SplitMix64};

#[derive(Clone, Debug)]
pub struct BatchCellResult {
    pub batch_l: usize,
    pub ic_total_ops: f64,
    pub ic_per_target_ops: f64,
    pub ic_verified: usize,
    pub ks_rho_mean_total_ops: f64,
    pub ks_rho_per_target_ops: f64,
    pub ks_rho_cv: f64,
    pub ks_rho_verified: usize,
    pub ks_rho_total_checks: usize,
    pub ratio_ic_to_ks: f64,
    pub best_par_ratio: f64,
    pub best_par_p_ic: f64,
    pub best_seq_ratio: f64,
    pub best_seq_cutoff_mult: f64,
    pub par_beats_rho: bool,
    pub seq_beats_rho: bool,
}

#[derive(Clone, Debug)]
pub struct BatchCurveRecord {
    pub curve_id: String,
    pub family: String,
    pub order_r: u64,
    pub aut_size: u64,
    pub n_orb: u64,
    pub fb_size: usize,
    pub ic_setup_ops: u64,
    pub ic_mean_online_ops: f64,
    pub amgm_product_ratio: f64, // 4 * S_setup * S_online / N_orb
    pub breakeven_l_ideal: f64,  // S_setup^2 / E[T_rho(L=1)]^2 (for S_online = 0)
    pub cells: Vec<BatchCellResult>,
    pub ks_total_ols_vs_l: OlsFit,
    pub ks_per_target_ols_vs_l: OlsFit,
}

#[derive(Clone, Debug)]
pub struct NwueControlResult {
    pub mean_base: f64,
    pub t_ic: f64,
    pub cutoff_t0: f64,
    pub seq_portfolio_mean: f64,
    pub seq_ratio: f64,
    pub speedup_pct: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub ep_records: Vec<BatchCurveRecord>,
    pub koblitz_records: Vec<BatchCurveRecord>,
    pub total_target_solves: usize,
    pub verified_target_solves: usize,
    pub cells_total: usize,
    pub ic_loses_cells: usize,
    pub par_portfolio_wins_above_floor: usize,
    pub seq_portfolio_wins_above_floor: usize,
    pub min_par_ratio_all: f64,
    pub min_seq_ratio_all: f64,
    pub ep_ks_total_slope_mean: f64,
    pub ep_ks_per_target_slope_mean: f64,
    pub kob_ks_total_slope_mean: f64,
    pub kob_ks_per_target_slope_mean: f64,
    pub ep_breakeven_l_ols: OlsFit,
    pub min_amgm_product_ratio: f64,
    pub nwue_control: NwueControlResult,
}

/// Live Batch IC: pay setup S_setup ONCE, then solve all max_L targets via live online descent.
/// Returns (fb_size, S_setup, Vec<(k_rec, online_ops, verified)>).
fn run_batch_ic<C: EllipticGroup>(
    curve: &C,
    targets: &[C::Point],
    rng: &mut SplitMix64,
) -> (usize, u64, Vec<(u64, u64, bool)>) {
    let r = curve.order_r();
    let g = curve.generator();
    let n_orb = curve.n_orb();
    let fb_size = ((0.65 * (2.0 * (n_orb as f64)).cbrt()).round() as usize).clamp(10, 64);
    let (fb_pts, _) = curve.build_canonical_pools(fb_size, 0);

    // Build B +/- B lookup table
    let mut table: HashMap<u64, (usize, usize, bool, u64)> =
        HashMap::with_capacity(fb_size * fb_size);
    let mut table_ops = 0u64;
    for i in 0..fb_size {
        for j in (i + 1)..fb_size {
            let s_add = curve.add(fb_pts[i].1, fb_pts[j].1);
            table_ops += 1;
            if !curve.is_infinity(s_add) {
                let (k, _, cf) = curve.canonicalize(s_add);
                table.entry(k).or_insert((i, j, false, cf));
            }
            let s_sub = curve.add(fb_pts[i].1, curve.neg(fb_pts[j].1));
            table_ops += 1;
            if !curve.is_infinity(s_sub) {
                let (k, _, cf) = curve.canonicalize(s_sub);
                table.entry(k).or_insert((i, j, true, cf));
            }
        }
    }

    // Relation collection
    let step_s = rng.gen_range_inclusive(2, r - 2);
    let step_p = curve.mul(step_s, g);
    let mut cur_a = rng.gen_range_inclusive(1, r - 1);
    let mut cur_p = curve.mul(cur_a, g);
    let mut rels: Vec<FullRel> = Vec::with_capacity(fb_size + 16);
    let mut hit_counts = vec![0usize; fb_size];
    let mut coll_ops = 0u64;
    let mut total_la_ops = 0u64;
    let mut target_rels = fb_size + 6;

    let logs = loop {
        while rels.len() < target_rels || hit_counts.contains(&0) {
            cur_a = add_mod(cur_a, step_s, r);
            cur_p = curve.add(cur_p, step_p);
            coll_ops += 1;
            if curve.is_infinity(cur_p) {
                cur_a = rng.gen_range_inclusive(1, r - 1);
                cur_p = curve.mul(cur_a, g);
                continue;
            }
            let (rk, _, r_cf) = curve.canonicalize(cur_p);
            if let Some(&(i, j, is_neg, t_cf)) = table.get(&rk) {
                let s2 = if is_neg { r - 1 } else { 1 };
                let rhs = mul_mod(mul_mod(t_cf, inv_mod(r_cf, r).unwrap(), r), cur_a, r);
                let terms = BaseExpr::from_terms(vec![(i, 1), (j, s2)], 0, r).terms;
                if !terms.is_empty() {
                    hit_counts[i] += 1;
                    hit_counts[j] += 1;
                    rels.push(FullRel { terms, rhs });
                }
                if (coll_ops & 15) == 0 {
                    cur_a = rng.gen_range_inclusive(1, r - 1);
                    cur_p = curve.mul(cur_a, g);
                }
            }
        }
        if let Some(la) = solve_sparse_system(&rels, fb_size, r, rng) {
            total_la_ops += la.la_field_ops;
            let ok = fb_pts
                .iter()
                .enumerate()
                .all(|(i, &(_, pt))| curve.mul(la.solution[i], g) == pt);
            if ok {
                break la.solution;
            }
        }
        target_rels = rels.len() + 6;
    };

    let s_setup = table_ops + coll_ops + total_la_ops.div_ceil(10);

    // Live online descent for each of the L targets
    let mut out = Vec::with_capacity(targets.len());
    for &q_pt in targets {
        let mut r_t = rng.gen_range_inclusive(1, r - 1);
        let mut cur = curve.add(curve.mul(r_t, g), q_pt);
        let mut on_ops = 1u64;
        let k_rec = loop {
            if !curve.is_infinity(cur) {
                let (rk, _, r_cf) = curve.canonicalize(cur);
                if let Some(&(i, j, is_neg, t_cf)) = table.get(&rk) {
                    let s2 = if is_neg { r - 1 } else { 1 };
                    let rhs_log = add_mod(logs[i], mul_mod(s2, logs[j], r), r);
                    let rk_log = mul_mod(mul_mod(r_cf, inv_mod(t_cf, r).unwrap(), r), rhs_log, r);
                    break sub_mod(rk_log, r_t, r);
                }
            }
            r_t = add_mod(r_t, step_s, r);
            cur = curve.add(cur, step_p);
            on_ops += 1;
        };
        let ok = curve.mul(k_rec, g) == q_pt;
        out.push((k_rec, on_ops, ok));
    }

    (fb_size, s_setup, out)
}

/// Live Batch Kuhn-Struik Multi-Target Pollard Rho:
/// Single shared pure-G deterministic step function + single shared canonical point/DP table.
/// Solves all L independent targets Q_1..Q_L simultaneously with ~sqrt(2 * L * N_orb) total ops.
pub fn solve_kuhn_struik_batch_rho<C: EllipticGroup>(
    curve: &C,
    targets: &[C::Point],
    rng: &mut SplitMix64,
) -> (Vec<u64>, u64, usize) {
    const R_STEP: usize = 32;
    let r = curve.order_r();
    let g = curve.generator();
    let l = targets.len();

    // Pure-G deterministic step table shared across ALL L targets
    let mut step_u = [0u64; R_STEP];
    let mut step_pt = [curve.infinity(); R_STEP];
    for i in 0..R_STEP {
        step_u[i] = rng.gen_range_inclusive(1, r - 1);
        step_pt[i] = curve.mul(step_u[i], g);
    }

    // Known-log canonical table: key -> log_G(canon_pt) mod r.
    // Every point visited by known trails (and solved target trails) enters this shared table!
    let mut known: HashMap<u64, u64> = HashMap::new();
    let mut total_ops = 0u64;
    let mut keys = vec![0u64; l];

    let step_one = |pt: C::Point,
                    key: u64,
                    a: u64,
                    b: u64,
                    prev_k: u64,
                    ops: &mut u64|
     -> Option<(C::Point, u64, u64, u64)> {
        let mut idx = ((key.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 59) as usize;
        let mut np = curve.add(pt, step_pt[idx]);
        *ops += 1;
        let mut na = add_mod(a, step_u[idx], r);
        if curve.is_infinity(np) {
            idx = (idx + 1) % R_STEP;
            np = curve.add(pt, step_pt[idx]);
            *ops += 1;
            na = add_mod(a, step_u[idx], r);
        }
        if curve.is_infinity(np) {
            return None;
        }
        let (mut nk, mut ncpt, mut cf) = curve.canonicalize(np);
        if nk == prev_k || nk == key {
            idx = (idx + 7) % R_STEP;
            np = curve.add(pt, step_pt[idx]);
            *ops += 1;
            if curve.is_infinity(np) {
                return None;
            }
            na = add_mod(a, step_u[idx], r);
            let (k2, c2, cf2) = curve.canonicalize(np);
            nk = k2;
            ncpt = c2;
            cf = cf2;
        }
        let inv_c = inv_mod(cf, r).unwrap();
        Some((ncpt, nk, mul_mod(na, inv_c, r), mul_mod(b, inv_c, r)))
    };

    // Phase 1: Solve target 0 by alternating a pure-G walk and a Q_0 walk into the shared table.
    // Both walks use the exact same pure-G step function!
    {
        let q0 = targets[0];
        let mut q0_seen: HashMap<u64, (u64, u64)> = HashMap::new();
        let mut q0_trail: Vec<(u64, u64, u64)> = Vec::new();

        let init_g = |rng: &mut SplitMix64| -> (C::Point, u64, u64) {
            loop {
                let a = rng.gen_range_inclusive(1, r - 1);
                let pt = curve.mul(a, g);
                if !curve.is_infinity(pt) {
                    let (k, cpt, cf) = curve.canonicalize(pt);
                    return (cpt, k, mul_mod(a, inv_mod(cf, r).unwrap(), r));
                }
            }
        };
        let init_q = |q_pt: C::Point, rng: &mut SplitMix64| -> (C::Point, u64, u64, u64) {
            loop {
                let a = rng.gen_range_inclusive(1, r - 1);
                let pt = curve.add(curve.mul(a, g), q_pt);
                if !curve.is_infinity(pt) {
                    let (k, cpt, cf) = curve.canonicalize(pt);
                    let inv_c = inv_mod(cf, r).unwrap();
                    return (cpt, k, mul_mod(a, inv_c, r), inv_c);
                }
            }
        };

        let (mut gp, mut gk, mut ga) = init_g(rng);
        let mut g_prev = u64::MAX;
        known.insert(gk, ga);

        let (mut qp, mut qk, mut qa, mut qb) = init_q(q0, rng);
        let mut q_prev = u64::MAX;
        q0_seen.insert(qk, (qa, qb));
        q0_trail.push((qk, qa, qb));

        let k0 = loop {
            // Step pure-G walk
            if let Some((np, nk, na, _)) = step_one(gp, gk, ga, 0, g_prev, &mut total_ops) {
                g_prev = gk;
                gp = np;
                gk = nk;
                ga = na;
                if let Some(&(oqa, oqb)) = q0_seen.get(&nk) {
                    // na * G == (oqa + oqb * k0) * G
                    let k = mul_mod(sub_mod(na, oqa, r), inv_mod(oqb, r).unwrap(), r);
                    if curve.mul(k, g) == q0 {
                        break k;
                    }
                }
                if known.insert(nk, na).is_some() {
                    // Self-loop on G-walk: reseed
                    let (p2, k2, a2) = init_g(rng);
                    gp = p2;
                    gk = k2;
                    ga = a2;
                    g_prev = u64::MAX;
                }
            } else {
                let (p2, k2, a2) = init_g(rng);
                gp = p2;
                gk = k2;
                ga = a2;
                g_prev = u64::MAX;
            }

            // Step Q_0 walk
            if let Some((np, nk, na, nb)) = step_one(qp, qk, qa, qb, q_prev, &mut total_ops) {
                q_prev = qk;
                qp = np;
                qk = nk;
                qa = na;
                qb = nb;
                if let Some(&g_log) = known.get(&nk) {
                    let k = mul_mod(sub_mod(g_log, na, r), inv_mod(nb, r).unwrap(), r);
                    if curve.mul(k, g) == q0 {
                        break k;
                    }
                }
                if let Some(&(oa, ob)) = q0_seen.get(&nk) {
                    let db = sub_mod(nb, ob, r);
                    if db != 0 {
                        let k = mul_mod(sub_mod(oa, na, r), inv_mod(db, r).unwrap(), r);
                        if curve.mul(k, g) == q0 {
                            break k;
                        }
                    }
                    let (p2, k2, a2, b2) = init_q(q0, rng);
                    qp = p2;
                    qk = k2;
                    qa = a2;
                    qb = b2;
                    q_prev = u64::MAX;
                } else {
                    q0_seen.insert(nk, (na, nb));
                    q0_trail.push((nk, na, nb));
                }
            } else {
                let (p2, k2, a2, b2) = init_q(q0, rng);
                qp = p2;
                qk = k2;
                qa = a2;
                qb = b2;
                q_prev = u64::MAX;
            }
        };
        keys[0] = k0;
        // Every point on Q_0's trail now has a KNOWN discrete log and joins the shared table!
        for (tk, ta, tb) in q0_trail {
            known.entry(tk).or_insert_with(|| add_mod(ta, mul_mod(tb, k0, r), r));
        }
    }

    // Phase 2: Solve targets 1..L-1 sequentially into the growing shared known-log table.
    // Target j hits the S_{j-1} known points in ~ N_orb / S_{j-1} steps -> total S_L ~ sqrt(2 * L * N_orb)!
    for j in 1..l {
        let qj = targets[j];
        let mut local_seen: HashMap<u64, (u64, u64)> = HashMap::new();
        let mut trail: Vec<(u64, u64, u64)> = Vec::new();

        let init_q = |rng: &mut SplitMix64| -> (C::Point, u64, u64, u64) {
            loop {
                let a = rng.gen_range_inclusive(1, r - 1);
                let pt = curve.add(curve.mul(a, g), qj);
                if !curve.is_infinity(pt) {
                    let (k, cpt, cf) = curve.canonicalize(pt);
                    let inv_c = inv_mod(cf, r).unwrap();
                    return (cpt, k, mul_mod(a, inv_c, r), inv_c);
                }
            }
        };

        let (mut qp, mut qk, mut qa, mut qb) = init_q(rng);
        let mut q_prev = u64::MAX;

        let kj = loop {
            if let Some(&g_log) = known.get(&qk) {
                let k = mul_mod(sub_mod(g_log, qa, r), inv_mod(qb, r).unwrap(), r);
                if curve.mul(k, g) == qj {
                    break k;
                }
            }
            local_seen.insert(qk, (qa, qb));
            trail.push((qk, qa, qb));

            if let Some((np, nk, na, nb)) = step_one(qp, qk, qa, qb, q_prev, &mut total_ops) {
                q_prev = qk;
                qp = np;
                qk = nk;
                qa = na;
                qb = nb;
                if let Some(&g_log) = known.get(&nk) {
                    let k = mul_mod(sub_mod(g_log, na, r), inv_mod(nb, r).unwrap(), r);
                    if curve.mul(k, g) == qj {
                        break k;
                    }
                }
                if let Some(&(oa, ob)) = local_seen.get(&nk) {
                    let db = sub_mod(nb, ob, r);
                    if db != 0 {
                        let k = mul_mod(sub_mod(oa, na, r), inv_mod(db, r).unwrap(), r);
                        if curve.mul(k, g) == qj {
                            break k;
                        }
                    }
                    // Self-cycle without hitting shared table: fresh start
                    let (p2, k2, a2, b2) = init_q(rng);
                    qp = p2;
                    qk = k2;
                    qa = a2;
                    qb = b2;
                    q_prev = u64::MAX;
                }
            } else {
                let (p2, k2, a2, b2) = init_q(rng);
                qp = p2;
                qk = k2;
                qa = a2;
                qb = b2;
                q_prev = u64::MAX;
            }
        };
        keys[j] = kj;
        for (tk, ta, tb) in trail {
            known.entry(tk).or_insert_with(|| add_mod(ta, mul_mod(tb, kj, r), r));
        }
    }

    let verified = targets
        .iter()
        .zip(keys.iter())
        .filter(|(&q_pt, &k)| curve.mul(k, g) == q_pt)
        .count();
    (keys, total_ops, verified)
}

fn evaluate_portfolios(
    t_ic: f64,
    rho_samples: &[f64],
    p_ic_grid: &[f64],
    seq_cutoffs: &[f64],
) -> (f64, f64, f64, f64) {
    let e_rho = mean(rho_samples);
    // Time-sliced parallel portfolio: W_par(p) = min(T_IC / p, T_rho / (1 - p)) for p in (0, 1)
    let mut best_par_ratio = f64::INFINITY;
    let mut best_par_p = 0.0;
    for &p in p_ic_grid {
        if p <= 0.0 || p >= 1.0 {
            continue;
        }
        let mut acc = 0.0;
        for &tr in rho_samples {
            let w = (t_ic / p).min(tr / (1.0 - p));
            acc += w;
        }
        let ratio = (acc / (rho_samples.len() as f64)) / e_rho;
        if ratio < best_par_ratio {
            best_par_ratio = ratio;
            best_par_p = p;
        }
    }

    // Sequential restart portfolio: W_seq(t_0) = min(T_rho, t_0) + 1_{T_rho > t_0} * T_IC
    let mut best_seq_ratio = f64::INFINITY;
    let mut best_seq_mult = 0.0;
    for &cm in seq_cutoffs {
        let t0 = cm * e_rho;
        let mut acc = 0.0;
        for &tr in rho_samples {
            let w = if tr <= t0 { tr } else { t0 + t_ic };
            acc += w;
        }
        let ratio = (acc / (rho_samples.len() as f64)) / e_rho;
        if ratio < best_seq_ratio {
            best_seq_ratio = ratio;
            best_seq_mult = cm;
        }
    }

    (best_par_ratio, best_par_p, best_seq_ratio, best_seq_mult)
}

fn evaluate_curve_panel3<C: EllipticGroup>(
    curve: &C,
    cfg: &SeedsConfig,
    rng_t: &mut SplitMix64,
    rng_s: &mut SplitMix64,
) -> (BatchCurveRecord, usize, usize) {
    let r = curve.order_r();
    let g = curve.generator();
    let n_orb = curve.n_orb();
    let max_l = *cfg.p3_batch_sizes.iter().max().unwrap();

    let mut all_targets = Vec::with_capacity(max_l);
    for _ in 0..max_l {
        let k = rng_t.gen_range_inclusive(2, r - 2);
        all_targets.push(curve.mul(k, g));
    }

    // Arm A: Batch IC (setup paid ONCE, online descent on all 64 targets)
    let (fb_size, ic_setup_ops, ic_targets) = run_batch_ic(curve, &all_targets, rng_s);
    let online_all: Vec<f64> = ic_targets.iter().map(|&(_, ops, _)| ops as f64).collect();
    let ic_mean_online = mean(&online_all);
    let amgm_product_ratio = (4.0 * (ic_setup_ops as f64) * ic_mean_online) / (n_orb as f64);

    let mut cells = Vec::with_capacity(cfg.p3_batch_sizes.len());
    let mut total_checks = 0usize;
    let mut ver_checks = 0usize;
    let mut e_rho_l1 = 1.0;

    for &batch_l in &cfg.p3_batch_sizes {
        let sub_targets = &all_targets[..batch_l];
        let ic_online_sum: u64 = ic_targets[..batch_l].iter().map(|&(_, ops, _)| ops).sum();
        let ic_ver = ic_targets[..batch_l].iter().filter(|&&(_, _, ok)| ok).count();
        let ic_total_ops = (ic_setup_ops + ic_online_sum) as f64;
        let ic_per_target = ic_total_ops / (batch_l as f64);

        total_checks += batch_l;
        ver_checks += ic_ver;

        // Arm B: Batch Kuhn-Struik Pollard Rho replicates
        let reps = if batch_l == 1 {
            cfg.p3_rho_replicates_l1
        } else {
            cfg.p3_rho_replicates_batch
        };
        let mut ks_samples = Vec::with_capacity(reps);
        let mut ks_ver = 0usize;
        let mut ks_tot = 0usize;
        for _ in 0..reps {
            let (_keys, ops, ver) = solve_kuhn_struik_batch_rho(curve, sub_targets, rng_s);
            ks_samples.push(ops as f64);
            ks_ver += ver;
            ks_tot += batch_l;
        }
        total_checks += ks_tot;
        ver_checks += ks_ver;

        let ks_mean = mean(&ks_samples);
        if batch_l == 1 {
            e_rho_l1 = ks_mean;
        }
        let ks_var = ks_samples
            .iter()
            .map(|&x| (x - ks_mean) * (x - ks_mean))
            .sum::<f64>()
            / (ks_samples.len().max(1) as f64);
        let ks_cv = ks_var.sqrt() / ks_mean.max(1.0);

        // Arm C: Restart & time-sliced portfolios
        let (best_par_ratio, best_par_p, best_seq_ratio, best_seq_mult) = evaluate_portfolios(
            ic_total_ops,
            &ks_samples,
            &cfg.p3_p_ic_grid,
            &cfg.p3_seq_cutoffs,
        );

        cells.push(BatchCellResult {
            batch_l,
            ic_total_ops,
            ic_per_target_ops: ic_per_target,
            ic_verified: ic_ver,
            ks_rho_mean_total_ops: ks_mean,
            ks_rho_per_target_ops: ks_mean / (batch_l as f64),
            ks_rho_cv: ks_cv,
            ks_rho_verified: ks_ver,
            ks_rho_total_checks: ks_tot,
            ratio_ic_to_ks: ic_total_ops / ks_mean,
            best_par_ratio,
            best_par_p_ic: best_par_p,
            best_seq_ratio,
            best_seq_cutoff_mult: best_seq_mult,
            par_beats_rho: best_par_ratio < 0.9999,
            seq_beats_rho: best_seq_ratio < 0.9999,
        });
    }

    let lx: Vec<f64> = cells.iter().map(|c| (c.batch_l as f64).log2()).collect();
    let ly_tot: Vec<f64> = cells.iter().map(|c| c.ks_rho_mean_total_ops.log2()).collect();
    let ly_pt: Vec<f64> = cells.iter().map(|c| c.ks_rho_per_target_ops.log2()).collect();
    let breakeven_l_ideal = ((ic_setup_ops as f64) / e_rho_l1).powi(2);

    let rec = BatchCurveRecord {
        curve_id: curve.id().to_string(),
        family: curve.family().to_string(),
        order_r: r,
        aut_size: curve.aut_size(),
        n_orb,
        fb_size,
        ic_setup_ops,
        ic_mean_online_ops: ic_mean_online,
        amgm_product_ratio,
        breakeven_l_ideal,
        cells,
        ks_total_ols_vs_l: ols_fit(&lx, &ly_tot),
        ks_per_target_ols_vs_l: ols_fit(&lx, &ly_pt),
    };
    (rec, total_checks, ver_checks)
}

pub fn run_panel3(cfg: &SeedsConfig) -> Panel3Report {
    let mut rng_ep_c = SplitMix64::new(cfg.stream("panel3_ep_curve_gen"));
    let mut rng_t = SplitMix64::new(cfg.stream("panel3_batch_targets"));
    let mut rng_s = SplitMix64::new(cfg.stream("panel3_batch_solvers"));

    let mut ep_records = Vec::new();
    let mut koblitz_records = Vec::new();
    let mut total_target_solves = 0usize;
    let mut verified_target_solves = 0usize;

    for &bits in &cfg.p3_ep_bit_sizes {
        for idx in 0..cfg.p3_ep_curves_per_bit {
            let cid = format!("EpBatch_{bits}b_{idx}");
            let curve = generate_prime_order_ep_curve(cid, bits, &mut rng_ep_c);
            let (rec, tot, ver) = evaluate_curve_panel3(&curve, cfg, &mut rng_t, &mut rng_s);
            total_target_solves += tot;
            verified_target_solves += ver;
            ep_records.push(rec);
        }
    }

    for spec in &cfg.p2_koblitz {
        let curve = KoblitzCurve::from_spec(spec);
        let (rec, tot, ver) = evaluate_curve_panel3(&curve, cfg, &mut rng_t, &mut rng_s);
        total_target_solves += tot;
        verified_target_solves += ver;
        koblitz_records.push(rec);
    }

    let all_recs: Vec<&BatchCurveRecord> = ep_records.iter().chain(koblitz_records.iter()).collect();
    let mut cells_total = 0usize;
    let mut ic_loses_cells = 0usize;
    let mut par_wins = 0usize;
    let mut seq_wins = 0usize;
    let mut min_par = f64::INFINITY;
    let mut min_seq = f64::INFINITY;

    for rec in &all_recs {
        for c in &rec.cells {
            cells_total += 1;
            if c.ratio_ic_to_ks > 1.0 {
                ic_loses_cells += 1;
                if c.par_beats_rho {
                    par_wins += 1;
                }
                if c.seq_beats_rho {
                    seq_wins += 1;
                }
                if c.best_par_ratio < min_par {
                    min_par = c.best_par_ratio;
                }
                if c.best_seq_ratio < min_seq {
                    min_seq = c.best_seq_ratio;
                }
            }
        }
    }

    let ep_ks_tot: Vec<f64> = ep_records.iter().map(|r| r.ks_total_ols_vs_l.slope).collect();
    let ep_ks_pt: Vec<f64> = ep_records
        .iter()
        .map(|r| r.ks_per_target_ols_vs_l.slope)
        .collect();
    let kob_ks_tot: Vec<f64> = koblitz_records
        .iter()
        .map(|r| r.ks_total_ols_vs_l.slope)
        .collect();
    let kob_ks_pt: Vec<f64> = koblitz_records
        .iter()
        .map(|r| r.ks_per_target_ols_vs_l.slope)
        .collect();

    let ep_x: Vec<f64> = ep_records.iter().map(|r| (r.order_r as f64).log2()).collect();
    let ep_lstar: Vec<f64> = ep_records.iter().map(|r| r.breakeven_l_ideal.log2()).collect();
    let ep_breakeven_l_ols = ols_fit(&ep_x, &ep_lstar);

    let min_amgm = all_recs
        .iter()
        .map(|r| r.amgm_product_ratio)
        .fold(f64::INFINITY, f64::min);

    // Calibrated heavy-tailed NWUE positive control (bimodal: p_low at low_val, 1-p_low at high_val)
    let mean_base = cfg.nwue_p_low * cfg.nwue_low + (1.0 - cfg.nwue_p_low) * cfg.nwue_high;
    let seq_mean = cfg.nwue_p_low * cfg.nwue_low
        + (1.0 - cfg.nwue_p_low) * (cfg.nwue_cutoff + cfg.nwue_t_ic);
    let seq_ratio = seq_mean / mean_base;
    let nwue_control = NwueControlResult {
        mean_base,
        t_ic: cfg.nwue_t_ic,
        cutoff_t0: cfg.nwue_cutoff,
        seq_portfolio_mean: seq_mean,
        seq_ratio,
        speedup_pct: (1.0 - seq_ratio) * 100.0,
    };

    Panel3Report {
        ep_records,
        koblitz_records,
        total_target_solves,
        verified_target_solves,
        cells_total,
        ic_loses_cells,
        par_portfolio_wins_above_floor: par_wins,
        seq_portfolio_wins_above_floor: seq_wins,
        min_par_ratio_all: min_par,
        min_seq_ratio_all: min_seq,
        ep_ks_total_slope_mean: mean(&ep_ks_tot),
        ep_ks_per_target_slope_mean: mean(&ep_ks_pt),
        kob_ks_total_slope_mean: mean(&kob_ks_tot),
        kob_ks_per_target_slope_mean: mean(&kob_ks_pt),
        ep_breakeven_l_ols,
        min_amgm_product_ratio: min_amgm,
        nwue_control,
    }
}
