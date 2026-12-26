//! Panel 1A: LEAD-ICB-tau-horner-chain (IDEA-20261018-f2cd4d)
//! Panel 1B: w = 2 Frobenius-stable normal-basis Hamming ball orbit-repeat penalty

use crate::ec_bin::{BinaryCurve, IncrementalModSolver, Point};
use crate::gf2n::SplitMix64;
use std::collections::{HashMap, HashSet};

#[derive(Clone, Debug)]
pub struct ArmMetrics {
    pub arm_name: String,
    pub trials: usize,
    pub total_ops: u64,
    pub raw_hits: u64,
    pub distinct_relations: u64,
    pub independent_rank: usize,
    pub distinct_rel_per_1k: f64,
    pub indep_rank_per_1k: f64,
    pub ops_per_distinct_rel: f64,
    pub per_target_distinct: Vec<u64>,
    pub per_target_ops: Vec<u64>,
}

#[derive(Clone, Debug)]
pub struct SolveSummary {
    pub arm_name: String,
    pub instances: usize,
    pub verified_recoveries: usize,
    pub mean_collection_ops: f64,
    pub mean_la_ops: f64,
    pub mean_total_ops: f64,
    pub mean_targets_needed: f64,
    pub mean_s_cost: f64,
    pub matched_rho_s: f64,
    pub gap_bits_above_rho: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1ACellResult {
    pub n: usize,
    pub m: usize,
    pub curve_name: String,
    pub is_koblitz: bool,
    pub r: u64,
    pub fb_size: usize,
    pub subspace_dim: usize,
    pub plain: ArmMetrics,
    pub sb_lookup: ArmMetrics,
    pub horner: ArmMetrics,
    pub ratio_horner_vs_sb_lookup: f64,
    pub ratio_horner_vs_sb_lookup_ci: (f64, f64),
    pub ratio_horner_vs_sb_full: f64,
    pub ratio_horner_vs_sb_full_ci: (f64, f64),
    pub ratio_plain_vs_horner: f64,
    pub solves: Vec<SolveSummary>,
}

#[derive(Clone, Debug)]
pub struct Panel1BCurveResult {
    pub n: usize,
    pub curve_name: String,
    pub r: u64,
    pub ball_size_x: usize,
    pub stable_fb_size: usize,
    pub stable_orbit_count: usize,
    pub stable_is_frob_stable: bool,
    pub random_bases_count: usize,
    pub random_mean_fb_size: f64,
    pub stable_exact_p_sys: f64,
    pub random_mean_exact_p_sys: f64,
    pub p_sys_ratio_stable_over_random: f64,
    pub stable_raw_yield_per_1k: f64,
    pub random_mean_raw_yield_per_1k: f64,
    pub stable_orbit_repeat_rate: f64,
    pub random_mean_orbit_repeat_rate: f64,
    pub stable_unfolded_indep_per_1k: f64,
    pub random_mean_indep_per_1k: f64,
    pub stable_unfolded_solve_ops: f64,
    pub stable_unfolded_targets_needed: f64,
    pub stable_orbit_folded_solve_ops: f64,
    pub stable_orbit_folded_targets_needed: f64,
    pub random_mean_solve_ops: f64,
    pub random_mean_targets_needed: f64,
    pub log2_stable_unfolded_over_random_ops: f64,
    pub log2_stable_unfolded_over_random_ci: (f64, f64),
    pub stable_unfolded_gap_bits_rho: f64,
    pub random_gap_bits_rho: f64,
    pub all_solves_verified: bool,
}

fn matched_rho_s(n: usize, is_koblitz: bool) -> f64 {
    if is_koblitz {
        (std::f64::consts::PI / (4.0 * (n as f64))).sqrt()
    } else {
        (std::f64::consts::PI / 4.0).sqrt()
    }
}

/// Build full signed factor base `{±P : x(P) in V}` with each canonical `x` giving
/// `(idx, +1)` and `(idx, -1)` (both points of `{P, -P}`), matching standard binary IC.
fn build_subspace_signed_fb(curve: &BinaryCurve, dim: usize, seed: u64) -> Vec<Point> {
    let mut rng = SplitMix64::new(seed);
    let xs = curve.field.random_subspace_elements(dim, &mut rng);
    let mut canon = Vec::new();
    for x in xs {
        if let Some(pt) = curve.lift_canonical(x) {
            canon.push(pt);
        }
    }
    canon.sort();
    canon.dedup();
    canon
}

/// Convert canonical points `canon` (size B) into signed points `signed` (size 2B):
/// `signed[2*i] = +canon[i]`, `signed[2*i + 1] = -canon[i]`.
/// Signed index `u` maps to `(col = u/2, sign_coeff = 1 if u%2==0 else r-1)`.
fn expand_signed_points(curve: &BinaryCurve, canon: &[Point]) -> Vec<Point> {
    let mut out = Vec::with_capacity(canon.len() * 2);
    for &p in canon {
        out.push(p);
        out.push(curve.neg(p));
    }
    out
}

#[inline]
fn signed_coeff(u: usize, mult: u64, r: u64) -> (usize, u64) {
    let col = u >> 1;
    let c = if (u & 1) == 0 {
        mult % r
    } else {
        let m = mult % r;
        if m == 0 { 0 } else { r - m }
    };
    (col, c)
}

#[inline]
fn has_cancelling_pair_2(u1: usize, u2: usize) -> bool {
    (u1 ^ u2) == 1
}

#[inline]
fn has_cancelling_pair_3(u1: usize, u2: usize, u3: usize) -> bool {
    (u1 ^ u2) == 1 || (u1 ^ u3) == 1 || (u2 ^ u3) == 1
}

fn bootstrap_ratio_ci(
    num_ops: &[u64],
    num_rel: &[u64],
    den_ops: &[u64],
    den_rel: &[u64],
    scale: f64,
    n_boot: usize,
    seed: u64,
) -> (f64, f64) {
    let len = num_ops.len();
    if len == 0 {
        return (f64::NAN, f64::NAN);
    }
    let mut rng = SplitMix64::new(seed);
    let mut samples = Vec::with_capacity(n_boot);
    for _ in 0..n_boot {
        let mut no = 0u64;
        let mut nr = 0u64;
        let mut do_ = 0u64;
        let mut dr = 0u64;
        for _ in 0..len {
            let idx = rng.next_usize(len);
            no += num_ops[idx];
            nr += num_rel[idx];
            do_ += den_ops[idx];
            dr += den_rel[idx];
        }
        if nr > 0 && dr > 0 && do_ > 0 {
            let cost_n = (no as f64) / (nr as f64);
            let cost_d = ((do_ as f64) * scale) / (dr as f64);
            samples.push(cost_n / cost_d);
        }
    }
    if samples.is_empty() {
        return (f64::NAN, f64::NAN);
    }
    samples.sort_by(|a, b| a.total_cmp(b));
    let lo = samples[(samples.len() * 25) / 1000];
    let hi = samples[((samples.len() * 975) / 1000).min(samples.len() - 1)];
    (lo, hi)
}

fn bootstrap_mean_log2_ratio_ci(
    stable_val: f64,
    random_vals: &[f64],
    n_boot: usize,
    seed: u64,
) -> (f64, f64) {
    if random_vals.is_empty() || stable_val <= 0.0 {
        return (f64::NAN, f64::NAN);
    }
    let mut rng = SplitMix64::new(seed);
    let mut samples = Vec::with_capacity(n_boot);
    for _ in 0..n_boot {
        let mut sum = 0.0;
        for _ in 0..random_vals.len() {
            sum += random_vals[rng.next_usize(random_vals.len())];
        }
        let mean_rand = sum / (random_vals.len() as f64);
        if mean_rand > 0.0 {
            samples.push((stable_val / mean_rand).log2());
        }
    }
    samples.sort_by(|a, b| a.total_cmp(b));
    let lo = samples[(samples.len() * 25) / 1000];
    let hi = samples[((samples.len() * 975) / 1000).min(samples.len() - 1)];
    (lo, hi)
}

#[derive(Copy, Clone, Eq, PartialEq)]
enum ChainArm {
    Plain,
    SymmetryBroken,
    Horner,
}

#[allow(clippy::too_many_arguments)]
fn measure_arm_on_targets(
    curve: &BinaryCurve,
    signed_fb: &[Point],
    fb_map: &HashMap<Point, usize>,
    phi1: &[Point],
    phi2: &[Point],
    m: usize,
    arm: ChainArm,
    targets: &[(u64, u64, Point)],
) -> ArmMetrics {
    let sb = signed_fb.len();
    let ncols = sb / 2;
    let r = curve.r;
    let lam = curve.lambda_phi;
    let lam2 = ((lam as u128 * lam as u128) % r as u128) as u64;
    let mut solver = IncrementalModSolver::new(ncols, r);
    let mut total_ops = 0u64;
    let mut raw_hits = 0u64;
    let mut distinct_relations = 0u64;
    let mut per_target_distinct = Vec::with_capacity(targets.len());
    let mut per_target_ops = Vec::with_capacity(targets.len());

    let mut seen_unordered: HashSet<[usize; 3]> = HashSet::new();

    for &(a_t, b_t, target) in targets {
        let mut t_ops = 0u64;
        let mut t_dist = 0u64;
        seen_unordered.clear();

        if m == 2 {
            for u1 in 0..sb {
                let p1 = match arm {
                    ChainArm::Plain | ChainArm::SymmetryBroken => signed_fb[u1],
                    ChainArm::Horner => phi1[u1],
                };
                let rem = curve.sub(target, p1);
                t_ops += 1;
                if let Some(&u2) = fb_map.get(&rem) {
                    if arm != ChainArm::Horner && has_cancelling_pair_2(u1, u2) {
                        continue;
                    }
                    match arm {
                        ChainArm::Plain => {
                            raw_hits += 1;
                            let key = [u1.min(u2), u1.max(u2), usize::MAX];
                            if seen_unordered.insert(key) {
                                distinct_relations += 1;
                                t_dist += 1;
                                solver.insert_relation(
                                    &[signed_coeff(u1, 1, r), signed_coeff(u2, 1, r)],
                                    a_t,
                                    b_t,
                                );
                            }
                        }
                        ChainArm::SymmetryBroken => {
                            if u1 <= u2 {
                                raw_hits += 1;
                                distinct_relations += 1;
                                t_dist += 1;
                                solver.insert_relation(
                                    &[signed_coeff(u1, 1, r), signed_coeff(u2, 1, r)],
                                    a_t,
                                    b_t,
                                );
                            }
                        }
                        ChainArm::Horner => {
                            raw_hits += 1;
                            distinct_relations += 1;
                            t_dist += 1;
                            solver.insert_relation(
                                &[signed_coeff(u1, lam, r), signed_coeff(u2, 1, r)],
                                a_t,
                                b_t,
                            );
                        }
                    }
                }
            }
        } else {
            // m == 3
            for u1 in 0..sb {
                let j_start = if arm == ChainArm::SymmetryBroken { u1 } else { 0 };
                let p1 = match arm {
                    ChainArm::Plain | ChainArm::SymmetryBroken => signed_fb[u1],
                    ChainArm::Horner => phi2[u1],
                };
                for u2 in j_start..sb {
                    let p2 = match arm {
                        ChainArm::Plain | ChainArm::SymmetryBroken => signed_fb[u2],
                        ChainArm::Horner => phi1[u2],
                    };
                    let sum12 = curve.add(p1, p2);
                    let rem = curve.sub(target, sum12);
                    t_ops += 1;
                    if let Some(&u3) = fb_map.get(&rem) {
                        if arm != ChainArm::Horner && has_cancelling_pair_3(u1, u2, u3) {
                            continue;
                        }
                        match arm {
                            ChainArm::Plain => {
                                raw_hits += 1;
                                let mut key = [u1, u2, u3];
                                key.sort_unstable();
                                if seen_unordered.insert(key) {
                                    distinct_relations += 1;
                                    t_dist += 1;
                                    solver.insert_relation(
                                        &[
                                            signed_coeff(u1, 1, r),
                                            signed_coeff(u2, 1, r),
                                            signed_coeff(u3, 1, r),
                                        ],
                                        a_t,
                                        b_t,
                                    );
                                }
                            }
                            ChainArm::SymmetryBroken => {
                                if u2 <= u3 {
                                    raw_hits += 1;
                                    distinct_relations += 1;
                                    t_dist += 1;
                                    solver.insert_relation(
                                        &[
                                            signed_coeff(u1, 1, r),
                                            signed_coeff(u2, 1, r),
                                            signed_coeff(u3, 1, r),
                                        ],
                                        a_t,
                                        b_t,
                                    );
                                }
                            }
                            ChainArm::Horner => {
                                raw_hits += 1;
                                distinct_relations += 1;
                                t_dist += 1;
                                solver.insert_relation(
                                    &[
                                        signed_coeff(u1, lam2, r),
                                        signed_coeff(u2, lam, r),
                                        signed_coeff(u3, 1, r),
                                    ],
                                    a_t,
                                    b_t,
                                );
                            }
                        }
                    }
                }
            }
        }
        total_ops += t_ops;
        per_target_distinct.push(t_dist);
        per_target_ops.push(t_ops);
    }

    let trials = targets.len();
    let arm_name = match arm {
        ChainArm::Plain => "plain_ordered_chain",
        ChainArm::SymmetryBroken => "symmetry_broken_chain",
        ChainArm::Horner => {
            if curve.is_koblitz {
                "tau_horner_chain"
            } else {
                "ord_horner_chain"
            }
        }
    }
    .to_string();

    ArmMetrics {
        arm_name,
        trials,
        total_ops,
        raw_hits,
        distinct_relations,
        independent_rank: solver.rank,
        distinct_rel_per_1k: (distinct_relations as f64) * 1000.0 / (trials as f64),
        indep_rank_per_1k: (solver.rank as f64) * 1000.0 / (trials as f64),
        ops_per_distinct_rel: if distinct_relations > 0 {
            (total_ops as f64) / (distinct_relations as f64)
        } else {
            f64::INFINITY
        },
        per_target_distinct,
        per_target_ops,
    }
}

#[allow(clippy::too_many_arguments)]
fn run_complete_dlp_solves(
    curve: &BinaryCurve,
    signed_fb: &[Point],
    fb_map: &HashMap<Point, usize>,
    phi1: &[Point],
    phi2: &[Point],
    m: usize,
    arm: ChainArm,
    instances: usize,
    seed: u64,
) -> SolveSummary {
    let sb = signed_fb.len();
    let ncols = sb / 2;
    let r = curve.r;
    let lam = curve.lambda_phi;
    let lam2 = ((lam as u128 * lam as u128) % r as u128) as u64;
    let mut rng = SplitMix64::new(seed);
    let max_targets = 20_000usize;
    let mut verified = 0usize;
    let mut sum_coll_ops = 0.0;
    let mut sum_la_ops = 0.0;
    let mut sum_total_ops = 0.0;
    let mut sum_targets = 0.0;

    for inst in 0..instances {
        let secret_k = 2 + (rng.next_u64() % (r - 3));
        let q_pt = curve.scalar_mul(curve.gen, secret_k);
        let mut solver = IncrementalModSolver::new(ncols, r);
        let mut coll_ops = 0u64;
        let mut targets_used = 0usize;
        let mut recovered: Option<u64> = None;
        let mut seen_unordered: HashSet<[usize; 3]> = HashSet::new();
        let mut trng = SplitMix64::new(seed ^ ((inst as u64 + 1) * 0x517C_C1B7_2722_0A95));

        'target_loop: for _ in 0..max_targets {
            targets_used += 1;
            let a_t = trng.next_u64() % r;
            let b_t = 1 + (trng.next_u64() % (r - 1));
            let target = curve.add(
                curve.scalar_mul(curve.gen, a_t),
                curve.scalar_mul(q_pt, b_t),
            );
            seen_unordered.clear();

            if m == 2 {
                for u1 in 0..sb {
                    let p1 = match arm {
                        ChainArm::Plain | ChainArm::SymmetryBroken => signed_fb[u1],
                        ChainArm::Horner => phi1[u1],
                    };
                    let rem = curve.sub(target, p1);
                    coll_ops += 1;
                    if let Some(&u2) = fb_map.get(&rem) {
                        if arm != ChainArm::Horner && has_cancelling_pair_2(u1, u2) {
                            continue;
                        }
                        let maybe = match arm {
                            ChainArm::Plain => {
                                let key = [u1.min(u2), u1.max(u2), usize::MAX];
                                if seen_unordered.insert(key) {
                                    solver
                                        .insert_relation(
                                            &[signed_coeff(u1, 1, r), signed_coeff(u2, 1, r)],
                                            a_t,
                                            b_t,
                                        )
                                        .1
                                } else {
                                    None
                                }
                            }
                            ChainArm::SymmetryBroken => {
                                if u1 <= u2 {
                                    solver
                                        .insert_relation(
                                            &[signed_coeff(u1, 1, r), signed_coeff(u2, 1, r)],
                                            a_t,
                                            b_t,
                                        )
                                        .1
                                } else {
                                    None
                                }
                            }
                            ChainArm::Horner => {
                                solver
                                    .insert_relation(
                                        &[signed_coeff(u1, lam, r), signed_coeff(u2, 1, r)],
                                        a_t,
                                        b_t,
                                    )
                                    .1
                            }
                        };
                        if let Some(k) = maybe {
                            recovered = Some(k);
                            break 'target_loop;
                        }
                    }
                }
            } else {
                for u1 in 0..sb {
                    let j_start = if arm == ChainArm::SymmetryBroken { u1 } else { 0 };
                    let p1 = match arm {
                        ChainArm::Plain | ChainArm::SymmetryBroken => signed_fb[u1],
                        ChainArm::Horner => phi2[u1],
                    };
                    for u2 in j_start..sb {
                        let p2 = match arm {
                            ChainArm::Plain | ChainArm::SymmetryBroken => signed_fb[u2],
                            ChainArm::Horner => phi1[u2],
                        };
                        let rem = curve.sub(target, curve.add(p1, p2));
                        coll_ops += 1;
                        if let Some(&u3) = fb_map.get(&rem) {
                            if arm != ChainArm::Horner && has_cancelling_pair_3(u1, u2, u3) {
                                continue;
                            }
                            let maybe = match arm {
                                ChainArm::Plain => {
                                    let mut key = [u1, u2, u3];
                                    key.sort_unstable();
                                    if seen_unordered.insert(key) {
                                        solver
                                            .insert_relation(
                                                &[
                                                    signed_coeff(u1, 1, r),
                                                    signed_coeff(u2, 1, r),
                                                    signed_coeff(u3, 1, r),
                                                ],
                                                a_t,
                                                b_t,
                                            )
                                            .1
                                    } else {
                                        None
                                    }
                                }
                                ChainArm::SymmetryBroken => {
                                    if u2 <= u3 {
                                        solver
                                            .insert_relation(
                                                &[
                                                    signed_coeff(u1, 1, r),
                                                    signed_coeff(u2, 1, r),
                                                    signed_coeff(u3, 1, r),
                                                ],
                                                a_t,
                                                b_t,
                                            )
                                            .1
                                    } else {
                                        None
                                    }
                                }
                                ChainArm::Horner => {
                                    solver
                                        .insert_relation(
                                            &[
                                                signed_coeff(u1, lam2, r),
                                                signed_coeff(u2, lam, r),
                                                signed_coeff(u3, 1, r),
                                            ],
                                            a_t,
                                            b_t,
                                        )
                                        .1
                                }
                            };
                            if let Some(k) = maybe {
                                recovered = Some(k);
                                break 'target_loop;
                            }
                        }
                    }
                }
            }
        }
        if let Some(k) = recovered {
            assert_eq!(
                curve.scalar_mul(curve.gen, k),
                q_pt,
                "Group replay verification failed for {}",
                curve.name
            );
            assert_eq!(k, secret_k);
            verified += 1;
        }
        sum_coll_ops += coll_ops as f64;
        sum_la_ops += solver.la_ops as f64;
        sum_total_ops += (coll_ops + solver.la_ops) as f64;
        sum_targets += targets_used as f64;
    }

    let inst_f = instances as f64;
    let mean_total = sum_total_ops / inst_f;
    let mean_s = mean_total / (r as f64).sqrt();
    let rho_s = matched_rho_s(curve.field.n, curve.is_koblitz);
    let arm_name = match arm {
        ChainArm::Plain => "plain_ordered_chain",
        ChainArm::SymmetryBroken => "symmetry_broken_chain",
        ChainArm::Horner => {
            if curve.is_koblitz {
                "tau_horner_chain"
            } else {
                "ord_horner_chain"
            }
        }
    }
    .to_string();

    SolveSummary {
        arm_name,
        instances,
        verified_recoveries: verified,
        mean_collection_ops: sum_coll_ops / inst_f,
        mean_la_ops: sum_la_ops / inst_f,
        mean_total_ops: mean_total,
        mean_targets_needed: sum_targets / inst_f,
        mean_s_cost: mean_s,
        matched_rho_s: rho_s,
        gap_bits_above_rho: (mean_s / rho_s).log2(),
    }
}

pub fn run_panel1a() -> Vec<Panel1ACellResult> {
    // Frozen parameters matching SEEDS.json exactly.
    let cells: &[(usize, usize, usize, usize, bool)] = &[
        // (n, m, dim_l, targets, do_full_solves)
        (17, 2, 8, 600, true),
        (19, 2, 9, 500, true),
        (23, 2, 10, 200, false),
        (17, 3, 6, 200, true),
        (19, 3, 6, 200, true),
        (23, 3, 7, 80, false),
    ];
    let mut results = Vec::new();
    let seed_curve = 490101u64;
    let seed_basis = 490102u64;
    let seed_target = 490103u64;
    let seed_dlp = 490104u64;
    let seed_boot = 490105u64;

    // Cache curves per n (all near-prime Koblitz curves + size-matched ordinary null).
    // Note: E_0 / GF(2^17) has smooth order 4 * 137 * 239 (no large prime subgroup).
    let mut curve_sets: HashMap<usize, Vec<BinaryCurve>> = HashMap::new();
    for &n in &[17usize, 19, 23] {
        let mut set = Vec::new();
        if n != 17 {
            set.push(BinaryCurve::koblitz(n, 0));
        }
        let k1 = BinaryCurve::koblitz(n, 1);
        let ord = BinaryCurve::ordinary_matched(n, seed_curve, k1.r);
        set.push(k1);
        set.push(ord);
        curve_sets.insert(n, set);
    }

    for &(n, m, dim_l, n_targets, do_solves) in cells {
        let curves = &curve_sets[&n];
        // Build raw subspace FBs and match exact cardinality across K0, K1, Ord at this cell.
        let mut raw_fbs: Vec<Vec<Point>> = curves
            .iter()
            .enumerate()
            .map(|(ci, c)| {
                build_subspace_signed_fb(
                    c,
                    dim_l,
                    seed_basis ^ ((n as u64) << 16) ^ ((m as u64) << 8) ^ (ci as u64),
                )
            })
            .collect();
        let matched_fb_len = raw_fbs.iter().map(|v| v.len()).min().unwrap_or(0);
        assert!(matched_fb_len >= 12, "Factor base too small at n={n}, m={m}");
        for fb in &mut raw_fbs {
            fb.truncate(matched_fb_len);
        }

        let m_fact = if m == 2 { 2.0 } else { 6.0 };

        for (ci, (curve, canon_fb)) in curves.iter().zip(raw_fbs.iter()).enumerate() {
            let signed_fb = expand_signed_points(curve, canon_fb);
            let mut fb_map = HashMap::with_capacity(signed_fb.len() * 2);
            for (idx, &pt) in signed_fb.iter().enumerate() {
                fb_map.insert(pt, idx);
            }
            let phi1: Vec<Point> = signed_fb.iter().map(|&p| curve.horner_step(p)).collect();
            let phi2: Vec<Point> = phi1.iter().map(|&p| curve.horner_step(p)).collect();

            // Deterministic target stream for this cell/curve.
            let mut trng = SplitMix64::new(
                seed_target ^ ((n as u64) << 24) ^ ((m as u64) << 12) ^ (ci as u64),
            );
            let secret_q_k = 2 + (trng.next_u64() % (curve.r - 3));
            let q_pt = curve.scalar_mul(curve.gen, secret_q_k);
            let mut targets = Vec::with_capacity(n_targets);
            for _ in 0..n_targets {
                let a_t = trng.next_u64() % curve.r;
                let b_t = 1 + (trng.next_u64() % (curve.r - 1));
                let target = curve.add(
                    curve.scalar_mul(curve.gen, a_t),
                    curve.scalar_mul(q_pt, b_t),
                );
                targets.push((a_t, b_t, target));
            }

            let plain = measure_arm_on_targets(
                curve,
                &signed_fb,
                &fb_map,
                &phi1,
                &phi2,
                m,
                ChainArm::Plain,
                &targets,
            );
            let sb_lookup = measure_arm_on_targets(
                curve,
                &signed_fb,
                &fb_map,
                &phi1,
                &phi2,
                m,
                ChainArm::SymmetryBroken,
                &targets,
            );
            let horner = measure_arm_on_targets(
                curve,
                &signed_fb,
                &fb_map,
                &phi1,
                &phi2,
                m,
                ChainArm::Horner,
                &targets,
            );

            let ratio_vs_sb_lookup = horner.ops_per_distinct_rel / sb_lookup.ops_per_distinct_rel;
            let ratio_vs_sb_lookup_ci = bootstrap_ratio_ci(
                &horner.per_target_ops,
                &horner.per_target_distinct,
                &sb_lookup.per_target_ops,
                &sb_lookup.per_target_distinct,
                1.0,
                1000,
                seed_boot ^ ((n as u64) << 16) ^ ((m as u64) << 8) ^ (ci as u64),
            );

            // Full-m! symmetry breaking cuts plain search work by exactly m!.
            let sb_full_cost = plain.ops_per_distinct_rel / m_fact;
            let ratio_vs_sb_full = horner.ops_per_distinct_rel / sb_full_cost;
            let ratio_vs_sb_full_ci = bootstrap_ratio_ci(
                &horner.per_target_ops,
                &horner.per_target_distinct,
                &plain.per_target_ops,
                &plain.per_target_distinct,
                1.0 / m_fact,
                1000,
                seed_boot ^ 0xABCD ^ ((n as u64) << 16) ^ ((m as u64) << 8) ^ (ci as u64),
            );
            let ratio_plain_vs_horner = plain.ops_per_distinct_rel / horner.ops_per_distinct_rel;

            let solves = if do_solves {
                let sseed = seed_dlp ^ ((n as u64) << 20) ^ ((m as u64) << 10) ^ (ci as u64);
                vec![
                    run_complete_dlp_solves(
                        curve,
                        &signed_fb,
                        &fb_map,
                        &phi1,
                        &phi2,
                        m,
                        ChainArm::Plain,
                        4,
                        sseed,
                    ),
                    run_complete_dlp_solves(
                        curve,
                        &signed_fb,
                        &fb_map,
                        &phi1,
                        &phi2,
                        m,
                        ChainArm::SymmetryBroken,
                        4,
                        sseed,
                    ),
                    run_complete_dlp_solves(
                        curve,
                        &signed_fb,
                        &fb_map,
                        &phi1,
                        &phi2,
                        m,
                        ChainArm::Horner,
                        4,
                        sseed,
                    ),
                ]
            } else {
                Vec::new()
            };

            results.push(Panel1ACellResult {
                n,
                m,
                curve_name: curve.name.clone(),
                is_koblitz: curve.is_koblitz,
                r: curve.r,
                fb_size: signed_fb.len(),
                subspace_dim: dim_l,
                plain,
                sb_lookup,
                horner,
                ratio_horner_vs_sb_lookup: ratio_vs_sb_lookup,
                ratio_horner_vs_sb_lookup_ci: ratio_vs_sb_lookup_ci,
                ratio_horner_vs_sb_full: ratio_vs_sb_full,
                ratio_horner_vs_sb_full_ci: ratio_vs_sb_full_ci,
                ratio_plain_vs_horner,
                solves,
            });
        }
    }

    results
}

fn exact_sumset_coverage_m2(curve: &BinaryCurve, fb: &[Point]) -> f64 {
    let mut sums: HashSet<Point> = HashSet::with_capacity(fb.len() * fb.len() / 2);
    for i in 0..fb.len() {
        for j in i..fb.len() {
            sums.insert(curve.add(fb[i], fb[j]));
        }
    }
    (sums.len() as f64) / (curve.r as f64)
}

/// Canonical Frobenius-orbit signature of an unordered pair {P, Q} on a Koblitz curve.
fn frobenius_pair_orbit_sig(curve: &BinaryCurve, mut p: Point, mut q: Point) -> (Point, Point) {
    let mut best = if p <= q { (p, q) } else { (q, p) };
    for _ in 1..curve.field.n {
        p = curve.frobenius(p);
        q = curve.frobenius(q);
        let cand = if p <= q { (p, q) } else { (q, p) };
        if cand < best {
            best = cand;
        }
    }
    best
}

struct BallMeasure {
    exact_p_sys: f64,
    raw_yield_per_1k: f64,
    orbit_repeat_rate: f64,
    indep_per_1k: f64,
    unfolded_solve_ops: f64,
    unfolded_targets_needed: f64,
    verified: bool,
}

fn measure_hamming_ball_basis(
    curve: &BinaryCurve,
    fb: &[Point],
    n_targets_yield: usize,
    max_targets_solve: usize,
    seed: u64,
) -> BallMeasure {
    let b = fb.len();
    let r = curve.r;
    let exact_p_sys = exact_sumset_coverage_m2(curve, fb);
    let mut fb_map = HashMap::with_capacity(b * 2);
    for (idx, &pt) in fb.iter().enumerate() {
        fb_map.insert(pt, idx);
    }

    let mut rng = SplitMix64::new(seed);
    let secret_k = 2 + (rng.next_u64() % (r - 3));
    let q_pt = curve.scalar_mul(curve.gen, secret_k);

    let mut solver = IncrementalModSolver::new(b, r);
    let mut seen_orbits: HashSet<(Point, Point)> = HashSet::new();
    let mut raw_rels_window = 0u64;
    let mut repeat_rels_window = 0u64;
    let mut rank_at_window = 0usize;

    let mut coll_ops = 0u64;
    let mut solved_ops = 0u64;
    let mut solved_targets = max_targets_solve;
    let mut verified = false;

    for t in 0..max_targets_solve {
        let a_t = rng.next_u64() % r;
        let b_t = 1 + (rng.next_u64() % (r - 1));
        let target = curve.add(
            curve.scalar_mul(curve.gen, a_t),
            curve.scalar_mul(q_pt, b_t),
        );
        for i1 in 0..b {
            let rem = curve.sub(target, fb[i1]);
            coll_ops += 1;
            if let Some(&i2) = fb_map.get(&rem) {
                if i1 <= i2 {
                    if t < n_targets_yield {
                        raw_rels_window += 1;
                        let sig = frobenius_pair_orbit_sig(curve, fb[i1], fb[i2]);
                        if !seen_orbits.insert(sig) {
                            repeat_rels_window += 1;
                        }
                    }
                    let (_inc, maybe_k) = solver.insert_relation(&[(i1, 1), (i2, 1)], a_t, b_t);
                    if !verified {
                        if let Some(k) = maybe_k {
                            assert_eq!(curve.scalar_mul(curve.gen, k), q_pt);
                            assert_eq!(k, secret_k);
                            verified = true;
                            solved_ops = coll_ops + solver.la_ops;
                            solved_targets = t + 1;
                        }
                    }
                }
            }
        }
        if t + 1 == n_targets_yield {
            rank_at_window = solver.rank;
        }
        if verified && t + 1 >= n_targets_yield {
            break;
        }
    }

    if !verified {
        solved_ops = coll_ops + solver.la_ops;
    }

    BallMeasure {
        exact_p_sys,
        raw_yield_per_1k: (raw_rels_window as f64) * 1000.0 / (n_targets_yield as f64),
        orbit_repeat_rate: if raw_rels_window > 0 {
            (repeat_rels_window as f64) / (raw_rels_window as f64)
        } else {
            0.0
        },
        indep_per_1k: (rank_at_window as f64) * 1000.0 / (n_targets_yield as f64),
        unfolded_solve_ops: solved_ops as f64,
        unfolded_targets_needed: solved_targets as f64,
        verified,
    }
}

/// Orbit-folded solver on a Frobenius-stable factor base: each point P = tau^e(O_idx)
/// maps to `(orbit_idx, lam^e mod r)`, compressing the matrix from |F| columns to |F|/n columns.
fn measure_orbit_folded_solve(
    curve: &BinaryCurve,
    fb: &[Point],
    max_targets: usize,
    seed: u64,
) -> (usize, f64, f64, bool) {
    let r = curve.r;
    let n = curve.field.n;
    let lam = curve.lambda_phi;
    let mut pow_lam = vec![1u64; n];
    for i in 1..n {
        pow_lam[i] = ((pow_lam[i - 1] as u128 * lam as u128) % r as u128) as u64;
    }

    let fb_set: HashSet<Point> = fb.iter().copied().collect();
    let mut visited: HashSet<Point> = HashSet::new();
    let mut pt_to_orbit: HashMap<Point, (usize, u64)> = HashMap::with_capacity(fb.len() * 2);
    let mut orbit_count = 0usize;

    for &p in fb {
        if visited.contains(&p) {
            continue;
        }
        let oid = orbit_count;
        orbit_count += 1;
        let mut cur = p;
        for &coeff in &pow_lam {
            assert!(
                fb_set.contains(&cur),
                "Expected Frobenius stability for {}",
                curve.name
            );
            visited.insert(cur);
            pt_to_orbit.insert(cur, (oid, coeff));
            cur = curve.frobenius(cur);
        }
    }

    let mut rng = SplitMix64::new(seed);
    let secret_k = 2 + (rng.next_u64() % (r - 3));
    let q_pt = curve.scalar_mul(curve.gen, secret_k);
    let mut solver = IncrementalModSolver::new(orbit_count, r);
    let mut coll_ops = 0u64;
    let mut targets_used = max_targets;
    let mut verified = false;
    let mut fb_map = HashMap::with_capacity(fb.len() * 2);
    for (idx, &pt) in fb.iter().enumerate() {
        fb_map.insert(pt, idx);
    }

    'outer: for t in 0..max_targets {
        let a_t = rng.next_u64() % r;
        let b_t = 1 + (rng.next_u64() % (r - 1));
        let target = curve.add(
            curve.scalar_mul(curve.gen, a_t),
            curve.scalar_mul(q_pt, b_t),
        );
        for i1 in 0..fb.len() {
            let rem = curve.sub(target, fb[i1]);
            coll_ops += 1;
            if let Some(&i2) = fb_map.get(&rem) {
                if i1 <= i2 {
                    let (o1, c1) = pt_to_orbit[&fb[i1]];
                    let (o2, c2) = pt_to_orbit[&fb[i2]];
                    if let (_, Some(k)) = solver.insert_relation(&[(o1, c1), (o2, c2)], a_t, b_t) {
                        assert_eq!(curve.scalar_mul(curve.gen, k), q_pt);
                        assert_eq!(k, secret_k);
                        verified = true;
                        targets_used = t + 1;
                        break 'outer;
                    }
                }
            }
        }
    }

    (
        orbit_count,
        (coll_ops + solver.la_ops) as f64,
        targets_used as f64,
        verified,
    )
}

pub fn run_panel1b() -> Vec<Panel1BCurveResult> {
    let mut out = Vec::new();
    let n_random = 20usize;
    let n_targets_yield = 1500usize;
    let max_targets_solve = 25_000usize;

    for &(n, a) in &[(17usize, 1u32), (19, 0), (19, 1)] {
            let curve = BinaryCurve::koblitz(n, a);
            let nb = curve.field.find_normal_basis(490201 ^ (n as u64));
            let stable_xs = curve.field.hamming_ball_w2(&nb);
            let mut stable_fb: Vec<Point> = stable_xs
                .iter()
                .filter_map(|&x| curve.lift_canonical(x))
                .collect();
            stable_fb.sort();
            stable_fb.dedup();

            // Verify exact Frobenius stability of stable_fb.
            let stable_set: HashSet<Point> = stable_fb.iter().copied().collect();
            let is_frob_stable = stable_fb
                .iter()
                .all(|&p| stable_set.contains(&curve.frobenius(p)));
            assert!(is_frob_stable);

            let base_seed = 490203u64 ^ ((n as u64) << 16) ^ (a as u64);
            let stab_m = measure_hamming_ball_basis(
                &curve,
                &stable_fb,
                n_targets_yield,
                max_targets_solve,
                base_seed,
            );
            let (orbit_count, folded_ops, folded_targets, folded_ver) =
                measure_orbit_folded_solve(&curve, &stable_fb, max_targets_solve, base_seed);

            // 20 matched random-basis w<=2 Hamming balls.
            let mut gl_rng = SplitMix64::new(490202u64 ^ ((n as u64) << 16) ^ (a as u64));
            let mut rand_fb_sizes = Vec::with_capacity(n_random);
            let mut rand_p_sys = Vec::with_capacity(n_random);
            let mut rand_raw = Vec::with_capacity(n_random);
            let mut rand_repeat = Vec::with_capacity(n_random);
            let mut rand_indep = Vec::with_capacity(n_random);
            let mut rand_solve_ops = Vec::with_capacity(n_random);
            let mut rand_solve_targets = Vec::with_capacity(n_random);
            let mut all_verified = stab_m.verified && folded_ver;

            for bi in 0..n_random {
                let rbasis = curve.field.random_basis(&mut gl_rng);
                let rxs = curve.field.hamming_ball_w2(&rbasis);
                let mut rfb: Vec<Point> = rxs
                    .iter()
                    .filter_map(|&x| curve.lift_canonical(x))
                    .collect();
                rfb.sort();
                rfb.dedup();
                let rm = measure_hamming_ball_basis(
                    &curve,
                    &rfb,
                    n_targets_yield,
                    max_targets_solve,
                    base_seed ^ ((bi as u64 + 1) * 0x9E37_79B9),
                );
                all_verified &= rm.verified;
                rand_fb_sizes.push(rfb.len() as f64);
                rand_p_sys.push(rm.exact_p_sys);
                rand_raw.push(rm.raw_yield_per_1k);
                rand_repeat.push(rm.orbit_repeat_rate);
                rand_indep.push(rm.indep_per_1k);
                rand_solve_ops.push(rm.unfolded_solve_ops);
                rand_solve_targets.push(rm.unfolded_targets_needed);
            }

            let mean = |v: &[f64]| v.iter().sum::<f64>() / (v.len() as f64);
            let mean_rand_p = mean(&rand_p_sys);
            let mean_rand_ops = mean(&rand_solve_ops);
            let rho_s = matched_rho_s(n, true);
            let sqrt_r = (curve.r as f64).sqrt();
            let ci = bootstrap_mean_log2_ratio_ci(
                stab_m.unfolded_solve_ops,
                &rand_solve_ops,
                1000,
                490205u64 ^ ((n as u64) << 16) ^ (a as u64),
            );

            out.push(Panel1BCurveResult {
                n,
                curve_name: curve.name.clone(),
                r: curve.r,
                ball_size_x: stable_xs.len(),
                stable_fb_size: stable_fb.len(),
                stable_orbit_count: orbit_count,
                stable_is_frob_stable: is_frob_stable,
                random_bases_count: n_random,
                random_mean_fb_size: mean(&rand_fb_sizes),
                stable_exact_p_sys: stab_m.exact_p_sys,
                random_mean_exact_p_sys: mean_rand_p,
                p_sys_ratio_stable_over_random: stab_m.exact_p_sys / mean_rand_p,
                stable_raw_yield_per_1k: stab_m.raw_yield_per_1k,
                random_mean_raw_yield_per_1k: mean(&rand_raw),
                stable_orbit_repeat_rate: stab_m.orbit_repeat_rate,
                random_mean_orbit_repeat_rate: mean(&rand_repeat),
                stable_unfolded_indep_per_1k: stab_m.indep_per_1k,
                random_mean_indep_per_1k: mean(&rand_indep),
                stable_unfolded_solve_ops: stab_m.unfolded_solve_ops,
                stable_unfolded_targets_needed: stab_m.unfolded_targets_needed,
                stable_orbit_folded_solve_ops: folded_ops,
                stable_orbit_folded_targets_needed: folded_targets,
                random_mean_solve_ops: mean_rand_ops,
                random_mean_targets_needed: mean(&rand_solve_targets),
                log2_stable_unfolded_over_random_ops: (stab_m.unfolded_solve_ops / mean_rand_ops)
                    .log2(),
                log2_stable_unfolded_over_random_ci: ci,
                stable_unfolded_gap_bits_rho: ((stab_m.unfolded_solve_ops / sqrt_r) / rho_s).log2(),
                random_gap_bits_rho: ((mean_rand_ops / sqrt_r) / rho_s).log2(),
                all_solves_verified: all_verified,
            });
    }

    out
}
