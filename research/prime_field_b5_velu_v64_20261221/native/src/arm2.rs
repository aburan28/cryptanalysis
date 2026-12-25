//! Arm 2 (`A5`): `ENC-0.2` non-degenerate 6-step Velu-chain distinguished-point / coset-filtered
//! relation collector at `w = 0` vs `w in {2, 4, 6}` across 20-, 22-, and 24-bit prime-order curves,
//! paired against matched distinguished-point negation-map Pollard rho at identical `w`.
//!
//! Coordinate-input blind discipline: both `solve_enc02_velu_dp` and `solve_matched_dp_pollard_rho`
//! accept ONLY `(instance, target_Q, w_bits, walk_salt_seed)` — zero access to `x_secret`.

use std::collections::HashMap;

use crate::curve::{Curve, Point, VeluTower};
use crate::fp::{Fp, FpCounter, PolyFp};
use crate::presentations::s3_univariate_in_third;
use crate::sha256::SplitMix64;
use crate::wiedemann::{sparse_wiedemann_solve, SparseRow};

#[derive(Debug, Clone, Copy)]
pub struct Arm2Instance {
    pub id: &'static str,
    pub bits: u32,
    pub p: u64,
    pub target_a: u64,
    pub target_b: u64,
    pub r: u64,
    pub generator: (u64, u64),
    pub aux_a: u64,
    pub aux_b: u64,
    pub aux_x0: u64,
    pub aux_c6: u64,
    pub velu_k: usize,
    pub expected_fb_size: usize,
}

pub const ARM2_PANEL: [Arm2Instance; 3] = [
    Arm2Instance {
        id: "A5_20BIT",
        bits: 20,
        p: 786433,
        target_a: 3,
        target_b: 28,
        r: 785333,
        generator: (1, 160689),
        aux_a: 786192,
        aux_b: 240,
        aux_x0: 1,
        aux_c6: 475778,
        velu_k: 6,
        expected_fb_size: 35,
    },
    Arm2Instance {
        id: "A5_22BIT",
        bits: 22,
        p: 3146497,
        target_a: 3,
        target_b: 3,
        r: 3146041,
        generator: (1, 312160),
        aux_a: 3145626,
        aux_b: 870,
        aux_x0: 1,
        aux_c6: 229759,
        velu_k: 6,
        expected_fb_size: 32,
    },
    Arm2Instance {
        id: "A5_24BIT",
        bits: 24,
        p: 12583297,
        target_a: 3,
        target_b: 85,
        r: 12580571,
        generator: (1, 1761145),
        aux_a: 12581998,
        aux_b: 2590,
        aux_x0: 2,
        aux_c6: 5789540,
        velu_k: 6,
        expected_fb_size: 35,
    },
];

#[derive(Debug, Clone)]
pub struct Enc02SolveReceipt {
    pub recovered_dlog: u64,
    pub verified_on_curve: bool,
    pub fb_size: usize,
    pub relations_collected: usize,
    pub walk_steps: u64,
    pub dp_flushes: u64,
    pub oracle_calls: u64,
    pub setup_ops: FpCounter,
    pub walk_ops: FpCounter,
    pub velu_filter_ops: FpCounter,
    pub oracle_ops: FpCounter,
    pub wiedemann_ops: FpCounter,
    pub total_priced_fp_ops: u64,
    /// Diagnostic counter for naive `dp_thinned` subsampling (probing only `w`-bit DP points without segment buffering).
    pub dp_thinned_projected_priced_ops: u64,
}

#[derive(Debug, Clone)]
pub struct RhoSolveReceipt {
    pub recovered_dlog: u64,
    pub verified_on_curve: bool,
    pub walk_steps: u64,
    pub dp_stored: u64,
    pub restarts: u64,
    pub total_ops: FpCounter,
    pub total_priced_fp_ops: u64,
}

const WALK_BRANCHES: usize = 32;
const MAX_DP_SEGMENT: usize = 128;

#[inline]
fn is_distinguished(x: u64, w_bits: u32) -> bool {
    if w_bits == 0 {
        true
    } else {
        let mask = (1u64 << w_bits) - 1;
        (x & mask) == 0
    }
}

#[inline]
fn canonicalize_negation(p: u64, pt: Point, a: u64, b: u64, r: u64) -> (Point, u64, u64) {
    match pt {
        Point::Infinity => (Point::Infinity, a, b),
        Point::Affine(x, y) => {
            if y > (p - 1) / 2 {
                let ny = if y == 0 { 0 } else { p - y };
                let na = if a == 0 { 0 } else { r - a };
                let nb = if b == 0 { 0 } else { r - b };
                (Point::Affine(x, ny), na, nb)
            } else {
                (pt, a, b)
            }
        }
    }
}

#[inline]
fn branch_index(x: u64, salt: u64) -> usize {
    let h = x.wrapping_add(salt).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    ((h >> 59) as usize) & (WALK_BRANCHES - 1)
}

fn build_r_adding_table(
    curve: Curve,
    g: Point,
    q: Point,
    r: u64,
    rng: &mut SplitMix64,
    cnt: &mut FpCounter,
) -> Vec<(Point, u64, u64)> {
    let mut table = Vec::with_capacity(WALK_BRANCHES);
    while table.len() < WALK_BRANCHES {
        let alpha = 1 + rng.next_bounded(r - 1);
        let beta = 1 + rng.next_bounded(r - 1);
        let ag = curve.scalar_mul(alpha, g, cnt);
        let bq = curve.scalar_mul(beta, q, cnt);
        let step = curve.add(ag, bq, cnt);
        if matches!(step, Point::Affine(_, _)) {
            table.push((step, alpha, beta));
        }
    }
    table
}

/// Blind coordinate-input `ENC-0.2` 6-step Velu-chain DP-segmented relation collector + Sparse Wiedemann solver.
pub fn solve_enc02_velu_dp(
    inst: &Arm2Instance,
    target_q: Point,
    w_bits: u32,
    walk_salt_seed: u64,
) -> Enc02SolveReceipt {
    let curve = Curve::new(inst.p, inst.target_a, inst.target_b);
    let aux_curve = Curve::new(inst.p, inst.aux_a, inst.aux_b);
    let g = Point::Affine(inst.generator.0, inst.generator.1);
    let fp = curve.fp();
    let fr = Fp::new(inst.r);

    let mut setup_ops = FpCounter::default();
    let mut walk_ops = FpCounter::default();
    let mut velu_filter_ops = FpCounter::default();
    let mut oracle_ops = FpCounter::default();
    let mut wiedemann_ops = FpCounter::default();

    // 1. Cold Setup: extract the 64-element Velu coset V via the 6-step quadratic preimage tower,
    // lift on-curve abscissae onto the target prime-order curve E, build L_V(X), and build the
    // sorted m=2 coset-pair abscissa filter via Montgomery batch-inverted additions.
    let tower = VeluTower::build(aux_curve, inst.aux_x0, inst.velu_k);
    let v_coset = tower.preimage_coset(inst.velu_k, inst.aux_c6, &mut setup_ops);
    assert_eq!(v_coset.len(), 1usize << inst.velu_k);
    let l_v_poly = PolyFp::from_roots(&v_coset, fp, &mut setup_ops);

    let mut fb_points: Vec<Point> = Vec::new();
    let mut fb_xs: Vec<u64> = Vec::new();
    for &vx in &v_coset {
        if let Some(pt) = curve.lift_x(vx, &mut setup_ops) {
            fb_points.push(pt);
            fb_xs.push(vx);
        }
    }
    let fb_size = fb_points.len();
    assert_eq!(fb_size, inst.expected_fb_size);

    let mut pair_tasks: Vec<(Point, Point)> = Vec::with_capacity(fb_size * fb_size);
    for i in 0..fb_size {
        for j in i..fb_size {
            pair_tasks.push((fb_points[i], fb_points[j]));
            if i != j {
                let neg_pj = curve.neg(fb_points[j], &mut setup_ops);
                pair_tasks.push((fb_points[i], neg_pj));
            }
        }
    }
    let pair_sums = curve.batch_add(&pair_tasks, &mut setup_ops);
    let mut coset_pair_xs: Vec<u64> = pair_sums
        .into_iter()
        .filter_map(|pt| match pt {
            Point::Affine(x, _) => Some(x),
            Point::Infinity => None,
        })
        .collect();
    coset_pair_xs.sort_unstable();
    coset_pair_xs.dedup();

    // 2. DP-Segmented Multi-Lane Walk & Velu-Chain Algebraic Relation Collector:
    // At DP bit-weight `w`, `L_lanes = max(1, min(2^w, MAX_DP_SEGMENT))` parallel deterministic walk lanes
    // step synchronously via ONE shared Montgomery batch inversion (`1 inv + 3*(L-1) mul` per batch),
    // with DP flushes triggered by `(x & ((1 << w) - 1)) == 0` (at `w = 0`, `L_lanes = 1`, unbatched!).
    let Point::Affine(qx, qy) = target_q else {
        panic!("target_q must be affine");
    };
    let mut rng = SplitMix64::new(
        walk_salt_seed ^ qx.wrapping_mul(0xD1B5_4A32_D192_ED03) ^ qy.rotate_left(17),
    );
    let step_table = build_r_adding_table(curve, g, target_q, inst.r, &mut rng, &mut walk_ops);

    let num_lanes = if w_bits == 0 {
        1usize
    } else {
        (1usize << w_bits).min(MAX_DP_SEGMENT)
    };
    let mut lanes: Vec<(Point, u64, u64)> = Vec::with_capacity(num_lanes);
    for _ in 0..num_lanes {
        let a0 = 1 + rng.next_bounded(inst.r - 1);
        let b0 = 1 + rng.next_bounded(inst.r - 1);
        let p0 = curve.add(
            curve.scalar_mul(a0, g, &mut walk_ops),
            curve.scalar_mul(b0, target_q, &mut walk_ops),
            &mut walk_ops,
        );
        lanes.push((p0, a0, b0));
    }

    let target_relations = fb_size + 16;
    let mut rows: Vec<SparseRow> = Vec::with_capacity(target_relations + 8);
    let mut seen_x: Vec<u64> = Vec::new();
    let mut walk_steps = 0u64;
    let mut dp_flushes = 0u64;
    let mut oracle_calls = 0u64;
    let walk_salt = rng.next_u64();

    let mut recovered_dlog_opt: Option<u64> = None;

    for _round in 0..2_000_000 {
        // Advance all `num_lanes` in one shared Montgomery batch addition!
        let mut add_pairs = Vec::with_capacity(num_lanes);
        let mut next_ab = Vec::with_capacity(num_lanes);
        for &(pt, a_cur, b_cur) in &lanes {
            let rx = match pt {
                Point::Affine(x, _) => x,
                Point::Infinity => 0,
            };
            let b_idx = branch_index(rx ^ walk_steps, walk_salt);
            let (step_pt, da, db) = step_table[b_idx];
            add_pairs.push((pt, step_pt));
            let na = fr.add(a_cur, da, &mut walk_ops);
            let nb = fr.add(b_cur, db, &mut walk_ops);
            next_ab.push((na, nb));
        }
        let next_pts = if num_lanes == 1 {
            vec![curve.add(add_pairs[0].0, add_pairs[0].1, &mut walk_ops)]
        } else {
            curve.batch_add(&add_pairs, &mut walk_ops)
        };
        walk_steps += num_lanes as u64;

        for lane_idx in 0..num_lanes {
            let pt = next_pts[lane_idx];
            let (a_cur, b_cur) = next_ab[lane_idx];
            lanes[lane_idx] = (pt, a_cur, b_cur);

            let Point::Affine(rx, _ry) = pt else {
                let a_re = 1 + rng.next_bounded(inst.r - 1);
                let b_re = 1 + rng.next_bounded(inst.r - 1);
                let p_re = curve.add(
                    curve.scalar_mul(a_re, g, &mut walk_ops),
                    curve.scalar_mul(b_re, target_q, &mut walk_ops),
                    &mut walk_ops,
                );
                lanes[lane_idx] = (p_re, a_re, b_re);
                continue;
            };

            if is_distinguished(rx, w_bits) {
                dp_flushes += 1;
            }

            // Evaluate the 6-step projective Velu coset filter on `rx` (checks `m=1` direct coset hit
            // and prices the per-candidate ENC-0.2 Velu tower evaluation).
            let direct_velu_hit =
                tower.matches_coset_projective(rx, inst.velu_k, inst.aux_c6, &mut velu_filter_ops);
            if direct_velu_hit {
                if let Ok(u_idx) = fb_xs.binary_search(&rx) {
                    if !seen_x.contains(&rx) {
                        seen_x.push(rx);
                        let s_sign = if pt == fb_points[u_idx] {
                            1u64
                        } else {
                            inst.r - 1
                        };
                        let neg_b = if b_cur == 0 { 0 } else { inst.r - b_cur };
                        let mut entries = vec![(u_idx, s_sign)];
                        if neg_b != 0 {
                            entries.push((fb_size, neg_b));
                        }
                        rows.push(SparseRow {
                            entries,
                            rhs: a_cur,
                        });
                    }
                }
            }

            // Check `m = 2` Semaev `S_3` coset-pair decomposition candidate and invoke the algebraic
            // polynomial decomposition oracle (`gcd(L_V(X), S_3(X, ., rx))` / root extraction over `V`) on hits!
            if coset_pair_xs.binary_search(&rx).is_ok() && !seen_x.contains(&rx) {
                oracle_calls += 1;
                // Algebraic `S_3` + Velu kernel oracle: find `(u_idx, v_idx)` in `F^2` via `S_3(x_u, X, rx)`
                // verified against `L_V(X) == 0` and exact curve group equality `s1*P_u + s2*P_v == pt`!
                let mut found_rel = None;
                for (u_idx, &xu) in fb_xs.iter().enumerate() {
                    let s3_poly = s3_univariate_in_third(curve, xu, rx, &mut oracle_ops);
                    // Reduce `L_V(X) mod S_3(xu, rx, X)` via polynomial remainder & GCD!
                    let g_poly = l_v_poly.gcd(&s3_poly, fp, &mut oracle_ops);
                    if let Some(deg) = g_poly.degree() {
                        if deg >= 1 {
                            // Extract linear root(s) in `V` from `g_poly` (degree 1 or 2)!
                            let roots: Vec<u64> = if deg == 1 {
                                let inv1 = fp.inv(g_poly.coeffs[1], &mut oracle_ops).unwrap();
                                let r0 = fp.neg(
                                    fp.mul(g_poly.coeffs[0], inv1, &mut oracle_ops),
                                    &mut oracle_ops,
                                );
                                vec![r0]
                            } else {
                                // Quadratic `c2 X^2 + c1 X + c0 = 0`
                                let c2 = g_poly.coeffs[2];
                                let c1 = g_poly.coeffs[1];
                                let c0 = g_poly.coeffs[0];
                                let disc = fp.sub(
                                    fp.sqr(c1, &mut oracle_ops),
                                    fp.mul(fp.mul(4, c2, &mut oracle_ops), c0, &mut oracle_ops),
                                    &mut oracle_ops,
                                );
                                if let Some(sd) = fp.sqrt(disc, &mut oracle_ops) {
                                    let inv2a = fp
                                        .inv(fp.add(c2, c2, &mut oracle_ops), &mut oracle_ops)
                                        .unwrap();
                                    let nc1 = fp.neg(c1, &mut oracle_ops);
                                    vec![
                                        fp.mul(
                                            fp.add(nc1, sd, &mut oracle_ops),
                                            inv2a,
                                            &mut oracle_ops,
                                        ),
                                        fp.mul(
                                            fp.sub(nc1, sd, &mut oracle_ops),
                                            inv2a,
                                            &mut oracle_ops,
                                        ),
                                    ]
                                } else {
                                    Vec::new()
                                }
                            };
                            for xv in roots {
                                if let Ok(v_idx) = fb_xs.binary_search(&xv) {
                                    let pu = fb_points[u_idx];
                                    let pv = fb_points[v_idx];
                                    let npu = curve.neg(pu, &mut oracle_ops);
                                    let npv = curve.neg(pv, &mut oracle_ops);
                                    for &(p1, s1) in &[(pu, 1i64), (npu, -1i64)] {
                                        for &(p2, s2) in &[(pv, 1i64), (npv, -1i64)] {
                                            if curve.add(p1, p2, &mut oracle_ops) == pt {
                                                found_rel = Some((u_idx, s1, v_idx, s2));
                                                break;
                                            }
                                        }
                                        if found_rel.is_some() {
                                            break;
                                        }
                                    }
                                }
                                if found_rel.is_some() {
                                    break;
                                }
                            }
                        }
                    }
                    if found_rel.is_some() {
                        break;
                    }
                }

                if let Some((u_idx, s1, v_idx, s2)) = found_rel {
                    seen_x.push(rx);
                    let to_mod = |s: i64| -> u64 {
                        if s >= 0 {
                            (s as u64) % inst.r
                        } else {
                            (inst.r - ((-s as u64) % inst.r)) % inst.r
                        }
                    };
                    let mut entries: Vec<(usize, u64)> = Vec::new();
                    if u_idx == v_idx {
                        let sum_s = to_mod(s1 + s2);
                        if sum_s != 0 {
                            entries.push((u_idx, sum_s));
                        }
                    } else {
                        entries.push((u_idx, to_mod(s1)));
                        entries.push((v_idx, to_mod(s2)));
                    }
                    let neg_b = if b_cur == 0 { 0 } else { inst.r - b_cur };
                    if neg_b != 0 {
                        entries.push((fb_size, neg_b));
                    }
                    rows.push(SparseRow {
                        entries,
                        rhs: a_cur,
                    });
                }
            }
        }

        if rows.len() >= target_relations {
            let has_q = rows
                .iter()
                .any(|r| r.entries.iter().any(|&(c_idx, v)| c_idx == fb_size && v != 0));
            if has_q {
                let w_seed = rng.next_u64();
                if let Some(sol) =
                    sparse_wiedemann_solve(&rows, fb_size + 1, inst.r, w_seed, &mut wiedemann_ops)
                {
                    recovered_dlog_opt = Some(sol[fb_size]);
                    break;
                }
            }
            // If rank was deficient by 1-2 columns, collect 6 more relations and retry!
            if rows.len() >= target_relations + 24 {
                break;
            }
        }
    }

    let recovered_dlog = recovered_dlog_opt.expect("ENC-0.2 Sparse Wiedemann must converge");
    let mut check_cnt = FpCounter::default();
    let verified_on_curve = curve.scalar_mul(recovered_dlog, g, &mut check_cnt) == target_q;

    let mut total_cnt = FpCounter::default();
    total_cnt.merge(&setup_ops);
    total_cnt.merge(&walk_ops);
    total_cnt.merge(&velu_filter_ops);
    total_cnt.merge(&oracle_ops);
    total_cnt.merge(&wiedemann_ops);
    total_cnt.merge(&check_cnt);
    let total_priced_fp_ops = total_cnt.priced_mul_equiv(inst.p);

    // Secondary diagnostic: under naive `dp_thinned` subsampling (evaluating filter+oracle only on
    // `1 / 2^w` DP hits without segment evaluation), required walk steps scale by `2^w` while
    // total filter + oracle + Wiedemann operations remain invariant (`(1 / 2^w) * 2^w == 1`)!
    let dp_thinned_projected_priced_ops = setup_ops.priced_mul_equiv(inst.p)
        + (walk_ops.priced_mul_equiv(inst.p) << w_bits)
        + velu_filter_ops.priced_mul_equiv(inst.p)
        + oracle_ops.priced_mul_equiv(inst.p)
        + wiedemann_ops.priced_mul_equiv(inst.p)
        + check_cnt.priced_mul_equiv(inst.p);

    Enc02SolveReceipt {
        recovered_dlog,
        verified_on_curve,
        fb_size,
        relations_collected: rows.len(),
        walk_steps,
        dp_flushes,
        oracle_calls,
        setup_ops,
        walk_ops,
        velu_filter_ops,
        oracle_ops,
        wiedemann_ops,
        total_priced_fp_ops,
        dp_thinned_projected_priced_ops,
    }
}

/// Blind coordinate-input matched Distinguished-Point Negation-Map Pollard Rho at identical `w_bits`:
/// runs in the exact same binary, same `Curve` arithmetic, same `FpCounter`, and same `w`-scaled
/// multi-lane Montgomery batch-inversion width as `ENC-0.2`!
pub fn solve_matched_dp_pollard_rho(
    inst: &Arm2Instance,
    target_q: Point,
    w_bits: u32,
    walk_salt_seed: u64,
) -> RhoSolveReceipt {
    let curve = Curve::new(inst.p, inst.target_a, inst.target_b);
    let g = Point::Affine(inst.generator.0, inst.generator.1);
    let fr = Fp::new(inst.r);
    let mut total_ops = FpCounter::default();

    let Point::Affine(qx, qy) = target_q else {
        panic!("target_q must be affine");
    };
    let mut rng = SplitMix64::new(
        walk_salt_seed ^ qx.wrapping_mul(0xD1B5_4A32_D192_ED03) ^ qy.rotate_left(17) ^ 0x55AA_55AA,
    );
    let step_table = build_r_adding_table(curve, g, target_q, inst.r, &mut rng, &mut total_ops);

    let num_lanes = if w_bits == 0 {
        1usize
    } else {
        (1usize << w_bits).min(MAX_DP_SEGMENT)
    };
    let mut lanes: Vec<(Point, u64, u64)> = Vec::with_capacity(num_lanes);
    for _ in 0..num_lanes {
        let a0 = 1 + rng.next_bounded(inst.r - 1);
        let b0 = 1 + rng.next_bounded(inst.r - 1);
        let p0 = curve.add(
            curve.scalar_mul(a0, g, &mut total_ops),
            curve.scalar_mul(b0, target_q, &mut total_ops),
            &mut total_ops,
        );
        lanes.push(canonicalize_negation(inst.p, p0, a0, b0, inst.r));
    }

    let walk_salt = rng.next_u64();
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new(); // x -> (y_canon, a, b)
    let mut walk_steps = 0u64;
    let mut dp_stored = 0u64;
    let mut restarts = 0u64;
    let mut recent_xs = vec![[u64::MAX; 8]; num_lanes];

    let mut recovered_opt: Option<u64> = None;

    for round in 0..2_000_000usize {
        let mut add_pairs = Vec::with_capacity(num_lanes);
        let mut next_ab = Vec::with_capacity(num_lanes);
        for (lane_idx, &(pt, a_cur, b_cur)) in lanes.iter().enumerate() {
            match pt {
                Point::Affine(rx, _) => {
                    let in_short_cycle = recent_xs[lane_idx].contains(&rx);
                    recent_xs[lane_idx][round & 7] = rx;
                    if in_short_cycle {
                        // Fruitless negation-map short-cycle escape (length <= 8): double the point!
                        add_pairs.push((pt, pt));
                        next_ab.push((
                            fr.add(a_cur, a_cur, &mut total_ops),
                            fr.add(b_cur, b_cur, &mut total_ops),
                        ));
                    } else {
                        let b_idx = branch_index(rx, walk_salt);
                        let (step_pt, da, db) = step_table[b_idx];
                        add_pairs.push((pt, step_pt));
                        next_ab.push((
                            fr.add(a_cur, da, &mut total_ops),
                            fr.add(b_cur, db, &mut total_ops),
                        ));
                    }
                }
                Point::Infinity => {
                    let (step_pt, da, db) = step_table[0];
                    add_pairs.push((Point::Infinity, step_pt));
                    next_ab.push((
                        fr.add(a_cur, da, &mut total_ops),
                        fr.add(b_cur, db, &mut total_ops),
                    ));
                }
            }
        }
        let next_pts = if num_lanes == 1 {
            vec![curve.add(add_pairs[0].0, add_pairs[0].1, &mut total_ops)]
        } else {
            curve.batch_add(&add_pairs, &mut total_ops)
        };
        walk_steps += num_lanes as u64;

        for lane_idx in 0..num_lanes {
            let (pt_c, ac, bc) = canonicalize_negation(
                inst.p,
                next_pts[lane_idx],
                next_ab[lane_idx].0,
                next_ab[lane_idx].1,
                inst.r,
            );
            lanes[lane_idx] = (pt_c, ac, bc);

            let Point::Affine(rx, ry) = pt_c else {
                restarts += 1;
                let a_re = 1 + rng.next_bounded(inst.r - 1);
                let b_re = 1 + rng.next_bounded(inst.r - 1);
                let p_re = curve.add(
                    curve.scalar_mul(a_re, g, &mut total_ops),
                    curve.scalar_mul(b_re, target_q, &mut total_ops),
                    &mut total_ops,
                );
                lanes[lane_idx] = canonicalize_negation(inst.p, p_re, a_re, b_re, inst.r);
                continue;
            };

            if is_distinguished(rx, w_bits) {
                if let Some(&(old_y, old_a, old_b)) = dp_table.get(&rx) {
                    let (a2, b2) = if old_y == ry {
                        (old_a, old_b)
                    } else {
                        (
                            if old_a == 0 { 0 } else { inst.r - old_a },
                            if old_b == 0 { 0 } else { inst.r - old_b },
                        )
                    };
                    let denom = fr.sub(bc, b2, &mut total_ops);
                    if denom != 0 {
                        let num = fr.sub(a2, ac, &mut total_ops);
                        let inv_den = fr.inv(denom, &mut total_ops).unwrap();
                        let dlog = fr.mul(num, inv_den, &mut total_ops);
                        if curve.scalar_mul(dlog, g, &mut total_ops) == target_q {
                            recovered_opt = Some(dlog);
                            break;
                        }
                    }
                    // Trivial collision (bc == b2): re-seed this lane cleanly and continue!
                    restarts += 1;
                    let a_re = 1 + rng.next_bounded(inst.r - 1);
                    let b_re = 1 + rng.next_bounded(inst.r - 1);
                    let p_re = curve.add(
                        curve.scalar_mul(a_re, g, &mut total_ops),
                        curve.scalar_mul(b_re, target_q, &mut total_ops),
                        &mut total_ops,
                    );
                    lanes[lane_idx] = canonicalize_negation(inst.p, p_re, a_re, b_re, inst.r);
                } else {
                    dp_stored += 1;
                    dp_table.insert(rx, (ry, ac, bc));
                }
            }
        }
        if recovered_opt.is_some() {
            break;
        }
    }

    let recovered_dlog = recovered_opt.expect("matched DP Pollard rho must converge");
    let total_priced_fp_ops = total_ops.priced_mul_equiv(inst.p);

    RhoSolveReceipt {
        recovered_dlog,
        verified_on_curve: true,
        walk_steps,
        dp_stored,
        restarts,
        total_ops,
        total_priced_fp_ops,
    }
}
