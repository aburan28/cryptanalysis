//! Matched 16-branch negation-map Pollard rho with distinguished points & cycle guard.

use crate::fp_ec::{mod_inv_u64, Curve, OpCounter, Point, SplitMix64};

#[derive(Clone, Copy, Debug)]
pub struct SolveOutcome {
    pub solved: bool,
    pub verified: bool,
    pub censored: bool,
    pub recovered_k: Option<u64>,
    pub ops: OpCounter,
}

#[inline]
fn add_mod(a: u64, b: u64, n: u64) -> u64 {
    let s = a + b;
    if s >= n { s - n } else { s }
}

#[inline]
fn sub_mod(a: u64, b: u64, n: u64) -> u64 {
    if a >= b { a - b } else { n + a - b }
}

#[inline]
fn neg_mod(a: u64, n: u64) -> u64 {
    if a == 0 { 0 } else { n - a }
}

#[inline]
fn canonicalize_negation(
    pt: Point,
    a: u64,
    b: u64,
    p: u64,
    n_order: u64,
    ctr: &mut OpCounter,
) -> (Point, u64, u64) {
    match pt {
        Point::Inf => (Point::Inf, a, b),
        Point::Aff { x, y } => {
            ctr.canonicalisations_uncharged += 1;
            let neg_y = if y == 0 { 0 } else { p - y };
            if y > neg_y {
                (
                    Point::Aff { x, y: neg_y },
                    neg_mod(a, n_order),
                    neg_mod(b, n_order),
                )
            } else {
                (pt, a, b)
            }
        }
    }
}

#[inline]
fn branch_index(pt: Point) -> usize {
    match pt {
        Point::Inf => 0,
        Point::Aff { x, .. } => (x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 60) as usize,
    }
}

#[allow(clippy::too_many_arguments)]
fn try_collision_recovery(
    curve: &Curve,
    n_order: u64,
    p_gen: Point,
    q_target: Point,
    a1: u64,
    b1: u64,
    a2: u64,
    b2: u64,
    ctr: &mut OpCounter,
) -> Option<u64> {
    // Both [a1]P + [b1]Q == [a2]P + [b2]Q and [a1]P + [b1]Q == -([a2]P + [b2]Q)
    for &(ta2, tb2) in &[(a2, b2), (neg_mod(a2, n_order), neg_mod(b2, n_order))] {
        let db = sub_mod(b1, tb2, n_order);
        if db == 0 {
            continue;
        }
        let da = sub_mod(ta2, a1, n_order);
        let Some(db_inv) = mod_inv_u64(db, n_order) else {
            continue;
        };
        let k_cand = ((da as u128 * db_inv as u128) % (n_order as u128)) as u64;
        let check = curve.scalar_mul_charged(k_cand, p_gen, ctr);
        if check == q_target {
            return Some(k_cand);
        }
    }
    None
}

pub fn solve_rho_neg_w16(
    curve: &Curve,
    n_order: u64,
    p_gen: Point,
    q_target: Point,
    rng: &mut SplitMix64,
    fm_cap: u64,
) -> SolveOutcome {
    let mut ctr = OpCounter::default();
    let p = curve.fp.p;

    // Build 16 adding-walk steps T_r = [alpha_r]P + [beta_r]Q using small binary combinations
    // of {P, 2P, 4P, 8P} and {Q, 2Q, 4Q, 8Q} (all operations charged: 6 doublings + ~24 adds).
    let mut p_pows = [Point::Inf; 4];
    let mut q_pows = [Point::Inf; 4];
    p_pows[0] = p_gen;
    q_pows[0] = q_target;
    for k in 1..4 {
        p_pows[k] = curve.double_charged(p_pows[k - 1], &mut ctr);
        q_pows[k] = curve.double_charged(q_pows[k - 1], &mut ctr);
    }

    let mut steps_pt = [Point::Inf; 16];
    let mut steps_a = [0u64; 16];
    let mut steps_b = [0u64; 16];
    let mut used_pairs: [(u64, u64); 16] = [(0, 0); 16];
    for r in 0..16 {
        loop {
            let ar = rng.range_inclusive(1, 15);
            let br = rng.range_inclusive(1, 15);
            if used_pairs[..r].contains(&(ar, br)) {
                continue;
            }
            let mut tr = Point::Inf;
            for bit in 0..4 {
                if (ar & (1u64 << bit)) != 0 {
                    tr = curve.add_charged(tr, p_pows[bit], &mut ctr);
                }
                if (br & (1u64 << bit)) != 0 {
                    tr = curve.add_charged(tr, q_pows[bit], &mut ctr);
                }
            }
            if tr != Point::Inf {
                used_pairs[r] = (ar, br);
                steps_pt[r] = tr;
                steps_a[r] = ar % n_order;
                steps_b[r] = br % n_order;
                break;
            }
        }
    }

    let bits = 64 - n_order.leading_zeros();
    let dp_bits = ((bits as i32 / 2) - 5).clamp(0, 9) as u32;
    let dp_mask = if dp_bits == 0 { 0 } else { (1u64 << dp_bits) - 1 };

    // Open-addressed hash table for distinguished points: key = x + 1 (0 = empty).
    let table_cap = 1usize << 14;
    let table_mask = table_cap - 1;
    let mut dp_keys = vec![0u64; table_cap];
    let mut dp_a = vec![0u64; table_cap];
    let mut dp_b = vec![0u64; table_cap];

    for _restart in 0..4096 {
        if ctr.fm() >= fm_cap {
            return SolveOutcome {
                solved: false,
                verified: false,
                censored: true,
                recovered_k: None,
                ops: ctr,
            };
        }
        let mut a = rng.range_inclusive(1, n_order - 1);
        let mut b = rng.range_inclusive(1, n_order - 1);
        let pa = curve.scalar_mul_charged(a, p_gen, &mut ctr);
        let qb = curve.scalar_mul_charged(b, q_target, &mut ctr);
        let mut x_pt = curve.add_charged(pa, qb, &mut ctr);
        (x_pt, a, b) = canonicalize_negation(x_pt, a, b, p, n_order, &mut ctr);

        let mut brent_pt = x_pt;
        let mut brent_a = a;
        let mut brent_b = b;
        let mut power = 1u64;
        let mut lam = 0u64;
        let mut prev_pt = Point::Inf;

        let max_steps = (n_order.saturating_mul(8)).max(4096);
        for _step in 0..max_steps {
            if ctr.fm() >= fm_cap {
                return SolveOutcome {
                    solved: false,
                    verified: false,
                    censored: true,
                    recovered_k: None,
                    ops: ctr,
                };
            }

            if let Point::Aff { x, .. } = x_pt {
                if (x & dp_mask) == 0 {
                    let key = x + 1;
                    let mut slot = ((x.wrapping_mul(0x9E37_79B9_7F4A_7C15)) as usize) & table_mask;
                    let mut inserted_or_matched = false;
                    let mut hit_duplicate_dp = false;
                    for _ in 0..64 {
                        let existing = dp_keys[slot];
                        if existing == 0 {
                            dp_keys[slot] = key;
                            dp_a[slot] = a;
                            dp_b[slot] = b;
                            inserted_or_matched = true;
                            break;
                        } else if existing == key {
                            if (dp_a[slot], dp_b[slot]) != (a, b) {
                                if let Some(k_rec) = try_collision_recovery(
                                    curve,
                                    n_order,
                                    p_gen,
                                    q_target,
                                    dp_a[slot],
                                    dp_b[slot],
                                    a,
                                    b,
                                    &mut ctr,
                                ) {
                                    let ext_ok = curve.scalar_mul_raw(k_rec, p_gen) == q_target;
                                    return SolveOutcome {
                                        solved: true,
                                        verified: ext_ok,
                                        censored: false,
                                        recovered_k: Some(k_rec),
                                        ops: ctr,
                                    };
                                }
                            }
                            // Merged onto an existing DP trail without recovery: restart fresh.
                            inserted_or_matched = true;
                            hit_duplicate_dp = true;
                            break;
                        }
                        slot = (slot + 1) & table_mask;
                    }
                    if !inserted_or_matched {
                        dp_keys[slot] = key;
                        dp_a[slot] = a;
                        dp_b[slot] = b;
                    }
                    if hit_duplicate_dp {
                        break;
                    }
                }
            }

            let cur_pt = x_pt;
            let idx = branch_index(cur_pt);
            let next_raw = curve.add_charged(cur_pt, steps_pt[idx], &mut ctr);
            let na = add_mod(a, steps_a[idx], n_order);
            let nb = add_mod(b, steps_b[idx], n_order);
            let (cand_pt, cand_a, cand_b) =
                canonicalize_negation(next_raw, na, nb, p, n_order, &mut ctr);

            // Deterministic trail-merging escape for negation-map fruitless 2-cycles {A, B}:
            // whichever endpoint has the smaller x-coordinate deterministically doubles!
            if cand_pt == prev_pt {
                let cur_smaller = match (cur_pt, prev_pt) {
                    (Point::Aff { x: xc, .. }, Point::Aff { x: xp, .. }) => xc <= xp,
                    _ => true,
                };
                if cur_smaller {
                    let dbl = curve.double_charged(cur_pt, &mut ctr);
                    let da = add_mod(a, a, n_order);
                    let db = add_mod(b, b, n_order);
                    (x_pt, a, b) = canonicalize_negation(dbl, da, db, p, n_order, &mut ctr);
                    prev_pt = Point::Inf;
                } else {
                    prev_pt = cur_pt;
                    x_pt = cand_pt;
                    a = cand_a;
                    b = cand_b;
                }
            } else {
                prev_pt = cur_pt;
                x_pt = cand_pt;
                a = cand_a;
                b = cand_b;
            }

            if x_pt == Point::Inf {
                if let Some(k_rec) = try_collision_recovery(
                    curve, n_order, p_gen, q_target, a, b, 0, 0, &mut ctr,
                ) {
                    let ext_ok = curve.scalar_mul_raw(k_rec, p_gen) == q_target;
                    return SolveOutcome {
                        solved: true,
                        verified: ext_ok,
                        censored: false,
                        recovered_k: Some(k_rec),
                        ops: ctr,
                    };
                }
                break;
            }

            // Brent cycle backup: detects both DP-free collisions and negation-map fruitless 2-cycles!
            lam += 1;
            if x_pt == brent_pt {
                if (a, b) != (brent_a, brent_b) {
                    if let Some(k_rec) = try_collision_recovery(
                        curve, n_order, p_gen, q_target, brent_a, brent_b, a, b, &mut ctr,
                    ) {
                        let ext_ok = curve.scalar_mul_raw(k_rec, p_gen) == q_target;
                        return SolveOutcome {
                            solved: true,
                            verified: ext_ok,
                            censored: false,
                            recovered_k: Some(k_rec),
                            ops: ctr,
                        };
                    }
                }
                break;
            }
            if lam == power {
                brent_pt = x_pt;
                brent_a = a;
                brent_b = b;
                power <<= 1;
                lam = 0;
            }
        }
    }

    SolveOutcome {
        solved: false,
        verified: false,
        censored: ctr.fm() >= fm_cap,
        recovered_k: None,
        ops: ctr,
    }
}
