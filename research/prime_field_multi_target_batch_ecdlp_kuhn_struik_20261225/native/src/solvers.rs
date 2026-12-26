//! Exact ECDLP solvers for Wave 104B:
//! - Panel 1: Multi-Target Oorschot-Wiener / Kuhn-Struik DP Negation Pollard Rho
//! - Panel 2: Exact Batch BSGS with B = ceil(sqrt(T * N))
//! - Panel 3A: Self-Shifted Single-Target Fallacy Solver (Q_i = Q + [r_i]G)
//! - Panel 4: O(1)-RAM Single-Target W=16 Negation-Map Brent Pollard Rho

use std::collections::HashMap;

use crate::ec::{
    add_mod, inv_mod, isqrt_ceil_u128, mix64, mul_mod, neg_mod, sub_mod, Curve, Point,
};
use crate::prng::SplitMix64;

/// Affine Disjoint Set Union tracking k_i = sign_i * k_{root} + offset_i (mod N),
/// with sign_i in {+1, -1} represented as bool (false => +1, true => -1).
struct AffineDsu {
    n: u64,
    parent: Vec<usize>,
    /// True means k_i = -k_{parent} + offset (mod N); false means +k_{parent} + offset.
    neg: Vec<bool>,
    offset: Vec<u64>,
    members: Vec<Vec<usize>>,
    solved: Vec<Option<u64>>,
    solved_count: usize,
}

impl AffineDsu {
    fn new(t: usize, n: u64) -> Self {
        let parent = (0..t).collect();
        let members = (0..t).map(|i| vec![i]).collect();
        Self {
            n,
            parent,
            neg: vec![false; t],
            offset: vec![0; t],
            members,
            solved: vec![None; t],
            solved_count: 0,
        }
    }

    /// Returns (root, is_neg, offset) such that k_i = (if is_neg { -1 } else { +1 }) * k_root + offset (mod N).
    fn find(&mut self, i: usize) -> (usize, bool, u64) {
        if self.parent[i] == i {
            return (i, false, 0);
        }
        let p = self.parent[i];
        let (r, p_neg, p_off) = self.find(p);
        // k_i = s_i * (s_p * k_r + p_off) + off_i
        let new_neg = self.neg[i] ^ p_neg;
        let shifted_p_off = if self.neg[i] {
            neg_mod(p_off, self.n)
        } else {
            p_off
        };
        let new_off = add_mod(shifted_p_off, self.offset[i], self.n);
        self.parent[i] = r;
        self.neg[i] = new_neg;
        self.offset[i] = new_off;
        (r, new_neg, new_off)
    }

    /// Solve node `i` with exact scalar `k_i` and propagate to its entire connected component.
    fn mark_solved(&mut self, i: usize, k_i: u64, curve: &Curve, targets: &[Point]) {
        if self.solved[i].is_some() {
            return;
        }
        let (root, is_neg, off) = self.find(i);
        // k_i = s * k_root + off => k_root = s * (k_i - off)
        let diff = sub_mod(k_i % self.n, off, self.n);
        let k_root = if is_neg { neg_mod(diff, self.n) } else { diff };
        let comp: Vec<usize> = self.members[root].clone();
        for m in comp {
            if self.solved[m].is_some() {
                continue;
            }
            let (_, m_neg, m_off) = self.find(m);
            let term = if m_neg {
                neg_mod(k_root, self.n)
            } else {
                k_root
            };
            let km = add_mod(term, m_off, self.n);
            debug_assert!(curve.verify_dlog(km, targets[m]));
            self.solved[m] = Some(km);
            self.solved_count += 1;
        }
    }

    /// Incorporate exact relation: a1*G + b1*Q_i = a2*G + b2*Q_j (with b1, b2 in {+1, -1}).
    /// Returns true if a new target/component was solved or merged; false if degenerate.
    #[allow(clippy::too_many_arguments)]
    fn add_relation(
        &mut self,
        i: usize,
        a1: u64,
        b1_neg: bool,
        j: usize,
        a2: u64,
        b2_neg: bool,
        curve: &Curve,
        targets: &[Point],
    ) -> bool {
        let n = self.n;
        if let Some(kj) = self.solved[j] {
            if self.solved[i].is_some() {
                return false;
            }
            // b1 * k_i = a2 + b2 * k_j - a1 (mod N)
            let b2_kj = if b2_neg { neg_mod(kj, n) } else { kj };
            let rhs = sub_mod(add_mod(a2, b2_kj, n), a1, n);
            let ki = if b1_neg { neg_mod(rhs, n) } else { rhs };
            self.mark_solved(i, ki, curve, targets);
            return true;
        }
        if let Some(ki) = self.solved[i] {
            let b1_ki = if b1_neg { neg_mod(ki, n) } else { ki };
            let rhs = sub_mod(add_mod(a1, b1_ki, n), a2, n);
            let kj = if b2_neg { neg_mod(rhs, n) } else { rhs };
            self.mark_solved(j, kj, curve, targets);
            return true;
        }

        let (ri, si_neg, di) = self.find(i);
        let (rj, sj_neg, dj) = self.find(j);

        // Substitute Q_i = si * Q_ri + di * G, Q_j = sj * Q_rj + dj * G:
        // (a1 + b1 * di) G + (b1 * si) Q_ri = (a2 + b2 * dj) G + (b2 * sj) Q_rj
        let c1_neg = b1_neg ^ si_neg;
        let c2_neg = b2_neg ^ sj_neg;
        let lhs_g = add_mod(a1, if b1_neg { neg_mod(di, n) } else { di }, n);
        let rhs_g = add_mod(a2, if b2_neg { neg_mod(dj, n) } else { dj }, n);

        if ri == rj {
            if c1_neg == c2_neg {
                // Degenerate same-sign collision in same component.
                return false;
            }
            // (c1 - c2) * k_ri = rhs_g - lhs_g (mod N), where c1 - c2 = +/- 2
            let delta = sub_mod(rhs_g, lhs_g, n);
            let signed_delta = if c1_neg { neg_mod(delta, n) } else { delta };
            // Now 2 * k_ri = signed_delta (mod N)
            let inv2 = inv_mod(2, n).expect("odd prime N");
            let k_ri = mul_mod(signed_delta, inv2, n);
            self.mark_solved(ri, k_ri, curve, targets);
            true
        } else {
            // Merge smaller component into larger component.
            // c1 * k_ri = c2 * k_rj + (rhs_g - lhs_g)
            // => k_ri = (c1*c2) * k_rj + c1 * (rhs_g - lhs_g)
            let delta = sub_mod(rhs_g, lhs_g, n);
            if self.members[ri].len() <= self.members[rj].len() {
                let rel_neg = c1_neg ^ c2_neg;
                let rel_off = if c1_neg { neg_mod(delta, n) } else { delta };
                self.parent[ri] = rj;
                self.neg[ri] = rel_neg;
                self.offset[ri] = rel_off;
                let moved = std::mem::take(&mut self.members[ri]);
                self.members[rj].extend(moved);
            } else {
                // c2 * k_rj = c1 * k_ri + (lhs_g - rhs_g)
                let rev_delta = neg_mod(delta, n);
                let rel_neg = c1_neg ^ c2_neg;
                let rel_off = if c2_neg {
                    neg_mod(rev_delta, n)
                } else {
                    rev_delta
                };
                self.parent[rj] = ri;
                self.neg[rj] = rel_neg;
                self.offset[rj] = rel_off;
                let moved = std::mem::take(&mut self.members[rj]);
                self.members[ri].extend(moved);
            }
            true
        }
    }
}

#[derive(Copy, Clone, Debug)]
struct DpEntry {
    a: u64,
    b_neg: bool,
    target_idx: usize,
}

#[derive(Copy, Clone, Debug)]
struct Walker {
    pt: Point,
    a: u64,
    b_neg: bool,
    prev_x: u64,
    steps_since_dp: u32,
    attempt: u64,
}

#[derive(Clone, Debug)]
pub struct MultiTargetRhoResult {
    pub total_ops: u64,
    pub first_solve_total_ops: u64,
    pub first_solve_rounds: u64,
    pub verified_count: usize,
    pub dp_table_entries: usize,
    #[cfg(test)]
    pub solutions: Vec<u64>,
}

/// Build R deterministic r-adding walk steps S_j = [u_j]G.
fn build_g_step_table(curve: &Curve, r: usize, rng: &mut SplitMix64) -> Vec<(u64, Point)> {
    let mut table = Vec::with_capacity(r);
    for _ in 0..r {
        let u = rng.gen_nonzero_mod(curve.n);
        let pt = curve.scalar_mul(u, curve.g);
        table.push((u, pt));
    }
    table
}

fn relaunch_walker(
    w: &mut Walker,
    target_pt: Point,
    curve: &Curve,
    steps: &[(u64, Point)],
    ops: &mut u64,
    rng: &mut SplitMix64,
) {
    let r = steps.len();
    w.attempt += 1;
    let idx1 = (rng.next_u64() as usize) % r;
    let idx2 = (rng.next_u64() as usize) % r;
    let (u1, s1) = steps[idx1];
    let (u2, s2) = steps[idx2];
    let p1 = curve.add(target_pt, s1);
    let pt = curve.add(p1, s2);
    *ops += 2;
    let a = add_mod(u1, u2, curve.n);
    let (cpt, flipped) = curve.canonicalize(pt);
    w.pt = cpt;
    w.a = if flipped { neg_mod(a, curve.n) } else { a };
    w.b_neg = flipped;
    w.prev_x = u64::MAX;
    w.steps_since_dp = 0;
}

/// Bos-Kleinjung-Lenstra cycle-free negation-map r-adding step:
/// Computes Q1 = can(P + S_idx); if flipped and h(x(Q1)) % R == idx (fruitless 2-cycle),
/// deterministically deflects to can(Q1 + S_{(idx + 1) % R}).
#[inline]
fn bkl_negation_step(
    pt: Point,
    a: u64,
    b_neg: bool,
    curve: &Curve,
    steps: &[(u64, Point)],
    ops: &mut u64,
) -> (Point, u64, bool) {
    let x = match pt {
        Point::Affine(xv, _) => xv,
        Point::Inf => return (Point::Inf, 0, false),
    };
    let r = steps.len();
    let idx = (mix64(x) as usize) % r;
    let (u1, s1) = steps[idx];
    let raw1 = curve.add(pt, s1);
    *ops += 1;
    let a1_raw = add_mod(a, u1, curve.n);
    let (can1, fl1) = curve.canonicalize(raw1);
    let a1 = if fl1 { neg_mod(a1_raw, curve.n) } else { a1_raw };
    let b1_neg = b_neg ^ fl1;

    if fl1 {
        if let Point::Affine(x1, _) = can1 {
            if ((mix64(x1) as usize) % r) == idx {
                let idx2 = (idx + 1) % r;
                let (u2, s2) = steps[idx2];
                let raw2 = curve.add(can1, s2);
                *ops += 1;
                let a2_raw = add_mod(a1, u2, curve.n);
                let (can2, fl2) = curve.canonicalize(raw2);
                let a2 = if fl2 { neg_mod(a2_raw, curve.n) } else { a2_raw };
                return (can2, a2, b1_neg ^ fl2);
            }
        }
    }
    (can1, a1, b1_neg)
}

/// Panel 1: Exact Multi-Target Oorschot-Wiener / Kuhn-Struik DP Negation Pollard Rho.
pub fn solve_multi_target_dp_rho(
    curve: &Curve,
    targets: &[Point],
    step_table_size: usize,
    rng: &mut SplitMix64,
) -> MultiTargetRhoResult {
    let t = targets.len();
    let steps = build_g_step_table(curve, step_table_size, rng);
    let dp_bits = curve.bits.saturating_sub(12) / 2;
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = 32u32.max(16u32 << dp_bits);

    let mut dsu = AffineDsu::new(t, curve.n);
    let mut dp_table: HashMap<u64, DpEntry> = HashMap::new();
    let mut ops: u64 = 0;
    let mut first_solve_total_ops: Option<u64> = None;
    let mut first_solve_rounds: Option<u64> = None;

    let mut walkers: Vec<Walker> = Vec::with_capacity(t);
    for &q in targets {
        let (cpt, flipped) = curve.canonicalize(q);
        walkers.push(Walker {
            pt: cpt,
            a: 0,
            b_neg: flipped,
            prev_x: u64::MAX,
            steps_since_dp: 0,
            attempt: 0,
        });
    }

    let mut active: Vec<usize> = (0..t).collect();
    let mut rounds: u64 = 0;

    while dsu.solved_count < t {
        rounds += 1;
        let mut idx_pos = 0usize;
        while idx_pos < active.len() {
            let i = active[idx_pos];
            if dsu.solved[i].is_some() {
                active.swap_remove(idx_pos);
                continue;
            }
            let w = &mut walkers[i];
            let cur_x = match w.pt {
                Point::Affine(x, _) => x,
                Point::Inf => {
                    relaunch_walker(w, targets[i], curve, &steps, &mut ops, rng);
                    idx_pos += 1;
                    continue;
                }
            };

            let (next_can, next_a, next_b_neg) =
                bkl_negation_step(w.pt, w.a, w.b_neg, curve, &steps, &mut ops);

            let next_x = match next_can {
                Point::Affine(nx, _) => nx,
                Point::Inf => {
                    relaunch_walker(w, targets[i], curve, &steps, &mut ops, rng);
                    idx_pos += 1;
                    continue;
                }
            };

            if next_x == w.prev_x || w.steps_since_dp >= max_trail {
                relaunch_walker(w, targets[i], curve, &steps, &mut ops, rng);
                idx_pos += 1;
                continue;
            }

            w.prev_x = cur_x;
            w.pt = next_can;
            w.a = next_a;
            w.b_neg = next_b_neg;
            w.steps_since_dp += 1;

            if (mix64(next_x) & dp_mask) == 0 {
                w.steps_since_dp = 0;
                if let Some(&prev) = dp_table.get(&next_x) {
                    let before_solved = dsu.solved_count;
                    let _useful = dsu.add_relation(
                        i,
                        w.a,
                        w.b_neg,
                        prev.target_idx,
                        prev.a,
                        prev.b_neg,
                        curve,
                        targets,
                    );
                    if before_solved == 0 && dsu.solved_count > 0 {
                        first_solve_total_ops = Some(ops);
                        first_solve_rounds = Some(rounds);
                    }
                    if dsu.solved[i].is_some() {
                        active.swap_remove(idx_pos);
                        continue;
                    }
                    relaunch_walker(w, targets[i], curve, &steps, &mut ops, rng);
                } else {
                    dp_table.insert(
                        next_x,
                        DpEntry {
                            a: w.a,
                            b_neg: w.b_neg,
                            target_idx: i,
                        },
                    );
                }
            }

            idx_pos += 1;
        }
    }

    #[cfg(test)]
    let mut solutions = Vec::with_capacity(t);
    let mut verified_count = 0usize;
    for (i, &q) in targets.iter().enumerate() {
        let k = dsu.solved[i].expect("all targets solved");
        if curve.verify_dlog(k, q) {
            verified_count += 1;
        }
        #[cfg(test)]
        solutions.push(k);
    }

    MultiTargetRhoResult {
        total_ops: ops,
        first_solve_total_ops: first_solve_total_ops.unwrap_or(ops),
        first_solve_rounds: first_solve_rounds.unwrap_or(rounds),
        verified_count,
        dp_table_entries: dp_table.len(),
        #[cfg(test)]
        solutions,
    }
}

#[derive(Clone, Debug)]
pub struct BatchBsgsResult {
    pub baby_size: u64,
    pub total_ops: u64,
    pub verified_count: usize,
    #[cfg(test)]
    pub solutions: Vec<u64>,
}

/// Panel 2: Exact Batch BSGS with optimal baby-step table size B = ceil(sqrt(T * N)).
pub fn solve_batch_bsgs(curve: &Curve, targets: &[Point]) -> BatchBsgsResult {
    let t = targets.len() as u128;
    let n = curve.n as u128;
    let b = isqrt_ceil_u128(t * n).min(curve.n).max(1);

    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(b as usize);
    let mut cur = Point::Inf;
    let mut baby_ops: u64 = 0;
    for j in 0..b {
        baby.insert(cur, j);
        if j + 1 < b {
            cur = curve.add(cur, curve.g);
            baby_ops += 1;
        }
    }
    // Giant step: -B * G = -( (B-1)*G + G )
    let bg = curve.add(cur, curve.g);
    baby_ops += 1;
    let neg_bg = curve.neg(bg);
    let max_giant = (curve.n / b) + 2;

    let mut giant_ops: u64 = 0;
    let mut verified_count = 0usize;
    #[cfg(test)]
    let mut solutions = Vec::with_capacity(targets.len());
    for &q in targets {
        let mut gamma = q;
        let mut found = None;
        for i in 0..max_giant {
            if let Some(&j) = baby.get(&gamma) {
                let k = (i * b + j) % curve.n;
                found = Some(k);
                break;
            }
            gamma = curve.add(gamma, neg_bg);
            giant_ops += 1;
        }
        let k = found.expect("BSGS must always find exact discrete log");
        if curve.verify_dlog(k, q) {
            verified_count += 1;
        }
        #[cfg(test)]
        solutions.push(k);
    }

    BatchBsgsResult {
        baby_size: b,
        total_ops: baby_ops + giant_ops,
        verified_count,
        #[cfg(test)]
        solutions,
    }
}

#[derive(Clone, Debug)]
pub struct SelfShiftResult {
    pub shift_ops: u64,
    pub total_ops: u64,
    pub verified: bool,
    #[cfg(test)]
    pub recovered_k: u64,
}

/// Panel 3A: Exact Self-Shifted Single-Target Fallacy Solver.
/// Synthesizes T shifted copies Q_i = Q + [r_i]G (honestly counting every shift addition:
/// T - 1 additions for Q_0 = Q, Q_i = Q_{i-1} + S_{i % R}) and runs cycle-free negation-map
/// Pollard rho across all T walkers with best-case full-table collision detection (theta = 1)
/// until the first opposite-sign collision recovers k.
pub fn solve_self_shifted_single_target(
    curve: &Curve,
    q: Point,
    num_shifts: usize,
    step_table_size: usize,
    rng: &mut SplitMix64,
) -> SelfShiftResult {
    assert!(num_shifts >= 1);
    let steps = build_g_step_table(curve, step_table_size, rng);

    let mut shift_ops: u64 = 0;
    let mut walk_ops: u64 = 0;
    let mut dp_table: HashMap<u64, (u64, bool)> = HashMap::new();
    let mut walkers: Vec<Walker> = Vec::with_capacity(num_shifts);

    // Step 1: Honestly synthesize all T self-shifted targets Q_i = Q + [r_i]G (1 op per shift).
    let mut cur_pt = q;
    let mut cur_r = 0u64;
    let mut early_k: Option<u64> = None;
    let inv2 = inv_mod(2, curve.n).expect("odd prime");

    for i in 0..num_shifts {
        if i > 0 {
            let (u, s) = steps[i % steps.len()];
            cur_pt = curve.add(cur_pt, s);
            cur_r = add_mod(cur_r, u, curve.n);
            shift_ops += 1;
        }
        let (cpt, flipped) = curve.canonicalize(cur_pt);
        let a_init = if flipped {
            neg_mod(cur_r, curve.n)
        } else {
            cur_r
        };
        if let Point::Affine(x, _) = cpt {
            if early_k.is_none() {
                if let Some(&(a2, b2_neg)) = dp_table.get(&x) {
                    if b2_neg != flipped {
                        let delta = sub_mod(a2, a_init, curve.n);
                        let signed = if flipped { neg_mod(delta, curve.n) } else { delta };
                        early_k = Some(mul_mod(signed, inv2, curve.n));
                    }
                } else {
                    dp_table.insert(x, (a_init, flipped));
                }
            }
        }
        walkers.push(Walker {
            pt: cpt,
            a: a_init,
            b_neg: flipped,
            prev_x: u64::MAX,
            steps_since_dp: 0,
            attempt: i as u64,
        });
    }

    if let Some(k) = early_k {
        return SelfShiftResult {
            shift_ops,
            total_ops: shift_ops + walk_ops,
            verified: curve.verify_dlog(k, q),
            #[cfg(test)]
            recovered_k: k,
        };
    }

    // Step 2: Advance all T self-shifted walkers round-robin until first opposite-sign collision.
    loop {
        for w in &mut walkers {
            let cur_x = match w.pt {
                Point::Affine(x, _) => x,
                Point::Inf => {
                    relaunch_walker(w, q, curve, &steps, &mut walk_ops, rng);
                    continue;
                }
            };
            let (next_can, next_a, next_b_neg) =
                bkl_negation_step(w.pt, w.a, w.b_neg, curve, &steps, &mut walk_ops);

            let next_x = match next_can {
                Point::Affine(nx, _) => nx,
                Point::Inf => {
                    relaunch_walker(w, q, curve, &steps, &mut walk_ops, rng);
                    continue;
                }
            };
            if next_x == w.prev_x {
                relaunch_walker(w, q, curve, &steps, &mut walk_ops, rng);
                continue;
            }
            w.prev_x = cur_x;
            w.pt = next_can;
            w.a = next_a;
            w.b_neg = next_b_neg;

            if let Some(&(a2, b2_neg)) = dp_table.get(&next_x) {
                if b2_neg != w.b_neg {
                    let delta = sub_mod(a2, w.a, curve.n);
                    let signed = if w.b_neg { neg_mod(delta, curve.n) } else { delta };
                    let k = mul_mod(signed, inv2, curve.n);
                    return SelfShiftResult {
                        shift_ops,
                        total_ops: shift_ops + walk_ops,
                        verified: curve.verify_dlog(k, q),
                        #[cfg(test)]
                        recovered_k: k,
                    };
                }
                relaunch_walker(w, q, curve, &steps, &mut walk_ops, rng);
            } else {
                dp_table.insert(next_x, (w.a, w.b_neg));
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct SingleRhoResult {
    pub ops: u64,
    pub verified: bool,
    #[cfg(test)]
    pub recovered_k: u64,
}

/// Panel 4: O(1)-RAM Single-Target W=16 Negation-Map Pollard Rho (Brent cycle detection).
pub fn solve_single_target_rho_o1(
    curve: &Curve,
    q: Point,
    width: usize,
    rng: &mut SplitMix64,
) -> SingleRhoResult {
    let mut ops: u64 = 0;

    for _restart in 0..64 {
        // Build W-entry r-adding step table S_j = [u_j]G + [v_j]Q
        let mut steps: Vec<(u64, u64, Point)> = Vec::with_capacity(width);
        for _ in 0..width {
            let u = rng.gen_nonzero_mod(curve.n);
            let v = rng.gen_nonzero_mod(curve.n);
            let pt = curve.add(curve.scalar_mul(u, curve.g), curve.scalar_mul(v, q));
            steps.push((u, v, pt));
        }

        let step_fn = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let x = match pt {
                Point::Affine(xv, _) => xv,
                Point::Inf => 0,
            };
            let r = steps.len();
            let idx = (mix64(x) as usize) % r;
            let (u, v, spt) = steps[idx];
            let raw = curve.add(pt, spt);
            *ops += 1;
            let a_raw = add_mod(a, u, curve.n);
            let b_raw = add_mod(b, v, curve.n);
            let (can1, fl1) = curve.canonicalize(raw);
            let (a1, b1) = if fl1 {
                (neg_mod(a_raw, curve.n), neg_mod(b_raw, curve.n))
            } else {
                (a_raw, b_raw)
            };
            // Bos-Kleinjung-Lenstra deterministic 2-cycle deflection (O(1) RAM, stateless).
            if fl1 {
                if let Point::Affine(x1, _) = can1 {
                    if ((mix64(x1) as usize) % r) == idx {
                        let (u2, v2, spt2) = steps[(idx + 1) % r];
                        let raw2 = curve.add(can1, spt2);
                        *ops += 1;
                        let a2_raw = add_mod(a1, u2, curve.n);
                        let b2_raw = add_mod(b1, v2, curve.n);
                        let (can2, fl2) = curve.canonicalize(raw2);
                        return if fl2 {
                            (can2, neg_mod(a2_raw, curve.n), neg_mod(b2_raw, curve.n))
                        } else {
                            (can2, a2_raw, b2_raw)
                        };
                    }
                }
            }
            (can1, a1, b1)
        };

        let a0 = rng.gen_nonzero_mod(curve.n);
        let b0 = rng.gen_nonzero_mod(curve.n);
        let raw0 = curve.add(curve.scalar_mul(a0, curve.g), curve.scalar_mul(b0, q));
        let (p0, fl0) = curve.canonicalize(raw0);
        let (mut tort_p, mut tort_a, mut tort_b) = if fl0 {
            (p0, neg_mod(a0, curve.n), neg_mod(b0, curve.n))
        } else {
            (p0, a0, b0)
        };
        let (mut hare_p, mut hare_a, mut hare_b) = step_fn(tort_p, tort_a, tort_b, &mut ops);

        let mut power: u64 = 1;
        let mut lam: u64 = 1;
        let max_steps = 16 * isqrt_ceil_u128(curve.n as u128) + 256;
        let mut taken: u64 = 0;

        while taken < max_steps {
            if tort_p == hare_p {
                let db = sub_mod(hare_b, tort_b, curve.n);
                if db != 0 {
                    let da = sub_mod(tort_a, hare_a, curve.n);
                    let inv_db = inv_mod(db, curve.n).expect("prime N");
                    let k = mul_mod(da, inv_db, curve.n);
                    if curve.verify_dlog(k, q) {
                        return SingleRhoResult {
                            ops,
                            verified: true,
                            #[cfg(test)]
                            recovered_k: k,
                        };
                    }
                }
                break; // Fruitless 2-cycle or degenerate collision -> restart
            }
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = step_fn(hare_p, hare_a, hare_b, &mut ops);
            hare_p = np;
            hare_a = na;
            hare_b = nb;
            lam += 1;
            taken += 1;
        }
    }

    SingleRhoResult {
        ops,
        verified: false,
        #[cfg(test)]
        recovered_k: 0,
    }
}
