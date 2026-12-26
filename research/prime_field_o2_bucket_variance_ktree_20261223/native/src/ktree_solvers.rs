//! End-to-end ECDLP solvers on prime-order Short Weierstrass curves E(F_p):
//! 1. Left-cached 4-list Wagner `k`-tree (`wagner_4tree_interval_x` and `wagner_4tree_planted_dlog`)
//!    with bounded rotation/refresh caps and width-16 Montgomery batch inversion.
//! 2. Width-16 Montgomery-batched Baby-Step Giant-Step (`bsgs_plain`).
//! 3. Width-16 Montgomery-batched cycle-free 32-branch `r`-adding Pollard rho (`cyclefree_pollard_rho_w16`).

use crate::fp_curve::{fp_inv, fp_mul, AffinePoint, CurveFp, OpCounter, SplitMix64};
use std::collections::HashMap;
use std::time::Instant;

#[derive(Clone, Copy, Debug)]
pub struct SolveOutcome {
    pub k_recovered: u64,
    pub verified: bool,
    pub ops: OpCounter,
    pub group_adds: u64,
    pub rotations_or_batches: u64,
    pub wall_us: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KTreeFilterMode {
    IntervalX { winner_offset: usize, winner_target_bucket: usize },
    PlantedDlog,
}

#[inline]
fn eval_ktree_bucket(
    mode: KTreeFilterMode,
    pt: AffinePoint,
    dlog_lookup: Option<&HashMap<u64, u32>>,
    p: u64,
    n: u64,
    m: usize,
) -> usize {
    match mode {
        KTreeFilterMode::IntervalX { .. } => {
            let x = if pt.inf { 0 } else { pt.x };
            (((x as u128) * (m as u128)) / (p as u128)) as usize
        }
        KTreeFilterMode::PlantedDlog => {
            let idx = if pt.inf {
                0u64
            } else {
                *dlog_lookup
                    .expect("planted dlog lookup table required")
                    .get(&pt.compressed_key())
                    .expect("curve point missing from dlog lookup") as u64
            };
            (((idx as u128) * (m as u128)) / (n as u128)) as usize
        }
    }
}

/// Generate a list `B` of `l_size` pseudorandom leaf points `B[i] = [scalars[i]] G` by stepping
/// 16 parallel lanes across an 8-element random step table `[s_0]G .. [s_7]G` using width-16
/// Montgomery batch additions! Unlike an arithmetic progression `{a_0 + i * d}` (which suffers
/// Freiman's `|B + B| = 2L - 1` additive collapse!), a pseudorandom walk produces `L(L+1)/2`
/// distinct pairwise sums at the exact same `~ l_size` batched-addition cost!
#[allow(clippy::too_many_arguments)]
fn generate_pseudorandom_leaf_list(
    curve: &CurveFp,
    rng: &mut SplitMix64,
    l_size: usize,
    p1_buf: &mut Vec<AffinePoint>,
    p2_buf: &mut Vec<AffinePoint>,
    out_buf: &mut Vec<AffinePoint>,
    dens: &mut Vec<u64>,
    nums: &mut Vec<u64>,
    scratch: &mut Vec<u64>,
    ops: &mut OpCounter,
    group_adds: &mut u64,
) -> (Vec<AffinePoint>, Vec<u64>) {
    let n = curve.n;
    let width = 16usize.min(l_size.max(1));
    let mut pts = vec![AffinePoint::INFINITY; l_size];
    let mut scalars = vec![0u64; l_size];

    // Build an 8-entry step table + `width` starting points from a small doubling ladder of `G` (`<= 24` adds total!)
    let mut pow2_g = [AffinePoint::INFINITY; 24];
    let bits_n = (64 - n.leading_zeros() as usize).clamp(4, 24);
    pow2_g[0] = curve.g;
    for b in 1..bits_n {
        pow2_g[b] = curve.add_counted(pow2_g[b - 1], pow2_g[b - 1], ops);
        *group_adds += 1;
    }

    // Build 8 distinct 3-sparse random step vectors `step_pts[0..8]` in `2 * 8 = 16` batched additions!
    let mut step_sc = [0u64; 8];
    let mut b0_pts = [AffinePoint::INFINITY; 8];
    let mut b1_pts = [AffinePoint::INFINITY; 8];
    let mut b2_pts = [AffinePoint::INFINITY; 8];
    for j in 0..8 {
        let i0 = (rng.next_u64() as usize) % bits_n;
        let i1 = (i0 + 1 + ((rng.next_u64() as usize) % (bits_n - 1))) % bits_n;
        let i2 = (i1 + 1 + ((rng.next_u64() as usize) % (bits_n - 1))) % bits_n;
        step_sc[j] = ((1u64 << i0) + (1u64 << i1) + (1u64 << i2)) % n;
        if step_sc[j] == 0 {
            step_sc[j] = 1;
            b0_pts[j] = curve.g;
            b1_pts[j] = AffinePoint::INFINITY;
            b2_pts[j] = AffinePoint::INFINITY;
        } else {
            b0_pts[j] = pow2_g[i0];
            b1_pts[j] = pow2_g[i1];
            b2_pts[j] = pow2_g[i2];
        }
    }
    let mut tmp8 = [AffinePoint::INFINITY; 8];
    let mut step_pts = [AffinePoint::INFINITY; 8];
    curve.batch_add_pairs(&b0_pts, &b1_pts, &mut tmp8, dens, nums, scratch, ops);
    curve.batch_add_pairs(&tmp8, &b2_pts, &mut step_pts, dens, nums, scratch, ops);
    *group_adds += 16;

    // Build `width` random 2-sparse lane seeds in 1 batched addition of size `width`!
    p1_buf.clear();
    p2_buf.clear();
    for slot_sc in scalars.iter_mut().take(width) {
        let i0 = (rng.next_u64() as usize) % bits_n;
        let i1 = (i0 + 1 + ((rng.next_u64() as usize) % (bits_n - 1))) % bits_n;
        let sc = ((1u64 << i0) + (1u64 << i1)) % n;
        *slot_sc = if sc == 0 { 1 } else { sc };
        p1_buf.push(pow2_g[i0]);
        p2_buf.push(if sc == 0 { AffinePoint::INFINITY } else { pow2_g[i1] });
    }
    out_buf.resize(width, AffinePoint::INFINITY);
    curve.batch_add_pairs(p1_buf, p2_buf, out_buf, dens, nums, scratch, ops);
    *group_adds += width as u64;
    pts[..width].copy_from_slice(out_buf);

    // Step `width` lanes forward in lockstep using pseudorandom step selection!
    let mut filled = width;
    while filled < l_size {
        let chunk = (l_size - filled).min(width);
        p1_buf.clear();
        p2_buf.clear();
        p1_buf.extend_from_slice(&pts[filled - width..filled - width + chunk]);
        for j in 0..chunk {
            let prev_pt = p1_buf[j];
            let idx = (((prev_pt.x.wrapping_mul(0x9E37_79B1)) ^ rng.next_u64()) & 7) as usize;
            p2_buf.push(step_pts[idx]);
            scalars[filled + j] = (scalars[filled - width + j] + step_sc[idx]) % n;
        }
        out_buf.resize(chunk, AffinePoint::INFINITY);
        curve.batch_add_pairs(p1_buf, p2_buf, out_buf, dens, nums, scratch, ops);
        *group_adds += chunk as u64;
        pts[filled..filled + chunk].copy_from_slice(out_buf);
        filled += chunk;
    }

    (pts, scalars)
}

/// Left-cached 4-list Wagner `k`-tree ECDLP solver:
/// Finds `(a_1, a_2, a_3, a_4)` and rotation `r_rot` such that
///   `[a_1]G + [a_2]G == (H_Q - [a_3]G) + (H_Q - [a_4]G) = Q + [r_rot]G - [a_3 + a_4]G`,
/// recovering `k = (a_1 + a_2 + a_3 + a_4 - r_rot) mod N` with `0` infinite-loop possibility.
#[allow(clippy::too_many_arguments)]
pub fn solve_wagner_4tree(
    curve: &CurveFp,
    target_q: AffinePoint,
    mode: KTreeFilterMode,
    dlog_lookup: Option<&HashMap<u64, u32>>,
    l_size: usize,
    m_buckets: usize,
    left_refresh_period: usize,
    max_rotations: usize,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let n = curve.n;
    assert!(l_size >= 4 && m_buckets >= 2);
    let mut ops = OpCounter::default();
    let mut group_adds = 0u64;
    let mut rng = SplitMix64::new(seed);

    let (offset_d, c_star) = match mode {
        KTreeFilterMode::IntervalX {
            winner_offset,
            winner_target_bucket,
        } => (winner_offset % m_buckets, winner_target_bucket % m_buckets),
        KTreeFilterMode::PlantedDlog => (0usize, m_buckets / 2),
    };
    // Combiner sum s* such that `(s* + offset_d) % M == c_star`
    let s_star = (c_star + m_buckets - offset_d) % m_buckets;

    let mut p1_buf = Vec::with_capacity(16);
    let mut p2_buf = Vec::with_capacity(16);
    let mut out_buf = Vec::with_capacity(16);
    let mut dens = Vec::with_capacity(16);
    let mut nums = Vec::with_capacity(16);
    let mut scratch = Vec::with_capacity(16);

    // Map compressed point key -> (AffinePoint, sum_scalar_left mod n)
    let mut left_table: HashMap<u64, (AffinePoint, u64)> = HashMap::new();
    let mut base_neg_pts: Vec<AffinePoint> = Vec::new();
    let mut base_scalars: Vec<u64> = Vec::new();

    // Precompute `H_0 = [(N + 1)/2] Q` using a shared width-2 batched doubling+accumulation ladder
    // (`<= 21` batch inversions total instead of 90+ unbatched setup inversions!)
    let inv2 = n.div_ceil(2);
    let mut h0_q = AffinePoint::INFINITY;
    {
        let mut cur_q = target_q;
        let mut k_rem = inv2;
        for _ in 0..64 {
            if k_rem == 0 {
                break;
            }
            if (k_rem & 1) == 1 {
                let p_in1 = [h0_q, cur_q];
                let p_in2 = [cur_q, cur_q];
                let mut p_out = [AffinePoint::INFINITY; 2];
                curve.batch_add_pairs(&p_in1, &p_in2, &mut p_out, &mut dens, &mut nums, &mut scratch, &mut ops);
                h0_q = p_out[0];
                cur_q = p_out[1];
                group_adds += 2;
            } else {
                cur_q = curve.add_counted(cur_q, cur_q, &mut ops);
                group_adds += 1;
            }
            k_rem >>= 1;
        }
    }

    let mut pair_p1 = Vec::with_capacity(64);
    let mut pair_p2 = Vec::with_capacity(64);
    let mut pair_sc = Vec::with_capacity(64);
    let mut sum_out = Vec::with_capacity(16);
    let mut r_pts = vec![AffinePoint::INFINITY; l_size];
    let mut buckets: Vec<Vec<usize>> = (0..m_buckets).map(|_| Vec::with_capacity(8)).collect();
    let mut r_buckets: Vec<Vec<usize>> = (0..m_buckets).map(|_| Vec::with_capacity(8)).collect();

    // Zero-scalar-mul incremental rotation `H_rot <- H_rot + G` (`2 * H_rot` advances by `2 * G` per rotation!)
    let mut h_rot = h0_q;
    let mut r_rot = 0u64;
    let c_star_carry = (c_star + 1) % m_buckets;
    let accept_bucket = |b: usize| -> bool {
        match mode {
            KTreeFilterMode::IntervalX { .. } => b == c_star,
            KTreeFilterMode::PlantedDlog => b == c_star || b == c_star_carry,
        }
    };

    for rot in 0..max_rotations {
        // Rebuild left tree at rot == 0, every `left_refresh_period`, or whenever empty!
        if rot == 0 || rot % left_refresh_period == 0 || left_table.is_empty() {
            left_table.clear();
            let (b_pts, b_scs) = generate_pseudorandom_leaf_list(
                curve,
                &mut rng,
                l_size,
                &mut p1_buf,
                &mut p2_buf,
                &mut out_buf,
                &mut dens,
                &mut nums,
                &mut scratch,
                &mut ops,
                &mut group_adds,
            );

            for b in &mut buckets {
                b.clear();
            }
            for (idx, &pt) in b_pts.iter().enumerate() {
                let b = eval_ktree_bucket(mode, pt, dlog_lookup, curve.p, n, m_buckets);
                buckets[b].push(idx);
            }

            pair_p1.clear();
            pair_p2.clear();
            pair_sc.clear();

            for u in 0..m_buckets {
                let v = (s_star + m_buckets - u) % m_buckets;
                if u > v {
                    continue;
                }
                if u == v {
                    let bu = &buckets[u];
                    for a_i in 0..bu.len() {
                        for b_i in a_i..bu.len() {
                            let i1 = bu[a_i];
                            let i2 = bu[b_i];
                            pair_p1.push(b_pts[i1]);
                            pair_p2.push(b_pts[i2]);
                            pair_sc.push((b_scs[i1] + b_scs[i2]) % n);
                        }
                    }
                } else {
                    for &i1 in &buckets[u] {
                        for &i2 in &buckets[v] {
                            pair_p1.push(b_pts[i1]);
                            pair_p2.push(b_pts[i2]);
                            pair_sc.push((b_scs[i1] + b_scs[i2]) % n);
                        }
                    }
                }
            }

            for chunk_start in (0..pair_p1.len()).step_by(16) {
                let chunk_end = (chunk_start + 16).min(pair_p1.len());
                let c_len = chunk_end - chunk_start;
                sum_out.resize(c_len, AffinePoint::INFINITY);
                curve.batch_add_pairs(
                    &pair_p1[chunk_start..chunk_end],
                    &pair_p2[chunk_start..chunk_end],
                    &mut sum_out,
                    &mut dens,
                    &mut nums,
                    &mut scratch,
                    &mut ops,
                );
                group_adds += c_len as u64;
                for (off, &u_pt) in sum_out.iter().enumerate() {
                    if accept_bucket(eval_ktree_bucket(mode, u_pt, dlog_lookup, curve.p, n, m_buckets)) {
                        left_table.insert(u_pt.compressed_key(), (u_pt, pair_sc[chunk_start + off]));
                    }
                }
            }

            base_neg_pts = b_pts.iter().map(|&pt| curve.neg(pt)).collect();
            base_scalars = b_scs;
            if rot > 0 {
                h_rot = curve.add_counted(h_rot, curve.g, &mut ops);
                r_rot = (r_rot + 2) % n;
                group_adds += 1;
            }
            if left_table.is_empty() {
                continue;
            }
        } else {
            // Advance `H_rot <- H_rot + G` (`2 * H_rot` advances by `2` mod N) in 1 curve addition!
            h_rot = curve.add_counted(h_rot, curve.g, &mut ops);
            r_rot = (r_rot + 2) % n;
            group_adds += 1;
        }

        // Compute `R_pts[i] = H_rot - B[i] = H_rot + (-B[i])` in width-16 Montgomery batches!
        for chunk_start in (0..l_size).step_by(16) {
            let chunk_end = (chunk_start + 16).min(l_size);
            let c_len = chunk_end - chunk_start;
            p1_buf.clear();
            p1_buf.resize(c_len, h_rot);
            p2_buf.clear();
            p2_buf.extend_from_slice(&base_neg_pts[chunk_start..chunk_end]);
            out_buf.resize(c_len, AffinePoint::INFINITY);
            curve.batch_add_pairs(
                &p1_buf,
                &p2_buf,
                &mut out_buf,
                &mut dens,
                &mut nums,
                &mut scratch,
                &mut ops,
            );
            group_adds += c_len as u64;
            r_pts[chunk_start..chunk_end].copy_from_slice(&out_buf);
        }

        for b in &mut r_buckets {
            b.clear();
        }
        for (idx, &pt) in r_pts.iter().enumerate() {
            let b = eval_ktree_bucket(mode, pt, dlog_lookup, curve.p, n, m_buckets);
            r_buckets[b].push(idx);
        }

        pair_p1.clear();
        pair_p2.clear();
        pair_sc.clear();
        for u in 0..m_buckets {
            let v = (s_star + m_buckets - u) % m_buckets;
            if u > v {
                continue;
            }
            if u == v {
                let bu = &r_buckets[u];
                for a_i in 0..bu.len() {
                    for b_i in a_i..bu.len() {
                        let i3 = bu[a_i];
                        let i4 = bu[b_i];
                        pair_p1.push(r_pts[i3]);
                        pair_p2.push(r_pts[i4]);
                        pair_sc.push((base_scalars[i3] + base_scalars[i4]) % n);
                    }
                }
            } else {
                for &i3 in &r_buckets[u] {
                    for &i4 in &r_buckets[v] {
                        pair_p1.push(r_pts[i3]);
                        pair_p2.push(r_pts[i4]);
                        pair_sc.push((base_scalars[i3] + base_scalars[i4]) % n);
                    }
                }
            }
        }

        for chunk_start in (0..pair_p1.len()).step_by(16) {
            let chunk_end = (chunk_start + 16).min(pair_p1.len());
            let c_len = chunk_end - chunk_start;
            sum_out.resize(c_len, AffinePoint::INFINITY);
            curve.batch_add_pairs(
                &pair_p1[chunk_start..chunk_end],
                &pair_p2[chunk_start..chunk_end],
                &mut sum_out,
                &mut dens,
                &mut nums,
                &mut scratch,
                &mut ops,
            );
            group_adds += c_len as u64;
            for (off, &v_pt) in sum_out.iter().enumerate() {
                if let Some(&(u_pt, sc_left)) = left_table.get(&v_pt.compressed_key()) {
                    if u_pt == v_pt {
                        let sc_right = pair_sc[chunk_start + off];
                        let k_rec = (sc_left + sc_right + n - r_rot) % n;
                        let check = curve.scalar_mul_uncounted(curve.g, k_rec);
                        let verified = check == target_q;
                        return SolveOutcome {
                            k_recovered: k_rec,
                            verified,
                            ops,
                            group_adds,
                            rotations_or_batches: (rot + 1) as u64,
                            wall_us: t0.elapsed().as_micros() as u64,
                        };
                    }
                }
            }
        }
    }

    SolveOutcome {
        k_recovered: 0,
        verified: false,
        ops,
        group_adds,
        rotations_or_batches: max_rotations as u64,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

/// Width-16 Montgomery-batched Baby-Step Giant-Step (`bsgs_plain`) on prime-order `E(F_p)`.
pub fn solve_bsgs_plain(curve: &CurveFp, target_q: AffinePoint) -> SolveOutcome {
    let t0 = Instant::now();
    let n = curve.n;
    let m = ((n as f64).sqrt().ceil() as usize).max(16);
    let mut ops = OpCounter::default();
    let mut group_adds = 0u64;

    let mut p1_buf = Vec::with_capacity(16);
    let mut p2_buf = Vec::with_capacity(16);
    let mut out_buf = Vec::with_capacity(16);
    let mut dens = Vec::with_capacity(16);
    let mut nums = Vec::with_capacity(16);
    let mut scratch = Vec::with_capacity(16);

    // Baby steps `[0..m) G` in width-16 batches
    let mut babies = vec![AffinePoint::INFINITY; m];
    let mut cur = AffinePoint::INFINITY;
    for item in babies.iter_mut().take(16) {
        *item = cur;
        cur = curve.add_counted(cur, curve.g, &mut ops);
        group_adds += 1;
    }
    let step16 = cur; // [16] G
    let mut filled = 16usize;
    while filled < m {
        let chunk = (m - filled).min(16);
        p1_buf.clear();
        p1_buf.extend_from_slice(&babies[filled - 16..filled - 16 + chunk]);
        p2_buf.clear();
        p2_buf.resize(chunk, step16);
        out_buf.resize(chunk, AffinePoint::INFINITY);
        curve.batch_add_pairs(&p1_buf, &p2_buf, &mut out_buf, &mut dens, &mut nums, &mut scratch, &mut ops);
        group_adds += chunk as u64;
        babies[filled..filled + chunk].copy_from_slice(&out_buf);
        filled += chunk;
    }

    let mut baby_map: HashMap<u64, (AffinePoint, u64)> = HashMap::with_capacity(m);
    for (j, &pt) in babies.iter().enumerate() {
        baby_map.insert(pt.compressed_key(), (pt, j as u64));
    }

    // Giant step `-m * G`
    let m_pt = curve.add_counted(babies[m - 1], curve.g, &mut ops);
    group_adds += 1;
    let neg_m_pt = curve.neg(m_pt);

    // Step giant steps `Q + i * (-m G)` in width-16 batches, exiting on first hit!
    let mut giant_lane = Vec::with_capacity(16);
    let mut cur_g = target_q;
    for i in 0..16 {
        if let Some(&(b_pt, j_sc)) = baby_map.get(&cur_g.compressed_key()) {
            if b_pt == cur_g {
                let k_rec = ((i as u64) * (m as u64) + j_sc) % n;
                let verified = curve.scalar_mul_uncounted(curve.g, k_rec) == target_q;
                return SolveOutcome {
                    k_recovered: k_rec,
                    verified,
                    ops,
                    group_adds,
                    rotations_or_batches: 1,
                    wall_us: t0.elapsed().as_micros() as u64,
                };
            }
        }
        giant_lane.push(cur_g);
        cur_g = curve.add_counted(cur_g, neg_m_pt, &mut ops);
        group_adds += 1;
    }
    let neg_16m_pt = curve.scalar_mul_counted(neg_m_pt, 16, &mut ops);
    group_adds += 5;

    let max_giant_batches = (m / 16) + 3;
    for b_idx in 1..=max_giant_batches {
        p1_buf.clear();
        p1_buf.extend_from_slice(&giant_lane);
        p2_buf.clear();
        p2_buf.resize(16, neg_16m_pt);
        out_buf.resize(16, AffinePoint::INFINITY);
        curve.batch_add_pairs(&p1_buf, &p2_buf, &mut out_buf, &mut dens, &mut nums, &mut scratch, &mut ops);
        group_adds += 16;
        giant_lane.copy_from_slice(&out_buf);

        for (lane_i, &g_pt) in giant_lane.iter().enumerate() {
            let i_tot = (b_idx * 16 + lane_i) as u64;
            if let Some(&(b_pt, j_sc)) = baby_map.get(&g_pt.compressed_key()) {
                if b_pt == g_pt {
                    let k_rec = (i_tot * (m as u64) + j_sc) % n;
                    let verified = curve.scalar_mul_uncounted(curve.g, k_rec) == target_q;
                    return SolveOutcome {
                        k_recovered: k_rec,
                        verified,
                        ops,
                        group_adds,
                        rotations_or_batches: (b_idx + 1) as u64,
                        wall_us: t0.elapsed().as_micros() as u64,
                    };
                }
            }
        }
    }

    SolveOutcome {
        k_recovered: 0,
        verified: false,
        ops,
        group_adds,
        rotations_or_batches: max_giant_batches as u64,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

/// `W = 16` Montgomery-batched cycle-free 32-branch `r`-adding Pollard rho (`cyclefree_pollard_rho_w16`).
/// All 16 walk lanes share one width-16 Montgomery batch inversion per step, with immediate-negation
/// cycle guard (`R_next != -R_prev`), distinguished-point table, and explicit batch cap.
pub fn solve_cyclefree_pollard_rho_w16(
    curve: &CurveFp,
    target_q: AffinePoint,
    width_w: usize,
    max_batches_factor: usize,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let n = curve.n;
    assert!(width_w >= 2);
    let mut ops = OpCounter::default();
    let mut group_adds = 0u64;
    let mut rng = SplitMix64::new(seed);

    // Build 32-branch r-adding step table `R_j = [u_j] G + [v_j] Q` (`R_j != O`) AND `width_w`
    // initial walk lanes using a lightweight doubling ladder + width-16 Montgomery batch additions
    // (`~6` inversions total instead of `96` unbatched scalar multiplications!).
    let bits_n = (64 - n.leading_zeros() as usize).clamp(4, 24);
    let mut pow2_g = [AffinePoint::INFINITY; 24];
    let mut pow2_q = [AffinePoint::INFINITY; 24];
    pow2_g[0] = curve.g;
    pow2_q[0] = target_q;
    let mut dens = Vec::with_capacity(width_w.max(32));
    let mut nums = Vec::with_capacity(width_w.max(32));
    let mut scratch = Vec::with_capacity(width_w.max(32));
    for b in 1..bits_n {
        let pair_in = [pow2_g[b - 1], pow2_q[b - 1]];
        let mut pair_out = [AffinePoint::INFINITY; 2];
        curve.batch_add_pairs(&pair_in, &pair_in, &mut pair_out, &mut dens, &mut nums, &mut scratch, &mut ops);
        pow2_g[b] = pair_out[0];
        pow2_q[b] = pair_out[1];
        group_adds += 2;
    }

    let mut r_pts = [AffinePoint::INFINITY; 32];
    let mut r_u = [0u64; 32];
    let mut r_v = [0u64; 32];
    {
        let mut g1 = [AffinePoint::INFINITY; 32];
        let mut g2 = [AffinePoint::INFINITY; 32];
        let mut q1 = [AffinePoint::INFINITY; 32];
        let mut q2 = [AffinePoint::INFINITY; 32];
        for j in 0..32 {
            let ig0 = (rng.next_u64() as usize) % bits_n;
            let ig1 = (ig0 + 1 + ((rng.next_u64() as usize) % (bits_n - 1))) % bits_n;
            let iq0 = (rng.next_u64() as usize) % bits_n;
            let iq1 = (iq0 + 1 + ((rng.next_u64() as usize) % (bits_n - 1))) % bits_n;
            r_u[j] = ((1u64 << ig0) + (1u64 << ig1)) % n;
            r_v[j] = ((1u64 << iq0) + (1u64 << iq1)) % n;
            g1[j] = pow2_g[ig0];
            g2[j] = pow2_g[ig1];
            q1[j] = pow2_q[iq0];
            q2[j] = pow2_q[iq1];
        }
        let mut ug = [AffinePoint::INFINITY; 32];
        let mut vq = [AffinePoint::INFINITY; 32];
        curve.batch_add_pairs(&g1, &g2, &mut ug, &mut dens, &mut nums, &mut scratch, &mut ops);
        curve.batch_add_pairs(&q1, &q2, &mut vq, &mut dens, &mut nums, &mut scratch, &mut ops);
        curve.batch_add_pairs(&ug, &vq, &mut r_pts, &mut dens, &mut nums, &mut scratch, &mut ops);
        group_adds += 96;
        for j in 0..32 {
            if r_pts[j].inf {
                r_pts[j] = curve.g;
                r_u[j] = 1;
                r_v[j] = 0;
            }
        }
    }

    // Initialize `W = 16` walk lanes `X_i = [a_i] G + [b_i] Q` in 3 batched width-16 additions!
    let mut lane_pts = vec![AffinePoint::INFINITY; width_w];
    let mut lane_a = vec![0u64; width_w];
    let mut lane_b = vec![0u64; width_w];
    let mut prev_branch = vec![usize::MAX; width_w];
    {
        let mut g1 = vec![AffinePoint::INFINITY; width_w];
        let mut g2 = vec![AffinePoint::INFINITY; width_w];
        let mut q1 = vec![AffinePoint::INFINITY; width_w];
        let mut q2 = vec![AffinePoint::INFINITY; width_w];
        for i in 0..width_w {
            let ig0 = (rng.next_u64() as usize) % bits_n;
            let ig1 = (ig0 + 1 + ((rng.next_u64() as usize) % (bits_n - 1))) % bits_n;
            let iq0 = (rng.next_u64() as usize) % bits_n;
            let iq1 = (iq0 + 1 + ((rng.next_u64() as usize) % (bits_n - 1))) % bits_n;
            lane_a[i] = ((1u64 << ig0) + (1u64 << ig1)) % n;
            lane_b[i] = ((1u64 << iq0) + (1u64 << iq1)) % n;
            g1[i] = pow2_g[ig0];
            g2[i] = pow2_g[ig1];
            q1[i] = pow2_q[iq0];
            q2[i] = pow2_q[iq1];
        }
        let mut ag = vec![AffinePoint::INFINITY; width_w];
        let mut bq = vec![AffinePoint::INFINITY; width_w];
        curve.batch_add_pairs(&g1, &g2, &mut ag, &mut dens, &mut nums, &mut scratch, &mut ops);
        curve.batch_add_pairs(&q1, &q2, &mut bq, &mut dens, &mut nums, &mut scratch, &mut ops);
        curve.batch_add_pairs(&ag, &bq, &mut lane_pts, &mut dens, &mut nums, &mut scratch, &mut ops);
        group_adds += (3 * width_w) as u64;
    }

    // Distinguished-point mask: ~1/4 of points stored (`x & 3 == 0`) for ultra-low tail overhead at 14..20b.
    let dp_mask = 3u64;
    let mut dp_table: HashMap<u64, (AffinePoint, u64, u64)> = HashMap::new();

    let mut step_addends = vec![AffinePoint::INFINITY; width_w];
    let mut out_pts = vec![AffinePoint::INFINITY; width_w];

    let max_batches = max_batches_factor * ((n as f64).sqrt().ceil() as usize).max(32);

    for batch_idx in 0..max_batches {
        // Check current lane points for DP collisions or point-at-infinity `[a]G + [b]Q == O`!
        for i in 0..width_w {
            let pt = lane_pts[i];
            if pt.inf {
                if !lane_b[i].is_multiple_of(n) {
                    let inv_b = fp_inv(lane_b[i], n);
                    let k_rec = fp_mul((n - lane_a[i]) % n, inv_b, n);
                    let verified = curve.scalar_mul_uncounted(curve.g, k_rec) == target_q;
                    return SolveOutcome {
                        k_recovered: k_rec,
                        verified,
                        ops,
                        group_adds,
                        rotations_or_batches: (batch_idx + 1) as u64,
                        wall_us: t0.elapsed().as_micros() as u64,
                    };
                }
                // Reseed degenerate `b == 0` hit on `O`
                let a_new = 1 + rng.next_bounded(n - 1);
                lane_pts[i] = curve.scalar_mul_counted(curve.g, a_new, &mut ops);
                group_adds += 64 - n.leading_zeros() as u64;
                lane_a[i] = a_new;
                lane_b[i] = 0;
                continue;
            }

            if (pt.x & dp_mask) == 0 {
                // Canonical negation-quotient key `x` with sign orientation `y <= p - y`
                let is_neg = pt.y > curve.p - pt.y;
                let (can_pt, can_a, can_b) = if is_neg {
                    (curve.neg(pt), (n - lane_a[i]) % n, (n - lane_b[i]) % n)
                } else {
                    (pt, lane_a[i], lane_b[i])
                };
                if let Some(&(old_pt, old_a, old_b)) = dp_table.get(&can_pt.x) {
                    if old_pt == can_pt {
                        let db = (can_b + n - old_b) % n;
                        if db != 0 {
                            let da = (old_a + n - can_a) % n;
                            let inv_db = fp_inv(db, n);
                            let k_rec = fp_mul(da, inv_db, n);
                            let verified = curve.scalar_mul_uncounted(curve.g, k_rec) == target_q;
                            return SolveOutcome {
                                k_recovered: k_rec,
                                verified,
                                ops,
                                group_adds,
                                rotations_or_batches: (batch_idx + 1) as u64,
                                wall_us: t0.elapsed().as_micros() as u64,
                            };
                        } else {
                            // Degenerate identical `(a, b)` merge: deterministically perturb lane `i`
                            let pert = 1 + rng.next_bounded(n - 1);
                            let pg = curve.scalar_mul_counted(curve.g, pert, &mut ops);
                            lane_pts[i] = curve.add_counted(lane_pts[i], pg, &mut ops);
                            group_adds += 1 + (64 - n.leading_zeros() as u64);
                            lane_a[i] = (lane_a[i] + pert) % n;
                            prev_branch[i] = usize::MAX;
                        }
                    }
                } else {
                    dp_table.insert(can_pt.x, (can_pt, can_a, can_b));
                }
            }
        }

        // Select cycle-free 32-branch r-adding step for each of the `W = 16` lanes
        for i in 0..width_w {
            let pt = lane_pts[i];
            let can_y = if pt.y > curve.p - pt.y { curve.p - pt.y } else { pt.y };
            let mut br = (((pt.x.wrapping_mul(0x9E37_79B1)) ^ can_y) & 31) as usize;
            if prev_branch[i] < 32 && r_pts[br] == curve.neg(r_pts[prev_branch[i]]) {
                br = (br + 1) & 31;
            }
            step_addends[i] = r_pts[br];
            lane_a[i] = (lane_a[i] + r_u[br]) % n;
            lane_b[i] = (lane_b[i] + r_v[br]) % n;
            prev_branch[i] = br;
        }

        curve.batch_add_pairs(
            &lane_pts,
            &step_addends,
            &mut out_pts,
            &mut dens,
            &mut nums,
            &mut scratch,
            &mut ops,
        );
        group_adds += width_w as u64;
        lane_pts.copy_from_slice(&out_pts);
    }

    SolveOutcome {
        k_recovered: 0,
        verified: false,
        ops,
        group_adds,
        rotations_or_batches: max_batches as u64,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}
