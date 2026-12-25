//! Arm C1 (`ec_m5_ic`: Clean Engineered `m = 5` `(3,2)`-MITM Index Calculus on `E(F_p)`)
//! and Arm C2 (`cyclefree_pollard_rho`: `W = 16` Montgomery-batched `32`-branch DP Pollard rho).

use std::collections::HashMap;
use std::time::Instant;

use crate::fp_ec::{
    batch_inv_fp, mod_add, mod_inv_raw, mod_mul, mod_sub, Curve, Fp, OpCounters, Relation,
    SolveOutcome, SparseEchelon, SplitMix64,
};

const BUILD_BATCH: usize = 128;
const QUERY_BATCH: usize = 128;
const RHO_LANES_W: usize = 16;
const RHO_BRANCHES: usize = 32;
const EMPTY_SLOT: u64 = u64::MAX;

#[derive(Clone, Copy)]
struct SumEntry {
    x: u32,
    y: u32,
    idx: [u16; 3],
    sgn: [i8; 3],
    len: u8,
}

#[derive(Clone, Copy)]
struct PendingAdd {
    x1: u64,
    y1: u64,
    x2: u64,
    y2: u64,
    idx: [u16; 3],
    sgn: [i8; 3],
    len: u8,
}

fn flush_adds(
    curve: &Curve,
    batch: &mut Vec<PendingAdd>,
    dens: &mut Vec<u64>,
    prefix: &mut Vec<u64>,
    invs: &mut Vec<u64>,
    out: &mut Vec<SumEntry>,
    c: &mut OpCounters,
) {
    let n = batch.len();
    if n == 0 {
        return;
    }
    let fp = &curve.fp;
    dens.clear();
    dens.extend(batch.iter().map(|it| fp.sub(it.x2, it.x1)));
    batch_inv_fp(fp, dens, prefix, invs, c);
    for (i, it) in batch.iter().enumerate() {
        if dens[i] == 0 {
            if let Some((x, y)) = curve.add(Some((it.x1, it.y1)), Some((it.x2, it.y2)), c) {
                out.push(SumEntry {
                    x: x as u32,
                    y: y as u32,
                    idx: it.idx,
                    sgn: it.sgn,
                    len: it.len,
                });
            }
        } else {
            let lam = fp.mul(fp.sub(it.y2, it.y1), invs[i], c);
            let x3 = fp.sub(fp.sub(fp.sqr(lam, c), it.x1), it.x2);
            let y3 = fp.sub(fp.mul(lam, fp.sub(it.x1, x3), c), it.y1);
            out.push(SumEntry {
                x: x3 as u32,
                y: y3 as u32,
                idx: it.idx,
                sgn: it.sgn,
                len: it.len,
            });
        }
    }
    batch.clear();
}

fn build_ksums(curve: &Curve, fb: &[(u64, u64)], k: usize, c: &mut OpCounters) -> Vec<SumEntry> {
    let b = fb.len();
    let fp = &curve.fp;
    let mut out = Vec::new();
    for (i, &(xi, yi)) in fb.iter().enumerate() {
        out.push(SumEntry {
            x: xi as u32,
            y: yi as u32,
            idx: [i as u16, 0, 0],
            sgn: [1, 0, 0],
            len: 1,
        });
        out.push(SumEntry {
            x: xi as u32,
            y: fp.neg(yi) as u32,
            idx: [i as u16, 0, 0],
            sgn: [-1, 0, 0],
            len: 1,
        });
    }

    let mut pairs = Vec::with_capacity(b * b * 2);
    let mut batch = Vec::with_capacity(BUILD_BATCH);
    let mut dens = Vec::with_capacity(BUILD_BATCH);
    let mut prefix = Vec::with_capacity(BUILD_BATCH);
    let mut invs = Vec::with_capacity(BUILD_BATCH);

    for i in 0..b {
        let (xi, yi) = fb[i];
        let nyi = fp.neg(yi);
        for (j, &(xj, yj)) in fb.iter().enumerate().skip(i) {
            let nyj = fp.neg(yj);
            for &(y1, s1, y2, s2) in &[(yi, 1i8, yj, 1i8), (yi, 1, nyj, -1), (nyi, -1, yj, 1), (nyi, -1, nyj, -1)] {
                if i == j && s1 != s2 {
                    continue;
                }
                batch.push(PendingAdd {
                    x1: xi,
                    y1,
                    x2: xj,
                    y2,
                    idx: [i as u16, j as u16, 0],
                    sgn: [s1, s2, 0],
                    len: 2,
                });
                if batch.len() == BUILD_BATCH {
                    flush_adds(curve, &mut batch, &mut dens, &mut prefix, &mut invs, &mut pairs, c);
                }
            }
        }
    }
    flush_adds(curve, &mut batch, &mut dens, &mut prefix, &mut invs, &mut pairs, c);
    out.extend_from_slice(&pairs);
    if k == 2 {
        return out;
    }

    let mut triples = Vec::with_capacity(pairs.len() * b / 2);
    for pr in &pairs {
        let j_min = pr.idx[1] as usize;
        for (l, &(xl, yl)) in fb.iter().enumerate().skip(j_min) {
            let nyl = fp.neg(yl);
            for &(y3, s3) in &[(yl, 1i8), (nyl, -1)] {
                if l == j_min && s3 != pr.sgn[1] {
                    continue;
                }
                batch.push(PendingAdd {
                    x1: pr.x as u64,
                    y1: pr.y as u64,
                    x2: xl,
                    y2: y3,
                    idx: [pr.idx[0], pr.idx[1], l as u16],
                    sgn: [pr.sgn[0], pr.sgn[1], s3],
                    len: 3,
                });
                if batch.len() == BUILD_BATCH {
                    flush_adds(curve, &mut batch, &mut dens, &mut prefix, &mut invs, &mut triples, c);
                }
            }
        }
    }
    flush_adds(curve, &mut batch, &mut dens, &mut prefix, &mut invs, &mut triples, c);
    out.extend_from_slice(&triples);
    out
}

/// Cold blind solver for Arm C1 (`ec_m5_ic`): engineered `m = 5` `(3,2)`-MITM IC on `E(F_p)[r]`.
pub fn solve_ec_m5_ic(
    curve: Curve,
    g: (u64, u64),
    r: u64,
    cofactor: u64,
    q: (u64, u64),
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let fp = curve.fp;
    let fb_cols = ((fp.p as f64).powf(0.20).round() as usize).max(4);

    // 1. Deterministic factor base on E(F_p)[r]
    let mut fb = Vec::with_capacity(fb_cols);
    for ux in 1..fp.p {
        let rhs = curve.eval_rhs(ux, &mut c);
        if rhs == 0 {
            continue;
        }
        let Some(vy) = fp.sqrt(rhs, &mut c) else {
            continue;
        };
        let pt = (ux, vy);
        if cofactor > 1 && curve.mul(r, Some(pt), &mut c).is_some() {
            continue;
        }
        fb.push(pt);
        if fb.len() == fb_cols {
            break;
        }
    }

    // 2. Build (3, 2)-MITM lists and packed flat u64 open-addressed 3-sum hash table
    let lhs_3 = build_ksums(&curve, &fb, 3, &mut c);
    let rhs_2 = build_ksums(&curve, &fb, 2, &mut c);

    let cap = (lhs_3.len() * 2 + 16).next_power_of_two();
    let mask = cap - 1;
    let mut tbl_keys = vec![EMPTY_SLOT; cap];
    let mut tbl_vals = vec![0u32; cap];
    for (idx, ent) in lhs_3.iter().enumerate() {
        let key = ((ent.x as u64) << 20) | (ent.y as u64);
        let mut h = ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 32) as usize & mask;
        while tbl_keys[h] != EMPTY_SLOT {
            if tbl_keys[h] == key {
                break;
            }
            h = (h + 1) & mask;
        }
        if tbl_keys[h] == EMPTY_SLOT {
            tbl_keys[h] = key;
            tbl_vals[h] = idx as u32;
        }
    }

    // 3. Walk R = [a]G + [b]Q and batch-query R - S_2 against 3-sum table
    let mut echelon = SparseEchelon::new(r);
    let mut trials = 0u64;
    let mut relations = 0u64;

    let mut cur_a = rng.next_range(1, r);
    let mut cur_b = rng.next_range(1, r);
    let step_a = rng.next_range(1, r);
    let step_b = rng.next_range(1, r);
    let mut cur_r = curve.add(
        curve.mul(cur_a, Some(g), &mut c),
        curve.mul(cur_b, Some(q), &mut c),
        &mut c,
    );
    let step_pt = curve
        .add(
            curve.mul(step_a, Some(g), &mut c),
            curve.mul(step_b, Some(q), &mut c),
            &mut c,
        )
        .unwrap_or(g);

    let mut dens = Vec::with_capacity(QUERY_BATCH);
    let mut prefix = Vec::with_capacity(QUERY_BATCH);
    let mut invs = Vec::with_capacity(QUERY_BATCH);

    let mut walk_steps = 0u64;

    loop {
        if walk_steps > 0 && walk_steps.is_multiple_of(64) {
            cur_a = rng.next_range(1, r);
            cur_b = rng.next_range(1, r);
            cur_r = curve.add(
                curve.mul(cur_a, Some(g), &mut c),
                curve.mul(cur_b, Some(q), &mut c),
                &mut c,
            );
        }
        walk_steps += 1;
        if let Some((rx, ry)) = cur_r {
            trials += 1;
            for chunk in rhs_2.chunks(QUERY_BATCH) {
                dens.clear();
                dens.extend(chunk.iter().map(|e2| fp.sub(e2.x as u64, rx)));
                batch_inv_fp(&fp, &dens, &mut prefix, &mut invs, &mut c);

                for (i, e2) in chunk.iter().enumerate() {
                    // Compute R - e2 = (rx, ry) + (e2.x, -e2.y)
                    let neg_y2 = fp.neg(e2.y as u64);
                    let pt_diff = if dens[i] == 0 {
                        curve.add(Some((rx, ry)), Some((e2.x as u64, neg_y2)), &mut c)
                    } else {
                        let lam = fp.mul(fp.sub(neg_y2, ry), invs[i], &mut c);
                        let x3 = fp.sub(fp.sub(fp.sqr(lam, &mut c), rx), e2.x as u64);
                        let y3 = fp.sub(fp.mul(lam, fp.sub(rx, x3), &mut c), ry);
                        Some((x3, y3))
                    };
                    let Some((qx, qy)) = pt_diff else {
                        continue;
                    };
                    let key = (qx << 20) | qy;
                    let mut h = ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 32) as usize & mask;
                    let mut hit_idx: Option<usize> = None;
                    loop {
                        let k = tbl_keys[h];
                        if k == EMPTY_SLOT {
                            break;
                        }
                        if k == key {
                            hit_idx = Some(tbl_vals[h] as usize);
                            break;
                        }
                        h = (h + 1) & mask;
                    }
                    if let Some(l_idx) = hit_idx {
                        let e3 = lhs_3[l_idx];
                        // R - e2 == e3  =>  -[e3] - [e2] + a*G + b*Q == O
                        let mut terms: Vec<(usize, i64)> = Vec::with_capacity(5);
                        for t in 0..(e3.len as usize) {
                            terms.push((e3.idx[t] as usize, -(e3.sgn[t] as i64)));
                        }
                        for t in 0..(e2.len as usize) {
                            terms.push((e2.idx[t] as usize, -(e2.sgn[t] as i64)));
                        }
                        relations += 1;
                        let rel = Relation::from_signed_terms(&terms, cur_a, cur_b, r);
                        if let Some(x_rec) = echelon.insert(rel, &mut c) {
                            return SolveOutcome {
                                x: x_rec,
                                ops30: c.ops30(),
                                wall_ns: t0.elapsed().as_nanos() as u64,
                                trials,
                                relations,
                                fb_cols,
                            };
                        }
                    }
                }
            }
        }
        cur_a = mod_add(cur_a, step_a, r);
        cur_b = mod_add(cur_b, step_b, r);
        cur_r = curve.add(cur_r, Some(step_pt), &mut c);
    }
}

/// Cold blind solver for Arm C2 (`cyclefree_pollard_rho`, `W = 16` lanes, `32`-branch `r`-adding walk).
pub fn solve_cyclefree_pollard_rho(
    curve: Curve,
    g: (u64, u64),
    r: u64,
    q: (u64, u64),
    dp_bits: u32,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let fp: Fp = curve.fp;
    let dp_mask = (1u64 << dp_bits) - 1;

    // 1. Build 32-branch r-adding step table R_k = [u_k]G + [v_k]Q (non-identity)
    let mut step_pts = [(0u64, 0u64); RHO_BRANCHES];
    let mut step_u = [0u64; RHO_BRANCHES];
    let mut step_v = [0u64; RHO_BRANCHES];
    for k in 0..RHO_BRANCHES {
        loop {
            let uk = rng.next_range(1, r);
            let vk = rng.next_range(1, r);
            if let Some(pt) = curve.add(
                curve.mul(uk, Some(g), &mut c),
                curve.mul(vk, Some(q), &mut c),
                &mut c,
            ) {
                step_pts[k] = pt;
                step_u[k] = uk;
                step_v[k] = vk;
                break;
            }
        }
    }

    // 2. Initialize W = 16 lanes
    let mut lane_pt = [(0u64, 0u64); RHO_LANES_W];
    let mut lane_a = [0u64; RHO_LANES_W];
    let mut lane_b = [0u64; RHO_LANES_W];
    let mut lane_age = [0u64; RHO_LANES_W];
    let cycle_cap = (16u64 << dp_bits).max(256);

    let reseed_lane = |rng: &mut SplitMix64, c: &mut OpCounters| -> ((u64, u64), u64, u64) {
        loop {
            let a0 = rng.next_range(1, r);
            let b0 = rng.next_range(1, r);
            if let Some(pt) = curve.add(
                curve.mul(a0, Some(g), c),
                curve.mul(b0, Some(q), c),
                c,
            ) {
                return (pt, a0, b0);
            }
        }
    };

    for lane in 0..RHO_LANES_W {
        let (pt, a0, b0) = reseed_lane(&mut rng, &mut c);
        lane_pt[lane] = pt;
        lane_a[lane] = a0;
        lane_b[lane] = b0;
    }

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut dens = vec![0u64; RHO_LANES_W];
    let mut prefix = Vec::with_capacity(RHO_LANES_W);
    let mut invs = Vec::with_capacity(RHO_LANES_W);
    let mut steps = 0u64;

    loop {
        // Check distinguished points before advancing
        for lane in 0..RHO_LANES_W {
            let (px, py) = lane_pt[lane];
            if (px & dp_mask) == 0 {
                let key = (px << 20) | py;
                if let Some(&(prev_a, prev_b)) = dp_table.get(&key) {
                    let db = mod_sub(lane_b[lane], prev_b, r);
                    if db != 0 {
                        let da = mod_sub(prev_a, lane_a[lane], r);
                        c.fr_inv += 1;
                        c.fr_mul += 1;
                        let x_rec = mod_mul(da, mod_inv_raw(db, r), r);
                        return SolveOutcome {
                            x: x_rec,
                            ops30: c.ops30(),
                            wall_ns: t0.elapsed().as_nanos() as u64,
                            trials: steps,
                            relations: dp_table.len() as u64,
                            fb_cols: 0,
                        };
                    }
                    // Same-(a,b) self-collision: cycle-free deterministic reseed
                    let (pt, a0, b0) = reseed_lane(&mut rng, &mut c);
                    lane_pt[lane] = pt;
                    lane_a[lane] = a0;
                    lane_b[lane] = b0;
                    lane_age[lane] = 0;
                } else {
                    dp_table.insert(key, (lane_a[lane], lane_b[lane]));
                    lane_age[lane] = 0;
                }
            } else if lane_age[lane] > cycle_cap {
                let (pt, a0, b0) = reseed_lane(&mut rng, &mut c);
                lane_pt[lane] = pt;
                lane_a[lane] = a0;
                lane_b[lane] = b0;
                lane_age[lane] = 0;
            }
        }

        // Batched W = 16 affine step
        let mut br = [0usize; RHO_LANES_W];
        for lane in 0..RHO_LANES_W {
            let b_idx = (lane_pt[lane].0 as usize) & (RHO_BRANCHES - 1);
            br[lane] = b_idx;
            dens[lane] = fp.sub(step_pts[b_idx].0, lane_pt[lane].0);
        }
        batch_inv_fp(&fp, &dens, &mut prefix, &mut invs, &mut c);
        steps += RHO_LANES_W as u64;

        for lane in 0..RHO_LANES_W {
            let b_idx = br[lane];
            let sp = step_pts[b_idx];
            lane_a[lane] = mod_add(lane_a[lane], step_u[b_idx], r);
            lane_b[lane] = mod_add(lane_b[lane], step_v[b_idx], r);
            lane_age[lane] += 1;

            if dens[lane] == 0 {
                if let Some(np) = curve.add(Some(lane_pt[lane]), Some(sp), &mut c) {
                    lane_pt[lane] = np;
                } else {
                    // Hit O_E directly: cur_a * G + cur_b * Q == O_E!
                    if lane_b[lane] != 0 {
                        c.fr_inv += 1;
                        c.fr_mul += 1;
                        let da = mod_sub(0, lane_a[lane], r);
                        let x_rec = mod_mul(da, mod_inv_raw(lane_b[lane], r), r);
                        return SolveOutcome {
                            x: x_rec,
                            ops30: c.ops30(),
                            wall_ns: t0.elapsed().as_nanos() as u64,
                            trials: steps,
                            relations: dp_table.len() as u64,
                            fb_cols: 0,
                        };
                    }
                    let (pt, a0, b0) = reseed_lane(&mut rng, &mut c);
                    lane_pt[lane] = pt;
                    lane_a[lane] = a0;
                    lane_b[lane] = b0;
                    lane_age[lane] = 0;
                }
            } else {
                let (x1, y1) = lane_pt[lane];
                let lam = fp.mul(fp.sub(sp.1, y1), invs[lane], &mut c);
                let x3 = fp.sub(fp.sub(fp.sqr(lam, &mut c), x1), sp.0);
                let y3 = fp.sub(fp.mul(lam, fp.sub(x1, x3), &mut c), y1);
                lane_pt[lane] = (x3, y3);
            }
        }
    }
}
