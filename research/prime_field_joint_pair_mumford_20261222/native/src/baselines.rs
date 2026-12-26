//! Baseline Cold ECDLP Solvers on `E(F_p)`:
//! - `ec_m5_ic`: Engineered `m = 5` `(3,2)`-MITM Index Calculus on `E(F_p)` (`W = 128` batch inv + cycle escape),
//! - `cyclefree_pollard_rho`: `W = 16` Montgomery-batched `32`-branch distinguished-point Pollard rho with deterministic cycle escape.

use std::collections::HashMap;
use std::time::Instant;

use crate::fp_ec::{
    batch_inv_fp, mod_add, mod_inv_raw, mod_mul, mod_sub, Curve, OpCounters, Relation,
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
    if batch.is_empty() {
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
            for &(y1, s1, y2, s2) in &[
                (yi, 1i8, yj, 1i8),
                (yi, 1, nyj, -1),
                (nyi, -1, yj, 1),
                (nyi, -1, nyj, -1),
            ] {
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
                    flush_adds(
                        curve,
                        &mut batch,
                        &mut dens,
                        &mut prefix,
                        &mut invs,
                        &mut pairs,
                        c,
                    );
                }
            }
        }
    }
    flush_adds(
        curve,
        &mut batch,
        &mut dens,
        &mut prefix,
        &mut invs,
        &mut pairs,
        c,
    );

    if k == 2 {
        out.extend_from_slice(&pairs);
        return out;
    }

    let mut triples = Vec::with_capacity(pairs.len() * b / 2);
    for pr in &pairs {
        let last_i = pr.idx[1] as usize;
        let last_s = pr.sgn[1];
        for (t, &(xt, yt)) in fb.iter().enumerate().skip(last_i) {
            let nyt = fp.neg(yt);
            for &(y2, st) in &[(yt, 1i8), (nyt, -1i8)] {
                if t == last_i && st != last_s {
                    continue;
                }
                batch.push(PendingAdd {
                    x1: pr.x as u64,
                    y1: pr.y as u64,
                    x2: xt,
                    y2,
                    idx: [pr.idx[0], pr.idx[1], t as u16],
                    sgn: [pr.sgn[0], pr.sgn[1], st],
                    len: 3,
                });
                if batch.len() == BUILD_BATCH {
                    flush_adds(
                        curve,
                        &mut batch,
                        &mut dens,
                        &mut prefix,
                        &mut invs,
                        &mut triples,
                        c,
                    );
                }
            }
        }
    }
    flush_adds(
        curve,
        &mut batch,
        &mut dens,
        &mut prefix,
        &mut invs,
        &mut triples,
        c,
    );

    out.extend_from_slice(&pairs);
    out.extend_from_slice(&triples);
    out
}

/// Cold blind solver for `ec_m5_ic` (`m = 5` `(3,2)`-MITM index calculus directly on `E(F_p)`).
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

    let b_cols = (((r as f64).powf(0.20) * 1.45).round() as usize).clamp(6, 28);
    let mut fb = Vec::with_capacity(b_cols);
    let mut seen_x = Vec::with_capacity(b_cols);
    for x in 1..fp.p {
        let rhs = curve.eval_rhs(x, &mut c);
        if rhs == 0 {
            continue;
        }
        if let Some(y) = fp.sqrt(rhs, &mut c) {
            let pt = if cofactor > 1 {
                let Some(p2) = curve.mul(cofactor, Some((x, y)), &mut c) else {
                    continue;
                };
                p2
            } else {
                (x, y)
            };
            if seen_x.contains(&pt.0) {
                continue;
            }
            seen_x.push(pt.0);
            fb.push(pt);
            if fb.len() == b_cols {
                break;
            }
        }
    }
    let fb_cols = fb.len();

    let lhs_entries = build_ksums(&curve, &fb, 3, &mut c);
    let rhs_entries = build_ksums(&curve, &fb, 2, &mut c);

    let cap = (lhs_entries.len() * 2 + 32).next_power_of_two();
    let mask = cap - 1;
    let mut keys = vec![EMPTY_SLOT; cap];
    let mut vals = vec![0u32; cap];
    for (i, e) in lhs_entries.iter().enumerate() {
        let key = ((e.x as u64) << 24) | (e.y as u64);
        let mut idx = ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 32) as usize & mask;
        while keys[idx] != EMPTY_SLOT {
            if keys[idx] == key {
                break;
            }
            idx = (idx + 1) & mask;
        }
        if keys[idx] == EMPTY_SLOT {
            keys[idx] = key;
            vals[idx] = i as u32;
        }
    }

    let mut echelon = SparseEchelon::new(r);
    let mut trials = 0u64;
    let mut relations = 0u64;

    let reseed_walk = |rng: &mut SplitMix64, c: &mut OpCounters| {
        let a0 = rng.next_range(1, r);
        let b0 = rng.next_range(1, r);
        let mut sa = rng.next_range(1, r);
        let mut sb = rng.next_range(1, r);
        let cur = curve.add(
            curve.mul(a0, Some(g), c),
            curve.mul(b0, Some(q), c),
            c,
        );
        let step = loop {
            if let Some(sp) = curve.add(
                curve.mul(sa, Some(g), c),
                curve.mul(sb, Some(q), c),
                c,
            ) {
                break sp;
            }
            sa = rng.next_range(1, r);
            sb = rng.next_range(1, r);
        };
        (a0, b0, sa, sb, cur, step)
    };

    let (mut cur_a, mut cur_b, mut step_a, mut step_b, mut cur_r, mut step_pt) =
        reseed_walk(&mut rng, &mut c);
    let mut walk_age = 0u64;
    let walk_cap = 8_192u64;

    let mut dens = Vec::with_capacity(QUERY_BATCH);
    let mut prefix = Vec::with_capacity(QUERY_BATCH);
    let mut invs = Vec::with_capacity(QUERY_BATCH);

    loop {
        if walk_age >= walk_cap {
            (cur_a, cur_b, step_a, step_b, cur_r, step_pt) = reseed_walk(&mut rng, &mut c);
            walk_age = 0;
        }
        if let Some((rx, ry)) = cur_r {
            for chunk in rhs_entries.chunks(QUERY_BATCH) {
                dens.clear();
                dens.extend(chunk.iter().map(|e| fp.sub(e.x as u64, rx)));
                batch_inv_fp(&fp, &dens, &mut prefix, &mut invs, &mut c);
                for (k_idx, e_rhs) in chunk.iter().enumerate() {
                    trials += 1;
                    let pt = if dens[k_idx] == 0 {
                        curve.add(Some((rx, ry)), Some((e_rhs.x as u64, e_rhs.y as u64)), &mut c)
                    } else {
                        let lam = fp.mul(fp.sub(e_rhs.y as u64, ry), invs[k_idx], &mut c);
                        let x3 = fp.sub(fp.sub(fp.sqr(lam, &mut c), rx), e_rhs.x as u64);
                        let y3 = fp.sub(fp.mul(lam, fp.sub(rx, x3), &mut c), ry);
                        Some((x3, y3))
                    };
                    let Some((tx, ty)) = pt else {
                        continue;
                    };
                    let key = (tx << 24) | ty;
                    let mut idx =
                        ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 32) as usize & mask;
                    let mut hit_lhs = None;
                    loop {
                        let k = keys[idx];
                        if k == EMPTY_SLOT {
                            break;
                        }
                        if k == key {
                            hit_lhs = Some(lhs_entries[vals[idx] as usize]);
                            break;
                        }
                        idx = (idx + 1) & mask;
                    }
                    if let Some(e_lhs) = hit_lhs {
                        relations += 1;
                        let mut terms: Vec<(usize, i64)> = Vec::with_capacity(5);
                        for t in 0..(e_rhs.len as usize) {
                            terms.push((e_rhs.idx[t] as usize, e_rhs.sgn[t] as i64));
                        }
                        for t in 0..(e_lhs.len as usize) {
                            terms.push((e_lhs.idx[t] as usize, -(e_lhs.sgn[t] as i64)));
                        }
                        let rel = Relation::from_signed_terms(&terms, cur_a, cur_b, r);
                        if let Some(x_rec) = echelon.insert(rel, &mut c) {
                            return SolveOutcome {
                                x: x_rec,
                                ops30: c.ops30(),
                                wall_ns: t0.elapsed().as_nanos() as u64,
                                trials,
                                smooth_hits: relations,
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
        walk_age += 1;
    }
}

/// Cold blind solver for `cyclefree_pollard_rho` (`W = 16` Montgomery-batched `32`-branch DP Pollard rho).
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
    let fp = curve.fp;
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut step_pts = [(0u64, 0u64); RHO_BRANCHES];
    let mut step_u = [0u64; RHO_BRANCHES];
    let mut step_v = [0u64; RHO_BRANCHES];
    for b in 0..RHO_BRANCHES {
        loop {
            let u = rng.next_range(1, r);
            let v = rng.next_range(1, r);
            if let Some(pt) = curve.add(
                curve.mul(u, Some(g), &mut c),
                curve.mul(v, Some(q), &mut c),
                &mut c,
            ) {
                step_pts[b] = pt;
                step_u[b] = u;
                step_v[b] = v;
                break;
            }
        }
    }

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
        for lane in 0..RHO_LANES_W {
            let (px, py) = lane_pt[lane];
            if (px & dp_mask) == 0 {
                let key = (px << 24) | py;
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
                            smooth_hits: dp_table.len() as u64,
                            relations: dp_table.len() as u64,
                            fb_cols: 0,
                        };
                    }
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
                            smooth_hits: dp_table.len() as u64,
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
