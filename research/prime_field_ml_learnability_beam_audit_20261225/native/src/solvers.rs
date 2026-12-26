#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{fp_add, fp_inv, fp_mul, fp_sub, Curve, OpCounter, Point, Rng};

pub const RHO_BATCH_W: usize = 16;
pub const RHO_STEPS: usize = 32;

#[derive(Clone, Debug)]
pub struct SolveOutcome {
    pub x: u64,
    pub verified: bool,
    pub ops: OpCounter,
    pub wall_ms: f64,
    pub peak_table_entries: usize,
    pub beam_hit: bool,
    pub beam_queries: u64,
}

/// Cold W=16 batched Montgomery-inversion Pollard rho solver (strictly bounded iterations + deterministic re-seed).
pub fn solve_cyclefree_pollard_rho(curve: &Curve, q: Point, seed: u64) -> SolveOutcome {
    let t0 = Instant::now();
    let mut c = OpCounter::default();
    let n = curve.order;

    if q == Point::Inf {
        return SolveOutcome {
            x: 0,
            verified: true,
            ops: c,
            wall_ms: t0.elapsed().as_secs_f64() * 1e3,
            peak_table_entries: 0,
            beam_hit: false,
            beam_queries: 0,
        };
    }
    if q == curve.gen {
        return SolveOutcome {
            x: 1,
            verified: true,
            ops: c,
            wall_ms: t0.elapsed().as_secs_f64() * 1e3,
            peak_table_entries: 0,
            beam_hit: false,
            beam_queries: 0,
        };
    }

    let dp_bits: u32 = if curve.bits <= 14 { 0 } else if curve.bits <= 16 { 1 } else { 2 };
    let dp_mask: u64 = (1u64 << dp_bits) - 1;
    let max_rounds_per_attempt: usize = ((1usize << (curve.bits / 2)) * 8).max(256);

    let mut peak_table = 0usize;

    for attempt in 0..16u64 {
        let mut rng = Rng::new(seed ^ attempt.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        // Precompute 32 random additive walk steps s_j = [a_j]P + [b_j]Q
        let mut step_a = [0u64; RHO_STEPS];
        let mut step_b = [0u64; RHO_STEPS];
        let mut step_pt = [Point::Inf; RHO_STEPS];
        for j in 0..RHO_STEPS {
            let a = 1 + rng.gen_range(n - 1);
            let b = if j % 2 == 0 { 1 + rng.gen_range(n - 1) } else { 0 };
            step_a[j] = a;
            step_b[j] = b;
            let pa = curve.scalar_mul_counted(a, curve.gen, &mut c);
            let pb = if b == 0 {
                Point::Inf
            } else {
                curve.scalar_mul_counted(b, q, &mut c)
            };
            step_pt[j] = curve.add_counted(pa, pb, &mut c);
        }

        // Initialize W=16 independent lanes
        let mut lane_a = [0u64; RHO_BATCH_W];
        let mut lane_b = [0u64; RHO_BATCH_W];
        let mut lane_pt = [Point::Inf; RHO_BATCH_W];
        for w in 0..RHO_BATCH_W {
            let a = 1 + rng.gen_range(n - 1);
            let b = 1 + rng.gen_range(n - 1);
            lane_a[w] = a;
            lane_b[w] = b;
            let pa = curve.scalar_mul_counted(a, curve.gen, &mut c);
            let pb = curve.scalar_mul_counted(b, q, &mut c);
            lane_pt[w] = curve.add_counted(pa, pb, &mut c);
        }

        let mut table: HashMap<u64, (u64, u64, u64)> = HashMap::with_capacity(512);
        let mut pairs = [(Point::Inf, Point::Inf); RHO_BATCH_W];
        let mut next_pt = [Point::Inf; RHO_BATCH_W];

        for _round in 0..max_rounds_per_attempt {
            for w in 0..RHO_BATCH_W {
                if let Point::Affine(x, y) = lane_pt[w] {
                    if (x & dp_mask) == 0 {
                        if let Some(&(oa, ob, oy)) = table.get(&x) {
                            // Collision on x-coordinate: either same point (y == oy) or negation (y == p - oy)
                            let (da, db) = if y == oy {
                                (fp_sub(lane_a[w], oa, n), fp_sub(ob, lane_b[w], n))
                            } else {
                                (fp_add(lane_a[w], oa, n), fp_sub(0, fp_add(lane_b[w], ob, n), n))
                            };
                            if db != 0 {
                                let cand = fp_mul(da, fp_inv(db, n), n);
                                if curve.scalar_mul(cand, curve.gen) == q {
                                    peak_table = peak_table.max(table.len());
                                    return SolveOutcome {
                                        x: cand,
                                        verified: true,
                                        ops: c,
                                        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                                        peak_table_entries: peak_table,
                                        beam_hit: false,
                                        beam_queries: 0,
                                    };
                                }
                            }
                        } else {
                            table.insert(x, (lane_a[w], lane_b[w], y));
                            if table.len() > peak_table {
                                peak_table = table.len();
                            }
                        }
                    }
                    let idx = (x as usize) % RHO_STEPS;
                    pairs[w] = (lane_pt[w], step_pt[idx]);
                    lane_a[w] = fp_add(lane_a[w], step_a[idx], n);
                    lane_b[w] = fp_add(lane_b[w], step_b[idx], n);
                } else {
                    // Hit Inf: check if b != 0 gives direct solve
                    if lane_b[w] != 0 {
                        let cand = fp_mul(fp_sub(0, lane_a[w], n), fp_inv(lane_b[w], n), n);
                        if curve.scalar_mul(cand, curve.gen) == q {
                            return SolveOutcome {
                                x: cand,
                                verified: true,
                                ops: c,
                                wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                                peak_table_entries: peak_table,
                                beam_hit: false,
                                beam_queries: 0,
                            };
                        }
                    }
                    pairs[w] = (Point::Inf, step_pt[0]);
                    lane_a[w] = fp_add(lane_a[w], step_a[0], n);
                    lane_b[w] = fp_add(lane_b[w], step_b[0], n);
                }
            }
            curve.batch_add_counted(&pairs, &mut next_pt, &mut c);
            lane_pt = next_pt;
        }
    }

    SolveOutcome {
        x: 0,
        verified: false,
        ops: c,
        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        peak_table_entries: peak_table,
        beam_hit: false,
        beam_queries: 0,
    }
}

/// Precomputed BSGS table for exact baby-step giant-step (W=16 batched Montgomery inversion).
pub struct BsgsTable {
    pub m_step: u64,
    pub giant_step: Point,
    pub table: HashMap<Point, u64>,
    pub precomp_ops: OpCounter,
    pub precomp_wall_ms: f64,
}

impl BsgsTable {
    pub fn build(curve: &Curve) -> Self {
        let t0 = Instant::now();
        let mut c = OpCounter::default();
        let m_step = ((curve.order as f64).sqrt().ceil() as u64).max(1);
        let mut table = HashMap::with_capacity(m_step as usize + 1);

        // Compute first W baby steps sequentially, then advance W lanes in parallel by [W]P.
        let mut base_pts = [Point::Inf; RHO_BATCH_W];
        let mut cur = Point::Inf;
        for j in 0..(RHO_BATCH_W as u64).min(m_step) {
            table.insert(cur, j);
            base_pts[j as usize] = cur;
            cur = curve.add_counted(cur, curve.gen, &mut c);
        }
        let step_w = cur; // [W]P
        let mut next_j = RHO_BATCH_W as u64;
        let mut pairs = [(Point::Inf, Point::Inf); RHO_BATCH_W];
        let mut out_pts = [Point::Inf; RHO_BATCH_W];

        while next_j < m_step {
            let chunk = ((m_step - next_j) as usize).min(RHO_BATCH_W);
            for w in 0..chunk {
                pairs[w] = (base_pts[w], step_w);
            }
            curve.batch_add_counted(&pairs[..chunk], &mut out_pts[..chunk], &mut c);
            for w in 0..chunk {
                base_pts[w] = out_pts[w];
                table.insert(base_pts[w], next_j + w as u64);
            }
            next_j += chunk as u64;
        }

        let giant_step = curve.neg(curve.scalar_mul_counted(m_step, curve.gen, &mut c));
        Self {
            m_step,
            giant_step,
            table,
            precomp_ops: c,
            precomp_wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        }
    }

    pub fn solve_online(&self, curve: &Curve, q: Point) -> SolveOutcome {
        let t0 = Instant::now();
        let mut c = OpCounter::default();
        let max_i = curve.order / self.m_step + 2;

        // Batch W giant steps at a time
        let mut lanes = [Point::Inf; RHO_BATCH_W];
        let mut cur = q;
        for (w, lane) in lanes.iter_mut().enumerate() {
            if let Some(&j) = self.table.get(&cur) {
                let x = (w as u64) * self.m_step + j;
                if x < curve.order && curve.scalar_mul(x, curve.gen) == q {
                    return SolveOutcome {
                        x,
                        verified: true,
                        ops: c,
                        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                        peak_table_entries: self.table.len(),
                        beam_hit: false,
                        beam_queries: 0,
                    };
                }
            }
            *lane = cur;
            cur = curve.add_counted(cur, self.giant_step, &mut c);
        }

        let big_giant = curve.scalar_mul_counted(RHO_BATCH_W as u64, self.giant_step, &mut c);
        let mut i_base = RHO_BATCH_W as u64;
        let mut pairs = [(Point::Inf, Point::Inf); RHO_BATCH_W];
        let mut next_lanes = [Point::Inf; RHO_BATCH_W];

        while i_base <= max_i {
            for w in 0..RHO_BATCH_W {
                pairs[w] = (lanes[w], big_giant);
            }
            curve.batch_add_counted(&pairs, &mut next_lanes, &mut c);
            lanes = next_lanes;
            for (w, &lane_pt) in lanes.iter().enumerate() {
                if let Some(&j) = self.table.get(&lane_pt) {
                    let x = (i_base + w as u64) * self.m_step + j;
                    if x < curve.order && curve.scalar_mul(x, curve.gen) == q {
                        return SolveOutcome {
                            x,
                            verified: true,
                            ops: c,
                            wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                            peak_table_entries: self.table.len(),
                            beam_hit: false,
                            beam_queries: 0,
                        };
                    }
                }
            }
            i_base += RHO_BATCH_W as u64;
        }

        SolveOutcome {
            x: 0,
            verified: false,
            ops: c,
            wall_ms: t0.elapsed().as_secs_f64() * 1e3,
            peak_table_entries: self.table.len(),
            beam_hit: false,
            beam_queries: 0,
        }
    }
}

/// Matched-memory (2,048-entry) Bernstein-Lange distinguished-point precomputed table.
pub struct BernsteinLangeTable {
    pub dp_mask: u64,
    pub max_chain_len: usize,
    pub step_s: [u64; RHO_STEPS],
    pub step_pt: [Point; RHO_STEPS],
    pub table: HashMap<u64, (u64, u64)>, // x_dp -> (scalar_dp, y_dp)
    pub precomp_ops: OpCounter,
    pub precomp_wall_ms: f64,
}

impl BernsteinLangeTable {
    pub fn build(curve: &Curve, target_entries: usize, dp_len: u64, seed: u64) -> Self {
        let t0 = Instant::now();
        let mut c = OpCounter::default();
        let mut rng = Rng::new(seed);
        let n = curve.order;
        let dp_mask = dp_len.saturating_sub(1);
        let max_chain_len = ((dp_len as usize) * 8).max(16);

        let mut step_s = [0u64; RHO_STEPS];
        let mut step_pt = [Point::Inf; RHO_STEPS];
        for j in 0..RHO_STEPS {
            let s = 1 + rng.gen_range(n - 1);
            step_s[j] = s;
            step_pt[j] = curve.scalar_mul_counted(s, curve.gen, &mut c);
        }

        let mut table: HashMap<u64, (u64, u64)> = HashMap::with_capacity(target_entries + 64);

        // Run W=16 lanes concurrently to collect `target_entries` distinguished-point chains
        // with strictly bounded total rounds.
        let mut lane_s = [0u64; RHO_BATCH_W];
        let mut lane_pt = [Point::Inf; RHO_BATCH_W];
        let mut lane_len = [0usize; RHO_BATCH_W];
        let mut chains_done = 0usize;

        for w in 0..RHO_BATCH_W {
            let s0 = 1 + rng.gen_range(n - 1);
            lane_s[w] = s0;
            lane_pt[w] = curve.scalar_mul_counted(s0, curve.gen, &mut c);
            lane_len[w] = 0;
        }

        let max_rounds = (target_entries * (dp_len as usize) * 2) / RHO_BATCH_W + 64;
        let mut pairs = [(Point::Inf, Point::Inf); RHO_BATCH_W];
        let mut next_pt = [Point::Inf; RHO_BATCH_W];

        for _ in 0..max_rounds {
            if chains_done >= target_entries {
                break;
            }
            for w in 0..RHO_BATCH_W {
                let mut reseed = false;
                if let Point::Affine(x, y) = lane_pt[w] {
                    if (x & dp_mask) == 0 {
                        table.entry(x).or_insert((lane_s[w], y));
                        chains_done += 1;
                        reseed = true;
                    } else if lane_len[w] >= max_chain_len {
                        chains_done += 1;
                        reseed = true;
                    }
                } else {
                    reseed = true;
                }
                if reseed {
                    // Restart from a cheap random shift of an existing step point to keep precomp fast & O(1)
                    let j = (rng.next_u64() as usize) % RHO_STEPS;
                    let k = (rng.next_u64() as usize) % RHO_STEPS;
                    lane_s[w] = fp_add(step_s[j], step_s[k], n);
                    pairs[w] = (step_pt[j], step_pt[k]);
                    lane_len[w] = 0;
                } else {
                    let Point::Affine(x, _) = lane_pt[w] else { unreachable!() };
                    let idx = (x as usize) % RHO_STEPS;
                    pairs[w] = (lane_pt[w], step_pt[idx]);
                    lane_s[w] = fp_add(lane_s[w], step_s[idx], n);
                    lane_len[w] += 1;
                }
            }
            curve.batch_add_counted(&pairs, &mut next_pt, &mut c);
            lane_pt = next_pt;
        }

        Self {
            dp_mask,
            max_chain_len,
            step_s,
            step_pt,
            table,
            precomp_ops: c,
            precomp_wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        }
    }

    pub fn solve_online(&self, curve: &Curve, q: Point, fallback_seed: u64) -> SolveOutcome {
        let t0 = Instant::now();
        let mut c = OpCounter::default();
        let n = curve.order;

        // Run W=16 parallel online walks from Q + [r_w]P into the precomputed DP table.
        let mut lane_r = [0u64; RHO_BATCH_W];
        let mut lane_pt = [Point::Inf; RHO_BATCH_W];
        let mut lane_len = [0usize; RHO_BATCH_W];
        let mut rng = Rng::new(fallback_seed ^ 0xA5A5_5A5A_1234_5678);

        let mut init_pairs = [(Point::Inf, Point::Inf); RHO_BATCH_W];
        for w in 0..RHO_BATCH_W {
            let j = w % RHO_STEPS;
            lane_r[w] = self.step_s[j];
            init_pairs[w] = (q, self.step_pt[j]);
        }
        curve.batch_add_counted(&init_pairs, &mut lane_pt, &mut c);

        let max_online_rounds = (self.max_chain_len * 8).max(64);
        let mut pairs = [(Point::Inf, Point::Inf); RHO_BATCH_W];
        let mut next_pt = [Point::Inf; RHO_BATCH_W];

        for _ in 0..max_online_rounds {
            for w in 0..RHO_BATCH_W {
                let mut restart = false;
                if let Point::Affine(x, y) = lane_pt[w] {
                    if (x & self.dp_mask) == 0 {
                        if let Some(&(s_dp, y_dp)) = self.table.get(&x) {
                            let cand = if y == y_dp {
                                fp_sub(s_dp, lane_r[w], n)
                            } else {
                                fp_sub(fp_sub(0, s_dp, n), lane_r[w], n)
                            };
                            if curve.scalar_mul(cand, curve.gen) == q {
                                return SolveOutcome {
                                    x: cand,
                                    verified: true,
                                    ops: c,
                                    wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                                    peak_table_entries: self.table.len(),
                                    beam_hit: false,
                                    beam_queries: 0,
                                };
                            }
                        }
                        restart = true;
                    } else if lane_len[w] >= self.max_chain_len {
                        restart = true;
                    }
                } else {
                    restart = true;
                }
                if restart {
                    let j = (rng.next_u64() as usize) % RHO_STEPS;
                    lane_r[w] = self.step_s[j];
                    pairs[w] = (q, self.step_pt[j]);
                    lane_len[w] = 0;
                } else {
                    let Point::Affine(x, _) = lane_pt[w] else { unreachable!() };
                    let idx = (x as usize) % RHO_STEPS;
                    pairs[w] = (lane_pt[w], self.step_pt[idx]);
                    lane_r[w] = fp_add(lane_r[w], self.step_s[idx], n);
                    lane_len[w] += 1;
                }
            }
            curve.batch_add_counted(&pairs, &mut next_pt, &mut c);
            lane_pt = next_pt;
        }

        // Honest W=16 Pollard rho fallback on rare table miss (all ops charged).
        let fb = solve_cyclefree_pollard_rho(curve, q, fallback_seed);
        c.add_assign(&fb.ops);
        SolveOutcome {
            x: fb.x,
            verified: fb.verified,
            ops: c,
            wall_ms: t0.elapsed().as_secs_f64() * 1e3,
            peak_table_entries: self.table.len().max(fb.peak_table_entries),
            beam_hit: false,
            beam_queries: 0,
        }
    }
}

/// EXP-ECDLP-9f7772 trained candidate: x_mod_7 / exact / beam 8 / 4 views / 2,048 training samples.
pub struct Exp9f7772Model {
    pub log_prob: [[[f64; 2]; 7]; 4], // [view][x mod 7][bit in {0, 1}]
    pub inv2: u64,
    pub neg_p: Point,
    pub train_ops: OpCounter,
    pub train_wall_ms: f64,
    pub train_samples: usize,
}

impl Exp9f7772Model {
    /// Compute the 4 public views {x(R) mod 7, x(2R) mod 7, x(R+P) mod 7, x(R-P) mod 7}.
    fn four_views(curve: &Curve, r: Point, neg_p: Point, c: &mut OpCounter) -> [usize; 4] {
        let r2 = curve.add_counted(r, r, c);
        let rp = curve.add_counted(r, curve.gen, c);
        let rm = curve.add_counted(r, neg_p, c);
        let mod7 = |pt: Point| -> usize {
            match pt {
                Point::Affine(x, _) => (x % 7) as usize,
                Point::Inf => 0,
            }
        };
        [mod7(r), mod7(r2), mod7(rp), mod7(rm)]
    }

    pub fn train(curve: &Curve, n_samples: usize, seed: u64) -> Self {
        let t0 = Instant::now();
        let mut c = OpCounter::default();
        let mut rng = Rng::new(seed);
        let n = curve.order;
        let inv2 = n.div_ceil(2);
        let neg_p = curve.neg(curve.gen);

        // Laplace-smoothed empirical counts for (view, x mod 7, LSB(k) in {0, 1})
        let mut counts = [[[1.0f64; 2]; 7]; 4];
        for _ in 0..n_samples {
            let k = 1 + rng.gen_range(n - 1);
            let pt = curve.scalar_mul_counted(k, curve.gen, &mut c);
            let views = Self::four_views(curve, pt, neg_p, &mut c);
            let bit = (k & 1) as usize;
            for v in 0..4 {
                counts[v][views[v]][bit] += 1.0;
            }
        }

        let mut log_prob = [[[0.0f64; 2]; 7]; 4];
        for v in 0..4 {
            for r7 in 0..7 {
                let tot = counts[v][r7][0] + counts[v][r7][1];
                log_prob[v][r7][0] = (counts[v][r7][0] / tot).ln();
                log_prob[v][r7][1] = (counts[v][r7][1] / tot).ln();
            }
        }

        Self {
            log_prob,
            inv2,
            neg_p,
            train_ops: c,
            train_wall_ms: t0.elapsed().as_secs_f64() * 1e3,
            train_samples: n_samples,
        }
    }

    /// Run beam=8 halving prefix search with honest W=16 Pollard rho fallback on miss.
    pub fn solve_hybrid(
        &self,
        curve: &Curve,
        q: Point,
        beam_width: usize,
        fallback_seed: u64,
    ) -> SolveOutcome {
        let t0 = Instant::now();
        let mut beam_ops = OpCounter::default();
        let mut queries = 0u64;

        // Beam state: (current residual R_t, accumulated prefix scalar k_lo, log-score)
        // Invariant: Q == [k_lo + 2^t * d_t]P where R_t == [d_t]P.
        // At depth t: try bit b in {0, 1}: R_{t+1} = [inv2](R_t - b*P), k_lo' = k_lo + (b << t).
        // If R_{t+1} == Inf, then d_{t+1} = 0 => exact candidate k_lo' (verified against Q)!
        let mut beam: Vec<(Point, u64, f64)> = vec![(q, 0u64, 0.0f64)];
        let depth = curve.bits as usize;

        for t in 0..depth {
            let mut next_beam: Vec<(Point, u64, f64)> = Vec::with_capacity(beam.len() * 2);
            for &(r_pt, k_lo, score) in &beam {
                let views = Self::four_views(curve, r_pt, self.neg_p, &mut beam_ops);
                let mut s0 = score;
                let mut s1 = score;
                for (v, &vw) in views.iter().enumerate() {
                    s0 += self.log_prob[v][vw][0];
                    s1 += self.log_prob[v][vw][1];
                }

                // Branch b = 0: R' = [inv2] R
                let r_next0 = curve.scalar_mul_counted(self.inv2, r_pt, &mut beam_ops);
                let k0 = k_lo;
                queries += 1;
                if r_next0 == Point::Inf && k0 < curve.order && curve.scalar_mul(k0, curve.gen) == q {
                    return SolveOutcome {
                        x: k0,
                        verified: true,
                        ops: beam_ops,
                        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                        peak_table_entries: self.train_samples,
                        beam_hit: true,
                        beam_queries: queries,
                    };
                }
                next_beam.push((r_next0, k0, s0));

                // Branch b = 1: R' = [inv2](R - P)
                let r_minus_p = curve.add_counted(r_pt, self.neg_p, &mut beam_ops);
                let r_next1 = curve.scalar_mul_counted(self.inv2, r_minus_p, &mut beam_ops);
                let k1 = k_lo | (1u64 << t);
                queries += 1;
                if r_next1 == Point::Inf && k1 < curve.order && curve.scalar_mul(k1, curve.gen) == q {
                    return SolveOutcome {
                        x: k1,
                        verified: true,
                        ops: beam_ops,
                        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                        peak_table_entries: self.train_samples,
                        beam_hit: true,
                        beam_queries: queries,
                    };
                }
                next_beam.push((r_next1, k1, s1));
            }
            next_beam.sort_by(|a, b| b.2.total_cmp(&a.2));
            next_beam.truncate(beam_width);
            beam = next_beam;
        }

        // Check final beam candidates explicitly
        for &(_, k_cand, _) in &beam {
            queries += 1;
            if k_cand < curve.order {
                let pt = curve.scalar_mul_counted(k_cand, curve.gen, &mut beam_ops);
                if pt == q {
                    return SolveOutcome {
                        x: k_cand,
                        verified: true,
                        ops: beam_ops,
                        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                        peak_table_entries: self.train_samples,
                        beam_hit: true,
                        beam_queries: queries,
                    };
                }
            }
        }

        // Beam search missed -> honest cold W=16 Pollard rho fallback (same seed, zero shared state)
        let fb = solve_cyclefree_pollard_rho(curve, q, fallback_seed);
        let mut total_ops = beam_ops;
        total_ops.add_assign(&fb.ops);
        SolveOutcome {
            x: fb.x,
            verified: fb.verified,
            ops: total_ops,
            wall_ms: t0.elapsed().as_secs_f64() * 1e3,
            peak_table_entries: self.train_samples.max(fb.peak_table_entries),
            beam_hit: false,
            beam_queries: queries,
        }
    }
}
