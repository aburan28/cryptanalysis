//! Zero-dependency Distinguished-Point ECDLP solvers:
//! 1. Standard 2-Kangaroo (1 tame + 1 wild, ~2.00 sqrt(W))
//! 2. Gaudry-Schost 4-Kangaroo (2 tame + 2 wild on unfolded E(F_p), ~1.66..1.80 sqrt(W))
//! 3. Galbraith-Pollard-Ruprai (GPR) <-1>-Equivalence Kangaroo (on E/<-1>, ~1.36..1.50 sqrt(W))
//! 4. Matched W = 16 Teske <-1>-Negation Pollard Rho (~0.89..0.98 sqrt(N))
//! 5. Split M-Bucket Kangaroo Sweep (Panel 3A & Panel 4)

use crate::ec::{mix64, mod_inv, Curve, Point, SplitMix64};
use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct SolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub group_ops: u64,
}

#[derive(Clone, Debug)]
pub struct SplitSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub total_ops: u64,
    pub buckets_visited: u64,
}

/// Normalize signed integer modulo `n` into `0..n`.
#[inline]
fn norm_mod(x: i128, n: u64) -> u64 {
    let ni = n as i128;
    (((x % ni) + ni) % ni) as u64
}

/// Compute `dp_mask = (1 << dp_bits) - 1` so average DP tail `L = 1/theta ~ sqrt(W)/32`
/// (never exceeding 1/16 of sqrt(W) so DP tail overhead stays tiny).
fn dp_mask_for_width(w: u64, divisor: f64, min_bits: u32, max_bits: u32) -> u64 {
    let target_l = ((w as f64).sqrt() / divisor).max(1.0);
    let bits = (target_l.log2().floor() as i32)
        .clamp(min_bits as i32, max_bits as i32) as u32;
    (1u64 << bits) - 1
}

/// Build a coprime (`gcd = 1`) positive jump table of length 32 with mean `~ target_mean`.
fn build_2k_jumps(curve: &Curve, target_mean: f64, seed: u64) -> (Vec<u64>, Vec<Point>) {
    let r = 32usize;
    let mut rng = SplitMix64::new(seed ^ 0xA5A5_1111_2222_3333);
    let hi = ((2.0 * target_mean).round() as u64).max(4);
    let mut raw = Vec::with_capacity(r);
    for _ in 0..r {
        raw.push(1 + rng.next_range(hi));
    }
    raw[0] = 1; // Guarantees gcd(jumps) == 1
    let cur_mean = (raw.iter().sum::<u64>() as f64) / (r as f64);
    let mut jumps = Vec::with_capacity(r);
    for &v in &raw {
        let scaled = ((v as f64) * target_mean / cur_mean).round().max(1.0) as u64;
        jumps.push(scaled);
    }
    jumps[0] = 1;
    let pts = jumps.iter().map(|&j| curve.mul(j, curve.g)).collect();
    (jumps, pts)
}

/// Build 64 positive jumps for Gaudry-Schost / GPR short walks so that:
/// - for large `W`, `r = 64` distinct values suppress 2-cycles to prob `1/128`,
/// - for small `W` (e.g. short-interval `W = sqrt(N)` at 12b..16b), walk drift stays
///   strictly inside `W / 16` so walks remain localized in their target strips.
fn build_short_walk_jumps(
    curve: &Curve,
    w: u64,
    avg_walk_len: u64,
    seed: u64,
) -> (Vec<u64>, Vec<Point>) {
    let r = 64usize;
    let mut rng = SplitMix64::new(seed ^ 0xC3C3_4444_5555_6666);
    let max_drift = (w / 16).max(2);
    let max_j = ((2 * max_drift) / avg_walk_len.max(1)).clamp(2, 1024);
    let mut jumps = Vec::with_capacity(r);
    if max_j >= r as u64 {
        let mut used = std::collections::HashSet::with_capacity(r * 2);
        jumps.push(1);
        used.insert(1);
        while jumps.len() < r {
            let v = 1 + rng.next_range(max_j);
            if used.insert(v) {
                jumps.push(v);
            }
        }
    } else {
        for i in 0..r {
            jumps.push(1 + ((i as u64 * 3 + 1) % max_j));
        }
        jumps[0] = 1;
    }
    let pts = jumps.iter().map(|&j| curve.mul(j, curve.g)).collect();
    (jumps, pts)
}

/// Standard 2-Kangaroo (1 tame + 1 wild) on `[a_lo, a_lo + w]` with an optional `op_budget`.
/// Returns `(Option<SolveResult>, ops_spent)`.
pub fn solve_standard_2_kangaroo_budgeted(
    curve: &Curve,
    q: Point,
    a_lo: u64,
    w: u64,
    seed: u64,
    op_budget: Option<u64>,
) -> (Option<SolveResult>, u64) {
    if w <= 8 {
        // Direct tiny-interval fallback (exact verification, counted in ops)
        let mut cur = curve.mul(a_lo % curve.n, curve.g);
        let mut ops = 0u64;
        for off in 0..=w {
            if cur == q {
                let k_rec = (a_lo + off) % curve.n;
                return (
                    Some(SolveResult {
                        k_rec,
                        verified: curve.mul(k_rec, curve.g) == q,
                        group_ops: ops.max(1),
                    }),
                    ops.max(1),
                );
            }
            cur = curve.add(cur, curve.g);
            ops += 1;
        }
        return (None, ops);
    }

    let c = a_lo + (w / 2);
    let c_pt = curve.mul(c % curve.n, curve.g);
    let qp = curve.add(q, curve.neg(c_pt));
    let sq = (w as f64).sqrt();
    let mean_jump = (0.50 * sq).max(1.0);
    let (jumps, jpts) = build_2k_jumps(curve, mean_jump, seed);
    let dp_mask = dp_mask_for_width(w, 32.0, 1, 8);
    let cap = ((12.0 * sq) as u64).max(256);

    let mut pt = curve.g;
    let mut dt: i128 = 1;
    let mut pw = qp;
    let mut dw: i128 = 0;
    let mut dps: HashMap<Point, (u8, i128)> = HashMap::new();
    let mut ops = 0u64;
    let mut steps_w = 0u64;
    let mut rng = SplitMix64::new(seed ^ 0x1234_5678_9ABC_DEF0);

    loop {
        if let Some(lim) = op_budget {
            if ops >= lim {
                return (None, ops);
            }
        }

        // Tame step
        let xt = match pt {
            Point::Infinity => 0,
            Point::Affine(x, _) => x,
        };
        let it = (mix64(xt, seed) & 31) as usize;
        pt = curve.add(pt, jpts[it]);
        dt += jumps[it] as i128;
        ops += 1;
        if let Point::Affine(x, _) = pt {
            if (mix64(x, seed.wrapping_add(1)) & dp_mask) == 0 {
                if let Some(&(kind, od)) = dps.get(&pt) {
                    if kind == 1 {
                        let k_rec = norm_mod((c as i128) + dt - od, curve.n);
                        if curve.mul(k_rec, curve.g) == q {
                            return (
                                Some(SolveResult {
                                    k_rec,
                                    verified: true,
                                    group_ops: ops,
                                }),
                                ops,
                            );
                        }
                    }
                }
                dps.insert(pt, (0, dt));
            }
        }

        if let Some(lim) = op_budget {
            if ops >= lim {
                return (None, ops);
            }
        }

        // Wild step
        let xw = match pw {
            Point::Infinity => 0,
            Point::Affine(x, _) => x,
        };
        let iw = (mix64(xw, seed) & 31) as usize;
        pw = curve.add(pw, jpts[iw]);
        dw += jumps[iw] as i128;
        ops += 1;
        steps_w += 1;
        if let Point::Affine(x, _) = pw {
            if (mix64(x, seed.wrapping_add(1)) & dp_mask) == 0 {
                if let Some(&(kind, od)) = dps.get(&pw) {
                    if kind == 0 {
                        let k_rec = norm_mod((c as i128) + od - dw, curve.n);
                        if curve.mul(k_rec, curve.g) == q {
                            return (
                                Some(SolveResult {
                                    k_rec,
                                    verified: true,
                                    group_ops: ops,
                                }),
                                ops,
                            );
                        }
                    }
                }
                dps.insert(pw, (1, dw));
            }
        }

        if steps_w >= cap {
            // Rare cycle or long tail: cleanly re-seed wild offset
            let r_off = 1 + rng.next_range((w / 4).max(2));
            pw = curve.add(qp, curve.mul(r_off, curve.g));
            dw = r_off as i128;
            steps_w = 0;
            // Also nudge tame to break any tame cycle
            let rt = 1 + rng.next_range((w / 4).max(2));
            pt = curve.mul(rt, curve.g);
            dt = rt as i128;
        }
    }
}

/// Unbudgeted Standard 2-Kangaroo on `[a_lo, a_lo + w]`.
pub fn solve_standard_2_kangaroo(
    curve: &Curve,
    q: Point,
    a_lo: u64,
    w: u64,
    seed: u64,
) -> SolveResult {
    let (res, _) = solve_standard_2_kangaroo_budgeted(curve, q, a_lo, w, seed, None);
    res.expect("unbudgeted 2-kangaroo always terminates")
}

/// 1-add modular Weyl cursor inside `[lo, hi]` (`span = hi - lo + 1`).
/// Uses precomputed `step_pt = [step]G` and `wrap_step_pt = [step - span]G` so
/// EVERY advance costs EXACTLY 1 EC addition and visits `[lo, hi]` with golden-ratio
/// low-discrepancy equidistribution (zero oscillation, zero wrap-add penalty).
struct WeylCursor {
    lo: i128,
    hi: i128,
    span: i128,
    off: i128,
    pt: Point,
    step: i128,
    step_pt: Point,
    wrap_step_pt: Point,
}

fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

impl WeylCursor {
    fn new(curve: &Curve, base_pt: Point, lo: i128, hi: i128, start_off: i128, step: i128) -> Self {
        let span = (hi - lo + 1).max(2);
        let mut step = step.clamp(1, span - 1);
        while gcd_i128(step, span) != 1 {
            step += 1;
            if step >= span {
                step = 1;
            }
        }
        let step_pt = curve.mul_signed(step, curve.g);
        let wrap_step_pt = curve.mul_signed(step - span, curve.g);
        let pt = if start_off == 0 {
            base_pt
        } else {
            curve.add(base_pt, curve.mul_signed(start_off, curve.g))
        };
        Self {
            lo,
            hi,
            span,
            off: start_off,
            pt,
            step,
            step_pt,
            wrap_step_pt,
        }
    }

    #[inline]
    fn advance(&mut self, curve: &Curve) -> (Point, i128) {
        if self.off + self.step <= self.hi {
            self.off += self.step;
            self.pt = curve.add(self.pt, self.step_pt);
        } else {
            self.off += self.step - self.span;
            if self.off < self.lo {
                self.off = self.lo;
            }
            self.pt = curve.add(self.pt, self.wrap_step_pt);
        }
        (self.pt, self.off)
    }
}

/// Gaudry-Schost 4-Kangaroo (2 tame + 2 wild on unfolded `E(F_p)`, centered on `[-W/2, W/2]`).
/// Tame walks start in `[-W/4, W/4]` (45%), Wild+ in `Q' + [-W/2, W/2]` (27.5%),
/// Wild- in `-Q' + [-W/2, W/2]` (27.5%), using 1-add triangle-wave Weyl cursors.
pub fn solve_gaudry_schost_4_kangaroo(
    curve: &Curve,
    q: Point,
    a_lo: u64,
    w: u64,
    seed: u64,
) -> SolveResult {
    if w <= 32 {
        return solve_standard_2_kangaroo(curve, q, a_lo, w, seed);
    }

    let c = a_lo + (w / 2);
    let c_pt = curve.mul(c % curve.n, curve.g);
    let qp = curve.add(q, curve.neg(c_pt));
    let neg_qp = curve.neg(qp);

    // For small short-interval widths W < 1024 (e.g. W = sqrt(N) at 12b..20b),
    // direct Weyl-point birthday sampling (dp_mask = 0, 1 EC add/sample) avoids
    // short-walk DP-tail & small-jump-table cycle distortion while preserving exact
    // Gaudry-Schost T / W+ / W- collision accounting.
    let direct_mode = w < 1024;
    let dp_mask = if direct_mode {
        0
    } else {
        dp_mask_for_width(w, 12.0, 3, 5)
    };
    let avg_l = dp_mask + 1;
    let max_walk = (avg_l * 6).max(16);
    let (jumps, jpts) = if direct_mode {
        (Vec::new(), Vec::new())
    } else {
        build_short_walk_jumps(curve, w, avg_l, seed)
    };

    let a_rad = (w / 4).max(4) as i128;
    let b_rad = (w / 2).max(8) as i128;

    let step_t = (((0.618_033_988_7 * (2 * a_rad) as f64).round() as i128) | 1).clamp(1, (2 * a_rad - 1).max(1));
    let step_w = (((0.618_033_988_7 * (2 * b_rad) as f64).round() as i128) | 1).clamp(1, (2 * b_rad - 1).max(1));

    let mut cur_t = WeylCursor::new(curve, Point::Infinity, -a_rad, a_rad, 0, step_t);
    let mut cur_wp = WeylCursor::new(curve, qp, -b_rad, b_rad, 0, step_w);
    let mut cur_wm = WeylCursor::new(curve, neg_qp, -b_rad, b_rad, 0, step_w);

    let inv2 = curve.n.div_ceil(2);
    let mut dps: HashMap<Point, (u8, i128)> = HashMap::new();
    let mut ops = 0u64;
    let mut turn = 0u64;
    let mut walk_seed = seed;
    let mut rng = SplitMix64::new(seed ^ 0xDEAD_BEEF_1020_3040);
    let reseed_ops = ((20.0 * (w as f64).sqrt()) as u64).max(512);
    let mut next_reseed = reseed_ops;

    loop {
        // Interleaved alternation (T, W+, T, W-) so short intervals never waste 9 tame walks upfront!
        let m4 = turn & 3;
        turn += 1;
        let (mut p_cur, kind, mut dist) = if m4 == 0 || m4 == 2 {
            let (pt, off) = cur_t.advance(curve);
            ops += 1;
            (pt, 0u8, off)
        } else if m4 == 1 {
            let (pt, off) = cur_wp.advance(curve);
            ops += 1;
            (pt, 1u8, off)
        } else {
            let (pt, off) = cur_wm.advance(curve);
            ops += 1;
            (pt, 2u8, off)
        };

        if direct_mode {
            if let Point::Affine(_, _) = p_cur {
                if let Some(&(okind, odist)) = dps.get(&p_cur) {
                    if okind != kind {
                        let k_off_mod = match (kind, okind) {
                            (0, 1) => norm_mod(dist - odist, curve.n),
                            (1, 0) => norm_mod(odist - dist, curve.n),
                            (0, 2) => norm_mod(odist - dist, curve.n),
                            (2, 0) => norm_mod(dist - odist, curve.n),
                            (1, 2) => {
                                let diff = norm_mod(odist - dist, curve.n);
                                (((diff as u128) * (inv2 as u128)) % (curve.n as u128)) as u64
                            }
                            (2, 1) => {
                                let diff = norm_mod(dist - odist, curve.n);
                                (((diff as u128) * (inv2 as u128)) % (curve.n as u128)) as u64
                            }
                            _ => 0,
                        };
                        let k_rec = ((c % curve.n) + k_off_mod) % curve.n;
                        if curve.mul(k_rec, curve.g) == q {
                            return SolveResult {
                                k_rec,
                                verified: true,
                                group_ops: ops,
                            };
                        }
                    }
                }
                dps.insert(p_cur, (kind, dist));
            }
        } else {
            for _ in 0..max_walk {
                let x = match p_cur {
                    Point::Infinity => break,
                    Point::Affine(x, _) => x,
                };
                let idx = (mix64(x, walk_seed) & 63) as usize;
                p_cur = curve.add(p_cur, jpts[idx]);
                dist += jumps[idx] as i128;
                ops += 1;

                let nx = match p_cur {
                    Point::Infinity => break,
                    Point::Affine(x, _) => x,
                };
                if (mix64(nx, walk_seed.wrapping_add(1)) & dp_mask) == 0 {
                    if let Some(&(okind, odist)) = dps.get(&p_cur) {
                        if okind != kind {
                            let k_off_mod = match (kind, okind) {
                                (0, 1) => norm_mod(dist - odist, curve.n),
                                (1, 0) => norm_mod(odist - dist, curve.n),
                                (0, 2) => norm_mod(odist - dist, curve.n),
                                (2, 0) => norm_mod(dist - odist, curve.n),
                                (1, 2) => {
                                    let diff = norm_mod(odist - dist, curve.n);
                                    (((diff as u128) * (inv2 as u128)) % (curve.n as u128)) as u64
                                }
                                (2, 1) => {
                                    let diff = norm_mod(dist - odist, curve.n);
                                    (((diff as u128) * (inv2 as u128)) % (curve.n as u128)) as u64
                                }
                                _ => 0,
                            };
                            let k_rec = ((c % curve.n) + k_off_mod) % curve.n;
                            if curve.mul(k_rec, curve.g) == q {
                                return SolveResult {
                                    k_rec,
                                    verified: true,
                                    group_ops: ops,
                                };
                            }
                        }
                    }
                    dps.insert(p_cur, (kind, dist));
                    break;
                }
            }
        }

        if ops >= next_reseed {
            // Safety escape: refresh walk hash seed and cursor positions
            walk_seed = rng.next_u64();
            dps.clear();
            let rt = (rng.next_range((2 * a_rad) as u64) as i128) - a_rad;
            let rw = (rng.next_range((2 * b_rad) as u64) as i128) - b_rad;
            cur_t = WeylCursor::new(curve, Point::Infinity, -a_rad, a_rad, rt, step_t);
            cur_wp = WeylCursor::new(curve, qp, -b_rad, b_rad, rw, step_w);
            cur_wm = WeylCursor::new(curve, neg_qp, -b_rad, b_rad, rw, step_w);
            next_reseed = ops + reseed_ops;
        }
    }
}

/// Galbraith-Pollard-Ruprai (GPR) `<-1>`-Equivalence Kangaroo on `E / <-1>`.
/// Centered on `[-W/2, W/2]`: Tame starts in `[0, W/4]` (45%), Wild starts in `Q' + [-W/2, W/2]` (55%).
/// Canonicalizes `y <= p/2` at every step with memoryless short-walk cycle abort.
pub fn solve_gpr_neg_kangaroo(
    curve: &Curve,
    q: Point,
    a_lo: u64,
    w: u64,
    seed: u64,
) -> SolveResult {
    if w <= 32 {
        return solve_standard_2_kangaroo(curve, q, a_lo, w, seed);
    }

    let c = a_lo + (w / 2);
    let c_pt = curve.mul(c % curve.n, curve.g);
    let qp = curve.add(q, curve.neg(c_pt));

    let direct_mode = w < 1024;
    let dp_mask = if direct_mode {
        0
    } else {
        dp_mask_for_width(w, 12.0, 3, 5)
    };
    let avg_l = dp_mask + 1;
    let max_walk = (avg_l * 6).max(16) as usize;
    let (jumps, jpts) = if direct_mode {
        (Vec::new(), Vec::new())
    } else {
        build_short_walk_jumps(curve, w, avg_l, seed)
    };

    let a_rad = (w / 4).max(4) as i128;
    let b_rad = (w / 2).max(8) as i128;
    let step_t = (((0.618_033_988_7 * a_rad as f64).round() as i128) | 1).clamp(1, (a_rad - 1).max(1));
    let step_w = (((0.618_033_988_7 * (2 * b_rad) as f64).round() as i128) | 1).clamp(1, (2 * b_rad - 1).max(1));

    let mut cur_t = WeylCursor::new(curve, Point::Infinity, 0, a_rad, 0, step_t);
    let mut cur_w = WeylCursor::new(curve, qp, -b_rad, b_rad, 0, step_w);

    let mut dps: HashMap<u64, (i8, i128)> = HashMap::new();
    let mut seen_x: Vec<u64> = Vec::with_capacity(max_walk + 2);
    let mut ops = 0u64;
    let mut turn = 0u64;
    let mut walk_seed = seed;
    let mut rng = SplitMix64::new(seed ^ 0xFEED_FACE_9988_7766);
    let reseed_ops = ((20.0 * (w as f64).sqrt()) as u64).max(512);
    let mut next_reseed = reseed_ops;

    loop {
        // Interleaved 45% tame / 55% wild alternation from turn 0 (zero front-loaded tame bias!)
        let is_tame = ((turn * 9) % 20) < 9;
        turn += 1;
        let (mut p_cur, mut sgn, mut dist) = if is_tame {
            let (pt, off) = cur_t.advance(curve);
            ops += 1;
            (pt, 0i8, off)
        } else {
            let (pt, off) = cur_w.advance(curve);
            ops += 1;
            (pt, 1i8, off)
        };

        if direct_mode {
            let (p_dp, dp_flip) = curve.canonicalize(p_cur);
            if let Point::Affine(cx, _) = p_dp {
                let (csgn, cd) = if dp_flip { (-sgn, -dist) } else { (sgn, dist) };
                if let Some(&(osgn, od)) = dps.get(&cx) {
                    let dsgn = (csgn - osgn) as i128;
                    if dsgn != 0 {
                        let num = norm_mod(od - cd, curve.n);
                        let den = norm_mod(dsgn, curve.n);
                        if let Some(inv_den) = mod_inv(den, curve.n) {
                            let k_off =
                                (((num as u128) * (inv_den as u128)) % (curve.n as u128)) as u64;
                            let k_rec = ((c % curve.n) + k_off) % curve.n;
                            if curve.mul(k_rec, curve.g) == q {
                                return SolveResult {
                                    k_rec,
                                    verified: true,
                                    group_ops: ops,
                                };
                            }
                        }
                    }
                }
                dps.insert(cx, (csgn, cd));
            }
        } else {
            seen_x.clear();
            for _ in 0..max_walk {
                let (pc, flipped) = curve.canonicalize(p_cur);
                if flipped {
                    sgn = -sgn;
                    dist = -dist;
                }
                let x = match pc {
                    Point::Infinity => break,
                    Point::Affine(x, _) => x,
                };
                if seen_x.contains(&x) {
                    // Memoryless abort on short 2/4/6-cycle (preserves merging for all non-cyclic trails!)
                    break;
                }
                seen_x.push(x);

                let idx = (mix64(x, walk_seed) & 63) as usize;
                p_cur = curve.add(pc, jpts[idx]);
                dist += jumps[idx] as i128;
                ops += 1;

                let (p_dp, dp_flip) = curve.canonicalize(p_cur);
                let cx = match p_dp {
                    Point::Infinity => break,
                    Point::Affine(x, _) => x,
                };
                if (mix64(cx, walk_seed.wrapping_add(1)) & dp_mask) == 0 {
                    let (csgn, cd) = if dp_flip { (-sgn, -dist) } else { (sgn, dist) };
                    if let Some(&(osgn, od)) = dps.get(&cx) {
                        let dsgn = (csgn - osgn) as i128;
                        if dsgn != 0 {
                            let num = norm_mod(od - cd, curve.n);
                            let den = norm_mod(dsgn, curve.n);
                            if let Some(inv_den) = mod_inv(den, curve.n) {
                                let k_off =
                                    (((num as u128) * (inv_den as u128)) % (curve.n as u128)) as u64;
                                let k_rec = ((c % curve.n) + k_off) % curve.n;
                                if curve.mul(k_rec, curve.g) == q {
                                    return SolveResult {
                                        k_rec,
                                        verified: true,
                                        group_ops: ops,
                                    };
                                }
                            }
                        }
                    }
                    dps.insert(cx, (csgn, cd));
                    break;
                }
            }
        }

        if ops >= next_reseed {
            walk_seed = rng.next_u64();
            dps.clear();
            let rt = rng.next_range(a_rad as u64) as i128;
            let rw = (rng.next_range((2 * b_rad) as u64) as i128) - b_rad;
            cur_t = WeylCursor::new(curve, Point::Infinity, 0, a_rad, rt, step_t);
            cur_w = WeylCursor::new(curve, qp, -b_rad, b_rad, rw, step_w);
            next_reseed = ops + reseed_ops;
        }
    }
}

/// Matched `W = 16` (`r = 16` Teske adding table) `<-1>`-Negation Pollard Rho with DP detection
/// and memoryless 2-cycle/self-collision restart.
pub fn solve_pollard_rho_w16_neg(curve: &Curve, q: Point, seed: u64) -> SolveResult {
    let mut rng = SplitMix64::new(seed ^ 0x55AA_33CC_7788_1122);
    let r = 16usize;
    let mut step_ab = Vec::with_capacity(r);
    let mut step_pts = Vec::with_capacity(r);
    for _ in 0..r {
        let sa = 1 + rng.next_range(curve.n - 1);
        let sb = 1 + rng.next_range(curve.n - 1);
        let pt = curve.add(curve.mul(sa, curve.g), curve.mul(sb, q));
        step_ab.push((sa, sb));
        step_pts.push(pt);
    }

    // Keep average DP trail length L <= 8 (dp_bits in 1..=3) with deterministic
    // 2-cycle escape so 2-cycle overhead stays flat across 12b..22b.
    let dp_mask = dp_mask_for_width(curve.n, 128.0, 1, 3);
    let max_run = ((dp_mask + 1) * 16).max(64);
    let mut dps: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut ops = 0u64;

    let mut ca = 1 + rng.next_range(curve.n - 1);
    let mut cb = 1 + rng.next_range(curve.n - 1);
    let mut pt = curve.add(curve.mul(ca, curve.g), curve.mul(cb, q));
    let mut prev_x: Option<u64> = None;
    let mut steps_since_dp = 0u64;

    loop {
        if pt == Point::Infinity || steps_since_dp > max_run {
            ca = 1 + rng.next_range(curve.n - 1);
            cb = 1 + rng.next_range(curve.n - 1);
            pt = curve.add(curve.mul(ca, curve.g), curve.mul(cb, q));
            prev_x = None;
            steps_since_dp = 0;
            continue;
        }
        let (pc, flipped) = curve.canonicalize(pt);
        if flipped {
            ca = if ca == 0 { 0 } else { curve.n - ca };
            cb = if cb == 0 { 0 } else { curve.n - cb };
        }
        let x = match pc {
            Point::Infinity => continue,
            Point::Affine(x, _) => x,
        };
        let mut idx = (mix64(x, seed) & 15) as usize;
        let mut next_pt = curve.add(pc, step_pts[idx]);
        ops += 1;
        steps_since_dp += 1;

        let mut next_x_opt = match next_pt {
            Point::Infinity => None,
            Point::Affine(nx, _) => Some(nx),
        };
        if prev_x.is_some() && next_x_opt == prev_x {
            // Deterministic 2-cycle escape: switch to alternate branch (idx + 1) mod 16
            idx = (idx + 1) & 15;
            next_pt = curve.add(pc, step_pts[idx]);
            ops += 1;
            steps_since_dp += 1;
            next_x_opt = match next_pt {
                Point::Infinity => None,
                Point::Affine(nx, _) => Some(nx),
            };
        }

        pt = next_pt;
        ca = (ca + step_ab[idx].0) % curve.n;
        cb = (cb + step_ab[idx].1) % curve.n;
        prev_x = Some(x);

        let (p_dp, dp_flip) = curve.canonicalize(pt);
        let cx = match (p_dp, next_x_opt) {
            (Point::Affine(cx, _), Some(_)) => cx,
            _ => {
                pt = Point::Infinity;
                continue;
            }
        };

        if (mix64(cx, seed.wrapping_add(1)) & dp_mask) == 0 {
            let (cca, ccb) = if dp_flip {
                (
                    if ca == 0 { 0 } else { curve.n - ca },
                    if cb == 0 { 0 } else { curve.n - cb },
                )
            } else {
                (ca, cb)
            };
            if let Some(&(oa, ob)) = dps.get(&cx) {
                let db = if ccb >= ob {
                    ccb - ob
                } else {
                    curve.n - (ob - ccb)
                };
                if db != 0 {
                    let da = if oa >= cca {
                        oa - cca
                    } else {
                        curve.n - (cca - oa)
                    };
                    if let Some(inv_db) = mod_inv(db, curve.n) {
                        let k_rec = (((da as u128) * (inv_db as u128)) % (curve.n as u128)) as u64;
                        if curve.mul(k_rec, curve.g) == q {
                            return SolveResult {
                                k_rec,
                                verified: true,
                                group_ops: ops,
                            };
                        }
                    }
                }
                // Degenerate/self collision: restart walk!
                pt = Point::Infinity;
                continue;
            }
            dps.insert(cx, (cca, ccb));
            steps_since_dp = 0;
        }
    }
}

/// Partition `[0, N)` into `m_buckets` disjoint contiguous sub-intervals and sweep
/// Standard 2-Kangaroo across buckets until exact `[k_rec]G == Q` recovery.
pub fn solve_split_m_bucket_kangaroo(
    curve: &Curve,
    q: Point,
    m_buckets: u64,
    budget_mult: f64,
    seed: u64,
) -> SplitSolveResult {
    if m_buckets <= 1 {
        let r = solve_standard_2_kangaroo(curve, q, 0, curve.n, seed);
        return SplitSolveResult {
            k_rec: r.k_rec,
            verified: r.verified,
            total_ops: r.group_ops,
            buckets_visited: 1,
        };
    }

    let mut total_ops = 0u64;
    let mut buckets_visited = 0u64;
    let mut pass = 0u64;
    let mut mult = budget_mult;

    loop {
        pass += 1;
        for bi in 0..m_buckets {
            let a_lo = ((bi as u128) * (curve.n as u128) / (m_buckets as u128)) as u64;
            let a_hi = (((bi + 1) as u128) * (curve.n as u128) / (m_buckets as u128)) as u64;
            let w_i = a_hi.saturating_sub(a_lo).max(1);
            let budget = ((mult * (w_i as f64).sqrt()).ceil() as u64).max(16);
            let b_seed = seed
                .wrapping_add(bi.wrapping_mul(0x9E37_79B9))
                .wrapping_add(pass.wrapping_mul(0xBF58_476D));
            let (res_opt, spent) =
                solve_standard_2_kangaroo_budgeted(curve, q, a_lo, w_i, b_seed, Some(budget));
            total_ops += spent;
            buckets_visited += 1;
            if let Some(res) = res_opt {
                return SplitSolveResult {
                    k_rec: res.k_rec,
                    verified: res.verified,
                    total_ops,
                    buckets_visited,
                };
            }
        }
        mult *= 2.0;
    }
}
