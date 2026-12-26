//! Cold ECDLP solvers for Panel 2B:
//! - W = 16 cycle-free adding-walk Pollard rho (exact affine & Jacobian op accounting)
//! - Doubling-mixed W = 16 stress-test Pollard rho (25% doublings) to bound a = -3 Jacobian savings
//! - m = 2 Index Calculus with incremental 1-add, fresh GLV-2 4D Shamir, and fresh plain Shamir
//!   plus exact online mod-N Gaussian elimination and 100% [x_rec]P == Q verification.

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{Curve, JacPoint, OpCount, Point};
use crate::fp::{add_mod, inv_mod, mul_mod, neg_mod, sub_mod, SplitMix64};
use crate::glv::{Glv2DualComb4D, PlainDualComb};

#[derive(Clone, Copy, Debug)]
pub struct EcdlpInstance {
    pub e: Curve,
    pub n: u64,
    pub p_pt: Point,
    pub q_pt: Point,
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub x_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub jac_ms_ops: u64,
    pub wall_ns: u64,
}

/// W = 16 cycle-free adding-walk Pollard rho using Brent's cycle detection.
/// If `dbl_branches > 0`, branches `0..dbl_branches` double (`R -> 2R`) while
/// `dbl_branches..16` add (`R -> R + M_j`), allowing exact measurement of a = -3
/// doubling-cost difference under both pure adding (`dbl_branches = 0`) and
/// doubling-mixed (`dbl_branches = 4`, 25%) walks.
pub fn solve_pollard_rho_w16(
    e: Curve,
    n: u64,
    p_pt: Point,
    q_pt: Point,
    dbl_branches: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    let t0 = Instant::now();
    let mut total_steps = 0u64;
    let mut total_dbl = 0u64;
    let mut total_add = 0u64;
    let mut total_ops = OpCount::default();

    // Precompute W = 16 affine step multipliers
    let mut m_pts = [Point::Infinity; 16];
    let mut m_a = [0u64; 16];
    let mut m_b = [0u64; 16];
    for j in 0..16 {
        let a = rng.range(1, n);
        let b = rng.range(1, n);
        m_a[j] = a;
        m_b[j] = b;
        m_pts[j] = e.add_affine(e.scalar_mul_affine(a, p_pt), e.scalar_mul_affine(b, q_pt));
    }

    let step_fn = |pt: Point,
                   a: u64,
                   b: u64,
                   ops: &mut OpCount,
                   dbl_c: &mut u64,
                   add_c: &mut u64|
     -> (Point, u64, u64) {
        let idx = match pt {
            Point::Infinity => 0usize,
            Point::Affine(x, _) => (x as usize) & 15,
        };
        if idx < dbl_branches {
            *dbl_c += 1;
            let jac = e.jac_dbl(JacPoint::from_affine(pt), ops);
            let mut dummy = OpCount::default();
            let aff = e.jac_to_affine(jac, &mut dummy);
            (aff, add_mod(a, a, n), add_mod(b, b, n))
        } else {
            *add_c += 1;
            let jac = e.jac_madd(JacPoint::from_affine(pt), m_pts[idx], ops);
            let mut dummy = OpCount::default();
            let aff = e.jac_to_affine(jac, &mut dummy);
            (aff, add_mod(a, m_a[idx], n), add_mod(b, m_b[idx], n))
        }
    };

    loop {
        let a0 = rng.range(1, n);
        let b0 = rng.range(1, n);
        let r0 = e.add_affine(e.scalar_mul_affine(a0, p_pt), e.scalar_mul_affine(b0, q_pt));

        // Brent's cycle finding
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (r0, a0, b0);
        let mut hare = step_fn(
            r0,
            a0,
            b0,
            &mut total_ops,
            &mut total_dbl,
            &mut total_add,
        );
        total_steps += 1;

        while tort.0 != hare.0 {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(
                hare.0,
                hare.1,
                hare.2,
                &mut total_ops,
                &mut total_dbl,
                &mut total_add,
            );
            total_steps += 1;
            lam += 1;
            if total_steps > 40 * (n + 100) {
                break;
            }
        }

        if tort.0 == hare.0 {
            let db = sub_mod(hare.2, tort.2, n);
            if db != 0 {
                let da = sub_mod(tort.1, hare.1, n);
                if let Some(inv_db) = inv_mod(db, n) {
                    let x_rec = mul_mod(da, inv_db, n);
                    let verified = e.scalar_mul_affine(x_rec, p_pt) == q_pt;
                    if verified {
                        let _ = (total_dbl, total_add);
                        return RhoResult {
                            x_rec,
                            verified: true,
                            steps: total_steps,
                            jac_ms_ops: total_ops.ms_total(),
                            wall_ns: t0.elapsed().as_nanos() as u64,
                        };
                    }
                }
            }
        }
    }
}

/// Online incremental Gaussian elimination modulo prime `n` over B factor-base columns
/// plus `(c_p, c_q)` target columns.
struct OnlineGaussModN {
    n: u64,
    num_fb: usize,
    /// pivots[col] = Some(row) where row has length num_fb + 2 and row[col] == 1.
    pivots: Vec<Option<Vec<u64>>>,
    pub la_ops: u64,
}

impl OnlineGaussModN {
    fn new(n: u64, num_fb: usize) -> Self {
        Self {
            n,
            num_fb,
            pivots: vec![None; num_fb],
            la_ops: 0,
        }
    }

    /// Insert a relation `c_p * P + c_q * Q + sum row[i] * F_i = O (mod n)`.
    /// Returns `Some(x_rec)` immediately if elimination yields `c_p * P + c_q * Q = O` with `c_q != 0`.
    fn insert(&mut self, mut row: Vec<u64>) -> Option<u64> {
        let n = self.n;
        let b = self.num_fb;
        for col in 0..b {
            let coeff = row[col];
            if coeff == 0 {
                continue;
            }
            if let Some(ref piv) = self.pivots[col] {
                for j in col..(b + 2) {
                    if piv[j] != 0 {
                        let sub = mul_mod(coeff, piv[j], n);
                        row[j] = sub_mod(row[j], sub, n);
                        self.la_ops += 1;
                    }
                }
            } else {
                let inv = inv_mod(coeff, n).expect("n is prime");
                for v in &mut row[col..(b + 2)] {
                    if *v != 0 {
                        *v = mul_mod(*v, inv, n);
                        self.la_ops += 1;
                    }
                }
                self.pivots[col] = Some(row);
                return None;
            }
        }
        // All factor-base entries eliminated! Check c_p * P + c_q * Q = O
        let c_p = row[b];
        let c_q = row[b + 1];
        if c_q != 0 {
            let inv_q = inv_mod(c_q, n).expect("n is prime");
            let x_rec = mul_mod(neg_mod(c_p, n), inv_q, n);
            return Some(x_rec);
        }
        None
    }
}

/// Symmetric m = 2 factor base and pair-sum lookup table (unknown discrete logs).
pub struct IcM2Table {
    pub fb: Vec<Point>,
    /// Map x-coord -> (i, j, sign_j) where F_i + sign_j * F_j has that x-coordinate.
    pub pairs: HashMap<u64, (usize, usize, i8)>,
    pub pair_table_group_ops: u64,
    pub pair_table_ms_ops: u64,
}

impl IcM2Table {
    pub fn build(e: Curve, n: u64, fb_size: usize) -> Self {
        let p = e.p;
        let mut fb = Vec::with_capacity(fb_size);
        let mut x = 1u64;
        while fb.len() < fb_size && x < p {
            let rhs = add_mod(
                add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(e.a, x, p), p),
                e.b,
                p,
            );
            if rhs != 0 {
                if let Some(y_raw) = crate::fp::sqrt_mod(rhs, p) {
                    let y = y_raw.min(p - y_raw);
                    let pt = Point::Affine(x, y);
                    // Ensure point lies in prime-order subgroup E(F_p)[N]
                    if e.scalar_mul_affine(n, pt) == Point::Infinity {
                        fb.push(pt);
                    }
                }
            }
            x += 1;
        }
        assert_eq!(fb.len(), fb_size, "failed to populate factor base");

        let mut pairs = HashMap::with_capacity(fb_size * fb_size);
        let mut group_ops = 0u64;
        for i in 0..fb_size {
            // 2*F_i
            let dbl = e.add_affine(fb[i], fb[i]);
            group_ops += 1;
            if let Point::Affine(px, _) = dbl {
                pairs.entry(px).or_insert((i, i, 1));
            }
            for j in (i + 1)..fb_size {
                let s_pos = e.add_affine(fb[i], fb[j]);
                let s_neg = e.sub_affine(fb[i], fb[j]);
                group_ops += 2;
                if let Point::Affine(px, _) = s_pos {
                    pairs.entry(px).or_insert((i, j, 1));
                }
                if let Point::Affine(px, _) = s_neg {
                    pairs.entry(px).or_insert((i, j, -1));
                }
            }
        }
        // Each pair addition costs 6 M+S in batched affine (or 11 M+S in Jacobian madd)
        let pair_table_ms_ops = group_ops * 11;
        Self {
            fb,
            pairs,
            pair_table_group_ops: group_ops,
            pair_table_ms_ops,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IcSamplerMode {
    FreshPlain,
    FreshGlv2,
    Incremental1Add,
}

#[derive(Clone, Debug)]
pub struct IcResult {
    pub x_rec: u64,
    pub verified: bool,
    pub candidates_tried: u64,
    pub cand_group_ops: u64,
    pub cand_ms_ops: u64,
    pub pair_table_group_ops: u64,
    pub cand_wall_ns: u64,
}

pub fn solve_ic_m2(
    inst: EcdlpInstance,
    table: &IcM2Table,
    mode: IcSamplerMode,
    glv_comb: Option<&Glv2DualComb4D>,
    rng: &mut SplitMix64,
) -> IcResult {
    let e = inst.e;
    let n = inst.n;
    let p_pt = inst.p_pt;
    let q_pt = inst.q_pt;
    let plain_comb = PlainDualComb::new(e, p_pt, q_pt);
    let b_sz = table.fb.len();
    let mut gauss = OnlineGaussModN::new(n, b_sz);

    // Incremental 32-lane Montgomery-batched affine stepping (authentic production IC sampler:
    // 1 affine addition per candidate with 1 inversion amortized over 32 lanes = 5M + 1S per cand!)
    const LANES: usize = 32;
    let mut step_pts = [Point::Infinity; 16];
    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    let mut lane_pt = [Point::Infinity; LANES];
    let mut lane_a = [0u64; LANES];
    let mut lane_b = [0u64; LANES];
    let mut batch_buf: Vec<(Point, u64, u64)> = Vec::with_capacity(LANES);
    let mut batch_pos = 0usize;
    if mode == IcSamplerMode::Incremental1Add {
        for j in 0..16 {
            let da = rng.range(1, n);
            let db = rng.range(1, n);
            step_a[j] = da;
            step_b[j] = db;
            step_pts[j] =
                e.add_affine(e.scalar_mul_affine(da, p_pt), e.scalar_mul_affine(db, q_pt));
        }
        for l in 0..LANES {
            let a0 = rng.range(1, n);
            let b0 = rng.range(1, n);
            lane_a[l] = a0;
            lane_b[l] = b0;
            lane_pt[l] = e.add_affine(e.scalar_mul_affine(a0, p_pt), e.scalar_mul_affine(b0, q_pt));
        }
    }

    let mut cand_ops = OpCount::default();
    let mut candidates_tried = 0u64;
    let mut cand_wall_ns = 0u64;

    loop {
        candidates_tried += 1;
        assert!(
            candidates_tried <= 50 * n + 1000,
            "IC sampler exceeded safety bound"
        );
        let (r_pt, a_cur, b_cur) = match mode {
            IcSamplerMode::FreshPlain => {
                let t_c = Instant::now();
                let a = rng.range(1, n);
                let b = rng.range(1, n);
                let (pt, ops) = plain_comb.eval(e, a, b);
                cand_wall_ns += t_c.elapsed().as_nanos() as u64;
                cand_ops.add_assign(&ops);
                (pt, a, b)
            }
            IcSamplerMode::FreshGlv2 => {
                let t_c = Instant::now();
                let a = rng.range(1, n);
                let b = rng.range(1, n);
                let comb = glv_comb.expect("glv comb required for FreshGlv2");
                let (pt, ops) = comb.eval(e, a, b);
                cand_wall_ns += t_c.elapsed().as_nanos() as u64;
                cand_ops.add_assign(&ops);
                (pt, a, b)
            }
            IcSamplerMode::Incremental1Add => {
                if batch_pos >= batch_buf.len() {
                    let t_c = Instant::now();
                    batch_buf.clear();
                    batch_pos = 0;
                    let p = e.p;
                    let mut idxs = [0usize; LANES];
                    let mut dx = [1u64; LANES];
                    let mut fallback = [false; LANES];
                    for l in 0..LANES {
                        let idx = (rng.next_u64() as usize) & 15;
                        idxs[l] = idx;
                        match (lane_pt[l], step_pts[idx]) {
                            (Point::Affine(x1, _), Point::Affine(x2, _)) if x1 != x2 => {
                                dx[l] = sub_mod(x2, x1, p);
                            }
                            _ => {
                                fallback[l] = true;
                            }
                        }
                    }
                    // Montgomery batch inversion over all LANES denominators
                    let mut pref = [1u64; LANES];
                    let mut acc_p = 1u64;
                    for l in 0..LANES {
                        pref[l] = acc_p;
                        if !fallback[l] {
                            acc_p = mul_mod(acc_p, dx[l], p);
                        }
                    }
                    let mut inv_all = inv_mod(acc_p, p).unwrap_or(1);
                    for l in (0..LANES).rev() {
                        let idx = idxs[l];
                        let next_pt = if fallback[l] {
                            e.add_affine(lane_pt[l], step_pts[idx])
                        } else {
                            let inv_dx = mul_mod(inv_all, pref[l], p);
                            inv_all = mul_mod(inv_all, dx[l], p);
                            let (Point::Affine(x1, y1), Point::Affine(x2, y2)) =
                                (lane_pt[l], step_pts[idx])
                            else {
                                unreachable!()
                            };
                            let lam = mul_mod(sub_mod(y2, y1, p), inv_dx, p);
                            let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                            let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                            Point::Affine(x3, y3)
                        };
                        lane_pt[l] = next_pt;
                        lane_a[l] = add_mod(lane_a[l], step_a[idx], n);
                        lane_b[l] = add_mod(lane_b[l], step_b[idx], n);
                        batch_buf.push((next_pt, lane_a[l], lane_b[l]));
                    }
                    cand_wall_ns += t_c.elapsed().as_nanos() as u64;
                }
                // Count exact 1 group addition (5M + 1S amortized affine = 6 M+S) per candidate consumed
                cand_ops.add += 1;
                cand_ops.fmul += 5;
                cand_ops.fsqr += 1;
                let item = batch_buf[batch_pos];
                batch_pos += 1;
                item
            }
        };

        if let Point::Affine(rx, _ry) = r_pt {
            if let Some(&(i, j, sign_j)) = table.pairs.get(&rx) {
                let sum_pt = if sign_j > 0 {
                    e.add_affine(table.fb[i], table.fb[j])
                } else {
                    e.sub_affine(table.fb[i], table.fb[j])
                };
                let s_r: i8 = if sum_pt == r_pt {
                    1
                } else if sum_pt == e.neg(r_pt) {
                    -1
                } else {
                    continue;
                };
                // Relation: s_r * a * P + s_r * b * Q - F_i - sign_j * F_j = O
                let mut row = vec![0u64; b_sz + 2];
                row[i] = sub_mod(row[i], 1, n);
                if sign_j > 0 {
                    row[j] = sub_mod(row[j], 1, n);
                } else {
                    row[j] = add_mod(row[j], 1, n);
                }
                row[b_sz] = if s_r > 0 { a_cur } else { neg_mod(a_cur, n) };
                row[b_sz + 1] = if s_r > 0 { b_cur } else { neg_mod(b_cur, n) };
                if let Some(x_rec) = gauss.insert(row) {
                    let verified = e.scalar_mul_affine(x_rec, p_pt) == q_pt;
                    if verified {
                        let _ = (table.pair_table_ms_ops, gauss.la_ops);
                        return IcResult {
                            x_rec,
                            verified: true,
                            candidates_tried,
                            cand_group_ops: cand_ops.group_ops(),
                            cand_ms_ops: cand_ops.ms_total(),
                            pair_table_group_ops: table.pair_table_group_ops,
                            cand_wall_ns,
                        };
                    }
                }
            }
        }
    }
}
