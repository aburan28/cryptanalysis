/// Blind `m = 3` Semaev summation-polynomial large-prime target-descent tree engine
/// over `F(E_v) U L_LP(E_v)` with exact `F_p` field-operation accounting and
/// bottom-up blind discrete-logarithm recovery modulo `r`.
use std::collections::VecDeque;

use crate::curve::{BsgsTable, CurveFp, Point};
use crate::fp::{
    FpOpCounter, FpOpWeights, SplitMix64, fp_add, fp_add_c, fp_batch_inv_c, fp_inv, fp_mul,
    fp_mul_c, fp_sqr, fp_sqr_c, fp_sqrt, fp_sub, fp_sub_c,
};

/// Coordinate-ordered prime-subgroup factor base `F(E_v)` (`|F| = B_0`) and
/// 1-large-prime descent band `L_LP(E_v)` (`|L_LP| = B_1`) on curve `E_v`.
/// Note: Discrete logs `fb_logs` are stored ONLY for `F(E_v)` (`0..B_0`);
/// logs of `L_LP(E_v)` (`B_0..B_0+B_1`) are NEVER stored and must be eliminated
/// blindly by recursive `m = 3` Semaev descent!
pub struct VertexSemaevContext {
    pub curve: CurveFp,
    pub r: u64,
    pub g_v: Point,
    pub b0: usize,
    pub b1: usize,
    /// Combined coordinate-ordered points `pool_pts[0..b0 + b1]` (`0..b0` = `F`, `b0..b0+b1` = `L_LP`).
    pub pool_pts: Vec<(u64, u64)>,
    /// Offline factor-base logs `z_i = log_{G_v}(P_i) mod r` for `0 <= i < b0` ONLY.
    pub fb_logs: Vec<u64>,
    /// O(1) lookup mapping `x in [0, p-1]` to `Some(rank in 0..b0+b1)`.
    x_to_rank: Vec<i32>,
}

#[derive(Clone, Debug)]
struct ResolvedNodeRelation {
    depth: usize,
    c_scalar: u64,
    d_scalar: u64,
    child1_rank: usize,
    child1_sign: i64,
    child1_tree_idx: Option<usize>,
    child2_rank: usize,
    child2_sign: i64,
    child2_tree_idx: Option<usize>,
}

#[derive(Clone, Debug)]
pub struct DescentTreeOutcome {
    pub recovered_dlog: u64,
    pub max_tree_depth: usize,
    pub tree_nodes_expanded: usize,
    pub total_probes: u64,
    pub s3_oracle_calls: u64,
    pub fp_counter: FpOpCounter,
    pub charged_descent_fp_ops: u64,
}

impl VertexSemaevContext {
    pub fn build(curve: CurveFp, g_v: Point, r: u64, b0: usize, b1: usize) -> Self {
        assert!(curve.is_on_curve(g_v) && g_v != Point::Infinity);
        assert_eq!(curve.scalar_mul(r, g_v), Point::Infinity);

        let total_needed = b0 + b1;
        let mut pool_pts = Vec::with_capacity(total_needed);
        let mut x_to_rank = vec![-1i32; curve.p as usize];

        for x in 0..curve.p {
            if pool_pts.len() >= total_needed {
                break;
            }
            let rhs = curve.rhs(x);
            if rhs == 0 {
                continue;
            }
            if let Some(y) = fp_sqrt(rhs, curve.p) {
                let pt = Point::Affine(x, y);
                if curve.scalar_mul(r, pt) == Point::Infinity {
                    let rank = pool_pts.len();
                    pool_pts.push((x, y));
                    x_to_rank[x as usize] = rank as i32;
                }
            }
        }
        assert_eq!(
            pool_pts.len(),
            total_needed,
            "insufficient order-r points on curve for B0+B1={total_needed}"
        );

        // Precompute discrete logarithms ONLY for the small factor base F(E_v) (0..b0).
        let bsgs = BsgsTable::build(curve, g_v, r);
        let mut fb_logs = Vec::with_capacity(b0);
        for &(x, y) in &pool_pts[..b0] {
            let z = bsgs.dlog(Point::Affine(x, y));
            assert_eq!(curve.scalar_mul(z, g_v), Point::Affine(x, y));
            fb_logs.push(z);
        }

        Self {
            curve,
            r,
            g_v,
            b0,
            b1,
            pool_pts,
            fb_logs,
            x_to_rank,
        }
    }

    /// Evaluates Semaev's third summation polynomial `S_3(x1, x2, x3) mod p`:
    /// `(x1 - x2)^2 x3^2 - 2 ((x1 + x2)(x1 x2 + a) + 2 b) x3 + (x1 x2 - a)^2 - 4 b (x1 + x2)`.
    pub fn semaev_s3_eval(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.curve.p;
        let a = self.curve.a;
        let b = self.curve.b;
        let diff = fp_sub(x1, x2, p);
        let a2 = fp_sqr(diff, p);
        let sum = fp_add(x1, x2, p);
        let prod = fp_mul(x1, x2, p);
        let c1 = fp_add(
            fp_mul(sum, fp_add(prod, a, p), p),
            fp_add(b, b, p),
            p,
        );
        let two_c1 = fp_add(c1, c1, p);
        let four_b = fp_mul(4 % p, b, p);
        let c0 = fp_sub(
            fp_sqr(fp_sub(prod, a, p), p),
            fp_mul(four_b, sum, p),
            p,
        );
        let t_hi = fp_sub(fp_mul(a2, x3, p), two_c1, p);
        fp_add(fp_mul(t_hi, x3, p), c0, p)
    }

    /// Execute blind recursive `m = 3` Semaev target descent on `target_q` (`[k_secret] G_v` with
    /// `k_secret` completely unknown to this solver), returning the recovered `k_hat mod r`
    /// together with exact descent-tree depth, node count, `S_3` calls, and `F_p` op counts.
    pub fn blind_target_descent(
        &self,
        target_q: Point,
        seed_base: u64,
        weights: FpOpWeights,
    ) -> DescentTreeOutcome {
        assert!(self.curve.is_on_curve(target_q));
        let mut counter = FpOpCounter::default();

        // Trivial base cases Q == O or Q == +-G_v
        if target_q == Point::Infinity {
            return DescentTreeOutcome {
                recovered_dlog: 0,
                max_tree_depth: 0,
                tree_nodes_expanded: 0,
                total_probes: 0,
                s3_oracle_calls: 0,
                fp_counter: counter,
                charged_descent_fp_ops: 0,
            };
        }

        // BFS expansion queue of unresolved nodes `(tree_idx, point_U, allowed_rank_bound, node_depth)`.
        // Root Q_v has allowed_rank_bound = b0 + b1 and depth = 0; when a node at depth `d`
        // decomposes into children, its relation step sits at tree depth `d + 1`.
        let mut queue: VecDeque<(usize, Point, usize, usize)> = VecDeque::new();
        let mut relations: Vec<Option<ResolvedNodeRelation>> = vec![None];
        queue.push_back((0, target_q, self.b0 + self.b1, 0));

        let mut max_tree_depth = 1usize;
        let mut total_probes = 0u64;
        let mut s3_oracle_calls = 0u64;
        let mut node_visit_serial = 0u64;

        while let Some((tree_idx, node_pt, rank_bound, node_depth)) = queue.pop_front() {
            let step_depth = node_depth + 1;
            if step_depth > max_tree_depth {
                max_tree_depth = step_depth;
            }
            let (c_s, d_s, r1, s1, r2, s2, probes, s3_calls) = self.decompose_single_node(
                node_pt,
                rank_bound,
                seed_base.wrapping_add(node_visit_serial.wrapping_mul(0x9E37_79B9_7F4A_7C15)),
                &mut counter,
            );
            node_visit_serial += 1;
            total_probes += probes;
            s3_oracle_calls += s3_calls;

            let child1_tree_idx = if r1 >= self.b0 {
                let cidx = relations.len();
                relations.push(None);
                let (cx, cy) = self.pool_pts[r1];
                queue.push_back((cidx, Point::Affine(cx, cy), r1, step_depth));
                Some(cidx)
            } else {
                None
            };

            let child2_tree_idx = if r2 >= self.b0 {
                let cidx = relations.len();
                relations.push(None);
                let (cx, cy) = self.pool_pts[r2];
                queue.push_back((cidx, Point::Affine(cx, cy), r2, step_depth));
                Some(cidx)
            } else {
                None
            };

            relations[tree_idx] = Some(ResolvedNodeRelation {
                depth: step_depth,
                c_scalar: c_s,
                d_scalar: d_s,
                child1_rank: r1,
                child1_sign: s1,
                child1_tree_idx,
                child2_rank: r2,
                child2_sign: s2,
                child2_tree_idx,
            });
        }

        // Bottom-up blind linear recovery modulo prime r:
        // [c] U + [d] G_v + s1 U1 + s2 U2 = O  ==>  log(U) = -c^{-1} * (d + s1 log(U1) + s2 log(U2)) mod r
        let r_mod = self.r;
        let mut node_logs = vec![0u64; relations.len()];
        for idx in (0..relations.len()).rev() {
            let rel = relations[idx].as_ref().expect("every queued node resolved");
            assert!(rel.depth <= max_tree_depth);
            let log1 = if let Some(c1) = rel.child1_tree_idx {
                node_logs[c1]
            } else {
                self.fb_logs[rel.child1_rank]
            };
            let log2 = if let Some(c2) = rel.child2_tree_idx {
                node_logs[c2]
            } else {
                self.fb_logs[rel.child2_rank]
            };
            let term1 = if rel.child1_sign >= 0 {
                log1
            } else {
                (r_mod - (log1 % r_mod)) % r_mod
            };
            let term2 = if rel.child2_sign >= 0 {
                log2
            } else {
                (r_mod - (log2 % r_mod)) % r_mod
            };
            let rhs_sum = (rel.d_scalar + term1 + term2) % r_mod;
            let neg_rhs = if rhs_sum == 0 { 0 } else { r_mod - rhs_sum };
            let c_inv = fp_inv(rel.c_scalar, r_mod).expect("c_scalar in (Z/rZ)*");
            node_logs[idx] = (neg_rhs * c_inv) % r_mod;
        }

        let charged = counter.charged(weights);
        DescentTreeOutcome {
            recovered_dlog: node_logs[0],
            max_tree_depth,
            tree_nodes_expanded: relations.len(),
            total_probes,
            s3_oracle_calls,
            fp_counter: counter,
            charged_descent_fp_ops: charged,
        }
    }

    /// Decompose `node_pt` via `m = 3` Semaev quadratic root solving over `pool_pts[0..rank_bound]`:
    /// finds `[c] node_pt + [d] G_v + s1 U_{r1} + s2 U_{r2} = O` with `r1, r2 < rank_bound`
    /// and `c != 0 mod r`.
    #[allow(clippy::too_many_lines)]
    fn decompose_single_node(
        &self,
        node_pt: Point,
        rank_bound: usize,
        node_seed: u64,
        counter: &mut FpOpCounter,
    ) -> (u64, u64, usize, i64, usize, i64, u64, u64) {
        assert!(rank_bound >= self.b0);
        let p = self.curve.p;
        let a = self.curve.a;
        let two_b = fp_add(self.curve.b, self.curve.b, p);
        let r_mod = self.r;

        let mut rng = SplitMix64::new(node_seed);
        // Step vector Delta = [step_u] node_pt + [1] G_v, choosing step_u = 1 unless node_pt + G_v == O.
        let ug = self.curve.add_c(node_pt, self.g_v, counter);
        let (step_u, delta_pt) = if ug == Point::Infinity {
            let two_u = self.curve.add_c(node_pt, node_pt, counter);
            (2u64, self.curve.add_c(two_u, self.g_v, counter))
        } else {
            (1u64, ug)
        };
        assert_ne!(delta_pt, Point::Infinity);

        let mut a2_buf = vec![0u64; rank_bound];
        let mut c1_buf = vec![0u64; rank_bound];
        let mut two_yw_y1_buf = vec![0u64; rank_bound];

        let mut probes = 0u64;
        let mut s3_calls = 0u64;

        loop {
            let d0 = rng.range(1, r_mod);
            let d0_g = self.curve.scalar_mul_c(d0, self.g_v, counter);
            let mut w_pt = self.curve.add_c(node_pt, d0_g, counter);
            let mut c_cur = 1u64;
            let mut d_cur = d0;

            for _ in 1..r_mod {
                if c_cur != 0
                    && let Point::Affine(xw, yw) = w_pt
                {
                    probes += 1;
                    let two_yw = fp_add_c(yw, yw, p, counter);

                    // Evaluate S_3(xw, x1, X) = A2 * X^2 - 2 * C1 * X + C0 across u1 in 0..rank_bound
                    for idx in 0..rank_bound {
                        let (x1, y1) = self.pool_pts[idx];
                        let diff = fp_sub_c(xw, x1, p, counter);
                        a2_buf[idx] = fp_sqr_c(diff, p, counter);
                        let sum = fp_add_c(xw, x1, p, counter);
                        let prod = fp_mul_c(xw, x1, p, counter);
                        let prod_a = fp_add_c(prod, a, p, counter);
                        c1_buf[idx] = fp_add_c(fp_mul_c(sum, prod_a, p, counter), two_b, p, counter);
                        two_yw_y1_buf[idx] = fp_mul_c(two_yw, y1, p, counter);
                    }
                    s3_calls += rank_bound as u64;

                    let inv_a2 = fp_batch_inv_c(&a2_buf, p, counter);

                    // Collect all decomposing pairs (r1, r2) < rank_bound, preferring lowest max rank.
                    type HitCandidate = ((usize, usize), usize, i64, usize, i64);
                    let mut best_hit: Option<HitCandidate> = None;
                    for r1 in 0..rank_bound {
                        let ia2 = inv_a2[r1];
                        if ia2 == 0 {
                            continue;
                        }
                        let c1 = c1_buf[r1];
                        let rad = two_yw_y1_buf[r1];
                        let root_a = fp_mul_c(fp_sub_c(c1, rad, p, counter), ia2, p, counter);
                        let root_b = fp_mul_c(fp_add_c(c1, rad, p, counter), ia2, p, counter);

                        for cand_x2 in [root_a, root_b] {
                            let rank2_i32 = self.x_to_rank[cand_x2 as usize];
                            if rank2_i32 >= 0 && (rank2_i32 as usize) < rank_bound {
                                let r2 = rank2_i32 as usize;
                                let key = (r1.max(r2), r1.min(r2));
                                if best_hit.as_ref().is_none_or(|b| key < b.0)
                                    && let Some((s1, s2)) =
                                        self.resolve_exact_signs(w_pt, r1, r2, counter)
                                {
                                    // Explicitly verify S_3(xw, x1, x2) == 0 mod p
                                    assert_eq!(
                                        self.semaev_s3_eval(xw, self.pool_pts[r1].0, cand_x2),
                                        0
                                    );
                                    best_hit = Some((key, r1, s1, r2, s2));
                                }
                            }
                        }
                    }

                    if let Some((_, r1, s1, r2, s2)) = best_hit {
                        return (c_cur, d_cur, r1, s1, r2, s2, probes, s3_calls);
                    }
                }

                w_pt = self.curve.add_c(w_pt, delta_pt, counter);
                c_cur = (c_cur + step_u) % r_mod;
                d_cur = (d_cur + 1) % r_mod;
            }
        }
    }

    fn resolve_exact_signs(
        &self,
        w_pt: Point,
        r1: usize,
        r2: usize,
        counter: &mut FpOpCounter,
    ) -> Option<(i64, i64)> {
        let (x1, y1) = self.pool_pts[r1];
        let (x2, y2) = self.pool_pts[r2];
        let p1_pos = Point::Affine(x1, y1);
        let p1_neg = Point::Affine(x1, self.curve.p - y1);
        let p2_pos = Point::Affine(x2, y2);
        let p2_neg = Point::Affine(x2, self.curve.p - y2);

        for (s1, pt1) in [(1i64, p1_pos), (-1i64, p1_neg)] {
            let w_plus_1 = self.curve.add_c(w_pt, pt1, counter);
            for (s2, pt2) in [(1i64, p2_pos), (-1i64, p2_neg)] {
                if w_plus_1 == self.curve.neg(pt2) {
                    return Some((s1, s2));
                }
            }
        }
        None
    }
}
