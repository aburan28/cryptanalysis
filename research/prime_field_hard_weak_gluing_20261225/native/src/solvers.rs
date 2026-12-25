use crate::curve::{EllipticCurve, Point};
use crate::field::{Fp, SplitMix64, get_fmuls, reset_fmuls};
use crate::gluing::GluedGenus2;
use std::collections::HashMap;
use std::time::Instant;

/// Result of a single E2E DLP solve.
#[derive(Clone, Debug)]
pub struct SolveOutcome {
    pub found_k: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub fmuls: u64,
    pub wall_ns: u64,
    pub factor_base_size: usize,
    pub smooth_hits: u64,
}

/// W = 16 cycle-free Pollard rho (Brent cycle detection) on E(F_p) subgroup of prime order `order`.
pub fn pollard_rho_w16(
    e: EllipticCurve,
    g: Point,
    q: Point,
    order: u64,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    reset_fmuls();
    let fp_n = Fp::new(order);
    let mut rng = SplitMix64::new(seed);
    let mut group_ops = 0u64;

    // Precompute W = 16 additive walk steps using 16 single additions (all with a_i, b_i >= 1).
    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    let mut step_p = [Point::Infinity; 16];
    let g_plus_q = e.add(g, q);
    step_a[0] = 1;
    step_b[0] = 1;
    step_p[0] = g_plus_q;
    step_a[1] = 2;
    step_b[1] = 1;
    step_p[1] = e.add(g_plus_q, g);
    group_ops += 2;
    for i in 2..16 {
        let j = (rng.next_u64() as usize) % i;
        step_a[i] = fp_n.add(step_a[i - 1], step_a[j]);
        step_b[i] = fp_n.add(step_b[i - 1], step_b[j]);
        step_p[i] = e.add(step_p[i - 1], step_p[j]);
        group_ops += 1;
    }

    for restart in 0..64u64 {
        let mask_salt = restart.wrapping_mul(0x9e37_79b9);
        let step_fn = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Infinity => 0usize,
                Point::Affine(x, y) => ((x ^ (y >> 1) ^ mask_salt) & 15) as usize,
            };
            let next_pt = e.add(pt, step_p[idx]);
            *ops += 1;
            (
                next_pt,
                fp_n.add(a, step_a[idx]),
                fp_n.add(b, step_b[idx]),
            )
        };
        let start_idx = ((rng.next_u64() + restart) & 15) as usize;
        let mut x_t = step_p[start_idx];
        let mut a_t = step_a[start_idx];
        let mut b_t = step_b[start_idx];
        let mut x_h = x_t;
        let mut a_h = a_t;
        let mut b_h = b_t;
        let mut power = 1u64;
        let mut lam = 0u64;

        loop {
            if lam == power {
                x_t = x_h;
                a_t = a_h;
                b_t = b_h;
                power <<= 1;
                lam = 0;
            }
            let (nx, na, nb) = step_fn(x_h, a_h, b_h, &mut group_ops);
            x_h = nx;
            a_h = na;
            b_h = nb;
            lam += 1;
            if x_h == x_t {
                let db = fp_n.sub(b_t, b_h);
                if db != 0 {
                    let da = fp_n.sub(a_h, a_t);
                    let k = fp_n.div(da, db).unwrap();
                    let verified = e.mul(g, k) == q;
                    let fmuls = get_fmuls();
                    let wall_ns = t0.elapsed().as_nanos() as u64;
                    return SolveOutcome {
                        found_k: k,
                        verified,
                        group_ops,
                        fmuls,
                        wall_ns,
                        factor_base_size: 0,
                        smooth_hits: 0,
                    };
                }
                // Rare degenerate collision: restart with fresh seed.
                break;
            }
        }
    }
    panic!("pollard_rho_w16 failed to converge within 64 restarts");
}

/// Signed Union-Find for solving 2-point relations P_u + P_v = [a]G + [b]Q (mod order).
/// Every vertex v has P_v = (sign_v ? +1 : -1) * P_{root(v)} + [da_v]G + [db_v]Q.
struct SignedGraphSolver {
    fp_n: Fp,
    parent: Vec<usize>,
    /// true means +1 * P_parent, false means -1 * P_parent.
    rel_sign: Vec<bool>,
    rel_a: Vec<u64>,
    rel_b: Vec<u64>,
    /// If a component has an odd cycle pinning 2*P_root = [pa]G + [pb]Q, store (pa/2, pb/2).
    root_pinned: Vec<Option<(u64, u64)>>,
}

impl SignedGraphSolver {
    fn new(n_verts: usize, order: u64) -> Self {
        Self {
            fp_n: Fp::new(order),
            parent: (0..n_verts).collect(),
            rel_sign: vec![true; n_verts],
            rel_a: vec![0; n_verts],
            rel_b: vec![0; n_verts],
            root_pinned: vec![None; n_verts],
        }
    }

    /// Returns (root, sign, a, b) such that P_v = (sign ? +1 : -1)*P_root + [a]G + [b]Q.
    fn find(&mut self, v: usize) -> (usize, bool, u64, u64) {
        if self.parent[v] == v {
            return (v, true, 0, 0);
        }
        let p = self.parent[v];
        let (root, psign, pa, pb) = self.find(p);
        let fp = self.fp_n;
        // P_v = s_vp * P_p + a_vp*G + b_vp*Q
        //     = s_vp * (psign * P_root + pa*G + pb*Q) + a_vp*G + b_vp*Q
        let new_sign = self.rel_sign[v] == psign;
        let new_a = if self.rel_sign[v] {
            fp.add(pa, self.rel_a[v])
        } else {
            fp.sub(self.rel_a[v], pa)
        };
        let new_b = if self.rel_sign[v] {
            fp.add(pb, self.rel_b[v])
        } else {
            fp.sub(self.rel_b[v], pb)
        };
        self.parent[v] = root;
        self.rel_sign[v] = new_sign;
        self.rel_a[v] = new_a;
        self.rel_b[v] = new_b;
        (root, new_sign, new_a, new_b)
    }

    /// Insert relation P_u + P_v = [rhs_a]G + [rhs_b]Q. Returns Some(k) if k = dlog_G(Q) is solved!
    fn add_edge(&mut self, u: usize, v: usize, rhs_a: u64, rhs_b: u64) -> Option<u64> {
        let fp = self.fp_n;
        let (ru, su, au, bu) = self.find(u);
        let (rv, sv, av, bv) = self.find(v);
        if ru != rv {
            // (su*P_ru + au*G + bu*Q) + (sv*P_rv + av*G + bv*Q) = rhs_a*G + rhs_b*Q
            // => su*P_ru = -sv*P_rv + (rhs_a - au - av)*G + (rhs_b - bu - bv)*Q
            let da = fp.sub(fp.sub(rhs_a, au), av);
            let db = fp.sub(fp.sub(rhs_b, bu), bv);
            let link_sign = su != sv; // -sv / su
            let (link_a, link_b) = if su {
                (da, db)
            } else {
                (fp.neg(da), fp.neg(db))
            };
            // Check if BOTH roots were already pinned!
            if let (Some((pa_u, pb_u)), Some((pa_v, pb_v))) =
                (self.root_pinned[ru], self.root_pinned[rv])
            {
                // P_ru = link_sign * P_rv + link_a*G + link_b*Q
                let lhs_a = pa_u;
                let lhs_b = pb_u;
                let rhs2_a = if link_sign {
                    fp.add(pa_v, link_a)
                } else {
                    fp.sub(link_a, pa_v)
                };
                let rhs2_b = if link_sign {
                    fp.add(pb_v, link_b)
                } else {
                    fp.sub(link_b, pb_v)
                };
                let del_b = fp.sub(rhs2_b, lhs_b);
                if del_b != 0 {
                    let del_a = fp.sub(lhs_a, rhs2_a);
                    return fp.div(del_a, del_b);
                }
            }
            self.parent[ru] = rv;
            self.rel_sign[ru] = link_sign;
            self.rel_a[ru] = link_a;
            self.rel_b[ru] = link_b;
            if self.root_pinned[rv].is_none()
                && let Some((pa_u, pb_u)) = self.root_pinned[ru]
            {
                // P_ru = link_sign * P_rv + link_a*G + link_b*Q => P_rv = link_sign*(P_ru - link)
                let pv_a = if link_sign {
                    fp.sub(pa_u, link_a)
                } else {
                    fp.sub(link_a, pa_u)
                };
                let pv_b = if link_sign {
                    fp.sub(pb_u, link_b)
                } else {
                    fp.sub(link_b, pb_u)
                };
                self.root_pinned[rv] = Some((pv_a, pv_b));
            }
            return None;
        }
        // Same component!
        if su != sv {
            // Even cycle: P_ru cancels identically!
            // (au + av)*G + (bu + bv)*Q = rhs_a*G + rhs_b*Q
            let del_b = fp.sub(fp.add(bu, bv), rhs_b);
            if del_b != 0 {
                let del_a = fp.sub(rhs_a, fp.add(au, av));
                return fp.div(del_a, del_b);
            }
            return None;
        }
        // Odd cycle: +/- 2*P_ru = (rhs_a - au - av)*G + (rhs_b - bu - bv)*Q
        let inv2 = fp.inv(2)?;
        let da = fp.sub(fp.sub(rhs_a, au), av);
        let db = fp.sub(fp.sub(rhs_b, bu), bv);
        let (pa, pb) = if su {
            (fp.mul(da, inv2), fp.mul(db, inv2))
        } else {
            (fp.mul(fp.neg(da), inv2), fp.mul(fp.neg(db), inv2))
        };
        if let Some((old_a, old_b)) = self.root_pinned[ru] {
            let del_b = fp.sub(pb, old_b);
            if del_b != 0 {
                let del_a = fp.sub(old_a, pa);
                return fp.div(del_a, del_b);
            }
        } else {
            self.root_pinned[ru] = Some((pa, pb));
        }
        None
    }
}

pub type FactorBase = (Vec<(u64, u64)>, HashMap<(u64, u64), usize>);

/// Build an F_p-rational factor base F subset C(F_p) of target size B (closed under negation pairing
/// or storing canonical points with both signs mapped to vertex IDs).
pub fn build_factor_base(g: &GluedGenus2, target_b: usize) -> FactorBase {
    let mut pts = Vec::with_capacity(target_b);
    let mut map = HashMap::with_capacity(target_b * 2);
    for x in 1..g.fp.p {
        if pts.len() >= target_b {
            break;
        }
        let rhs = g.eval_f6(x);
        if let Some(y) = g.fp.sqrt(rhs)
            && y != 0
        {
            let y_min = y.min(g.fp.neg(y));
            let y_max = g.fp.neg(y_min);
            let idx_pos = pts.len();
            pts.push((x, y_min));
            map.insert((x, y_min), idx_pos);
            if pts.len() < target_b {
                let idx_neg = pts.len();
                pts.push((x, y_max));
                map.insert((x, y_max), idx_neg);
            }
        }
    }
    (pts, map)
}

/// Glued Free-R_aux Coset Smooth-Divisor Even-Cycle Solver on Jac(C)(F_p).
///
/// Genuine, zero-oracle smooth-divisor coset solver at optimal table-balance B = ceil(N^{1/3}):
/// 1. Builds factor base F subset C(F_p) of size B = ceil(N_hard^{1/3}) (projected into <G>)
///    and indexes all smooth degree-2 divisor pairs (A_u) + (A_v) - D_infty by their exact
///    coset-conserved projection pi1(A_u) + pi1(A_v) in E_hard(F_p) (cost O(B^2) = O(N^{2/3})).
/// 2. Sweeps random 2D linear combinations T_j = [a_j]G + [b_j]Q via independent random steps,
///    looking up smooth coset hits [2]T_j = pi1(A_u) + pi1(A_v) in O(1), explicitly verifying
///    the glued divisor realization on Jac(C)(F_p), and solving the resulting 2-point graph
///    relations via SignedGraphSolver (expected O(N / B) = O(N^{2/3}) sweeps).
pub fn glued_coset_e2e_solver(
    glued: &GluedGenus2,
    g_hard: Point,
    q_hard: Point,
    order_hard: u64,
    ord_aux: u64,
    is_odd_aux: bool,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    reset_fmuls();
    let fp_n = Fp::new(order_hard);
    let mut rng = SplitMix64::new(seed);
    let mut group_ops = 0u64;

    // Optimal zero-oracle 2-SUM table balance B = max(12, ceil(N_hard^{1/3})).
    let target_b = ((order_hard as f64).cbrt().ceil() as usize).max(12);
    let mut fb_pts: Vec<(u64, u64)> = Vec::with_capacity(target_b);
    let mut fb_pi1: Vec<Point> = Vec::with_capacity(target_b);
    let mut fb_pi2: Vec<Point> = Vec::with_capacity(target_b);

    let mut x_cand = 1u64;
    while fb_pts.len() < target_b && x_cand < glued.fp.p {
        let neg_x = glued.fp.neg(x_cand);
        if x_cand <= neg_x {
            let rhs = glued.eval_f6(x_cand);
            if let Some(y) = glued.fp.sqrt(rhs)
                && y != 0
            {
                let p1 = glued.pi1(x_cand, y);
                let p2 = glued.pi2(x_cand, y);
                if glued.e1.mul(p1, order_hard) == Point::Infinity {
                    fb_pts.push((x_cand, y));
                    fb_pi1.push(p1);
                    fb_pi2.push(p2);
                    group_ops += 1;
                }
            }
        }
        x_cand += 1;
    }

    let fb_n = fb_pts.len();
    // Index all smooth degree-2 pairs {A_u, A_v} (A_u != -A_v) by pi1(A_u) + pi1(A_v).
    let mut pair_table: HashMap<Point, (usize, usize)> =
        HashMap::with_capacity(fb_n * (fb_n + 1) / 2);
    for u in 0..fb_n {
        for v in u..fb_n {
            if fb_pts[u].0 == fb_pts[v].0 && glued.fp.add(fb_pts[u].1, fb_pts[v].1) == 0 {
                continue;
            }
            let sum1 = glued.e1.add(fb_pi1[u], fb_pi1[v]);
            group_ops += 1;
            pair_table.entry(sum1).or_insert((u, v));
        }
    }

    let mut solver = SignedGraphSolver::new(fb_n, order_hard);
    let mut smooth_hits = 0u64;
    let inv2_aux = if is_odd_aux {
        ord_aux.div_ceil(2)
    } else {
        0
    };

    // Precompute W = 16 independent 2D walk steps on <G> via 14 single additions.
    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    let mut step_t = [Point::Infinity; 16];
    step_a[0] = 1;
    step_b[0] = 0;
    step_t[0] = g_hard;
    step_a[1] = 0;
    step_b[1] = 1;
    step_t[1] = q_hard;
    for i in 2..16 {
        let j = (rng.next_u64() as usize) % i;
        step_a[i] = fp_n.add(step_a[i - 1], step_a[j]);
        step_b[i] = fp_n.add(step_b[i - 1], step_b[j]);
        step_t[i] = glued.e1.add(step_t[i - 1], step_t[j]);
        group_ops += 1;
    }

    let s0 = (rng.next_u64() & 15) as usize;
    let mut cur_a = step_a[s0];
    let mut cur_b = step_b[s0];
    let mut cur_t = step_t[s0];

    for _trial in 0..2_000_000u64 {
        let w_idx = (rng.next_u64() & 15) as usize;
        cur_t = glued.e1.add(cur_t, step_t[w_idx]);
        cur_a = fp_n.add(cur_a, step_a[w_idx]);
        cur_b = fp_n.add(cur_b, step_b[w_idx]);
        let two_t = glued.e1.double(cur_t);
        group_ops += 2;

        if let Some(&(u, v)) = pair_table.get(&two_t) {
            let a_u = fb_pts[u];
            let a_v = fb_pts[v];
            // Verify glued smooth divisor realization in Jac(C)(F_p):
            if is_odd_aux {
                let s2 = glued.e2.add(fb_pi2[u], fb_pi2[v]);
                let r_aux = glued.e2.mul(s2, inv2_aux);
                let d_phi = glued.phi(cur_t, r_aux);
                let d_sm = glued.divisor_from_two_points(a_u, a_v).unwrap();
                debug_assert_eq!(d_phi, d_sm);
                group_ops += 1;
            } else {
                let d_sm = glued.divisor_from_two_points(a_u, a_v).unwrap();
                let (h1, _) = glued.phi_hat(d_sm);
                debug_assert_eq!(h1, two_t);
                group_ops += 1;
            }

            smooth_hits += 1;
            let rhs_a = fp_n.add(cur_a, cur_a);
            let rhs_b = fp_n.add(cur_b, cur_b);
            if let Some(k) = solver.add_edge(u, v, rhs_a, rhs_b)
                && glued.e1.mul(g_hard, k) == q_hard
            {
                let fmuls = get_fmuls();
                let wall_ns = t0.elapsed().as_nanos() as u64;
                return SolveOutcome {
                    found_k: k,
                    verified: true,
                    group_ops,
                    fmuls,
                    wall_ns,
                    factor_base_size: fb_n,
                    smooth_hits,
                };
            }
        }
    }
    panic!("glued_coset_e2e_solver did not converge");
}

/// Summary of Panel 4A coset-projection conservation audit for one glued curve.
#[derive(Clone, Debug)]
pub struct ConservationAudit {
    pub total_smooth_divisors: u64,
    pub direct_e_hard_hits: u64,
    pub free_r_aux_hits: u64,
    pub forward_conservation_ok: u64,
    pub forward_conservation_violations: u64,
    pub two_way_exact_matches: u64,
    pub hit_rate_ratio: f64,
}

/// Audit exact coset-projection conservation over a factor base F subset C(F_p).
/// Enumerates all unordered pairs {A1, A2} in F x F (with A1 != -A2), checks whether
/// pi1(A1) + pi1(A2) == [2]Q_hard (direct 2-SUM hit) AND whether there exists R_aux in E_aux(F_p)
/// such that D = (A1)+(A2)-D_infty == Phi(Q_hard, R_aux)!
pub fn audit_coset_conservation(
    glued: &GluedGenus2,
    e_aux_order: u64,
    is_odd_order: bool,
    q_targets: &[Point],
    fb_size: usize,
) -> ConservationAudit {
    let (pts, _) = build_factor_base(glued, fb_size);
    let n = pts.len();
    let mut target_set: HashMap<Point, Point> = HashMap::new();
    for &q in q_targets {
        let two_q = glued.e1.double(q);
        target_set.insert(two_q, q);
    }

    // Precompute [2]E_aux(F_p) lookup or halving map for exact check of `exists R_aux`.
    // When e_aux_order is odd (anomalous), [2] is a bijection with inverse ((order+1)/2)*·!
    // When e_aux_order is even (supersingular), enumerate all R_aux in E_aux(F_p) -> [2]R_aux map.
    let mut half_aux_map: HashMap<Point, Vec<Point>> = HashMap::new();
    if !is_odd_order {
        // Enumerate every point R in E_aux(F_p) and record [2]R -> R (up to 4 preimages).
        half_aux_map
            .entry(Point::Infinity)
            .or_default()
            .push(Point::Infinity);
        for x in 0..glued.fp.p {
            let rhs = glued.e2.eval_rhs(x);
            if let Some(y) = glued.fp.sqrt(rhs) {
                let p_pos = Point::Affine(x, y);
                let two_p = glued.e2.double(p_pos);
                half_aux_map.entry(two_p).or_default().push(p_pos);
                if y != 0 {
                    let p_neg = Point::Affine(x, glued.fp.neg(y));
                    let two_n = glued.e2.double(p_neg);
                    half_aux_map.entry(two_n).or_default().push(p_neg);
                }
            }
        }
    }
    let inv2_aux = if is_odd_order {
        e_aux_order.div_ceil(2)
    } else {
        0
    };

    let pi1_pts: Vec<Point> = pts.iter().map(|&(x, y)| glued.pi1(x, y)).collect();
    let pi2_pts: Vec<Point> = pts.iter().map(|&(x, y)| glued.pi2(x, y)).collect();

    let mut total_smooth_divisors = 0u64;
    let mut direct_e_hard_hits = 0u64;
    let mut free_r_aux_hits = 0u64;
    let mut forward_conservation_ok = 0u64;
    let mut forward_conservation_violations = 0u64;
    let mut two_way_exact_matches = 0u64;

    for i in 0..n {
        let a1 = pts[i];
        for j in i..n {
            let a2 = pts[j];
            if a1.0 == a2.0 && glued.fp.add(a1.1, a2.1) == 0 {
                continue;
            }
            total_smooth_divisors += 1;
            let s1 = glued.e1.add(pi1_pts[i], pi1_pts[j]);
            let Some(&q_hard) = target_set.get(&s1) else {
                continue;
            };
            direct_e_hard_hits += 1;

            let d = glued
                .divisor_from_two_points(a1, a2)
                .expect("valid smooth divisor");
            let s2 = glued.e2.add(pi2_pts[i], pi2_pts[j]);

            let realized = if is_odd_order {
                let r_aux = glued.e2.mul(s2, inv2_aux);
                let d_phi = glued.phi(q_hard, r_aux);
                d_phi == d
            } else if let Some(cands) = half_aux_map.get(&s2) {
                cands.iter().any(|&r_aux| glued.phi(q_hard, r_aux) == d)
            } else {
                false
            };

            if realized {
                free_r_aux_hits += 1;
                // Verify forward conservation: Phi_hat(D).0 == [2]Q_hard!
                let (check1, _) = glued.phi_hat(d);
                if check1 == glued.e1.double(q_hard) {
                    forward_conservation_ok += 1;
                } else {
                    forward_conservation_violations += 1;
                }
            }
            if is_odd_order && realized {
                two_way_exact_matches += 1;
            }
        }
    }

    let hit_rate_ratio = if direct_e_hard_hits > 0 {
        free_r_aux_hits as f64 / direct_e_hard_hits as f64
    } else {
        0.0
    };

    ConservationAudit {
        total_smooth_divisors,
        direct_e_hard_hits,
        free_r_aux_hits,
        forward_conservation_ok,
        forward_conservation_violations,
        two_way_exact_matches,
        hit_rate_ratio,
    }
}
