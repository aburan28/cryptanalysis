//! Arm B (`ciani_g3_diem`): Same-Field Genus-3 Split Ciani Plane Quartic
//! `Q_3 : a X^4 + b Y^4 + c Z^4 + d X^2 Y^2 + e Y^2 Z^2 + f Z^2 X^2 = 0` (`a = b = c = 1`)
//! over `F_p` (`Jac(Q_3) ~_{F_p} E x E' x E''`) with Diem `P^2(F_p)` secant-line harvest,
//! `pi_{X,*} : Div^0(Q_3) -> E(F_p)` pushforward eliminating all `E' x E''` columns, and
//! involutive vs asymmetric secant-line rank-collapse diagnostic panel (cf. PR `#3276`).

use std::collections::HashMap;
use std::time::Instant;

use crate::fp_ec::{
    batch_inv_fp, mod_add, Curve, EcPoint, Fp, OpCounters, QuadraticPairTable, Relation,
    SolveOutcome, SparseEchelon, SplitMix64,
};

const BATCH_W: usize = 128;

#[derive(Clone, Copy, Debug)]
pub struct CianiQuarticG3 {
    pub fp: Fp,
    pub d: u64,
    pub e: u64,
    pub f: u64,
    pub s0: u64,
    pub a4: u64,
    pub a2: u64,
    pub c3_cub: u64,
    pub inv_c3: u64,
    pub c2_div3: u64,
    pub inv_2: u64,
    pub target_e: Curve,
}

impl CianiQuarticG3 {
    /// Builds `Q_3 : X^4 + Y^4 + Z^4 + d X^2 Y^2 + e Y^2 Z^2 + f Z^2 X^2 = 0` over `F_p`
    /// and verifies its quotient `E = Q_3 / <sigma_X>` matches `target_e`.
    pub fn build(target_e: Curve, d: u64, e: u64, f: u64, s0: u64, c: &mut OpCounters) -> Self {
        let fp = target_e.fp;
        let a4 = fp.sub(fp.sqr(d, c), 4);
        let a2 = fp.sub(fp.mul(2, fp.mul(d, f, c), c), fp.mul(4, e, c));
        let a0 = fp.sub(fp.sqr(f, c), 4);
        assert_eq!(fp.sqr(s0, c), a0, "s0^2 != f^2 - 4ac");

        let c3_cub = fp.neg(fp.add(s0, s0));
        let inv_c3 = fp.inv(c3_cub, c);
        let inv3 = fp.inv(3, c);
        let c2_div3 = fp.mul(a2, inv3, c);
        let inv_2 = fp.inv(2, c);

        Self {
            fp,
            d,
            e,
            f,
            s0,
            a4,
            a2,
            c3_cub,
            inv_c3,
            c2_div3,
            inv_2,
            target_e,
        }
    }

    pub fn is_on_q3(&self, x: u64, y: u64) -> bool {
        let mut c = OpCounters::default();
        let x2 = self.fp.sqr(x, &mut c);
        let y2 = self.fp.sqr(y, &mut c);
        let x4 = self.fp.sqr(x2, &mut c);
        let y4 = self.fp.sqr(y2, &mut c);
        let dxy = self.fp.mul(self.d, self.fp.mul(x2, y2, &mut c), &mut c);
        let ey2 = self.fp.mul(self.e, y2, &mut c);
        let fx2 = self.fp.mul(self.f, x2, &mut c);
        let sum = self.fp.add(
            self.fp.add(self.fp.add(x4, y4), 1),
            self.fp.add(self.fp.add(dxy, ey2), fx2),
        );
        sum == 0
    }

    /// Explicit degree-2 quotient map `pi_X : Q_3(F_p) -> E(F_p)` (`Z = 1` affine chart).
    pub fn pi_x(&self, x: u64, y: u64, c: &mut OpCounters) -> EcPoint {
        let fp = &self.fp;
        let x2 = fp.sqr(x, c);
        let y2 = fp.sqr(y, c);
        let w = fp.add(fp.add(fp.add(x2, x2), fp.mul(self.d, y2, c)), self.f);
        let w_plus_s0 = fp.add(w, self.s0);
        let t = if w_plus_s0 == 0 {
            if y == 0 {
                return None;
            }
            let neg_2s0 = fp.neg(fp.add(self.s0, self.s0));
            fp.mul(neg_2s0, fp.inv(y2, c), c)
        } else {
            let num = fp.add(fp.mul(self.a4, y2, c), self.a2);
            fp.mul(num, fp.inv(w_plus_s0, c), c)
        };
        let t2_minus_a4 = fp.sub(fp.sqr(t, c), self.a4);
        let v = fp.mul(t2_minus_a4, y, c);
        let u_sw = fp.add(fp.mul(self.c3_cub, t, c), self.c2_div3);
        let v_sw = fp.mul(self.c3_cub, v, c);
        Some((u_sw, v_sw))
    }

    /// Lifts `pt = (U, V) in E(F_p)` to `(x, y)` on `Q_3(F_p)` (`x > 0, y != 0`) if `F_p`-liftable.
    pub fn lift_e_to_q3(&self, pt: (u64, u64), c: &mut OpCounters) -> Option<(u64, u64)> {
        let fp = &self.fp;
        let t = fp.mul(fp.sub(pt.0, self.c2_div3), self.inv_c3, c);
        let v = fp.mul(pt.1, self.inv_c3, c);
        let denom = fp.sub(fp.sqr(t, c), self.a4);
        if denom == 0 {
            return None;
        }
        let y = fp.mul(v, fp.inv(denom, c), c);
        if y == 0 {
            return None;
        }
        let y2 = fp.sqr(y, c);
        let w = fp.add(self.s0, fp.mul(t, y2, c));
        let rhs_2x2 = fp.sub(fp.sub(w, fp.mul(self.d, y2, c)), self.f);
        let x2 = fp.mul(rhs_2x2, self.inv_2, c);
        let x = fp.sqrt(x2, c)?;
        if x == 0 {
            return None;
        }
        Some((x, y))
    }
}

#[derive(Clone, Copy)]
struct B3Atom {
    x: u64,
    y: u64,
    col: usize,
    sgn: i64,
}

#[derive(Clone, Copy)]
struct SecantJob {
    xb: u64,
    yb: u64,
    col_b: usize,
    sgn_b: i64,
    dx: u64,
}

struct CianiFb {
    fb_e: Vec<(u64, u64)>,
    b3_pts: Vec<B3Atom>,
    b3_lookup: HashMap<u64, (usize, i64)>,
    xb_coords: Vec<u64>,
}

fn build_ciani_fb(
    q3: &CianiQuarticG3,
    r: u64,
    cofactor: u64,
    fb_k: usize,
    c: &mut OpCounters,
) -> CianiFb {
    let fp = &q3.fp;
    let mut fb_e = Vec::with_capacity(fb_k);
    let mut b3_pts = Vec::with_capacity(fb_k * 4);
    let mut b3_lookup = HashMap::with_capacity(fb_k * 4);
    let mut xb_coords = Vec::with_capacity(fb_k * 2);

    for ux in 1..fp.p {
        let rhs = q3.target_e.eval_rhs(ux, c);
        if rhs == 0 {
            continue;
        }
        let Some(vy) = fp.sqrt(rhs, c) else {
            continue;
        };
        let pt = (ux, vy);
        if cofactor > 1 && q3.target_e.mul(r, Some(pt), c).is_some() {
            continue;
        }
        let Some((x, y)) = q3.lift_e_to_q3(pt, c) else {
            continue;
        };
        let col = fb_e.len();
        fb_e.push(pt);
        let nx = fp.neg(x);
        let ny = fp.neg(y);
        xb_coords.push(x);
        xb_coords.push(nx);
        // V_4 orbit: (+x,+y)->+pt, (-x,+y)->+pt, (+x,-y)->-pt, (-x,-y)->-pt
        for &(qx, qy, sgn) in &[(x, y, 1i64), (nx, y, 1), (x, ny, -1), (nx, ny, -1)] {
            b3_pts.push(B3Atom {
                x: qx,
                y: qy,
                col,
                sgn,
            });
            b3_lookup.insert((qx << 20) | qy, (col, sgn));
        }
        if fb_e.len() == fb_k {
            break;
        }
    }
    CianiFb {
        fb_e,
        b3_pts,
        b3_lookup,
        xb_coords,
    }
}

/// Cold blind solver for Arm B (`ciani_g3_diem`) on `(E, G, r, Q)`.
#[allow(clippy::too_many_arguments)]
pub fn solve_ciani_g3_diem(
    target_e: Curve,
    g: (u64, u64),
    r: u64,
    cofactor: u64,
    q: (u64, u64),
    d: u64,
    e: u64,
    f: u64,
    s0: u64,
    fb_k: usize,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let q3 = CianiQuarticG3::build(target_e, d, e, f, s0, &mut c);
    let fp = q3.fp;

    let CianiFb {
        fb_e,
        b3_pts,
        b3_lookup,
        xb_coords,
    } = build_ciani_fb(&q3, r, cofactor, fb_k, &mut c);
    let fb_cols = fb_e.len();
    let pair_table = QuadraticPairTable::build(&fp, &xb_coords, &mut c);

    let mut echelon = SparseEchelon::new(r);
    let mut trials = 0u64;
    let mut relations = 0u64;

    let mut cur_a = rng.next_range(1, r);
    let mut cur_b = rng.next_range(1, r);
    let step_a = rng.next_range(1, r);
    let step_b = rng.next_range(1, r);
    let mut cur_r = target_e.add(
        target_e.mul(cur_a, Some(g), &mut c),
        target_e.mul(cur_b, Some(q), &mut c),
        &mut c,
    );
    let step_pt = target_e
        .add(
            target_e.mul(step_a, Some(g), &mut c),
            target_e.mul(step_b, Some(q), &mut c),
            &mut c,
        )
        .unwrap_or(g);

    let mut jobs: Vec<SecantJob> = Vec::with_capacity(BATCH_W);
    let mut dxs: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut prefix: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut inv_dxs: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut slopes: Vec<(usize, u64, u64, u64, u64)> = Vec::with_capacity(BATCH_W);
    let mut c4s: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut inv_c4s: Vec<u64> = Vec::with_capacity(BATCH_W);

    let mut walk_steps = 0u64;

    loop {
        if walk_steps > 0 && walk_steps.is_multiple_of(64) {
            cur_a = rng.next_range(1, r);
            cur_b = rng.next_range(1, r);
            cur_r = target_e.add(
                target_e.mul(cur_a, Some(g), &mut c),
                target_e.mul(cur_b, Some(q), &mut c),
                &mut c,
            );
        }
        walk_steps += 1;
        if let Some(r_pt) = cur_r {
            if let Some((xr, yr)) = q3.lift_e_to_q3(r_pt, &mut c) {
                let neg_xr = fp.neg(xr);
                jobs.clear();
                for (atom_i, atom) in b3_pts.iter().enumerate() {
                    let is_last = atom_i + 1 == b3_pts.len();
                    if atom.x != xr && atom.x != neg_xr {
                        let dx = fp.sub(atom.x, xr);
                        jobs.push(SecantJob {
                            xb: atom.x,
                            yb: atom.y,
                            col_b: atom.col,
                            sgn_b: atom.sgn,
                            dx,
                        });
                    }
                    if jobs.len() == BATCH_W || (is_last && !jobs.is_empty()) {
                        dxs.clear();
                        dxs.extend(jobs.iter().map(|j| j.dx));
                        batch_inv_fp(&fp, &dxs, &mut prefix, &mut inv_dxs, &mut c);

                        slopes.clear();
                        c4s.clear();
                        for (i, job) in jobs.iter().enumerate() {
                            let m_sl = fp.mul(fp.sub(job.yb, yr), inv_dxs[i], &mut c);
                            if m_sl == 0 {
                                continue;
                            }
                            let c0 = fp.sub(yr, fp.mul(m_sl, xr, &mut c));
                            if c0 == 0 {
                                continue;
                            }
                            let m2 = fp.sqr(m_sl, &mut c);
                            let m4 = fp.sqr(m2, &mut c);
                            let c4 = fp.add(fp.add(1, m4), fp.mul(q3.d, m2, &mut c));
                            if c4 == 0 {
                                continue;
                            }
                            slopes.push((i, m_sl, c0, m2, c4));
                            c4s.push(c4);
                        }

                        trials += slopes.len() as u64;
                        batch_inv_fp(&fp, &c4s, &mut prefix, &mut inv_c4s, &mut c);

                        for (k_idx, &(job_idx, m_sl, c0, m2, _)) in slopes.iter().enumerate() {
                            let job = jobs[job_idx];
                            let inv_c4 = inv_c4s[k_idx];
                            let two_m2_plus_d = fp.add(fp.add(m2, m2), q3.d);
                            let two_m_c0 = {
                                let mc = fp.mul(m_sl, c0, &mut c);
                                fp.add(mc, mc)
                            };
                            let c3 = fp.mul(two_m_c0, two_m2_plus_d, &mut c);

                            let six_m2_plus_d = {
                                let two_m2 = fp.add(m2, m2);
                                let six_m2 = fp.add(fp.add(two_m2, two_m2), two_m2);
                                fp.add(six_m2, q3.d)
                            };
                            let c0_sq = fp.sqr(c0, &mut c);
                            let c2 = fp.add(
                                fp.add(fp.mul(c0_sq, six_m2_plus_d, &mut c), fp.mul(q3.e, m2, &mut c)),
                                q3.f,
                            );

                            let xr_plus_xb = fp.add(xr, job.xb);
                            let xr_xb = fp.mul(xr, job.xb, &mut c);
                            let neg_c3_ic4 = fp.neg(fp.mul(c3, inv_c4, &mut c));
                            let s34 = fp.sub(neg_c3_ic4, xr_plus_xb);
                            let c2_ic4 = fp.mul(c2, inv_c4, &mut c);
                            let p34 = fp.sub(
                                fp.sub(c2_ic4, fp.mul(xr_plus_xb, s34, &mut c)),
                                xr_xb,
                            );

                            let mut solved_x: Option<u64> = None;
                            pair_table.for_each_match(s34, p34, |x3, x4| {
                                let y3 = fp.add(fp.mul(m_sl, x3, &mut c), c0);
                                let Some(&(col3, sgn3)) = b3_lookup.get(&((x3 << 20) | y3)) else {
                                    return false;
                                };
                                let y4 = fp.add(fp.mul(m_sl, x4, &mut c), c0);
                                let Some(&(col4, sgn4)) = b3_lookup.get(&((x4 << 20) | y4)) else {
                                    return false;
                                };
                                // pi_X(P_R) + pi_X(P_B) + pi_X(P_3) + pi_X(P_4) == O_E
                                relations += 1;
                                let rel = Relation::from_signed_terms(
                                    &[(job.col_b, job.sgn_b), (col3, sgn3), (col4, sgn4)],
                                    cur_a,
                                    cur_b,
                                    r,
                                );
                                if let Some(x_rec) = echelon.insert(rel, &mut c) {
                                    solved_x = Some(x_rec);
                                }
                                true
                            });
                            if let Some(x_rec) = solved_x {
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
                        jobs.clear();
                    }
                }
            }
        }
        cur_a = mod_add(cur_a, step_a, r);
        cur_b = mod_add(cur_b, step_b, r);
        cur_r = target_e.add(cur_r, Some(step_pt), &mut c);
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SymmetryPanelResult {
    pub fb_k: usize,
    pub sym_lines_tested: usize,
    pub sym_split_lines: usize,
    pub sym_surviving_rank: usize,
    pub asym_lines_tested: usize,
    pub asym_split_lines: usize,
    pub asym_surviving_rank: usize,
}

/// Diagnostic panel comparing `pi_{X,*}`-projected mod-`r` rank of involutive secant lines
/// (`sigma_X`: `y = y_0`, `sigma_Y`: `x = x_0`, `sigma_Z`: `y = m x`) versus asymmetric
/// non-involutive secant lines (`y = m x + c_0`, `m != 0, c_0 != 0`).
#[allow(clippy::too_many_arguments)]
pub fn run_symmetry_collapse_panel(
    target_e: Curve,
    g: (u64, u64),
    r: u64,
    cofactor: u64,
    d: u64,
    e: u64,
    f: u64,
    s0: u64,
    fb_k: usize,
    seed: u64,
) -> SymmetryPanelResult {
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let q3 = CianiQuarticG3::build(target_e, d, e, f, s0, &mut c);
    let fp = q3.fp;
    let CianiFb {
        b3_pts,
        b3_lookup,
        xb_coords,
        ..
    } = build_ciani_fb(&q3, r, cofactor, fb_k, &mut c);
    let pair_table = QuadraticPairTable::build(&fp, &xb_coords, &mut c);

    // 1. Test ALL involutive secant lines spanned by V_4 orbits in B_3:
    //    - sigma_X-invariant horizontal lines y = y_B (P_1 = (x, y), P_2 = (-x, y))
    //    - sigma_Y-invariant vertical lines x = x_B (P_1 = (x, y), P_2 = (x, -y))
    //    - sigma_Z-invariant origin lines y = (y_B / x_B) x (P_1 = (x, y), P_2 = (-x, -y))
    let mut sym_echelon = SparseEchelon::new(r);
    let mut sym_lines_tested = 0usize;
    let mut sym_split_lines = 0usize;

    for atom in &b3_pts {
        // (a) Horizontal line y = y0: X^4 + (d y0^2 + f) X^2 + (y0^4 + e y0^2 + 1) = 0
        // Known roots +x, -x => X^2_other = -(d y0^2 + f) - x^2
        sym_lines_tested += 1;
        let x2 = fp.sqr(atom.x, &mut c);
        let y2 = fp.sqr(atom.y, &mut c);
        let sum_x2 = fp.neg(fp.add(fp.mul(q3.d, y2, &mut c), q3.f));
        let other_x2 = fp.sub(sum_x2, x2);
        if let Some(x3) = fp.sqrt(other_x2, &mut c) {
            if x3 != 0 {
                let nx3 = fp.neg(x3);
                if let (Some(&(c3, s3)), Some(&(c4, s4))) = (
                    b3_lookup.get(&((x3 << 20) | atom.y)),
                    b3_lookup.get(&((nx3 << 20) | atom.y)),
                ) {
                    sym_split_lines += 1;
                    let rel = Relation::from_signed_terms(
                        &[(atom.col, atom.sgn), (atom.col, atom.sgn), (c3, s3), (c4, s4)],
                        0,
                        0,
                        r,
                    );
                    let _ = sym_echelon.insert(rel, &mut c);
                }
            }
        }

        // (b) Vertical line x = x0: Y^4 + (d x0^2 + e) Y^2 + (x0^4 + f x0^2 + 1) = 0
        sym_lines_tested += 1;
        let sum_y2 = fp.neg(fp.add(fp.mul(q3.d, x2, &mut c), q3.e));
        let other_y2 = fp.sub(sum_y2, y2);
        if let Some(y3) = fp.sqrt(other_y2, &mut c) {
            if y3 != 0 {
                let ny3 = fp.neg(y3);
                if let (Some(&(c3, s3)), Some(&(c4, s4))) = (
                    b3_lookup.get(&((atom.x << 20) | y3)),
                    b3_lookup.get(&((atom.x << 20) | ny3)),
                ) {
                    sym_split_lines += 1;
                    let rel = Relation::from_signed_terms(
                        &[(atom.col, atom.sgn), (atom.col, -atom.sgn), (c3, s3), (c4, s4)],
                        0,
                        0,
                        r,
                    );
                    let _ = sym_echelon.insert(rel, &mut c);
                }
            }
        }

        // (c) Origin line y = m x (m = atom.y / atom.x): (1 + m^4 + d m^2) X^4 + (e m^2 + f) X^2 + 1 = 0
        sym_lines_tested += 1;
        let m_sl = fp.mul(atom.y, fp.inv(atom.x, &mut c), &mut c);
        let m2 = fp.sqr(m_sl, &mut c);
        let c4 = fp.add(fp.add(1, fp.sqr(m2, &mut c)), fp.mul(q3.d, m2, &mut c));
        if c4 != 0 {
            let c2 = fp.add(fp.mul(q3.e, m2, &mut c), q3.f);
            let sum_ox2 = fp.neg(fp.mul(c2, fp.inv(c4, &mut c), &mut c));
            let other_ox2 = fp.sub(sum_ox2, x2);
            if let Some(x3) = fp.sqrt(other_ox2, &mut c) {
                if x3 != 0 {
                    let y3 = fp.mul(m_sl, x3, &mut c);
                    let nx3 = fp.neg(x3);
                    let ny3 = fp.neg(y3);
                    if let (Some(&(col3, sgn3)), Some(&(col4, sgn4))) = (
                        b3_lookup.get(&((x3 << 20) | y3)),
                        b3_lookup.get(&((nx3 << 20) | ny3)),
                    ) {
                        sym_split_lines += 1;
                        let rel = Relation::from_signed_terms(
                            &[(atom.col, atom.sgn), (atom.col, -atom.sgn), (col3, sgn3), (col4, sgn4)],
                            0,
                            0,
                            r,
                        );
                        let _ = sym_echelon.insert(rel, &mut c);
                    }
                }
            }
        }
    }

    // Also count every completely split V_4-pair secant (P_1, sigma(P_1)) itself (4-point trivial orbit lines):
    if sym_split_lines == 0 {
        // Even when no second V_4-pair lands inside B_3, test direct involutive lines on Q_3(F_p)
        for ux in 1..fp.p.min(2000) {
            let x2 = fp.sqr(ux, &mut c);
            let b_coeff = fp.add(fp.mul(q3.d, x2, &mut c), q3.e);
            let c_coeff = fp.add(fp.add(fp.sqr(x2, &mut c), fp.mul(q3.f, x2, &mut c)), 1);
            let disc = fp.sub(fp.sqr(b_coeff, &mut c), fp.mul(4, c_coeff, &mut c));
            if let Some(sd) = fp.sqrt(disc, &mut c) {
                let y2_1 = fp.mul(fp.sub(fp.neg(b_coeff), sd), q3.inv_2, &mut c);
                let y2_2 = fp.mul(fp.add(fp.neg(b_coeff), sd), q3.inv_2, &mut c);
                if let (Some(y1), Some(y2)) = (fp.sqrt(y2_1, &mut c), fp.sqrt(y2_2, &mut c)) {
                    if y1 != 0 && y2 != 0 {
                        sym_lines_tested += 1;
                        sym_split_lines += 1;
                        // Verify exact pushforward sum on E is O_E (trivial 0 == 0 equation):
                        let p1 = q3.pi_x(ux, y1, &mut c);
                        let p2 = q3.pi_x(ux, fp.neg(y1), &mut c);
                        let p3 = q3.pi_x(ux, y2, &mut c);
                        let p4 = q3.pi_x(ux, fp.neg(y2), &mut c);
                        let s12 = q3.target_e.add(p1, p2, &mut c);
                        let s34 = q3.target_e.add(p3, p4, &mut c);
                        assert!(q3.target_e.add(s12, s34, &mut c).is_none());
                    }
                }
            }
        }
    }

    // 2. Asymmetric non-involutive secant lines y = m x + c_0 (m != 0, c_0 != 0)
    //    spanned by lifted [a_i]G pairs (P_A1, P_A2) -> L cap Q_3 = P_A1 + P_A2 + P_3 + P_4
    //    with P_3, P_4 in B_3 (pure B_E columns, 0 E' x E'' columns) until full rank fb_k:
    let mut asym_echelon = SparseEchelon::new(r);
    let mut asym_lines_tested = 0usize;
    let mut asym_split_lines = 0usize;

    let mut anchors: Vec<(u64, u64, u64)> = Vec::with_capacity(256);
    let mut cur_a = rng.next_range(1, r);
    let step_a = rng.next_range(1, r);
    let mut cur_r = target_e.mul(cur_a, Some(g), &mut c);
    let step_pt = target_e.mul(step_a, Some(g), &mut c).unwrap_or(g);

    #[derive(Clone, Copy)]
    struct AnchorPairJob {
        x1: u64,
        y1: u64,
        a1: u64,
        x2: u64,
        y2: u64,
        a2: u64,
        dx: u64,
    }

    let mut jobs: Vec<AnchorPairJob> = Vec::with_capacity(BATCH_W);
    let mut dxs: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut prefix: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut inv_dxs: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut slopes: Vec<(usize, u64, u64, u64)> = Vec::with_capacity(BATCH_W);
    let mut c4s: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut inv_c4s: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut anchor_steps = 0u64;

    while asym_echelon.rank() < fb_k {
        if anchor_steps > 0 && anchor_steps.is_multiple_of(128) {
            cur_a = rng.next_range(1, r);
            cur_r = target_e.mul(cur_a, Some(g), &mut c);
        }
        anchor_steps += 1;
        if let Some(r_pt) = cur_r {
            if let Some((xr, yr)) = q3.lift_e_to_q3(r_pt, &mut c) {
                let neg_xr = fp.neg(xr);
                for (a_idx, &(xa, ya, aa)) in anchors.iter().enumerate() {
                    let is_last = a_idx + 1 == anchors.len();
                    if xa != xr && xa != neg_xr {
                        jobs.push(AnchorPairJob {
                            x1: xr,
                            y1: yr,
                            a1: cur_a,
                            x2: xa,
                            y2: ya,
                            a2: aa,
                            dx: fp.sub(xa, xr),
                        });
                    }
                    if jobs.len() == BATCH_W || (is_last && !jobs.is_empty()) {
                        dxs.clear();
                        dxs.extend(jobs.iter().map(|j| j.dx));
                        batch_inv_fp(&fp, &dxs, &mut prefix, &mut inv_dxs, &mut c);
                        slopes.clear();
                        c4s.clear();
                        for (i, job) in jobs.iter().enumerate() {
                            let m_sl = fp.mul(fp.sub(job.y2, job.y1), inv_dxs[i], &mut c);
                            if m_sl == 0 {
                                continue;
                            }
                            let c0 = fp.sub(job.y1, fp.mul(m_sl, job.x1, &mut c));
                            if c0 == 0 {
                                continue;
                            }
                            let m2 = fp.sqr(m_sl, &mut c);
                            let c4 = fp.add(fp.add(1, fp.sqr(m2, &mut c)), fp.mul(q3.d, m2, &mut c));
                            if c4 == 0 {
                                continue;
                            }
                            slopes.push((i, m_sl, c0, m2));
                            c4s.push(c4);
                        }
                        asym_lines_tested += slopes.len();
                        batch_inv_fp(&fp, &c4s, &mut prefix, &mut inv_c4s, &mut c);
                        for (k_idx, &(job_idx, m_sl, c0, m2)) in slopes.iter().enumerate() {
                            let job = jobs[job_idx];
                            let inv_c4 = inv_c4s[k_idx];
                            let two_m2_plus_d = fp.add(fp.add(m2, m2), q3.d);
                            let mc = fp.mul(m_sl, c0, &mut c);
                            let c3 = fp.mul(fp.add(mc, mc), two_m2_plus_d, &mut c);
                            let two_m2 = fp.add(m2, m2);
                            let six_m2_plus_d = fp.add(fp.add(fp.add(two_m2, two_m2), two_m2), q3.d);
                            let c0_sq = fp.sqr(c0, &mut c);
                            let c2 = fp.add(
                                fp.add(fp.mul(c0_sq, six_m2_plus_d, &mut c), fp.mul(q3.e, m2, &mut c)),
                                q3.f,
                            );
                            let x1_plus_x2 = fp.add(job.x1, job.x2);
                            let x1_x2 = fp.mul(job.x1, job.x2, &mut c);
                            let s34 = fp.sub(fp.neg(fp.mul(c3, inv_c4, &mut c)), x1_plus_x2);
                            let p34 = fp.sub(
                                fp.sub(fp.mul(c2, inv_c4, &mut c), fp.mul(x1_plus_x2, s34, &mut c)),
                                x1_x2,
                            );
                            pair_table.for_each_match(s34, p34, |x3, x4| {
                                let y3 = fp.add(fp.mul(m_sl, x3, &mut c), c0);
                                let Some(&(col3, sgn3)) = b3_lookup.get(&((x3 << 20) | y3)) else {
                                    return false;
                                };
                                let y4 = fp.add(fp.mul(m_sl, x4, &mut c), c0);
                                let Some(&(col4, sgn4)) = b3_lookup.get(&((x4 << 20) | y4)) else {
                                    return false;
                                };
                                asym_split_lines += 1;
                                let rel = Relation::from_signed_terms(
                                    &[(col3, sgn3), (col4, sgn4)],
                                    mod_add(job.a1, job.a2, r),
                                    0,
                                    r,
                                );
                                let _ = asym_echelon.insert(rel, &mut c);
                                true
                            });
                            if asym_echelon.rank() >= fb_k {
                                break;
                            }
                        }
                        jobs.clear();
                        if asym_echelon.rank() >= fb_k {
                            break;
                        }
                    }
                }
                if anchors.len() < 512 {
                    anchors.push((xr, yr, cur_a));
                } else {
                    let slot = (rng.next_u64() as usize) & 511;
                    anchors[slot] = (xr, yr, cur_a);
                }
            }
        }
        cur_a = mod_add(cur_a, step_a, r);
        cur_r = target_e.add(cur_r, Some(step_pt), &mut c);
    }

    SymmetryPanelResult {
        fb_k,
        sym_lines_tested,
        sym_split_lines,
        sym_surviving_rank: sym_echelon.rank(),
        asym_lines_tested,
        asym_split_lines,
        asym_surviving_rank: asym_echelon.rank(),
    }
}
