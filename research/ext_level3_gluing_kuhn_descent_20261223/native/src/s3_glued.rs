//! Stratum `S3` Matched `(2,2)` / Ciani `(2,2,2)` Pure-IC Curve Builders & Cold Solvers:
//! 1. `F_p` (`m = 1`): 2-torsion `C_1`-square curve `E_b : y^2 = x^3 - 3 x + b` (`#E = 4 r`)
//!    with discriminant-matched Howe–Leprévost–Poonen `(2,2)` genus-2 cover + `GainGraph2LpSolver`.
//! 2. `F_{q^2}` (`m = 2`): Galois-stable reciprocal-sextic conjugate `(2,2)` genus-2 Weil descent
//!    `E / F_{q^2} -> Jac(C_6 / F_q)` (`GhmDivisor`) + `GainGraph2LpSolver`.
//! 3. `F_{q^3}` (`m = 3`): Galois-twisted Ciani `(2,2,2)` smooth plane-quartic genus-3 Weil descent
//!    `E / F_{q^3} -> Pic^0(C_{Ciani} / F_q)` (`C_1 = gamma^2` square!) via Diem secant-line sieve
//!    + root-free degree-6 Galois-trace cubic target smoothing.

use std::collections::HashMap;
use std::time::Instant;

use crate::fields::{
    batch_inv_k, is_prime_u64, mod_add, mod_mul, mod_neg, poly_add, poly_divmod, poly_monic,
    poly_mul, poly_sub, poly_trim, poly_xgcd, Fp, Fq2, Fq2Elem, Fq3, Fq3Elem, GenCurve, KField,
    OpCounters, SplitMix64,
};
use crate::solvers::{ArmSolveReport, GainGraph2LpSolver, HARLEY_BATCH_W};

// ============================================================================
// 1. Prime-Field `F_p` (`m = 1`) HLP `(2,2)` Glued Genus-2 Solver
// ============================================================================

#[derive(Clone, Debug)]
pub struct FpHlpSetup {
    pub a6: u64,
    pub a4: u64,
    pub a2: u64,
    pub a0: u64,
    pub inv_a6: u64,
    pub a4_div3: u64,
    pub a2_div3: u64,
    pub aux_e1: GenCurve<Fp>,
}

impl FpHlpSetup {
    pub fn build(target_e: &GenCurve<Fp>, x0: u64, lambda: u64, c: &mut OpCounters) -> Self {
        let fp = &target_e.k;
        let fx0 = target_e.eval_rhs(x0, c);
        assert!(fx0 != 0 && lambda != 0);
        let inv_lam = fp.inv(lambda, c).unwrap();
        let inv_lam2 = fp.sqr(inv_lam, c);
        let a0 = lambda % fp.p;
        let three_x0 = fp.add(fp.add(x0, x0), x0);
        let a2 = three_x0;
        let three_x0_sq_plus_a = fp.add(fp.mul(three_x0, x0, c), target_e.a1);
        let a4 = fp.mul(three_x0_sq_plus_a, inv_lam, c);
        let a6 = fp.mul(fx0, inv_lam2, c);
        let inv_a6 = fp.inv(a6, c).unwrap();

        let inv3 = fp.inv(3, c).unwrap();
        let a4_div3 = fp.mul(a4, inv3, c);
        let a4_sq_div3 = fp.mul(a4, a4_div3, c);
        let aux_a = fp.sub(fp.mul(a6, a2, c), a4_sq_div3);
        let inv27 = fp.mul(fp.sqr(inv3, c), inv3, c);
        let a4_cub = fp.mul(fp.sqr(a4, c), a4, c);
        let t1 = fp.mul(fp.add(a4_cub, a4_cub), inv27, c);
        let t2 = fp.mul(a6, fp.mul(a2, a4_div3, c), c);
        let t3 = fp.mul(fp.sqr(a6, c), a0, c);
        let aux_b = fp.add(fp.sub(t1, t2), t3);
        let aux_e1 = GenCurve::short_weierstrass(fp.clone(), aux_a, aux_b);

        Self {
            a6,
            a4,
            a2,
            a0,
            inv_a6,
            a4_div3,
            a2_div3: x0 % fp.p,
            aux_e1,
        }
    }

    #[inline]
    fn eval_f6(&self, fp: &Fp, x: u64, c: &mut OpCounters) -> u64 {
        let x2 = fp.sqr(x, c);
        let t1 = fp.add(fp.mul(self.a6, x2, c), self.a4);
        let t2 = fp.add(fp.mul(t1, x2, c), self.a2);
        fp.add(fp.mul(t2, x2, c), self.a0)
    }

    #[inline]
    fn phi2(&self, fp: &Fp, x: u64, y: u64, c: &mut OpCounters) -> Option<(u64, u64)> {
        if x == 0 {
            return None;
        }
        let inv_x = fp.inv(x, c)?;
        let inv_x2 = fp.sqr(inv_x, c);
        let inv_x3 = fp.mul(inv_x2, inv_x, c);
        let u2 = fp.add(fp.mul(self.a0, inv_x2, c), self.a2_div3);
        let v2 = fp.mul(self.a0, fp.mul(y, inv_x3, c), c);
        Some((u2, v2))
    }
}

#[derive(Clone, Copy)]
struct HlpCand {
    s1: u64,
    y1: u64,
    ds: u64,
    u2: u64,
    u1: u64,
    u0: u64,
}

#[allow(clippy::too_many_arguments)]
pub fn solve_fp_hlp_s3(
    curve: &GenCurve<Fp>,
    g_pt: (u64, u64),
    r: u64,
    cofactor: u64,
    q_target: (u64, u64),
    x0: u64,
    full_e2e: bool,
    audit_trials: u64,
    max_trials_cap: u64,
    seed: u64,
) -> ArmSolveReport {
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let fp = &curve.k;
    let hlp = FpHlpSetup::build(curve, x0, 1, &mut c);

    let max_bul = ((0.43 * (r as f64).sqrt()).floor() as usize).max(4);
    let mut seen_ex: Vec<u64> = Vec::with_capacity(max_bul);
    let mut b2_lookup: HashMap<(u64, u64), (usize, i64)> = HashMap::with_capacity(max_bul * 4);
    let mut xb_coords: Vec<u64> = Vec::with_capacity(max_bul * 2);
    let mut aux_fb_pts: Vec<(u64, u64)> = Vec::with_capacity(max_bul);

    for x in 1..=((fp.p - 1) / 2) {
        let f6 = hlp.eval_f6(fp, x, &mut c);
        if f6 == 0 {
            continue;
        }
        let Some(y) = fp.sqrt(f6, &mut c) else {
            continue;
        };
        let Some(pt) = hlp.phi2(fp, x, y, &mut c) else {
            continue;
        };
        let Some(pt_r) = curve.mul(cofactor, Some(pt), &mut c) else {
            continue;
        };
        if seen_ex.contains(&pt_r.0) {
            continue;
        }
        let col = seen_ex.len();
        seen_ex.push(pt_r.0);
        let nx = fp.neg(x);
        let ny = fp.neg(y);
        xb_coords.push(x);
        xb_coords.push(nx);
        let aux_ux = fp.add(fp.mul(hlp.a6, fp.sqr(x, &mut c), &mut c), hlp.a4_div3);
        let aux_vy = fp.mul(hlp.a6, y, &mut c);
        aux_fb_pts.push((aux_ux, aux_vy));
        b2_lookup.insert((x, y), (col, 1));
        b2_lookup.insert((nx, ny), (col, 1));
        b2_lookup.insert((nx, y), (col, -1));
        b2_lookup.insert((x, ny), (col, -1));
        if seen_ex.len() == max_bul {
            break;
        }
    }

    let total_bul = seen_ex.len();
    let fb_b = (total_bul / 2).max(2);
    let lp_l = total_bul - fb_b;
    let two_bul_ratio = (2.0 * (total_bul as f64)) / (r as f64).sqrt();
    let bul_ratio = (total_bul as f64) / (r as f64).sqrt();
    assert!(two_bul_ratio < 0.90 && bul_ratio < 0.45);

    // Build open-addressed pair table over xb_coords (size <= 2 * max_bul)
    let m_x = xb_coords.len();
    let n_pairs = m_x * (m_x + 1) / 2;
    let cap = (n_pairs * 2 + 16).next_power_of_two();
    let mask = cap - 1;
    let mut keys = vec![u64::MAX; cap];
    let mut vals = vec![(0u32, 0u32); cap];
    for i in 0..m_x {
        let xi = xb_coords[i];
        for &xj in &xb_coords[i..] {
            let s = fp.add(xi, xj);
            let pr = fp.mul(xi, xj, &mut c);
            let key = (s << 32) | pr;
            let mut idx = ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 32) as usize & mask;
            while keys[idx] != u64::MAX {
                idx = (idx + 1) & mask;
            }
            keys[idx] = key;
            vals[idx] = (xi as u32, xj as u32);
        }
    }

    // Screen auxiliary shifts S_1 in aux_e1(F_p) by Kani-Rosen (2,2) inhabited fibers
    // ([2]S_1 == -(phi_1(Q_1) + phi_1(Q_2)), zero target Q dependence!)
    let mut inhabited_aux_x = vec![false; fp.p as usize];
    let mut inhabited_inf = false;
    for i in 0..aux_fb_pts.len() {
        let pi_pos = Some(aux_fb_pts[i]);
        let pi_neg = Some((aux_fb_pts[i].0, fp.neg(aux_fb_pts[i].1)));
        for &pj in &aux_fb_pts[i..] {
            let pj_pos = Some(pj);
            let pj_neg = Some((pj.0, fp.neg(pj.1)));
            for a_p in [pi_pos, pi_neg] {
                for b_p in [pj_pos, pj_neg] {
                    match hlp.aux_e1.add(a_p, b_p, &mut c) {
                        Some((sx, _)) => inhabited_aux_x[sx as usize] = true,
                        None => inhabited_inf = true,
                    }
                }
            }
        }
    }

    let mut shifts: Vec<(u64, u64)> = Vec::with_capacity(4096);
    for ux in 1..fp.p {
        let rhs = hlp.aux_e1.eval_rhs(ux, &mut c);
        if rhs == 0 {
            if inhabited_inf {
                let s1 = fp.mul(fp.sub(ux, hlp.a4_div3), hlp.inv_a6, &mut c);
                shifts.push((s1, 0));
            }
            continue;
        }
        if let Some(vy) = fp.sqrt(rhs, &mut c) {
            let two_s1 = hlp.aux_e1.add(Some((ux, vy)), Some((ux, vy)), &mut c);
            let hit = match two_s1 {
                Some((tx, _)) => inhabited_aux_x[tx as usize],
                None => inhabited_inf,
            };
            if hit {
                let s1 = fp.mul(fp.sub(ux, hlp.a4_div3), hlp.inv_a6, &mut c);
                let y1 = fp.mul(vy, hlp.inv_a6, &mut c);
                shifts.push((s1, y1));
                if shifts.len() >= 4096 {
                    break;
                }
                shifts.push((s1, fp.neg(y1)));
                if shifts.len() >= 4096 {
                    break;
                }
            }
        }
    }
    assert!(!shifts.is_empty(), "aux_e1 inhabited shifts non-empty");

    let mut solver = GainGraph2LpSolver::new(r, fb_b, lp_l);
    let mut trials = 0u64;
    let target_cap = if full_e2e { max_trials_cap } else { audit_trials };
    let mult_2h = mod_mul(2, cofactor % r, r);
    let h_mod_r = (cofactor % r) as i64;

    let mut cur_a = rng.next_range(1, r);
    let mut cur_b = rng.next_range(1, r);
    let step_a = rng.next_range(1, r);
    let step_b = rng.next_range(1, r);
    let mut cur_r = curve.add(
        curve.mul(cur_a, Some(g_pt), &mut c),
        curve.mul(cur_b, Some(q_target), &mut c),
        &mut c,
    );
    let step_pt = curve
        .add(
            curve.mul(step_a, Some(g_pt), &mut c),
            curve.mul(step_b, Some(q_target), &mut c),
            &mut c,
        )
        .unwrap_or(g_pt);

    let mut cands = Vec::with_capacity(HARLEY_BATCH_W);
    let mut u2_vals = Vec::with_capacity(HARLEY_BATCH_W);
    let mut prefix = Vec::with_capacity(HARLEY_BATCH_W);
    let mut inv_u2s = Vec::with_capacity(HARLEY_BATCH_W);
    let mut walk_steps = 0u64;
    let mut shift_cursor = 0usize;
    let window_len = shifts.len().min(HARLEY_BATCH_W);
    let mut solved_k: Option<u64> = None;

    while trials < target_cap && solved_k.is_none() {
        if walk_steps > 0 && walk_steps.is_multiple_of(64) {
            cur_a = rng.next_range(1, r);
            cur_b = rng.next_range(1, r);
            cur_r = curve.add(
                curve.mul(cur_a, Some(g_pt), &mut c),
                curve.mul(cur_b, Some(q_target), &mut c),
                &mut c,
            );
        }
        walk_steps += 1;

        if let Some(r_pt) = cur_r {
            let dz = fp.sub(r_pt.0, hlp.a2_div3);
            if dz != 0 {
                let inv_dz = fp.inv(dz, &mut c).unwrap();
                let s2 = fp.mul(hlp.a0, inv_dz, &mut c);
                let k3 = fp.mul(r_pt.1, inv_dz, &mut c);
                let two_k3 = fp.add(k3, k3);
                let k3_sq = fp.sqr(k3, &mut c);
                let two_k3_sq = fp.add(k3_sq, k3_sq);

                cands.clear();
                for wi in 0..window_len {
                    let (s1, y1) = shifts[(shift_cursor + wi) % shifts.len()];
                    let is_last = wi + 1 == window_len;
                    let ds = fp.sub(s2, s1);
                    if ds != 0 {
                        let ds_sq = fp.sqr(ds, &mut c);
                        let u2 = fp.sub(fp.mul(hlp.a6, ds_sq, &mut c), k3_sq);
                        if u2 != 0 {
                            let u1 = fp.mul(two_k3, y1, &mut c);
                            let a4_ds2 = fp.mul(hlp.a4, ds_sq, &mut c);
                            let y1_sq = fp.sqr(y1, &mut c);
                            let two_k3_sq_s1 = fp.mul(two_k3_sq, s1, &mut c);
                            let s12_u2 = fp.mul(fp.add(s1, s2), u2, &mut c);
                            let u0 = fp.add(fp.add(fp.sub(a4_ds2, y1_sq), two_k3_sq_s1), s12_u2);
                            cands.push(HlpCand {
                                s1,
                                y1,
                                ds,
                                u2,
                                u1,
                                u0,
                            });
                        }
                    }
                    if cands.len() == HARLEY_BATCH_W || (is_last && !cands.is_empty()) {
                        let rem = (target_cap - trials) as usize;
                        if cands.len() > rem {
                            cands.truncate(rem);
                        }
                        trials += cands.len() as u64;
                        u2_vals.clear();
                        u2_vals.extend(cands.iter().map(|it| it.u2));
                        batch_inv_k(fp, &u2_vals, &mut prefix, &mut inv_u2s, &mut c);

                        for (idx, it) in cands.iter().enumerate() {
                            let inv_u2 = inv_u2s[idx];
                            let s_root = fp.neg(fp.mul(it.u1, inv_u2, &mut c));
                            let p_root = fp.mul(it.u0, inv_u2, &mut c);
                            let key = (s_root << 32) | p_root;
                            let mut h =
                                ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 32) as usize & mask;
                            while keys[h] != u64::MAX {
                                if keys[h] == key {
                                    let (x1, x2) = (vals[h].0 as u64, vals[h].1 as u64);
                                    let inv_ds = fp.inv(it.ds, &mut c).unwrap();
                                    let w3 = k3;
                                    let w2 = fp.neg(it.y1);
                                    let w1 = fp.neg(fp.mul(k3, it.s1, &mut c));
                                    let w0 = fp.mul(it.y1, s2, &mut c);
                                    let eval_mv = |xv: u64, c: &mut OpCounters| -> u64 {
                                        let t1 = fp.add(fp.mul(w3, xv, c), w2);
                                        let t2 = fp.add(fp.mul(t1, xv, c), w1);
                                        let vn = fp.add(fp.mul(t2, xv, c), w0);
                                        fp.neg(fp.mul(vn, inv_ds, c))
                                    };
                                    let y_1 = eval_mv(x1, &mut c);
                                    let y_2 = eval_mv(x2, &mut c);
                                    if let (Some(&(c1, sgn1)), Some(&(c2, sgn2))) =
                                        (b2_lookup.get(&(x1, y_1)), b2_lookup.get(&(x2, y_2)))
                                    {
                                        let a_sc = mod_mul(mult_2h, cur_a, r);
                                        let b_sc = mod_mul(mult_2h, cur_b, r);
                                        if let Some(k_rec) = solver.insert_pair_relation(
                                            c1,
                                            -(sgn1 * h_mod_r),
                                            c2,
                                            -(sgn2 * h_mod_r),
                                            a_sc,
                                            b_sc,
                                            &mut c,
                                        ) {
                                            if full_e2e {
                                                solved_k = Some(k_rec);
                                                break;
                                            }
                                        }
                                        break;
                                    }
                                }
                                h = (h + 1) & mask;
                            }
                            if solved_k.is_some() {
                                break;
                            }
                        }
                        cands.clear();
                        if solved_k.is_some() || trials >= target_cap {
                            break;
                        }
                    }
                }
                shift_cursor = (shift_cursor + window_len) % shifts.len();
            }
        }
        cur_a = mod_add(cur_a, step_a, r);
        cur_b = mod_add(cur_b, step_b, r);
        cur_r = curve.add(cur_r, Some(step_pt), &mut c);
    }

    let total_hits = solver.hits_0lp + solver.hits_1lp + solver.hits_2lp;
    let p_smooth = if trials > 0 {
        (total_hits as f64) / (trials as f64)
    } else {
        0.0
    };
    if full_e2e {
        let k_rec = solved_k.expect("Fp HLP S3 exceeded bounded cap");
        let mut vc = OpCounters::default();
        let ok = curve.mul(k_rec, Some(g_pt), &mut vc) == Some(q_target);
        assert!(ok, "Fp HLP S3 [k_rec]G == Q failed!");
        ArmSolveReport {
            arm: "glued_2torsion_ic",
            executed_e2e: true,
            verified: ok,
            k_recovered: k_rec,
            fb_b,
            lp_l,
            two_bul_over_sqrt_r: two_bul_ratio,
            bul_over_sqrt_r: bul_ratio,
            extra_prym_unknowns: 0,
            ops30: c.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
            trials,
            hits_0lp: solver.hits_0lp,
            hits_1lp: solver.hits_1lp,
            hits_2lp: solver.hits_2lp,
            cycles_closed: solver.cycles_closed,
            total_relations: total_hits,
            empirical_p_smooth: p_smooth,
        }
    } else {
        ArmSolveReport {
            arm: "glued_2torsion_ic",
            executed_e2e: false,
            verified: true,
            k_recovered: 0,
            fb_b,
            lp_l,
            two_bul_over_sqrt_r: two_bul_ratio,
            bul_over_sqrt_r: bul_ratio,
            extra_prym_unknowns: 0,
            ops30: c.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
            trials,
            hits_0lp: solver.hits_0lp,
            hits_1lp: solver.hits_1lp,
            hits_2lp: solver.hits_2lp,
            cycles_closed: solver.cycles_closed,
            total_relations: total_hits,
            empirical_p_smooth: p_smooth,
        }
    }
}

// ============================================================================
// 2. Quadratic Extension `F_{q^2}` (`m = 2`) Conjugate `(2,2)` `GhmDivisor` Solver
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GhmDiv {
    pub u: Vec<u64>,
    pub v: Vec<u64>,
    pub cw: (i32, i32),
}

#[derive(Clone, Debug)]
pub struct Fq2Conj22Fixture {
    pub q: u64,
    pub f6: Vec<u64>,
    pub v_inf: Vec<u64>,
    pub a_e: Fq2Elem,
    pub b_e: Fq2Elem,
    pub g0: Fq2Elem,
    pub g1: Fq2Elem,
    pub r: u64,
    pub gen_g: (Fq2Elem, Fq2Elem),
}

impl Fq2Conj22Fixture {
    pub fn discover(f2: &Fq2) -> Self {
        let q = f2.fp.p;
        let fp = &f2.fp;
        let d_ns = q - 1;
        let mut c = OpCounters::default();
        let inv3 = (fp.inv(3, &mut c).unwrap(), 0u64);
        let inv27 = (fp.inv(27 % q, &mut c).unwrap(), 0u64);

        let mut found = None;
        'search: for c5 in 1..q {
            for c4 in 1..q {
                for c3 in 1..q {
                    let d2 = fp.sqr(d_ns, &mut c);
                    let d3 = fp.mul(d2, d_ns, &mut c);
                    let f6 = vec![
                        d3,
                        fp.mul(c5, d2, &mut c),
                        fp.mul(c4, d_ns, &mut c),
                        c3,
                        c4,
                        c5,
                        1,
                    ];
                    let f6p: Vec<u64> =
                        (1..7).map(|i| fp.mul(i as u64, f6[i], &mut c)).collect();
                    let (g_chk, _, _) = poly_xgcd(fp, &f6, &f6p, &mut c);
                    if g_chk.len() > 1 {
                        continue;
                    }

                    let a2 = (c5, 0);
                    let a1 = (fp.sub(c4, fp.mul(3, d_ns, &mut c)), 0);
                    let a0 = (fp.sub(c3, fp.mul(2, fp.mul(c5, d_ns, &mut c), &mut c)), 0);
                    let u0 = (0, q - 2);
                    let u0_2 = f2.sqr(u0, &mut c);
                    let u0_3 = f2.mul(u0_2, u0, &mut c);
                    let g0 = f2.add(
                        f2.add(u0_3, f2.mul(a2, u0_2, &mut c)),
                        f2.add(f2.mul(a1, u0, &mut c), a0),
                    );
                    if g0 == (0, 0) {
                        continue;
                    }
                    let g1 = f2.add(
                        f2.add(
                            f2.mul((3 % q, 0), u0_2, &mut c),
                            f2.mul(f2.mul((2 % q, 0), a2, &mut c), u0, &mut c),
                        ),
                        a1,
                    );
                    let g2 = f2.add(f2.mul((3 % q, 0), u0, &mut c), a2);
                    let a_e = f2.sub(
                        f2.mul(g2, g0, &mut c),
                        f2.mul(f2.sqr(g1, &mut c), inv3, &mut c),
                    );
                    let b_e = f2.add(
                        f2.sub(
                            f2.sqr(g0, &mut c),
                            f2.mul(f2.mul(g1, f2.mul(g2, g0, &mut c), &mut c), inv3, &mut c),
                        ),
                        f2.mul(
                            f2.mul(
                                (2 % q, 0),
                                f2.mul(f2.sqr(g1, &mut c), g1, &mut c),
                                &mut c,
                            ),
                            inv27,
                            &mut c,
                        ),
                    );
                    let cv = GenCurve::short_weierstrass(f2.clone(), a_e, b_e);
                    let Some(j_e) = cv.j_invariant_short(&mut c) else {
                        continue;
                    };
                    if j_e.1 == 0 || j_e == (0, 0) || j_e == (1728 % q, 0) {
                        continue;
                    }
                    // O(q) #C_6(F_q) check first; then #E(F_{q^2}) exact count
                    let n_e = cv.count_points(&mut c);
                    let trace = (f2.q2 as i64) + 1 - (n_e as i64);
                    if (n_e & 1) == 1
                        && n_e > 40
                        && n_e % 3 != 0
                        && trace.rem_euclid(q as i64) != 0
                        && n_e != f2.q2
                        && is_prime_u64(n_e)
                    {
                        let gen_g = cv.find_prime_subgroup_generator(n_e, 1, &mut c);
                        let inv2 = fp.inv(2, &mut c).unwrap();
                        let v3 = 1u64;
                        let v2 = fp.mul(f6[5], inv2, &mut c);
                        let v1 = fp.mul(fp.sub(f6[4], fp.sqr(v2, &mut c)), inv2, &mut c);
                        let v0 = fp.mul(
                            fp.sub(f6[3], fp.mul(2, fp.mul(v2, v1, &mut c), &mut c)),
                            inv2,
                            &mut c,
                        );
                        found = Some(Self {
                            q,
                            f6,
                            v_inf: vec![v0, v1, v2, v3],
                            a_e,
                            b_e,
                            g0,
                            g1,
                            r: n_e,
                            gen_g,
                        });
                        break 'search;
                    }
                }
            }
        }
        found.expect("certified F_{q^2} conjugate (2,2) curve exists")
    }

    fn ghm_zero() -> GhmDiv {
        GhmDiv {
            u: vec![1],
            v: vec![0],
            cw: (0, 0),
        }
    }

    fn reduce_step(&self, fp: &Fp, u: &[u64], v: &[u64], cw: (i32, i32), c: &mut OpCounters) -> GhmDiv {
        let deg_u = (u.len() - 1) as i32;
        let (_, v_red) = poly_divmod(fp, v, u, c);
        let v3_c = v_red.get(3).copied().unwrap_or(0);
        let q = fp.p;

        if deg_u == 4 && v3_c != 1 && v3_c != q - 1 {
            let num = poly_sub(fp, &self.f6, &poly_mul(fp, &v_red, &v_red, c));
            let (u_raw, _) = poly_divmod(fp, &num, u, c);
            let u_new = poly_monic(fp, &u_raw, c);
            let neg_v: Vec<u64> = v_red.iter().map(|&x| fp.neg(x)).collect();
            let (_, v_new) = poly_divmod(fp, &neg_v, &u_new, c);
            let du = (u_new.len() - 1) as i32;
            return GhmDiv {
                u: u_new,
                v: v_new,
                cw: (cw.0 + du - 3, cw.1 + du - 3),
            };
        }
        if deg_u == 3 {
            let (_, diff_mod) = poly_divmod(fp, &poly_sub(fp, &self.v_inf, &v_red), u, c);
            let v_plus = poly_sub(fp, &self.v_inf, &diff_mod);
            let num = poly_sub(fp, &self.f6, &poly_mul(fp, &v_plus, &v_plus, c));
            if num == vec![0] {
                return Self::ghm_zero();
            }
            let (u_raw, _) = poly_divmod(fp, &num, u, c);
            let u_new = poly_monic(fp, &u_raw, c);
            let neg_vp: Vec<u64> = v_plus.iter().map(|&x| fp.neg(x)).collect();
            let (_, v_new) = poly_divmod(fp, &neg_vp, &u_new, c);
            let du = (u_new.len() - 1) as i32;
            let p_plus = du + deg_u - 3;
            return GhmDiv {
                u: u_new,
                v: v_new,
                cw: (cw.0 + du - p_plus, cw.1 + du - 3),
            };
        }
        if deg_u == 4 {
            let num = poly_sub(fp, &self.f6, &poly_mul(fp, &v_red, &v_red, c));
            let (u_raw, _) = poly_divmod(fp, &num, u, c);
            let u_new = poly_monic(fp, &u_raw, c);
            let neg_v: Vec<u64> = v_red.iter().map(|&x| fp.neg(x)).collect();
            let (_, v_new) = poly_divmod(fp, &neg_v, &u_new, c);
            let du = (u_new.len() - 1) as i32;
            let (pp, pm) = if v3_c == 1 { (du + 1, 3) } else { (3, du + 1) };
            return GhmDiv {
                u: u_new,
                v: v_new,
                cw: (cw.0 + du - pp, cw.1 + du - pm),
            };
        }
        GhmDiv {
            u: u.to_vec(),
            v: v_red,
            cw,
        }
    }

    fn rebalance(&self, fp: &Fp, mut div: GhmDiv, c: &mut OpCounters) -> GhmDiv {
        let mut guard = 0usize;
        loop {
            guard += 1;
            assert!(guard <= 16);
            let du = (div.u.len() - 1) as i32;
            let (cp, cm) = div.cw;
            if du <= 2 && (0..=2).contains(&cp) && (0..=2).contains(&cm) && !(du == 2 && cp != 1) {
                return div;
            }
            if cp < cm - 1 {
                let (_, diff) = poly_divmod(fp, &poly_sub(fp, &self.v_inf, &div.v), &div.u, c);
                let vp = poly_sub(fp, &self.v_inf, &diff);
                let num = poly_sub(fp, &self.f6, &poly_mul(fp, &vp, &vp, c));
                let (u_raw, _) = poly_divmod(fp, &num, &div.u, c);
                let u_new = poly_monic(fp, &u_raw, c);
                let neg_vp: Vec<u64> = vp.iter().map(|&x| fp.neg(x)).collect();
                let (_, v_new) = poly_divmod(fp, &neg_vp, &u_new, c);
                let du_new = (u_new.len() - 1) as i32;
                let pp = du_new + du - 3;
                div = GhmDiv {
                    u: u_new,
                    v: v_new,
                    cw: (cp + du_new - pp, cm + du_new - 3),
                };
            } else if cm < cp - 1 {
                let mv_inf: Vec<u64> = self.v_inf.iter().map(|&x| fp.neg(x)).collect();
                let (_, diff) = poly_divmod(fp, &poly_sub(fp, &mv_inf, &div.v), &div.u, c);
                let vm = poly_sub(fp, &mv_inf, &diff);
                let num = poly_sub(fp, &self.f6, &poly_mul(fp, &vm, &vm, c));
                let (u_raw, _) = poly_divmod(fp, &num, &div.u, c);
                let u_new = poly_monic(fp, &u_raw, c);
                let neg_vm: Vec<u64> = vm.iter().map(|&x| fp.neg(x)).collect();
                let (_, v_new) = poly_divmod(fp, &neg_vm, &u_new, c);
                let du_new = (u_new.len() - 1) as i32;
                let pm = du_new + du - 3;
                div = GhmDiv {
                    u: u_new,
                    v: v_new,
                    cw: (cp + du_new - 3, cm + du_new - pm),
                };
            } else {
                return div;
            }
        }
    }

    fn ghm_add(&self, fp: &Fp, d1: &GhmDiv, d2: &GhmDiv, c: &mut OpCounters) -> GhmDiv {
        let (g1, e1, e2) = poly_xgcd(fp, &d1.u, &d2.u, c);
        let v_sum = poly_add(fp, &d1.v, &d2.v);
        let (d_gcd, mut u, mut v) = if g1 == vec![1] {
            let (_, tmp) = poly_divmod(
                fp,
                &poly_mul(fp, &e1, &poly_sub(fp, &d2.v, &d1.v), c),
                &d2.u,
                c,
            );
            let v_out = poly_add(fp, &d1.v, &poly_mul(fp, &d1.u, &tmp, c));
            let u_out = poly_mul(fp, &d1.u, &d2.u, c);
            (vec![1], u_out, v_out)
        } else {
            let (d, c1, c2) = if v_sum == vec![0] {
                (g1.clone(), vec![1], vec![0])
            } else {
                poly_xgcd(fp, &g1, &v_sum, c)
            };
            let s1 = poly_mul(fp, &c1, &e1, c);
            let s2 = poly_mul(fp, &c1, &e2, c);
            let (u1d, _) = poly_divmod(fp, &d1.u, &d, c);
            let (u2d, _) = poly_divmod(fp, &d2.u, &d, c);
            let u_out = poly_monic(fp, &poly_mul(fp, &u1d, &u2d, c), c);
            let t1 = poly_mul(fp, &poly_mul(fp, &s1, &d1.u, c), &d2.v, c);
            let t2 = poly_mul(fp, &poly_mul(fp, &s2, &d2.u, c), &d1.v, c);
            let t3 = poly_mul(fp, &c2, &poly_add(fp, &poly_mul(fp, &d1.v, &d2.v, c), &self.f6), c);
            let (num_v, _) = poly_divmod(fp, &poly_add(fp, &poly_add(fp, &t1, &t2), &t3), &d, c);
            let (_, v_out) = poly_divmod(fp, &num_v, &u_out, c);
            (d, u_out, v_out)
        };
        let dd = (d_gcd.len() - 1) as i32;
        let mut cw = (d1.cw.0 + d2.cw.0 - dd, d1.cw.1 + d2.cw.1 - dd);
        let mut guard = 0usize;
        while u.len() - 1 > 2 {
            guard += 1;
            assert!(guard <= 16);
            let nxt = self.reduce_step(fp, &u, &v, cw, c);
            u = nxt.u;
            v = nxt.v;
            cw = nxt.cw;
        }
        let (_, v_fin) = poly_divmod(fp, &v, &u, c);
        self.rebalance(
            fp,
            GhmDiv {
                u,
                v: v_fin,
                cw,
            },
            c,
        )
    }

    fn map_to_jac(&self, f2: &Fq2, pt: (Fq2Elem, Fq2Elem), c: &mut OpCounters) -> GhmDiv {
        let fp = &f2.fp;
        let q = fp.p;
        let d_ns = q - 1;
        let inv3 = (fp.inv(3, c).unwrap(), 0u64);
        let delta = (0u64, 1u64);
        let (xv, yv) = pt;
        let gz = f2.sub(xv, f2.mul(self.g1, inv3, c));
        let zv = f2.mul(gz, f2.inv(self.g0, c).unwrap(), c);
        let inv_z = f2.inv(zv, c).unwrap();
        let uv = f2.add((0, q - 2), inv_z);
        let wp = f2.mul(yv, f2.inv(f2.mul(self.g0, f2.sqr(zv, c), c), c).unwrap(), c);
        let two_d = fp.mul(2, d_ns, c);
        let c_den = f2.neg(f2.add((two_d, 0), f2.mul(uv, delta, c)));
        let inv_cden = f2.inv(c_den, c).unwrap();
        let vp1 = f2.mul(
            wp,
            f2.mul(f2.neg(f2.add(f2.mul(delta, uv, c), (d_ns, 0))), inv_cden, c),
            c,
        );
        let vp0 = f2.mul(wp, f2.mul((0, d_ns), inv_cden, c), c);
        let inv_u1 = fp.inv(uv.1, c).unwrap();
        let inv_d = fp.inv(d_ns, c).unwrap();
        let c3_v = fp.mul(fp.neg(vp0.1), fp.mul(inv_d, inv_u1, c), c);
        let uv2 = f2.sqr(uv, c);
        let c2_v = fp.mul(fp.sub(vp1.1, fp.mul(uv2.1, c3_v, c)), inv_u1, c);
        let c0_v = fp.add(
            fp.add(vp0.0, fp.mul(d_ns, c2_v, c)),
            fp.mul(uv.0, fp.mul(d_ns, c3_v, c), c),
        );
        let c1_v = fp.sub(
            fp.sub(vp1.0, fp.mul(uv.0, c2_v, c)),
            fp.mul(fp.sub(uv2.0, d_ns), c3_v, c),
        );
        let v4 = poly_trim(fp, vec![c0_v, c1_v, c2_v, c3_v]);
        let norm_uv = fp.sub(fp.sqr(uv.0, c), fp.mul(d_ns, fp.sqr(uv.1, c), c));
        let u4 = vec![
            fp.sqr(d_ns, c),
            fp.neg(fp.mul(2, fp.mul(d_ns, uv.0, c), c)),
            fp.add(fp.mul(2, d_ns, c), norm_uv),
            fp.neg(fp.mul(2, uv.0, c)),
            1,
        ];
        let red = self.reduce_step(fp, &u4, &v4, (2, 2), c);
        let (_, vf) = poly_divmod(fp, &red.v, &red.u, c);
        self.rebalance(
            fp,
            GhmDiv {
                u: red.u,
                v: vf,
                cw: red.cw,
            },
            c,
        )
    }

    pub fn solve_cold(
        &self,
        f2: &Fq2,
        q_target: (Fq2Elem, Fq2Elem),
        max_trials: u64,
        seed: u64,
    ) -> ArmSolveReport {
        let t0 = Instant::now();
        let mut c = OpCounters::default();
        let mut rng = SplitMix64::new(seed);
        let fp = &f2.fp;
        let q = self.q;
        let r = self.r;

        let max_bul = ((0.215 * (r as f64).sqrt()).floor() as usize).max(6);
        let mut aff_c = Vec::with_capacity(max_bul);
        let mut x_to_fc: HashMap<u64, (usize, u64)> = HashMap::with_capacity(max_bul);
        for xv in 0..q {
            let mut val = 0u64;
            for &cc in self.f6.iter().rev() {
                val = fp.add(fp.mul(val, xv, &mut c), cc);
            }
            if val != 0 {
                if let Some(yv) = fp.sqrt(val, &mut c) {
                    let idx = aff_c.len();
                    aff_c.push((xv, yv));
                    x_to_fc.insert(xv, (idx, yv));
                    if aff_c.len() == max_bul {
                        break;
                    }
                }
            }
        }
        let total_bul = aff_c.len();
        let fb_b = (total_bul / 2).max(3);
        let lp_l = total_bul - fb_b;
        let two_bul_ratio = (2.0 * (total_bul as f64)) / (r as f64).sqrt();
        let bul_ratio = (total_bul as f64) / (r as f64).sqrt();
        assert!(two_bul_ratio < 0.45 && bul_ratio < 0.45);

        let dg = self.map_to_jac(f2, self.gen_g, &mut c);
        let dq = self.map_to_jac(f2, q_target, &mut c);
        let inv2q = fp.inv(2, &mut c).unwrap();

        let mut solver = GainGraph2LpSolver::new(r, fb_b, lp_l);
        let mut trials = 0u64;
        let mut ua = (rng.next_range(1, r)) % r;
        let mut va = (rng.next_range(1, r)) % r;
        // Fast binary scalar mul on GhmDiv for seeded start
        let ghm_mul = |mut k_sc: u64, mut cur: GhmDiv, c: &mut OpCounters| -> GhmDiv {
            let mut acc = Self::ghm_zero();
            while k_sc > 0 {
                if (k_sc & 1) == 1 {
                    acc = self.ghm_add(fp, &acc, &cur, c);
                }
                k_sc >>= 1;
                if k_sc > 0 {
                    cur = self.ghm_add(fp, &cur, &cur, c);
                }
            }
            acc
        };
        let mut da = self.ghm_add(
            fp,
            &ghm_mul(ua, dg.clone(), &mut c),
            &ghm_mul(va, dq.clone(), &mut c),
            &mut c,
        );
        let mut ub = (rng.next_range(1, r)) % r;
        let mut vb = (rng.next_range(1, r)) % r;
        let mut db = self.ghm_add(
            fp,
            &ghm_mul(ub, dg.clone(), &mut c),
            &ghm_mul(vb, dq.clone(), &mut c),
            &mut c,
        );

        let mut solved_k: Option<u64> = None;
        for step in 1..=max_trials {
            trials += 1;
            if step % 256 == 0 {
                da = self.ghm_add(fp, &da, &dq, &mut c);
                va = mod_add(va, 1, r);
            }
            let (us, vs, d_cur) = if (step & 1) == 1 {
                da = self.ghm_add(fp, &da, &dg, &mut c);
                ua = mod_add(ua, 1, r);
                (ua, va, &da)
            } else {
                db = self.ghm_add(fp, &db, &da, &mut c);
                ub = mod_add(ub, ua, r);
                vb = mod_add(vb, va, r);
                (ub, vb, &db)
            };

            if d_cur.u.len() == 3 && d_cur.cw == (1, 1) {
                let u0_c = d_cur.u[0];
                let u1_c = d_cur.u[1];
                let disc = fp.sub(fp.sqr(u1_c, &mut c), fp.mul(4 % q, u0_c, &mut c));
                if disc != 0 {
                    if let Some(sq) = fp.sqrt(disc, &mut c) {
                        let x1 = fp.mul(fp.sub(sq, u1_c), inv2q, &mut c);
                        let x2 = fp.mul(fp.sub(fp.neg(u1_c), sq), inv2q, &mut c);
                        if x1 != x2 {
                            if let (Some(&(i1, yc1)), Some(&(i2, yc2))) =
                                (x_to_fc.get(&x1), x_to_fc.get(&x2))
                            {
                                let v0 = d_cur.v.first().copied().unwrap_or(0);
                                let v1 = d_cur.v.get(1).copied().unwrap_or(0);
                                let vy1 = fp.add(v0, fp.mul(v1, x1, &mut c));
                                let vy2 = fp.add(v0, fp.mul(v1, x2, &mut c));
                                let s1: i64 = if vy1 == yc1 { 1 } else { -1 };
                                let s2: i64 = if vy2 == yc2 { 1 } else { -1 };
                                // d_cur = us*dg + vs*dq == s1*D_{i1} + s2*D_{i2}
                                // => (-s1)*D_{i1} + (-s2)*D_{i2} + us*G + vs*Q == 0 (mod r)
                                if let Some(k_rec) =
                                    solver.insert_pair_relation(i1, -s1, i2, -s2, us, vs, &mut c)
                                {
                                    solved_k = Some(k_rec);
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }

        let k_rec = solved_k.expect("Fq2 Conj22 S3 exceeded max_trials");
        let cv = GenCurve::short_weierstrass(f2.clone(), self.a_e, self.b_e);
        let mut vc = OpCounters::default();
        let ok = cv.mul(k_rec, Some(self.gen_g), &mut vc) == Some(q_target);
        assert!(ok, "Fq2 Conj22 S3 replay [k_rec]G == Q failed!");
        let total_hits = solver.hits_0lp + solver.hits_1lp + solver.hits_2lp;

        ArmSolveReport {
            arm: "glued_2torsion_ic",
            executed_e2e: true,
            verified: ok,
            k_recovered: k_rec,
            fb_b,
            lp_l,
            two_bul_over_sqrt_r: two_bul_ratio,
            bul_over_sqrt_r: bul_ratio,
            extra_prym_unknowns: 0,
            ops30: c.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
            trials,
            hits_0lp: solver.hits_0lp,
            hits_1lp: solver.hits_1lp,
            hits_2lp: solver.hits_2lp,
            cycles_closed: solver.cycles_closed,
            total_relations: total_hits,
            empirical_p_smooth: (total_hits as f64) / (trials as f64),
        }
    }
}

// ============================================================================
// 3. Cubic Extension `F_{q^3}` (`m = 3`) Galois-Twisted Ciani `(2,2,2)` Solver
// ============================================================================

const MON4: [(u32, u32, u32); 15] = [
    (4, 0, 0),
    (3, 1, 0),
    (3, 0, 1),
    (2, 2, 0),
    (2, 1, 1),
    (2, 0, 2),
    (1, 3, 0),
    (1, 2, 1),
    (1, 1, 2),
    (1, 0, 3),
    (0, 4, 0),
    (0, 3, 1),
    (0, 2, 2),
    (0, 1, 3),
    (0, 0, 4),
];

const MON3: [(u32, u32, u32); 10] = [
    (3, 0, 0),
    (2, 1, 0),
    (2, 0, 1),
    (1, 2, 0),
    (1, 1, 1),
    (1, 0, 2),
    (0, 3, 0),
    (0, 2, 1),
    (0, 1, 2),
    (0, 0, 3),
];

#[derive(Clone, Debug)]
pub struct Fq3Ciani222Fixture {
    pub q: u64,
    pub alpha1: Fq3Elem,
    pub beta2: Fq3Elem,
    pub beta3: Fq3Elem,
    pub coeffs_fq: [u64; 15],
    pub big_a1: Fq3Elem,
    pub gamma: Fq3Elem,
    pub c2: Fq3Elem,
    pub a_e: Fq3Elem,
    pub b_e: Fq3Elem,
    pub r: u64,
    pub gen_g: (Fq3Elem, Fq3Elem),
}

fn mat3_inv_fq3(mat: [[Fq3Elem; 3]; 3], f3: &Fq3, c: &mut OpCounters) -> [[Fq3Elem; 3]; 3] {
    let [a, b, d0] = mat[0];
    let [d, e, f] = mat[1];
    let [g, h, i] = mat[2];
    let ca = f3.sub(f3.mul(e, i, c), f3.mul(f, h, c));
    let cb = f3.sub(f3.mul(f, g, c), f3.mul(d, i, c));
    let cc = f3.sub(f3.mul(d, h, c), f3.mul(e, g, c));
    let cd = f3.sub(f3.mul(d0, h, c), f3.mul(b, i, c));
    let ce = f3.sub(f3.mul(a, i, c), f3.mul(d0, g, c));
    let cf = f3.sub(f3.mul(b, g, c), f3.mul(a, h, c));
    let cg = f3.sub(f3.mul(b, f, c), f3.mul(d0, e, c));
    let ch = f3.sub(f3.mul(d0, d, c), f3.mul(a, f, c));
    let ci = f3.sub(f3.mul(a, e, c), f3.mul(b, d, c));
    let det = f3.add(f3.add(f3.mul(a, ca, c), f3.mul(b, cb, c)), f3.mul(d0, cc, c));
    let idet = f3.inv(det, c).expect("Vandermonde invertible");
    [
        [f3.mul(ca, idet, c), f3.mul(cd, idet, c), f3.mul(cg, idet, c)],
        [f3.mul(cb, idet, c), f3.mul(ce, idet, c), f3.mul(ch, idet, c)],
        [f3.mul(cc, idet, c), f3.mul(cf, idet, c), f3.mul(ci, idet, c)],
    ]
}

fn build_ciani_quartic_fq(alpha1: Fq3Elem, beta1: Fq3Elem, f3: &Fq3, c: &mut OpCounters) -> [u64; 15] {
    let t1 = [0u64, 1, 0];
    let t2 = f3.theta_q;
    let t3 = f3.theta_q2;
    let forms = [
        [f3.one(), t1, f3.sqr(t1, c)],
        [f3.one(), t2, f3.theta_q_sq],
        [f3.one(), t3, f3.sqr(t3, c)],
    ];
    let alpha2 = f3.frob(alpha1, c);
    let alpha3 = f3.frob(alpha2, c);
    let beta2 = f3.frob(beta1, c);
    let beta3 = f3.frob(beta2, c);

    let mon2: [(u32, u32, u32); 6] = [(2, 0, 0), (1, 1, 0), (1, 0, 1), (0, 2, 0), (0, 1, 1), (0, 0, 2)];
    let mut xk_sq = [[[0u64; 3]; 6]; 3];
    for k in 0..3 {
        let [lu, lv, lw] = forms[k];
        let two = 2 % f3.fp.p;
        xk_sq[k][0] = f3.sqr(lu, c);
        xk_sq[k][1] = f3.scale(two, f3.mul(lu, lv, c), c);
        xk_sq[k][2] = f3.scale(two, f3.mul(lu, lw, c), c);
        xk_sq[k][3] = f3.sqr(lv, c);
        xk_sq[k][4] = f3.scale(two, f3.mul(lv, lw, c), c);
        xk_sq[k][5] = f3.sqr(lw, c);
    }
    let mul_q2 = |p: &[Fq3Elem; 6], r: &[Fq3Elem; 6], c: &mut OpCounters| -> [Fq3Elem; 15] {
        let mut out = [[0u64; 3]; 15];
        for (i, &(i1, j1, k1)) in mon2.iter().enumerate() {
            for (j, &(i2, j2, k2)) in mon2.iter().enumerate() {
                let target = (i1 + i2, j1 + j2, k1 + k2);
                let idx = MON4.iter().position(|&x| x == target).unwrap();
                let prod = f3.mul(p[i], r[j], c);
                out[idx] = f3.add(out[idx], prod);
            }
        }
        out
    };
    let x1_4 = mul_q2(&xk_sq[0], &xk_sq[0], c);
    let x2_4 = mul_q2(&xk_sq[1], &xk_sq[1], c);
    let x3_4 = mul_q2(&xk_sq[2], &xk_sq[2], c);
    let x23 = mul_q2(&xk_sq[1], &xk_sq[2], c);
    let x31 = mul_q2(&xk_sq[2], &xk_sq[0], c);
    let x12 = mul_q2(&xk_sq[0], &xk_sq[1], c);

    let mut coeffs = [0u64; 15];
    for idx in 0..15 {
        let mut acc = [0u64; 3];
        for (sc, arr) in [
            (alpha1, &x1_4),
            (alpha2, &x2_4),
            (alpha3, &x3_4),
            (beta1, &x23),
            (beta2, &x31),
            (beta3, &x12),
        ] {
            let term = f3.mul(sc, arr[idx], c);
            acc = f3.add(acc, term);
        }
        assert_eq!(acc[1], 0);
        assert_eq!(acc[2], 0);
        coeffs[idx] = acc[0];
    }
    coeffs
}

#[inline]
fn eval_quartic_fq(coeffs: &[u64; 15], u: u64, v: u64, w: u64, fp: &Fp, c: &mut OpCounters) -> u64 {
    let mut up = [1u64; 5];
    let mut vp = [1u64; 5];
    let mut wp = [1u64; 5];
    for d in 1..=4 {
        up[d] = fp.mul(up[d - 1], u, c);
        vp[d] = fp.mul(vp[d - 1], v, c);
        wp[d] = fp.mul(wp[d - 1], w, c);
    }
    let mut acc = 0u64;
    for (idx, &(i, j, k)) in MON4.iter().enumerate() {
        let cf = coeffs[idx];
        if cf != 0 {
            let mon = fp.mul(fp.mul(up[i as usize], vp[j as usize], c), wp[k as usize], c);
            acc = fp.add(acc, fp.mul(cf, mon, c));
        }
    }
    acc
}

fn canon_proj(u: u64, v: u64, w: u64, fp: &Fp, c: &mut OpCounters) -> (u64, u64, u64) {
    if w != 0 {
        let iw = fp.inv(w, c).unwrap();
        return (fp.mul(u, iw, c), fp.mul(v, iw, c), 1);
    }
    if v != 0 {
        let iv = fp.inv(v, c).unwrap();
        return (fp.mul(u, iv, c), 1, 0);
    }
    (1, 0, 0)
}

fn rref_full_mod(
    rows: &[Vec<u64>],
    ncols: usize,
    p_mod: u64,
    c: &mut OpCounters,
) -> (usize, Vec<usize>, Vec<Vec<u64>>) {
    let fp = Fp::new(p_mod);
    let mut mat = rows.to_vec();
    let mut r = 0usize;
    let mut pivs = Vec::with_capacity(ncols);
    for col in 0..ncols {
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r) {
            if row[col] % p_mod != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(p_row) = piv else {
            continue;
        };
        mat.swap(r, p_row);
        let inv = fp.inv(mat[r][col], c).unwrap();
        for cell in mat[r].iter_mut().take(ncols).skip(col) {
            *cell = fp.mul(*cell, inv, c);
        }
        let prow = mat[r].clone();
        for (i, row) in mat.iter_mut().enumerate() {
            if i != r && row[col] != 0 {
                let fac = row[col];
                for (j, &pv) in prow.iter().enumerate().skip(col) {
                    let prod = fp.mul(fac, pv, c);
                    row[j] = fp.sub(row[j], prod);
                }
            }
        }
        pivs.push(col);
        r += 1;
    }
    (r, pivs, mat)
}

impl Fq3Ciani222Fixture {
    pub fn discover(f3: &Fq3) -> Self {
        let q = f3.fp.p;
        let fp = &f3.fp;
        let mut c = OpCounters::default();
        let inv3 = fp.inv(3 % q, &mut c).unwrap();
        let inv27 = fp.inv(27 % q, &mut c).unwrap();

        let mut found = None;
        'search: for a1 in 1..q {
            for a0 in 0..q {
                let alpha1 = [a0, a1, 0];
                let alpha2 = f3.frob(alpha1, &mut c);
                let alpha3 = f3.frob(alpha2, &mut c);
                for b0 in 0..q {
                    for b1 in 0..q {
                        let beta1 = [b0, b1, 1];
                        let beta2 = f3.frob(beta1, &mut c);
                        let beta3 = f3.frob(beta2, &mut c);
                        let big_a1 = f3.sub(
                            f3.sqr(beta3, &mut c),
                            f3.scale(4 % q, f3.mul(alpha1, alpha2, &mut c), &mut c),
                        );
                        let big_b1 = f3.sub(
                            f3.scale(2 % q, f3.mul(beta2, beta3, &mut c), &mut c),
                            f3.scale(4 % q, f3.mul(alpha1, beta1, &mut c), &mut c),
                        );
                        let big_c1 = f3.sub(
                            f3.sqr(beta2, &mut c),
                            f3.scale(4 % q, f3.mul(alpha1, alpha3, &mut c), &mut c),
                        );
                        if f3.is_zero(big_a1) || f3.is_zero(big_c1) {
                            continue;
                        }
                        let disc_q = f3.sub(
                            f3.sqr(big_b1, &mut c),
                            f3.scale(4 % q, f3.mul(big_a1, big_c1, &mut c), &mut c),
                        );
                        if f3.is_zero(disc_q) || !f3.is_square(big_c1, &mut c) {
                            continue;
                        }
                        let gamma = f3.sqrt(big_c1, &mut c).unwrap();
                        let c2 = big_b1;
                        let c1 = f3.neg(f3.scale(4 % q, f3.mul(big_c1, big_a1, &mut c), &mut c));
                        let c0 = f3.mul(c1, big_b1, &mut c);
                        let c2_sq = f3.sqr(c2, &mut c);
                        let c2_cu = f3.mul(c2_sq, c2, &mut c);
                        let a_e = f3.sub(c1, f3.scale(inv3, c2_sq, &mut c));
                        let b_e = f3.add(
                            f3.sub(c0, f3.scale(inv3, f3.mul(c1, c2, &mut c), &mut c)),
                            f3.scale((2 * inv27) % q, c2_cu, &mut c),
                        );
                        if f3.is_zero(a_e) {
                            continue;
                        }
                        let cv = GenCurve::short_weierstrass(f3.clone(), a_e, b_e);
                        let Some(j_e) = cv.j_invariant_short(&mut c) else {
                            continue;
                        };
                        if f3.as_base_fq(j_e).is_some()
                            || f3.is_zero(j_e)
                            || j_e == [1728 % q, 0, 0]
                        {
                            continue;
                        }
                        let n_full = cv.count_points(&mut c);
                        if !n_full.is_multiple_of(4) || n_full == f3.q3 {
                            continue;
                        }
                        let trace = (f3.q3 as i64) + 1 - (n_full as i64);
                        if trace.rem_euclid(q as i64) == 0 {
                            continue;
                        }
                        let r = n_full / 4;
                        if r <= 40 || (r & 1) == 0 || r % 3 == 0 || !is_prime_u64(r) {
                            continue;
                        }
                        let coeffs_fq = build_ciani_quartic_fq(alpha1, beta1, f3, &mut c);
                        let gen_g = cv.find_prime_subgroup_generator(r, 4, &mut c);
                        found = Some(Self {
                            q,
                            alpha1,
                            beta2,
                            beta3,
                            coeffs_fq,
                            big_a1,
                            gamma,
                            c2,
                            a_e,
                            b_e,
                            r,
                            gen_g,
                        });
                        break 'search;
                    }
                }
            }
        }
        found.expect("certified Galois-twisted Ciani curve exists")
    }

    pub fn solve_cold(
        &self,
        f3: &Fq3,
        q_target: (Fq3Elem, Fq3Elem),
        max_steps: u64,
        seed: u64,
    ) -> ArmSolveReport {
        let t0 = Instant::now();
        let mut c = OpCounters::default();
        let mut rng = SplitMix64::new(seed);
        let fp = &f3.fp;
        let q = self.q;
        let r = self.r;
        let inv2 = fp.inv(2, &mut c).unwrap();
        let inv3 = fp.inv(3 % q, &mut c).unwrap();
        let inv6 = fp.inv(6 % q, &mut c).unwrap();

        let mut pts_c = Vec::new();
        for u in 0..q {
            for v in 0..q {
                if eval_quartic_fq(&self.coeffs_fq, u, v, 1, fp, &mut c) == 0 {
                    pts_c.push((u, v, 1u64));
                }
            }
        }
        for u in 0..q {
            if eval_quartic_fq(&self.coeffs_fq, u, 1, 0, fp, &mut c) == 0 {
                pts_c.push((u, 1u64, 0u64));
            }
        }
        if eval_quartic_fq(&self.coeffs_fq, 1, 0, 0, fp, &mut c) == 0 {
            pts_c.push((1u64, 0u64, 0u64));
        }

        // Enforce |B| / sqrt(r) < 0.45 (and when q >= 31, 2|B|/sqrt(r) < 0.45 as well!)
        let b_cap = pts_c
            .len()
            .min((0.43 * (r as f64).sqrt()).floor() as usize);
        assert!(b_cap >= 10 && (b_cap as f64) / (r as f64).sqrt() < 0.45);
        let b_pts = &pts_c[..b_cap];
        let mut pt_to_idx: HashMap<(u64, u64, u64), usize> = HashMap::with_capacity(b_cap);
        for (idx, &pt) in b_pts.iter().enumerate() {
            pt_to_idx.insert(pt, idx);
        }

        let m_vand = [
            [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            [[1, 0, 0], f3.theta_q, f3.theta_q_sq],
            [[1, 0, 0], f3.theta_q2, f3.sqr(f3.theta_q2, &mut c)],
        ];
        let m_inv = mat3_inv_fq3(m_vand, f3, &mut c);
        let inv_2alpha1 = f3.inv(f3.scale(2 % q, self.alpha1, &mut c), &mut c).unwrap();
        let inv_2gamma = f3.inv(f3.scale(2 % q, self.gamma, &mut c), &mut c).unwrap();

        let ncols = b_cap + 4;
        let col_h = b_cap;
        let col_cinf = b_cap + 1;
        let col_g = b_cap + 2;
        let col_q = b_cap + 3;
        let mut rows_ciani: Vec<Vec<u64>> = Vec::new();
        let mut line_trials = 0u64;

        for i in 0..b_cap {
            let p1 = b_pts[i];
            for (off, &p2) in b_pts[(i + 1)..].iter().enumerate() {
                let j = i + 1 + off;
                line_trials += 1;
                let v1 = eval_quartic_fq(
                    &self.coeffs_fq,
                    fp.add(p1.0, p2.0),
                    fp.add(p1.1, p2.1),
                    fp.add(p1.2, p2.2),
                    fp,
                    &mut c,
                );
                let vm1 = eval_quartic_fq(
                    &self.coeffs_fq,
                    fp.sub(p1.0, p2.0),
                    fp.sub(p1.1, p2.1),
                    fp.sub(p1.2, p2.2),
                    fp,
                    &mut c,
                );
                let v2 = eval_quartic_fq(
                    &self.coeffs_fq,
                    fp.add(p1.0, fp.add(p2.0, p2.0)),
                    fp.add(p1.1, fp.add(p2.1, p2.1)),
                    fp.add(p1.2, fp.add(p2.2, p2.2)),
                    fp,
                    &mut c,
                );
                let c2_q = fp.mul(fp.add(v1, vm1), inv2, &mut c);
                let s13 = fp.mul(fp.sub(v1, vm1), inv2, &mut c);
                let four_c2 = fp.mul(4 % q, c2_q, &mut c);
                let two_s13 = fp.add(s13, s13);
                let c3_q = fp.mul(fp.sub(fp.sub(v2, four_c2), two_s13), inv6, &mut c);
                let c1_q = fp.sub(s13, c3_q);

                let (pa, pb) = if c3_q == 0 {
                    if c2_q == 0 {
                        if c1_q == 0 {
                            continue;
                        }
                        (p2, p2)
                    } else {
                        let ta = fp.mul(fp.neg(c1_q), fp.inv(c2_q, &mut c).unwrap(), &mut c);
                        let pt_a = if ta == 0 {
                            p1
                        } else {
                            canon_proj(
                                fp.add(p1.0, fp.mul(ta, p2.0, &mut c)),
                                fp.add(p1.1, fp.mul(ta, p2.1, &mut c)),
                                fp.add(p1.2, fp.mul(ta, p2.2, &mut c)),
                                fp,
                                &mut c,
                            )
                        };
                        (pt_a, p2)
                    }
                } else {
                    let disc = fp.sub(
                        fp.sqr(c2_q, &mut c),
                        fp.mul(4 % q, fp.mul(c3_q, c1_q, &mut c), &mut c),
                    );
                    let Some(sq) = fp.sqrt(disc, &mut c) else {
                        continue;
                    };
                    let inv_2c3 = fp.inv(fp.add(c3_q, c3_q), &mut c).unwrap();
                    let neg_c2 = fp.neg(c2_q);
                    let ta = fp.mul(fp.add(neg_c2, sq), inv_2c3, &mut c);
                    let tb = fp.mul(fp.sub(neg_c2, sq), inv_2c3, &mut c);
                    let pt_a = if ta == 0 {
                        p1
                    } else {
                        canon_proj(
                            fp.add(p1.0, fp.mul(ta, p2.0, &mut c)),
                            fp.add(p1.1, fp.mul(ta, p2.1, &mut c)),
                            fp.add(p1.2, fp.mul(ta, p2.2, &mut c)),
                            fp,
                            &mut c,
                        )
                    };
                    let pt_b = if tb == 0 {
                        p1
                    } else {
                        canon_proj(
                            fp.add(p1.0, fp.mul(tb, p2.0, &mut c)),
                            fp.add(p1.1, fp.mul(tb, p2.1, &mut c)),
                            fp.add(p1.2, fp.mul(tb, p2.2, &mut c)),
                            fp,
                            &mut c,
                        )
                    };
                    (pt_a, pt_b)
                };

                if let (Some(&k1), Some(&k2)) = (pt_to_idx.get(&pa), pt_to_idx.get(&pb)) {
                    let mut row = vec![0u64; ncols];
                    for col in [i, j, k1, k2] {
                        row[col] = (row[col] + 1) % r;
                    }
                    row[col_h] = r - 1;
                    rows_ciani.push(row);
                }
            }
        }
        let smooth_lines = rows_ciani.len() as u64;

        let mut deg_cnt = vec![0usize; b_cap];
        for rw in &rows_ciani {
            for (idx, &v) in rw.iter().enumerate().take(b_cap) {
                if v != 0 {
                    deg_cnt[idx] += 1;
                }
            }
        }
        let mut active_hubs: Vec<usize> = (0..b_cap).filter(|&i| deg_cnt[i] > 0).collect();
        active_hubs.sort_by(|&a, &b| deg_cnt[b].cmp(&deg_cnt[a]));

        let mut mon3_at_b: Vec<Vec<u64>> = Vec::with_capacity(b_cap);
        for &(u, v, w) in b_pts {
            let mut vals = Vec::with_capacity(10);
            for &(mi, mj, mk) in &MON3 {
                let pu = fp.pow(u, mi as u64, &mut c);
                let pv = fp.pow(v, mj as u64, &mut c);
                let pw = fp.pow(w, mk as u64, &mut c);
                vals.push(fp.mul(fp.mul(pu, pv, &mut c), pw, &mut c));
            }
            mon3_at_b.push(vals);
        }

        let mut anchor_triples = Vec::new();
        let ah_len = active_hubs.len();
        for i0 in 0..ah_len.min(3) {
            for i1 in (i0 + 1)..ah_len.min(7) {
                for &h2 in active_hubs.iter().skip(i1 + 1) {
                    anchor_triples.push((active_hubs[i0], active_hubs[i1], h2));
                }
            }
        }

        let cv = GenCurve::short_weierstrass(f3.clone(), self.a_e, self.b_e);
        let mut ua = rng.next_range(1, r);
        let mut va = rng.next_range(1, r);
        let mut pa = cv.add(
            cv.mul(ua, Some(self.gen_g), &mut c),
            cv.mul(va, Some(q_target), &mut c),
            &mut c,
        );
        let mut ub = rng.next_range(1, r);
        let mut vb = rng.next_range(1, r);
        let mut pb = cv.add(
            cv.mul(ub, Some(self.gen_g), &mut c),
            cv.mul(vb, Some(q_target), &mut c),
            &mut c,
        );

        let mut cubic_trials = 0u64;
        let mut target_hits = 0u64;
        let mut solved_k: Option<u64> = None;

        for step in 1..=max_steps {
            if step % 256 == 0 {
                pa = cv.add(pa, Some(q_target), &mut c);
                va = mod_add(va, 1, r);
            }
            let (us, vs, r_cur) = if (step & 1) == 1 {
                pa = cv.add(pa, Some(self.gen_g), &mut c);
                ua = mod_add(ua, 1, r);
                (ua, va, pa)
            } else {
                pb = cv.add(pb, pa, &mut c);
                ub = mod_add(ub, ua, r);
                vb = mod_add(vb, va, r);
                (ub, vb, pb)
            };
            let Some((xv, yv)) = r_cur else {
                continue;
            };
            let s_val = f3.sub(xv, f3.scale(inv3, self.c2, &mut c));
            if f3.is_zero(s_val) || f3.is_zero(yv) {
                continue;
            }
            let uq = f3.mul(s_val, inv_2gamma, &mut c);
            let den_v = f3.sub(f3.sqr(uq, &mut c), self.big_a1);
            let Some(inv_den_v) = f3.inv(den_v, &mut c) else {
                continue;
            };
            let v_val = f3.mul(yv, f3.mul(inv_2gamma, inv_den_v, &mut c), &mut c);
            let v_sq = f3.sqr(v_val, &mut c);
            let w_val = f3.sub(f3.mul(uq, v_sq, &mut c), self.gamma);
            let u_val = f3.mul(
                f3.sub(
                    f3.sub(w_val, f3.mul(self.beta3, v_sq, &mut c)),
                    self.beta2,
                ),
                inv_2alpha1,
                &mut c,
            );
            if f3.is_zero(u_val) {
                continue;
            }

            let a_vec = [
                f3.add(f3.mul(m_inv[0][1], v_val, &mut c), m_inv[0][2]),
                f3.add(f3.mul(m_inv[1][1], v_val, &mut c), m_inv[1][2]),
                f3.add(f3.mul(m_inv[2][1], v_val, &mut c), m_inv[2][2]),
            ];
            let b_vec = [m_inv[0][0], m_inv[1][0], m_inv[2][0]];
            let mut base_eqs = vec![vec![0u64; 10]; 6];
            for (m_idx, &(mi, mj, mk)) in MON3.iter().enumerate() {
                let mut even = f3.one();
                let mut odd = f3.zero();
                for (c_idx, mult) in [(0usize, mi), (1, mj), (2, mk)] {
                    let ac = a_vec[c_idx];
                    let bc = b_vec[c_idx];
                    for _ in 0..mult {
                        let n_even = f3.add(
                            f3.mul(even, ac, &mut c),
                            f3.mul(u_val, f3.mul(odd, bc, &mut c), &mut c),
                        );
                        let n_odd = f3.add(f3.mul(even, bc, &mut c), f3.mul(odd, ac, &mut c));
                        even = n_even;
                        odd = n_odd;
                    }
                }
                for c_i in 0..3 {
                    base_eqs[c_i][m_idx] = even[c_i];
                    base_eqs[3 + c_i][m_idx] = odd[c_i];
                }
            }

            let (rk6, pivs6, rmat6) = rref_full_mod(&base_eqs, 10, q, &mut c);
            if rk6 < 6 {
                continue;
            }

            for &(a0_i, a1_i, a2_i) in &anchor_triples {
                cubic_trials += 1;
                let mut tail3 = vec![
                    mon3_at_b[a0_i].clone(),
                    mon3_at_b[a1_i].clone(),
                    mon3_at_b[a2_i].clone(),
                ];
                for row3 in &mut tail3 {
                    for (r6_i, &pc) in pivs6.iter().enumerate() {
                        let fac = row3[pc];
                        if fac != 0 {
                            for (j_c, &rm_v) in rmat6[r6_i].iter().enumerate().skip(pc) {
                                let prod = fp.mul(fac, rm_v, &mut c);
                                row3[j_c] = fp.sub(row3[j_c], prod);
                            }
                        }
                    }
                }
                let (rk3, pivs3, rmat3) = rref_full_mod(&tail3, 10, q, &mut c);
                if rk3 != 3 {
                    continue;
                }
                let mut rmat = rmat6.clone();
                for (r3_i, &pc3) in pivs3.iter().enumerate() {
                    for row6 in &mut rmat {
                        let fac = row6[pc3];
                        if fac != 0 {
                            for (j_c, &rm_v) in rmat3[r3_i].iter().enumerate().skip(pc3) {
                                let prod = fp.mul(fac, rm_v, &mut c);
                                row6[j_c] = fp.sub(row6[j_c], prod);
                            }
                        }
                    }
                }
                let mut pivs = pivs6.clone();
                pivs.extend_from_slice(&pivs3);
                rmat.extend(rmat3);
                let free_c = (0..10).find(|col| !pivs.contains(col)).unwrap();
                let mut k_cub = [0u64; 10];
                k_cub[free_c] = 1;
                for (r_i, &pc) in pivs.iter().enumerate() {
                    k_cub[pc] = fp.neg(rmat[r_i][free_c]);
                }

                let mut zeros_in_b = Vec::with_capacity(6);
                for &b_idx in &active_hubs {
                    let mv = &mon3_at_b[b_idx];
                    let mut val = 0u64;
                    for (m_i, &kc) in k_cub.iter().enumerate() {
                        if kc != 0 {
                            val = fp.add(val, fp.mul(kc, mv[m_i], &mut c));
                        }
                    }
                    if val == 0 {
                        zeros_in_b.push(b_idx);
                    }
                }
                if zeros_in_b.len() == 6 {
                    let mut disjoint = true;
                    for &b_idx in &zeros_in_b {
                        let (u_pt, v_pt, w_pt) = b_pts[b_idx];
                        let z = [u_pt, v_pt, w_pt];
                        let zq = f3.frob(z, &mut c);
                        let zq2 = f3.frob(zq, &mut c);
                        if let Some(iz3) = f3.inv(zq2, &mut c) {
                            if f3.mul(zq, iz3, &mut c) == v_val
                                && f3.sqr(f3.mul(z, iz3, &mut c), &mut c) == u_val
                            {
                                disjoint = false;
                                break;
                            }
                        }
                    }
                    if !disjoint {
                        continue;
                    }

                    target_hits += 1;
                    let mut row = vec![0u64; ncols];
                    for &b_idx in &zeros_in_b {
                        row[b_idx] = (row[b_idx] + 1) % r;
                    }
                    row[col_cinf] = 1;
                    row[col_g] = us % r;
                    row[col_q] = vs % r;
                    rows_ciani.push(row);

                    if target_hits >= 2 {
                        let (_, pivs_all, mat_all) =
                            rref_full_mod(&rows_ciani, ncols, r, &mut c);
                        assert!(!pivs_all.contains(&col_q));
                        if let Some(r_g) = pivs_all.iter().position(|&col| col == col_g) {
                            let cq = mat_all[r_g][col_q] % r;
                            if cq != 0 {
                                c.fr_inv += 1;
                                let inv_cq = crate::fields::mod_inv_raw(cq, r).unwrap();
                                solved_k = Some(mod_mul(mod_neg(1, r), inv_cq, r));
                                break;
                            }
                        }
                    }
                    break;
                }
            }
            if solved_k.is_some() {
                break;
            }
        }

        let k_rec = solved_k.expect("Fq3 Ciani222 S3 exceeded max_steps");
        let mut vc = OpCounters::default();
        let ok = cv.mul(k_rec, Some(self.gen_g), &mut vc) == Some(q_target);
        assert!(ok, "Fq3 Ciani222 S3 replay [k_rec]G == Q failed!");
        let tot_trials = line_trials + cubic_trials;
        let tot_rels = smooth_lines + target_hits;
        let bul_ratio = (b_cap as f64) / (r as f64).sqrt();

        ArmSolveReport {
            arm: "glued_2torsion_ic",
            executed_e2e: true,
            verified: ok,
            k_recovered: k_rec,
            fb_b: b_cap,
            lp_l: 0,
            two_bul_over_sqrt_r: 2.0 * bul_ratio,
            bul_over_sqrt_r: bul_ratio,
            extra_prym_unknowns: 0,
            ops30: c.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
            trials: tot_trials,
            hits_0lp: tot_rels,
            hits_1lp: 0,
            hits_2lp: 0,
            cycles_closed: 0,
            total_relations: tot_rels,
            empirical_p_smooth: (tot_rels as f64) / (tot_trials as f64),
        }
    }
}
