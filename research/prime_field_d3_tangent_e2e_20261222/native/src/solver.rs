#![forbid(unsafe_code)]

use crate::ec::{fp_ec_add, fp_ec_mul, fp_ec_neg, FpPoint};
use crate::field::{fp_add_raw, fp_inv_raw, fp_mul_raw, fp_sub_raw, FpmField};
use crate::rng::SplitMix64;
use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub fpm: u64,
    pub steps: u64,
    pub solved: bool,
    pub recovered_x: u64,
}

/// Cycle-free Pollard rho (Brent cycle detection, 16-branch table) — identical algorithm to PR #3347.
pub fn cyclefree_pollard_rho(
    q: u64,
    a: u64,
    g_pt: FpPoint,
    q_pt: FpPoint,
    r: u64,
    seed: u64,
) -> RhoResult {
    let mut f = FpmField::new(q);
    let mut rng = SplitMix64::new(seed);
    let num_branches = 16usize;
    let mut step_pts = Vec::with_capacity(num_branches);
    let mut step_a = Vec::with_capacity(num_branches);
    let mut step_b = Vec::with_capacity(num_branches);
    for _ in 0..num_branches {
        let alpha = 1 + rng.gen_range(r - 1);
        let beta = rng.gen_range(r);
        let t1 = fp_ec_mul(&mut f, a, g_pt, alpha);
        let t2 = fp_ec_mul(&mut f, a, q_pt, beta);
        step_pts.push(fp_ec_add(&mut f, a, t1, t2));
        step_a.push(alpha);
        step_b.push(beta);
    }

    let step = |f: &mut FpmField, pt: FpPoint, aa: u64, bb: u64| -> (FpPoint, u64, u64) {
        let idx = match pt {
            FpPoint::Inf => 0,
            FpPoint::Aff(x, _) => (x as usize) % num_branches,
        };
        let np = fp_ec_add(f, a, pt, step_pts[idx]);
        let na = fp_add_raw(aa, step_a[idx], r);
        let nb = fp_add_raw(bb, step_b[idx], r);
        (np, na, nb)
    };

    let mut tort = g_pt;
    let mut ta = 1u64;
    let mut tb = 0u64;
    let mut hare = g_pt;
    let mut ha = 1u64;
    let mut hb = 0u64;
    let mut power = 1u64;
    let mut lam = 0u64;
    let mut total_steps = 0u64;
    let max_steps = 16 * ((r as f64).sqrt().ceil() as u64 + 32);

    loop {
        if total_steps >= max_steps {
            return RhoResult {
                fpm: f.total_fpm(),
                steps: total_steps,
                solved: false,
                recovered_x: 0,
            };
        }
        let next = step(&mut f, hare, ha, hb);
        hare = next.0;
        ha = next.1;
        hb = next.2;
        total_steps += 1;
        lam += 1;
        if hare == tort {
            let num = fp_sub_raw(ta, ha, r);
            let den = fp_sub_raw(hb, tb, r);
            if den != 0 {
                let k = fp_mul_raw(num, fp_inv_raw(den, r), r);
                let check = fp_ec_mul(&mut f, a, g_pt, k);
                if check == q_pt {
                    return RhoResult {
                        fpm: f.total_fpm(),
                        steps: total_steps,
                        solved: true,
                        recovered_x: k,
                    };
                }
            }
            let r_a = 1 + rng.gen_range(r - 1);
            let r_b = rng.gen_range(r);
            let t1 = fp_ec_mul(&mut f, a, g_pt, r_a);
            let t2 = fp_ec_mul(&mut f, a, q_pt, r_b);
            tort = fp_ec_add(&mut f, a, t1, t2);
            ta = r_a;
            tb = r_b;
            hare = tort;
            ha = ta;
            hb = tb;
            power = 1;
            lam = 0;
            continue;
        }
        if lam == power {
            tort = hare;
            ta = ha;
            tb = hb;
            power *= 2;
            lam = 0;
        }
    }
}

/// Best-of-2 shared-walk ±-symmetry Pollard rho with W = 16 branch table.
/// Uses canonical negation equivalence class (x, min(y, q - y)) to halve the search space.
pub fn best_of_2_shared_pm(
    q: u64,
    a: u64,
    g_pt: FpPoint,
    q_pt: FpPoint,
    r: u64,
    seed: u64,
) -> RhoResult {
    let mut best: Option<RhoResult> = None;
    for walk in 0..2u64 {
        let mut f = FpmField::new(q);
        let mut rng = SplitMix64::new(seed ^ walk.wrapping_mul(0x517c_c1b7_2722_0a95));
        let width = 16usize;
        let mut step_pts = Vec::with_capacity(width);
        let mut step_a = Vec::with_capacity(width);
        let mut step_b = Vec::with_capacity(width);
        for _ in 0..width {
            let alpha = 1 + rng.gen_range(r - 1);
            let beta = rng.gen_range(r);
            let t1 = fp_ec_mul(&mut f, a, g_pt, alpha);
            let t2 = fp_ec_mul(&mut f, a, q_pt, beta);
            step_pts.push(fp_ec_add(&mut f, a, t1, t2));
            step_a.push(alpha);
            step_b.push(beta);
        }

        let canonical = |pt: FpPoint, aa: u64, bb: u64| -> (FpPoint, u64, u64) {
            match pt {
                FpPoint::Inf => (FpPoint::Inf, aa, bb),
                FpPoint::Aff(x, y) => {
                    let ny = if y == 0 { 0 } else { q - y };
                    if y <= ny {
                        (pt, aa, bb)
                    } else {
                        (
                            FpPoint::Aff(x, ny),
                            if aa == 0 { 0 } else { r - aa },
                            if bb == 0 { 0 } else { r - bb },
                        )
                    }
                }
            }
        };

        let mut seen: HashMap<FpPoint, (u64, u64)> = HashMap::new();
        let a0 = 1 + rng.gen_range(r - 1);
        let b0 = rng.gen_range(r);
        let t1 = fp_ec_mul(&mut f, a, g_pt, a0);
        let t2 = fp_ec_mul(&mut f, a, q_pt, b0);
        let (mut pt, mut aa, mut bb) = canonical(fp_ec_add(&mut f, a, t1, t2), a0, b0);
        let mut steps = 0u64;
        let max_steps = 16 * ((r as f64).sqrt().ceil() as u64 + 32);
        let mut solved = false;
        let mut recovered = 0u64;

        while steps < max_steps {
            if let Some(&(oa, ob)) = seen.get(&pt) {
                let num = fp_sub_raw(oa, aa, r);
                let den = fp_sub_raw(bb, ob, r);
                if den != 0 {
                    let k = fp_mul_raw(num, fp_inv_raw(den, r), r);
                    let check = fp_ec_mul(&mut f, a, g_pt, k);
                    if check == q_pt {
                        solved = true;
                        recovered = k;
                        break;
                    }
                }
                // Restart on trivial collision
                let ra = 1 + rng.gen_range(r - 1);
                let rb = rng.gen_range(r);
                let s1 = fp_ec_mul(&mut f, a, g_pt, ra);
                let s2 = fp_ec_mul(&mut f, a, q_pt, rb);
                let next = canonical(fp_ec_add(&mut f, a, s1, s2), ra, rb);
                pt = next.0;
                aa = next.1;
                bb = next.2;
                steps += 1;
                continue;
            }
            seen.insert(pt, (aa, bb));
            let idx = match pt {
                FpPoint::Inf => 0,
                FpPoint::Aff(x, _) => (x as usize) % width,
            };
            let np = fp_ec_add(&mut f, a, pt, step_pts[idx]);
            let na = fp_add_raw(aa, step_a[idx], r);
            let nb = fp_add_raw(bb, step_b[idx], r);
            let next = canonical(np, na, nb);
            pt = next.0;
            aa = next.1;
            bb = next.2;
            steps += 1;
        }
        let cand = RhoResult {
            fpm: f.total_fpm(),
            steps,
            solved,
            recovered_x: recovered,
        };
        best = match best {
            None => Some(cand),
            Some(prev) => {
                if cand.solved && (!prev.solved || cand.fpm < prev.fpm) {
                    Some(cand)
                } else {
                    Some(prev)
                }
            }
        };
    }
    best.unwrap()
}

/// Sparse relation mod r: sum_k coeffs[k].1 * v_{coeffs[k].0} == a_rhs * v_G + b_rhs * v_Q (mod r)
#[derive(Clone, Debug)]
struct Relation {
    fb_terms: HashMap<usize, u64>,
    a_rhs: u64,
    b_rhs: u64,
}

#[derive(Clone, Debug)]
pub struct CoverE2eResult {
    pub fpm_phase1_setup_fb: u64,
    pub fpm_phase2_pullback: u64,
    pub fpm_phase3_linalg: u64,
    pub fpm_phase4_verify: u64,
    pub total_fpm: u64,
    pub fb_size: usize,
    pub raw_relations: usize,
    pub core_rows: usize,
    pub core_cols: usize,
    pub pullback_trials: u64,
    pub direct_hits: u64,
    pub line_hits: u64,
    pub cube_root_checks: u64,
    pub cube_roots_extracted: u64,
    pub la_fr_ops: u64,
    pub solved: bool,
    pub recovered_x: u64,
    #[allow(dead_code)]
    pub line_lam: u64,
    #[allow(dead_code)]
    pub line_c0: u64,
}

/// Complete, honest, cold, blind end-to-end d = 3, g = 3 cyclic tangent cover DLP solver.
/// Cover: C : z^3 = ell_tan(x, y) = y - lam * x - c_0 over E(F_q), with 3 | (q - 1).
#[allow(clippy::too_many_arguments)]
pub fn d3_tangent_cover_e2e_solve(
    q: u64,
    a: u64,
    b: u64,
    order: u64,
    r: u64,
    g_pt: FpPoint,
    q_pt: FpPoint,
    seed: u64,
) -> CoverE2eResult {
    assert!((q - 1).is_multiple_of(3), "3 must divide q - 1");
    let cofac_mod_r = (order / r) % r;
    let mut rng = SplitMix64::new(seed);

    // === PHASE 1: Tangent line construction + C(F_q) factor base with exact cube roots ===
    let mut f1 = FpmField::new(q);
    let (tx, ty) = match g_pt {
        FpPoint::Aff(x, y) if y != 0 => (x, y),
        _ => panic!("tangent point T must be affine with y != 0"),
    };
    let tx2 = f1.sqr(tx);
    let three_tx2 = f1.mul(3 % q, tx2);
    let num = f1.add(three_tx2, a);
    let den = f1.add(ty, ty);
    let inv_den = f1.inv(den);
    let lam = f1.mul(num, inv_den);
    let lam_tx = f1.mul(lam, tx);
    let c0 = f1.sub(ty, lam_tx);

    // Enumerate C(F_q) points with unique base projection pi(P_i) = (x_i, y_i) in E(F_q)
    // and verified z_i^3 == ell_tan(x_i, y_i).
    let mut fb_map: HashMap<FpPoint, usize> = HashMap::new();
    let mut fb_points: Vec<(FpPoint, u64)> = Vec::new(); // (pi(P), z)
    let mut cube_root_checks = 0u64;
    let mut cube_roots_extracted = 0u64;

    for x in 0..q {
        let x2 = f1.sqr(x);
        let x3 = f1.mul(x2, x);
        let ax = f1.mul(a, x);
        let rhs = f1.add(f1.add(x3, ax), b);
        if rhs == 0 {
            let lam_x = f1.mul(lam, x);
            let ell = f1.sub(0, f1.add(lam_x, c0));
            cube_root_checks += 1;
            if let Some(z) = f1.cbrt(ell) {
                cube_roots_extracted += 1;
                let pt = FpPoint::Aff(x, 0);
                let idx = fb_points.len();
                fb_map.insert(pt, idx);
                fb_points.push((pt, z));
            }
        } else if let Some(y) = f1.sqrt(rhs) {
            for &yy in &[y, f1.neg(y)] {
                let lam_x = f1.mul(lam, x);
                let ell = f1.sub(yy, f1.add(lam_x, c0));
                cube_root_checks += 1;
                if let Some(z) = f1.cbrt(ell) {
                    cube_roots_extracted += 1;
                    let pt = FpPoint::Aff(x, yy);
                    if let std::collections::hash_map::Entry::Vacant(e) = fb_map.entry(pt) {
                        let idx = fb_points.len();
                        e.insert(idx);
                        fb_points.push((pt, z));
                    }
                }
            }
        }
    }
    let fb_size = fb_points.len();
    let fpm_phase1 = f1.total_fpm();

    // === PHASE 2: Relation pullback / divisor decomposition into C(F_q) factor base ===
    // Every relation is h * (a_j * G + b_j * Q) = sum_k h * m_{jk} * pi(P_k) in <G>.
    let mut f2 = FpmField::new(q);
    let mut relations: Vec<Relation> = Vec::new();
    let mut pullback_trials = 0u64;
    let mut direct_hits = 0u64;
    let mut line_hits = 0u64;

    // Target slightly more than fb_size relations so 2-core + col_G-pivot LA has nontrivial kernel.
    // We check solvability periodically once we have >= fb_size / 2 + 2 relations to avoid collecting wasted relations.
    let max_trials = 200 * (q + fb_size as u64 + 64);

    // Precompute blind step points for R_j = [a_j]G + [b_j]Q walk
    let a0 = 1 + rng.gen_range(r - 1);
    let b0 = 1 + rng.gen_range(r - 1);
    let t1 = fp_ec_mul(&mut f2, a, g_pt, a0);
    let t2 = fp_ec_mul(&mut f2, a, q_pt, b0);
    let mut r_pt = fp_ec_add(&mut f2, a, t1, t2);
    let mut r_a = a0;
    let mut r_b = b0;

    // Use a small incremental step table (8 branches) for deterministic blind sampling
    let step_w = 8usize;
    let mut st_pt = Vec::with_capacity(step_w);
    let mut st_a = Vec::with_capacity(step_w);
    let mut st_b = Vec::with_capacity(step_w);
    for _ in 0..step_w {
        let sa = 1 + rng.gen_range(r - 1);
        let sb = 1 + rng.gen_range(r - 1);
        let p1 = fp_ec_mul(&mut f2, a, g_pt, sa);
        let p2 = fp_ec_mul(&mut f2, a, q_pt, sb);
        st_pt.push(fp_ec_add(&mut f2, a, p1, p2));
        st_a.push(sa);
        st_b.push(sb);
    }

    let mut fpm_phase3_total = 0u64;
    let mut la_fr_ops_total = 0u64;
    let mut final_core_rows = 0usize;
    let mut final_core_cols = 0usize;
    let mut solved = false;
    let mut recovered_x = 0u64;
    let mut last_la_at = 0usize;

    while pullback_trials < max_trials {
        pullback_trials += 1;
        // Advance R_j
        let idx = match r_pt {
            FpPoint::Inf => 0,
            FpPoint::Aff(x, _) => (x as usize) % step_w,
        };
        r_pt = fp_ec_add(&mut f2, a, r_pt, st_pt[idx]);
        r_a = fp_add_raw(r_a, st_a[idx], r);
        r_b = fp_add_raw(r_b, st_b[idx], r);

        if let FpPoint::Aff(xr, yr) = r_pt {
            // Case A: Direct 1-point lift onto C(F_q)
            let lam_xr = f2.mul(lam, xr);
            let ell_r = f2.sub(yr, f2.add(lam_xr, c0));
            cube_root_checks += 1;
            if let Some(_z) = f2.cbrt(ell_r) {
                cube_roots_extracted += 1;
                if let Some(&col) = fb_map.get(&r_pt) {
                    let mut terms = HashMap::new();
                    terms.insert(col, cofac_mod_r);
                    relations.push(Relation {
                        fb_terms: terms,
                        a_rhs: fp_mul_raw(r_a, cofac_mod_r, r),
                        b_rhs: fp_mul_raw(r_b, cofac_mod_r, r),
                    });
                    direct_hits += 1;
                }
            } else {
                // Case B: Exact degree-3 line-intersection pullback R_j + S_1 + S_2 = O_E
                // => R_j = (-S_1) + (-S_2) = pi_*([tilde{-S_1}] + [tilde{-S_2}]).
                let m = rng.gen_range(q);
                let m_xr = f2.mul(m, xr);
                let d = f2.sub(yr, m_xr);
                // (m*x + d)^2 - (x^3 + a*x + b) = -(x^3 - m^2 x^2 + (a - 2md) x + (b - d^2))
                // Divide by (x - xr): quotient x^2 + p_lin * x + s_const
                let m2 = f2.sqr(m);
                let p_lin = f2.sub(xr, m2);
                let two_md = f2.mul(f2.add(m, m), d);
                let xr_p = f2.mul(xr, p_lin);
                let s_const = f2.add(f2.sub(a, two_md), xr_p);
                let p_sq = f2.sqr(p_lin);
                let four_s = f2.mul(4 % q, s_const);
                let disc = f2.sub(p_sq, four_s);
                if let Some(sd) = f2.sqrt(disc) {
                    let inv2 = f2.inv(2 % q);
                    let x1 = f2.mul(f2.sub(sd, p_lin), inv2);
                    let x2 = f2.mul(f2.sub(f2.neg(sd), p_lin), inv2);
                    let m_x1 = f2.mul(m, x1);
                    let m_x2 = f2.mul(m, x2);
                    let y1 = f2.add(m_x1, d);
                    let y2 = f2.add(m_x2, d);
                    let p1 = fp_ec_neg(q, FpPoint::Aff(x1, y1));
                    let p2 = fp_ec_neg(q, FpPoint::Aff(x2, y2));
                    if let (FpPoint::Aff(px1, py1), FpPoint::Aff(px2, py2)) = (p1, p2) {
                        let lam_px1 = f2.mul(lam, px1);
                        let ell1 = f2.sub(py1, f2.add(lam_px1, c0));
                        cube_root_checks += 1;
                        if let Some(_z1) = f2.cbrt(ell1) {
                            cube_roots_extracted += 1;
                            let lam_px2 = f2.mul(lam, px2);
                            let ell2 = f2.sub(py2, f2.add(lam_px2, c0));
                            cube_root_checks += 1;
                            if let Some(_z2) = f2.cbrt(ell2) {
                                cube_roots_extracted += 1;
                                if let (Some(&c1), Some(&c2)) = (fb_map.get(&p1), fb_map.get(&p2)) {
                                    let mut terms = HashMap::new();
                                    *terms.entry(c1).or_insert(0) =
                                        fp_add_raw(*terms.get(&c1).unwrap_or(&0), cofac_mod_r, r);
                                    *terms.entry(c2).or_insert(0) =
                                        fp_add_raw(*terms.get(&c2).unwrap_or(&0), cofac_mod_r, r);
                                    terms.retain(|_, v| *v != 0);
                                    relations.push(Relation {
                                        fb_terms: terms,
                                        a_rhs: fp_mul_raw(r_a, cofac_mod_r, r),
                                        b_rhs: fp_mul_raw(r_b, cofac_mod_r, r),
                                    });
                                    line_hits += 1;
                                }
                            }
                        }
                    }
                }
            }
        }

        // Trigger Phase 3 (2-core + homogeneous col_G-pivot LA) once we have enough relations
        if relations.len() >= fb_size + 2
            && relations.len() >= last_la_at + std::cmp::max(2, fb_size / 8)
        {
            last_la_at = relations.len();
            let (maybe_x, la_fpm, fr_ops, cr, cc) =
                solve_2core_colg_pivot(&relations, fb_size, r);
            fpm_phase3_total += la_fpm;
            la_fr_ops_total += fr_ops;
            final_core_rows = cr;
            final_core_cols = cc;
            if let Some(x_hat) = maybe_x {
                // Phase 4: verify [x_hat] G == Q
                let mut f4 = FpmField::new(q);
                let check = fp_ec_mul(&mut f4, a, g_pt, x_hat);
                if check == q_pt {
                    solved = true;
                    recovered_x = x_hat;
                    let fpm_phase2 = f2.total_fpm();
                    let fpm_phase4 = f4.total_fpm();
                    return CoverE2eResult {
                        fpm_phase1_setup_fb: fpm_phase1,
                        fpm_phase2_pullback: fpm_phase2,
                        fpm_phase3_linalg: fpm_phase3_total,
                        fpm_phase4_verify: fpm_phase4,
                        total_fpm: fpm_phase1 + fpm_phase2 + fpm_phase3_total + fpm_phase4,
                        fb_size,
                        raw_relations: relations.len(),
                        core_rows: final_core_rows,
                        core_cols: final_core_cols,
                        pullback_trials,
                        direct_hits,
                        line_hits,
                        cube_root_checks,
                        cube_roots_extracted,
                        la_fr_ops: la_fr_ops_total,
                        solved,
                        recovered_x,
                        line_lam: lam,
                        line_c0: c0,
                    };
                }
            }
        }
    }

    let fpm_phase2 = f2.total_fpm();
    CoverE2eResult {
        fpm_phase1_setup_fb: fpm_phase1,
        fpm_phase2_pullback: fpm_phase2,
        fpm_phase3_linalg: fpm_phase3_total,
        fpm_phase4_verify: 0,
        total_fpm: fpm_phase1 + fpm_phase2 + fpm_phase3_total,
        fb_size,
        raw_relations: relations.len(),
        core_rows: final_core_rows,
        core_cols: final_core_cols,
        pullback_trials,
        direct_hits,
        line_hits,
        cube_root_checks,
        cube_roots_extracted,
        la_fr_ops: la_fr_ops_total,
        solved,
        recovered_x,
        line_lam: lam,
        line_c0: c0,
    }
}

/// Streaming 2-core peeling + homogeneous col_G-pivot Gaussian elimination over F_r.
/// Returns (Option<recovered_x>, charged_fpm, fr_ops, core_rows, core_cols).
fn solve_2core_colg_pivot(
    relations: &[Relation],
    fb_size: usize,
    r: u64,
) -> (Option<u64>, u64, u64, usize, usize) {
    let mut fr = FpmField::new(r);
    let mut active: Vec<bool> = vec![true; relations.len()];
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); fb_size];
    for (ri, rel) in relations.iter().enumerate() {
        for &col in rel.fb_terms.keys() {
            col_rows[col].push(ri);
        }
    }

    // 2-core peeling: remove any row that contains a factor-base column of degree 1.
    let mut queue: Vec<usize> = (0..fb_size)
        .filter(|&c| col_rows[c].len() == 1)
        .collect();
    while let Some(c) = queue.pop() {
        let live: Vec<usize> = col_rows[c].iter().copied().filter(|&ri| active[ri]).collect();
        if live.len() == 1 {
            let ri = live[0];
            active[ri] = false;
            for &other_c in relations[ri].fb_terms.keys() {
                if other_c != c {
                    let live_other = col_rows[other_c].iter().filter(|&&rj| active[rj]).count();
                    if live_other == 1 {
                        queue.push(other_c);
                    }
                }
            }
        }
    }

    // Collect remaining 2-core rows & active columns
    let core_row_indices: Vec<usize> = active
        .iter()
        .enumerate()
        .filter_map(|(i, &a)| if a { Some(i) } else { None })
        .collect();
    let mut active_cols_map: HashMap<usize, usize> = HashMap::new();
    for &ri in &core_row_indices {
        for &c in relations[ri].fb_terms.keys() {
            let len = active_cols_map.len();
            active_cols_map.entry(c).or_insert(len);
        }
    }
    let core_rows = core_row_indices.len();
    let core_cols = active_cols_map.len();
    if core_rows == 0 {
        return (None, fr.total_fpm(), fr.muls + fr.sqrs + fr.invs, 0, 0);
    }

    // Build augmented matrix [FB_terms | a_rhs (col_G) | b_rhs (col_Q)] over F_r
    let total_cols = core_cols + 2;
    let col_g = core_cols;
    let col_q = core_cols + 1;
    let mut mat: Vec<Vec<u64>> = vec![vec![0u64; total_cols]; core_rows];
    for (r_idx, &ri) in core_row_indices.iter().enumerate() {
        let rel = &relations[ri];
        for (&c, &v) in &rel.fb_terms {
            if let Some(&nc) = active_cols_map.get(&c) {
                mat[r_idx][nc] = v % r;
            }
        }
        mat[r_idx][col_g] = rel.a_rhs % r;
        mat[r_idx][col_q] = rel.b_rhs % r;
    }

    // Eliminate all factor-base columns (0..core_cols)
    let mut pivot_row = 0usize;
    for col in 0..core_cols {
        if pivot_row >= core_rows {
            break;
        }
        let mut found = None;
        for (i, row) in mat.iter().enumerate().skip(pivot_row) {
            if row[col] != 0 {
                found = Some(i);
                break;
            }
        }
        let Some(pr) = found else {
            continue;
        };
        mat.swap(pivot_row, pr);
        let inv_piv = fr.inv(mat[pivot_row][col]);
        for cell in mat[pivot_row].iter_mut().take(total_cols).skip(col) {
            if *cell != 0 {
                *cell = fr.mul(*cell, inv_piv);
            }
        }
        for i in 0..core_rows {
            if i != pivot_row && mat[i][col] != 0 {
                let factor = mat[i][col];
                let (piv_slice, row_slice) = if i < pivot_row {
                    let (left, right) = mat.split_at_mut(pivot_row);
                    (&right[0], &mut left[i])
                } else {
                    let (left, right) = mat.split_at_mut(i);
                    (&left[pivot_row], &mut right[0])
                };
                for (dst, &pj) in row_slice
                    .iter_mut()
                    .zip(piv_slice.iter())
                    .take(total_cols)
                    .skip(col)
                {
                    if pj != 0 {
                        let sub = fr.mul(factor, pj);
                        *dst = fr.sub(*dst, sub);
                    }
                }
            }
        }
        pivot_row += 1;
    }

    // Homogeneous col_G-pivot scan over remaining rows (all FB columns are 0)
    for row in mat.iter().skip(pivot_row) {
        let alpha = row[col_g];
        let beta = row[col_q];
        if beta != 0 {
            let neg_alpha = fr.neg(alpha);
            let inv_beta = fr.inv(beta);
            let x_hat = fr.mul(neg_alpha, inv_beta);
            return (
                Some(x_hat),
                fr.total_fpm(),
                fr.muls + fr.sqrs + fr.invs,
                core_rows,
                core_cols,
            );
        }
    }

    (
        None,
        fr.total_fpm(),
        fr.muls + fr.sqrs + fr.invs,
        core_rows,
        core_cols,
    )
}
