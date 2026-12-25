//! Arm A (`hlp_g2_prym`): Same-Field Genus-2 Howe–Leprévost–Poonen `(2,2)`-Gluing
//! `C_2 : Y^2 = a_6 X^6 + a_4 X^4 + a_2 X^2 + a_0` over `F_p` (`Jac(C_2) ~_{F_p} E'_{hlp} x E`)
//! with ultra-smooth `#E'_{hlp}(F_p)`, `0`-inversion projective Cantor reduction of
//! `phi_1^*(S_1) + phi_2^*(R_j)`, `W = 128` Montgomery batch inversion, flat open-addressed
//! quadratic-splitting lookup, and `phi_{2,*}` Prym pushforward eliminating all `E'_{hlp}` unknowns.

use std::collections::HashMap;
use std::time::Instant;

use crate::fp_ec::{
    batch_inv_fp, mod_add, mod_mul, Curve, EcPoint, Fp, OpCounters, QuadraticPairTable, Relation,
    SolveOutcome, SparseEchelon, SplitMix64,
};

const BATCH_W: usize = 128;
const NUM_AUX_SHIFTS: usize = 256;

#[derive(Clone, Debug)]
pub struct HlpGluedCoverG2 {
    pub fp: Fp,
    pub target_e: Curve,
    pub aux_e1: Curve,
    pub a6: u64,
    pub a4: u64,
    pub a2: u64,
    pub a0: u64,
    pub inv_a6: u64,
    pub a4_div3: u64,
    pub a2_div3: u64,
}

impl HlpGluedCoverG2 {
    /// Constructs a discriminant-matched HLP `(2,2)`-gluing `C_2 / F_p` from `(E, x0, lambda)`
    /// (`f_E(x0) != 0`, `lambda != 0`), where `E_2 == E` identically and `E_1 == E'_{hlp}`
    /// (works both when `#E[2](F_p) > 1` and when `#E[2](F_p) == 1`, i.e., `0` `F_p`-roots!).
    pub fn build(target_e: Curve, x0: u64, lambda: u64, c: &mut OpCounters) -> Self {
        let fp = target_e.fp;
        let fx0 = target_e.eval_rhs(x0, c);
        assert!(fx0 != 0 && lambda != 0);
        let inv_lam = fp.inv(lambda, c);
        let inv_lam2 = fp.sqr(inv_lam, c);
        let a0 = lambda % fp.p;
        let three_x0 = fp.add(fp.add(x0, x0), x0);
        let a2 = three_x0;
        let three_x0_sq_plus_a = fp.add(fp.mul(three_x0, x0, c), target_e.a);
        let a4 = fp.mul(three_x0_sq_plus_a, inv_lam, c);
        let a6 = fp.mul(fx0, inv_lam2, c);
        let inv_a6 = fp.inv(a6, c);

        // Compute short-Weierstrass coefficients of auxiliary quotient E_1:
        // v^2 = a6 t^3 + a4 t^2 + a2 t + a0  =>  V^2 = U^3 + A_1 U + B_1 via U = a6 t + a4/3
        let inv3 = fp.inv(3, c);
        let a4_div3 = fp.mul(a4, inv3, c);
        let a4_sq_div3 = fp.mul(a4, a4_div3, c);
        let aux_a = fp.sub(fp.mul(a6, a2, c), a4_sq_div3);
        let inv27 = fp.mul(fp.sqr(inv3, c), inv3, c);
        let a4_cub = fp.mul(fp.sqr(a4, c), a4, c);
        let t1 = fp.mul(fp.add(a4_cub, a4_cub), inv27, c);
        let t2 = fp.mul(a6, fp.mul(a2, a4_div3, c), c);
        let t3 = fp.mul(fp.sqr(a6, c), a0, c);
        let aux_b = fp.add(fp.sub(t1, t2), t3);
        let aux_e1 = Curve::new(fp.p, aux_a, aux_b);

        Self {
            fp,
            target_e,
            aux_e1,
            a6,
            a4,
            a2,
            a0,
            inv_a6,
            a4_div3,
            a2_div3: x0 % fp.p,
        }
    }

    #[inline]
    pub fn eval_f6(&self, x: u64, c: &mut OpCounters) -> u64 {
        let x2 = self.fp.sqr(x, c);
        let t1 = self.fp.add(self.fp.mul(self.a6, x2, c), self.a4);
        let t2 = self.fp.add(self.fp.mul(t1, x2, c), self.a2);
        self.fp.add(self.fp.mul(t2, x2, c), self.a0)
    }

    #[inline]
    pub fn phi2(&self, x: u64, y: u64, c: &mut OpCounters) -> EcPoint {
        if x == 0 {
            return None;
        }
        let inv_x = self.fp.inv(x, c);
        let inv_x2 = self.fp.sqr(inv_x, c);
        let inv_x3 = self.fp.mul(inv_x2, inv_x, c);
        let u2 = self.fp.add(self.fp.mul(self.a0, inv_x2, c), self.a2_div3);
        let v2 = self.fp.mul(self.a0, self.fp.mul(y, inv_x3, c), c);
        Some((u2, v2))
    }

    /// Checks `Delta(target_e) * Delta(aux_e1) in (F_p^x)^2` (discriminant-matched mod squares).
    pub fn check_discriminant_matched(&self) -> bool {
        let mut c = OpCounters::default();
        let disc = |cv: &Curve, c: &mut OpCounters| -> u64 {
            let a3 = self.fp.mul(self.fp.sqr(cv.a, c), cv.a, c);
            let b2 = self.fp.sqr(cv.b, c);
            let t1 = self.fp.mul(4, a3, c);
            let t2 = self.fp.mul(27, b2, c);
            self.fp.neg(self.fp.mul(16, self.fp.add(t1, t2), c))
        };
        let d_e = disc(&self.target_e, &mut c);
        let d_aux = disc(&self.aux_e1, &mut c);
        let prod = self.fp.mul(d_e, d_aux, &mut c);
        d_e != 0 && d_aux != 0 && self.fp.legendre(prod, &mut c) == 1
    }
}

#[derive(Clone, Copy)]
struct ShiftCandidate {
    s1: u64,
    y1: u64,
    ds: u64,
    u2: u64,
    u1: u64,
    u0: u64,
}

/// Cold blind solver for Arm A (`hlp_g2_prym`) on `(E, G, r, Q)`.
#[allow(clippy::too_many_arguments)]
pub fn solve_hlp_g2_prym(
    target_e: Curve,
    g: (u64, u64),
    r: u64,
    cofactor: u64,
    q: (u64, u64),
    x0: u64,
    lambda: u64,
    fb_k: usize,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let fp = target_e.fp;
    let cover = HlpGluedCoverG2::build(target_e, x0, lambda, &mut c);

    // 1. Build folded genus-2 factor base B_2 (4*k points (+-x, +-y) -> k folded E[r] columns)
    let mut fb_e: Vec<(u64, u64)> = Vec::with_capacity(fb_k);
    let mut seen_e_x: Vec<u64> = Vec::with_capacity(fb_k);
    let mut b2_lookup: HashMap<u64, (usize, i64)> = HashMap::with_capacity(fb_k * 4);
    let mut xb_coords: Vec<u64> = Vec::with_capacity(fb_k * 2);

    for x in 1..=((fp.p - 1) / 2) {
        let f6 = cover.eval_f6(x, &mut c);
        if f6 == 0 {
            continue;
        }
        let Some(y) = fp.sqrt(f6, &mut c) else {
            continue;
        };
        let Some(pt) = cover.phi2(x, y, &mut c) else {
            continue;
        };
        if cofactor > 1 && target_e.mul(r, Some(pt), &mut c).is_some() {
            continue;
        }
        if seen_e_x.contains(&pt.0) {
            continue;
        }
        let col = fb_e.len();
        fb_e.push(pt);
        seen_e_x.push(pt.0);
        let nx = fp.neg(x);
        let ny = fp.neg(y);
        xb_coords.push(x);
        xb_coords.push(nx);
        // (+x, +y) -> +pt, (-x, -y) -> +pt, (-x, +y) -> -pt, (+x, -y) -> -pt
        b2_lookup.insert((x << 20) | y, (col, 1));
        b2_lookup.insert((nx << 20) | ny, (col, 1));
        b2_lookup.insert((nx << 20) | y, (col, -1));
        b2_lookup.insert((x << 20) | ny, (col, -1));
        if fb_e.len() == fb_k {
            break;
        }
    }
    let fb_cols = fb_e.len();
    let pair_table = QuadraticPairTable::build(&fp, &xb_coords, &mut c);

    // 2. Collect auxiliary shifts S_1 in E'_{hlp}(F_p)
    let mut shifts: Vec<(u64, u64)> = Vec::with_capacity(NUM_AUX_SHIFTS);
    for ux in 1..fp.p {
        let rhs = cover.aux_e1.eval_rhs(ux, &mut c);
        if rhs == 0 {
            continue;
        }
        if let Some(vy) = fp.sqrt(rhs, &mut c) {
            let s1 = fp.mul(fp.sub(ux, cover.a4_div3), cover.inv_a6, &mut c);
            let y1 = fp.mul(vy, cover.inv_a6, &mut c);
            shifts.push((s1, y1));
            if shifts.len() >= NUM_AUX_SHIFTS {
                break;
            }
            let ny1 = fp.neg(y1);
            shifts.push((s1, ny1));
            if shifts.len() >= NUM_AUX_SHIFTS {
                break;
            }
        }
    }

    // 3. Incremental walk R = [a]G + [b]Q on E[r] + batched 0-inversion Cantor reduction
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

    let mut cands: Vec<ShiftCandidate> = Vec::with_capacity(BATCH_W);
    let mut u2_vals: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut prefix: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut inv_u2s: Vec<u64> = Vec::with_capacity(BATCH_W);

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
            let dz = fp.sub(r_pt.0, cover.a2_div3);
            if dz != 0 {
                let inv_dz = fp.inv(dz, &mut c);
                let s2 = fp.mul(cover.a0, inv_dz, &mut c);
                let k3 = fp.mul(r_pt.1, inv_dz, &mut c);
                let two_k3 = fp.add(k3, k3);
                let k3_sq = fp.sqr(k3, &mut c);
                let two_k3_sq = fp.add(k3_sq, k3_sq);

                cands.clear();
                for (shift_i, &(s1, y1)) in shifts.iter().enumerate() {
                    let is_last = shift_i + 1 == shifts.len();
                    let ds = fp.sub(s2, s1);
                    if ds != 0 {
                        let ds_sq = fp.sqr(ds, &mut c);
                        let u2 = fp.sub(fp.mul(cover.a6, ds_sq, &mut c), k3_sq);
                        if u2 != 0 {
                            let u1 = fp.mul(two_k3, y1, &mut c);
                            let a4_ds2 = fp.mul(cover.a4, ds_sq, &mut c);
                            let y1_sq = fp.sqr(y1, &mut c);
                            let two_k3_sq_s1 = fp.mul(two_k3_sq, s1, &mut c);
                            let s12_u2 = fp.mul(fp.add(s1, s2), u2, &mut c);
                            let u0 = fp.add(fp.add(fp.sub(a4_ds2, y1_sq), two_k3_sq_s1), s12_u2);
                            cands.push(ShiftCandidate {
                                s1,
                                y1,
                                ds,
                                u2,
                                u1,
                                u0,
                            });
                        }
                    }
                    if cands.len() == BATCH_W || (is_last && !cands.is_empty()) {
                        trials += cands.len() as u64;
                        u2_vals.clear();
                        u2_vals.extend(cands.iter().map(|it| it.u2));
                        batch_inv_fp(&fp, &u2_vals, &mut prefix, &mut inv_u2s, &mut c);
                        for (idx, it) in cands.iter().enumerate() {
                            let inv_u2 = inv_u2s[idx];
                            let s_root = fp.neg(fp.mul(it.u1, inv_u2, &mut c));
                            let p_root = fp.mul(it.u0, inv_u2, &mut c);
                            let mut solved_x: Option<u64> = None;
                            pair_table.for_each_match(s_root, p_root, |x1, x2| {
                                let inv_ds = fp.inv(it.ds, &mut c);
                                let w3 = k3;
                                let w2 = fp.neg(it.y1);
                                let w1 = fp.neg(fp.mul(k3, it.s1, &mut c));
                                let w0 = fp.mul(it.y1, s2, &mut c);
                                let eval_mv = |x: u64, c: &mut OpCounters| -> u64 {
                                    let t1 = fp.add(fp.mul(w3, x, c), w2);
                                    let t2 = fp.add(fp.mul(t1, x, c), w1);
                                    let vn = fp.add(fp.mul(t2, x, c), w0);
                                    fp.neg(fp.mul(vn, inv_ds, c))
                                };
                                let y_1 = eval_mv(x1, &mut c);
                                let Some(&(c1, sgn1)) = b2_lookup.get(&((x1 << 20) | y_1)) else {
                                    return false;
                                };
                                let y_2 = eval_mv(x2, &mut c);
                                let Some(&(c2, sgn2)) = b2_lookup.get(&((x2 << 20) | y_2)) else {
                                    return false;
                                };
                                // [2]R_j == sgn1 * F_{c1} + sgn2 * F_{c2}
                                // => -sgn1 * F_{c1} - sgn2 * F_{c2} + 2*cur_a + 2*cur_b * x == 0 (mod r)
                                relations += 1;
                                let two_a = mod_mul(2, cur_a, r);
                                let two_b = mod_mul(2, cur_b, r);
                                let rel = Relation::from_signed_terms(
                                    &[(c1, -sgn1), (c2, -sgn2)],
                                    two_a,
                                    two_b,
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
                        cands.clear();
                    }
                }
            }
        }
        cur_a = mod_add(cur_a, step_a, r);
        cur_b = mod_add(cur_b, step_b, r);
        cur_r = target_e.add(cur_r, Some(step_pt), &mut c);
    }
}
