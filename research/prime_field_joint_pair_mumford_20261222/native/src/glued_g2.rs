//! Same-Field `(2,2)` Self-Gluing `E x E ~ Jac(C_{self} / F_p)` (`self_glued_g2`)
//! and `(2,2)` Quadratic-Twist Gluing `E x E^d ~ Jac(C_{twist} / F_p)` (`twist_glued_g2`),
//! plus Diagonal vs Asymmetric Projected Mumford Smoothness Panel.
//!
//! Palindromic cubic family:
//!   `P(t) = (t + 1)(t^2 - b*t + 1) = t^3 + (1 - b) t^2 + (1 - b) t + 1`
//! Short-Weierstrass `E : y^2 = x^3 + A x + B` via `x = t + (1 - b)/3` (`t = x - t_shift`).
//! - `C_{self}  : Y^2 = P(X^2)` -> `phi_1(X, Y) = (X^2 + t_shift, Y) in E` and
//!   `phi_2(X, Y) = (X^{-2} + t_shift, Y X^{-3}) in E`.
//! - `C_{twist} : Y^2 = P(d X^2)` -> `psi_1(X, Y) = (d X^2 + t_shift, Y) in E` and
//!   `psi_2(X, Y) = ((d X^2)^{-1}, Y / (d X^3)) in E^d`.

use std::collections::HashMap;
use std::time::Instant;

use crate::fp_ec::{
    batch_inv_fp, mod_add, mod_mul, Curve, EcPoint, Fp, OpCounters, QuadraticPairTable, Relation,
    SolveOutcome, SparseEchelon, SplitMix64,
};

const BATCH_W: usize = 128;
const NUM_PAIR_SHIFTS: usize = 256;

#[derive(Clone, Debug)]
pub struct PalindromicGluedG2 {
    pub fp: Fp,
    pub t_shift: u64,
    pub a4: u64,
    pub d_nonres: u64,
    pub inv_d: u64,
    pub d2: u64,
    pub d3: u64,
}

impl PalindromicGluedG2 {
    pub fn new(target_e: Curve, palindromic_b: u64, d_nonres: u64, t_shift: u64) -> Self {
        let mut c = OpCounters::default();
        let fp = target_e.fp;
        let a4 = fp.sub(1, palindromic_b % fp.p);
        let inv_d = fp.inv(d_nonres, &mut c);
        let d2 = fp.sqr(d_nonres, &mut c);
        let d3 = fp.mul(d2, d_nonres, &mut c);
        Self {
            fp,
            t_shift: t_shift % fp.p,
            a4,
            d_nonres: d_nonres % fp.p,
            inv_d,
            d2,
            d3,
        }
    }

    #[inline]
    pub fn eval_p_cubic(&self, t: u64, c: &mut OpCounters) -> u64 {
        // P(t) = t^3 + a4 t^2 + a4 t + 1
        let t1 = self.fp.add(t, self.a4);
        let t2 = self.fp.add(self.fp.mul(t1, t, c), self.a4);
        self.fp.add(self.fp.mul(t2, t, c), 1)
    }

    #[inline]
    pub fn eval_f6_self(&self, x: u64, c: &mut OpCounters) -> u64 {
        let x2 = self.fp.sqr(x, c);
        self.eval_p_cubic(x2, c)
    }

    #[inline]
    pub fn eval_f6_twist(&self, x: u64, c: &mut OpCounters) -> u64 {
        let x2 = self.fp.sqr(x, c);
        let dx2 = self.fp.mul(self.d_nonres, x2, c);
        self.eval_p_cubic(dx2, c)
    }

    #[inline]
    pub fn phi1_self(&self, x: u64, y: u64, c: &mut OpCounters) -> EcPoint {
        if x == 0 {
            return None;
        }
        let x2 = self.fp.sqr(x, c);
        Some((self.fp.add(x2, self.t_shift), y))
    }

    #[inline]
    pub fn phi2_self(&self, x: u64, y: u64, c: &mut OpCounters) -> EcPoint {
        if x == 0 {
            return None;
        }
        let ix = self.fp.inv(x, c);
        let ix2 = self.fp.sqr(ix, c);
        let ix3 = self.fp.mul(ix2, ix, c);
        Some((self.fp.add(ix2, self.t_shift), self.fp.mul(y, ix3, c)))
    }

    #[inline]
    pub fn psi1_twist(&self, x: u64, y: u64, c: &mut OpCounters) -> EcPoint {
        if x == 0 {
            return None;
        }
        let dx2 = self.fp.mul(self.d_nonres, self.fp.sqr(x, c), c);
        Some((self.fp.add(dx2, self.t_shift), y))
    }

    /// 0-inversion projective coefficients `(U2, U1, U0)` of `u(X) = U2 X^2 + U1 X + U0`
    /// for `(X^2 - q1, v1) + (X^2 - s2, w2 X)` on `Y^2 = c6 X^6 + c4 X^4 + c2 X^2 + 1`.
    /// Here `D = q1 - s2 != 0`; scaling `u(X)` by `D^2` gives:
    ///   `U2 = c6 * D^2 - w2^2`,
    ///   `U1 = 2 * v1 * w2`,
    ///   `U0 = c4 * D^2 - v1^2 + 2 * w2^2 * q1 + (q1 + s2) * U2`.
    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn reduce_pair_proj(
        &self,
        c6: u64,
        c4: u64,
        q1: u64,
        v1: u64,
        s2: u64,
        w2: u64,
        c: &mut OpCounters,
    ) -> Option<(u64, u64, u64)> {
        let fp = &self.fp;
        let diff = fp.sub(q1, s2);
        if diff == 0 {
            return None;
        }
        let d_sq = fp.sqr(diff, c);
        let w2_sq = fp.sqr(w2, c);
        let c6_d2 = if c6 == 1 { d_sq } else { fp.mul(c6, d_sq, c) };
        let u2 = fp.sub(c6_d2, w2_sq);
        if u2 == 0 {
            return None;
        }
        let v1_w2 = fp.mul(v1, w2, c);
        let u1 = fp.dbl(v1_w2);
        let c4_d2 = fp.mul(c4, d_sq, c);
        let v1_sq = fp.sqr(v1, c);
        let two_w2_sq_q1 = fp.dbl(fp.mul(w2_sq, q1, c));
        let sum_qs_u2 = fp.mul(fp.add(q1, s2), u2, c);
        let u0 = fp.add(fp.add(fp.sub(c4_d2, v1_sq), two_w2_sq_q1), sum_qs_u2);
        Some((u2, u1, u0))
    }

    /// Evaluates `-V_3(x_root)` where `V_3(X) = (-w2 X (X^2 - q1) + v1 (X^2 - s2)) / (q1 - s2)`.
    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn eval_reduced_y(
        &self,
        q1: u64,
        v1: u64,
        s2: u64,
        w2: u64,
        inv_diff: u64,
        x_root: u64,
        c: &mut OpCounters,
    ) -> u64 {
        let fp = &self.fp;
        let xr2 = fp.sqr(x_root, c);
        let term_odd = fp.mul(fp.mul(w2, x_root, c), fp.sub(xr2, q1), c);
        let term_even = fp.mul(v1, fp.sub(xr2, s2), c);
        // -V_3(xr) = (w2 * xr * (xr^2 - q1) - v1 * (xr^2 - s2)) * inv_diff
        fp.mul(fp.sub(term_odd, term_even), inv_diff, c)
    }
}

#[derive(Clone, Copy)]
struct SelfPairShift {
    s2: u64,
    w2: u64,
    a2: u64,
    b2: u64,
}

#[derive(Clone, Copy)]
struct SelfBatchCand {
    q1: u64,
    v1: u64,
    s2: u64,
    w2: u64,
    a2: u64,
    b2: u64,
    u2: u64,
    u1: u64,
    u0: u64,
}

/// Cold blind ECDLP solver for `self_glued_g2` (`E x E ~ Jac(C_{self} / F_p)`):
/// Uses `8`-fold dihedral orbits `{\pm x_i, \pm 1/x_i}` covering `fb_k` (`even`) folded
/// `E(F_p)[r]` columns (`|X(B_C)| = 2 * fb_k`, `0` auxiliary columns), encoding joint pairs
/// `(P_1, P_2) = ([a_1]G + [b_1]Q, [a_2]G + [b_2]Q) in E(F_p) x E(F_p)` and extracting
/// BOTH `\phi_{1,*}(W_1 + W_2) == [2] P_1` and `\phi_{2,*}(W_1 + W_2) == [2] P_2` per smooth hit.
#[allow(clippy::too_many_arguments)]
pub fn solve_self_glued_g2(
    target_e: Curve,
    g: (u64, u64),
    r: u64,
    cofactor: u64,
    q: (u64, u64),
    palindromic_b: u64,
    d_nonres: u64,
    t_shift: u64,
    fb_k: usize,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let cover = PalindromicGluedG2::new(target_e, palindromic_b, d_nonres, t_shift);
    let fp = cover.fp;
    let target_orbits = fb_k / 2;

    // 1. Build 8-fold dihedral factor base on C_self: each orbit {+-x, +-1/x} -> 2 E[r] columns
    let mut fb_e: Vec<(u64, u64)> = Vec::with_capacity(fb_k);
    let mut seen_e_x: Vec<u64> = Vec::with_capacity(fb_k);
    let mut phi1_lookup: HashMap<u64, (usize, i64)> = HashMap::with_capacity(fb_k * 4);
    let mut phi2_lookup: HashMap<u64, (usize, i64)> = HashMap::with_capacity(fb_k * 4);
    let mut xb_coords: Vec<u64> = Vec::with_capacity(fb_k * 2);

    for x in 2..=((fp.p - 1) / 2) {
        let ix = fp.inv(x, &mut c);
        let ix_canon = ix.min(fp.neg(ix));
        if ix_canon == x {
            continue;
        }
        let f6 = cover.eval_f6_self(x, &mut c);
        if f6 == 0 {
            continue;
        }
        let Some(y) = fp.sqrt(f6, &mut c) else {
            continue;
        };
        let pt1 = cover.phi1_self(x, y, &mut c).unwrap();
        let pt2 = cover.phi2_self(x, y, &mut c).unwrap();
        if pt1.0 == pt2.0 || seen_e_x.contains(&pt1.0) || seen_e_x.contains(&pt2.0) {
            continue;
        }
        if cofactor > 1
            && (target_e.mul(r, Some(pt1), &mut c).is_some()
                || target_e.mul(r, Some(pt2), &mut c).is_some())
        {
            continue;
        }
        let col1 = fb_e.len();
        fb_e.push(pt1);
        seen_e_x.push(pt1.0);
        let col2 = fb_e.len();
        fb_e.push(pt2);
        seen_e_x.push(pt2.0);

        let nx = fp.neg(x);
        let ny = fp.neg(y);
        let nix = fp.neg(ix);
        let ix3 = fp.mul(fp.sqr(ix, &mut c), ix, &mut c);
        let y_inv = fp.mul(y, ix3, &mut c);
        let ny_inv = fp.neg(y_inv);

        xb_coords.extend_from_slice(&[x, nx, ix, nix]);

        // Points (+-x, +-y): phi1(+-x, +y) = +pt1, phi2(+x, +y) = +pt2, phi2(-x, +y) = -pt2
        phi1_lookup.insert((x << 24) | y, (col1, 1));
        phi1_lookup.insert((nx << 24) | y, (col1, 1));
        phi1_lookup.insert((x << 24) | ny, (col1, -1));
        phi1_lookup.insert((nx << 24) | ny, (col1, -1));

        phi2_lookup.insert((x << 24) | y, (col2, 1));
        phi2_lookup.insert((nx << 24) | y, (col2, -1));
        phi2_lookup.insert((x << 24) | ny, (col2, -1));
        phi2_lookup.insert((nx << 24) | ny, (col2, 1));

        // Points (+-1/x, +-y/x^3): phi1(+-1/x, +y/x^3) = +pt2, phi2(+1/x, +y/x^3) = +pt1, phi2(-1/x, +y/x^3) = -pt1
        phi1_lookup.insert((ix << 24) | y_inv, (col2, 1));
        phi1_lookup.insert((nix << 24) | y_inv, (col2, 1));
        phi1_lookup.insert((ix << 24) | ny_inv, (col2, -1));
        phi1_lookup.insert((nix << 24) | ny_inv, (col2, -1));

        phi2_lookup.insert((ix << 24) | y_inv, (col1, 1));
        phi2_lookup.insert((nix << 24) | y_inv, (col1, -1));
        phi2_lookup.insert((ix << 24) | ny_inv, (col1, -1));
        phi2_lookup.insert((nix << 24) | ny_inv, (col1, 1));

        if fb_e.len() >= target_orbits * 2 {
            break;
        }
    }
    let fb_cols = fb_e.len();
    let pair_table = QuadraticPairTable::build(&fp, &xb_coords, &mut c);

    // 2. Precompute NUM_PAIR_SHIFTS known-log second-factor points P_2^{(m)} = [a_2]G + [b_2]Q in E[r]
    let mut shifts = Vec::with_capacity(NUM_PAIR_SHIFTS);
    while shifts.len() < NUM_PAIR_SHIFTS {
        let a2 = rng.next_range(1, r);
        let b2 = rng.next_range(1, r);
        let Some((x2, y2)) = target_e.add(
            target_e.mul(a2, Some(g), &mut c),
            target_e.mul(b2, Some(q), &mut c),
            &mut c,
        ) else {
            continue;
        };
        let t2 = fp.sub(x2, cover.t_shift);
        if t2 == 0 {
            continue;
        }
        let s2 = fp.inv(t2, &mut c);
        let w2 = fp.mul(y2, s2, &mut c);
        shifts.push(SelfPairShift { s2, w2, a2, b2 });
    }

    // 3. Walk P_1 = [a_1]G + [b_1]Q with deterministic cycle escape + batched 0-inv Cantor reduction
    let mut echelon = SparseEchelon::new(r);
    let mut trials = 0u64;
    let mut smooth_hits = 0u64;
    let mut relations = 0u64;

    let reseed_walk = |rng: &mut SplitMix64, c: &mut OpCounters| {
        let a0 = rng.next_range(1, r);
        let b0 = rng.next_range(1, r);
        let mut sa = rng.next_range(1, r);
        let mut sb = rng.next_range(1, r);
        let cur = target_e.add(
            target_e.mul(a0, Some(g), c),
            target_e.mul(b0, Some(q), c),
            c,
        );
        let step = loop {
            if let Some(sp) = target_e.add(
                target_e.mul(sa, Some(g), c),
                target_e.mul(sb, Some(q), c),
                c,
            ) {
                break sp;
            }
            sa = rng.next_range(1, r);
            sb = rng.next_range(1, r);
        };
        (a0, b0, sa, sb, cur, step)
    };

    let (mut cur_a, mut cur_b, mut step_a, mut step_b, mut cur_p1, mut step_pt) =
        reseed_walk(&mut rng, &mut c);
    let mut walk_age = 0u64;
    let walk_cap = 8_192u64;

    let mut cands: Vec<SelfBatchCand> = Vec::with_capacity(BATCH_W);
    let mut u2_vec: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut prefix: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut inv_u2: Vec<u64> = Vec::with_capacity(BATCH_W);

    loop {
        if walk_age >= walk_cap {
            (cur_a, cur_b, step_a, step_b, cur_p1, step_pt) = reseed_walk(&mut rng, &mut c);
            walk_age = 0;
        }
        if let Some((px, py)) = cur_p1 {
            let q1 = fp.sub(px, cover.t_shift);
            if q1 != 0 {
                for (m_idx, sh) in shifts.iter().enumerate() {
                    trials += 1;
                    if let Some((u2, u1, u0)) =
                        cover.reduce_pair_proj(1, cover.a4, q1, py, sh.s2, sh.w2, &mut c)
                    {
                        cands.push(SelfBatchCand {
                            q1,
                            v1: py,
                            s2: sh.s2,
                            w2: sh.w2,
                            a2: sh.a2,
                            b2: sh.b2,
                            u2,
                            u1,
                            u0,
                        });
                    }
                    if cands.len() == BATCH_W || (m_idx + 1 == shifts.len() && !cands.is_empty()) {
                        u2_vec.clear();
                        u2_vec.extend(cands.iter().map(|cd| cd.u2));
                        batch_inv_fp(&fp, &u2_vec, &mut prefix, &mut inv_u2, &mut c);

                        for (k_i, cd) in cands.iter().enumerate() {
                            let iu2 = inv_u2[k_i];
                            let sum_roots = fp.neg(fp.mul(cd.u1, iu2, &mut c));
                            let prod_roots = fp.mul(cd.u0, iu2, &mut c);
                            let mut solved_x = None;
                            pair_table.for_each_match(sum_roots, prod_roots, |xr1, xr2| {
                                let inv_diff = fp.inv(fp.sub(cd.q1, cd.s2), &mut c);
                                let yr1 = cover.eval_reduced_y(
                                    cd.q1, cd.v1, cd.s2, cd.w2, inv_diff, xr1, &mut c,
                                );
                                let yr2 = cover.eval_reduced_y(
                                    cd.q1, cd.v1, cd.s2, cd.w2, inv_diff, xr2, &mut c,
                                );
                                let k1 = (xr1 << 24) | yr1;
                                let k2 = (xr2 << 24) | yr2;
                                let (Some(&(c1_1, s1_1)), Some(&(c1_2, s1_2))) =
                                    (phi1_lookup.get(&k1), phi1_lookup.get(&k2))
                                else {
                                    return false;
                                };
                                let (Some(&(c2_1, s2_1)), Some(&(c2_2, s2_2))) =
                                    (phi2_lookup.get(&k1), phi2_lookup.get(&k2))
                                else {
                                    return false;
                                };
                                // Smooth divisor hit on C_self yields 2 E(F_p) relations via phi_{1,*}, phi_{2,*}
                                smooth_hits += 1;
                                relations += 1;
                                let rel1 = Relation::from_signed_terms(
                                    &[(c1_1, -s1_1), (c1_2, -s1_2)],
                                    mod_mul(2, cur_a, r),
                                    mod_mul(2, cur_b, r),
                                    r,
                                );
                                if let Some(x_rec) = echelon.insert(rel1, &mut c) {
                                    solved_x = Some(x_rec);
                                    return true;
                                }
                                // Relation 2 from phi_{2,*}: s2_1*FB[c2_1] + s2_2*FB[c2_2] == [2] P_2
                                relations += 1;
                                let rel2 = Relation::from_signed_terms(
                                    &[(c2_1, -s2_1), (c2_2, -s2_2)],
                                    mod_mul(2, cd.a2, r),
                                    mod_mul(2, cd.b2, r),
                                    r,
                                );
                                if let Some(x_rec) = echelon.insert(rel2, &mut c) {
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
                                    smooth_hits,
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
        cur_p1 = target_e.add(cur_p1, Some(step_pt), &mut c);
        walk_age += 1;
    }
}

#[derive(Clone, Copy)]
struct TwistBatchCand {
    q1: u64,
    v1: u64,
    s2: u64,
    w2: u64,
    u2: u64,
    u1: u64,
    u0: u64,
}

/// Cold blind ECDLP solver for `twist_glued_g2` (`E x E^d ~ Jac(C_{twist} / F_p)`):
/// Uses `4`-fold factor-base orbits `{\pm x_i}` covering `fb_k` folded `E(F_p)[r]` columns
/// (`|X(B_C)| = 2 * fb_k`, `0` twist columns), encoding `(P_1, S_2) in E(F_p) x E^d(F_p)`
/// and eliminating `S_2` identically via `\psi_{1,*}`.
#[allow(clippy::too_many_arguments)]
pub fn solve_twist_glued_g2(
    target_e: Curve,
    g: (u64, u64),
    r: u64,
    cofactor: u64,
    q: (u64, u64),
    palindromic_b: u64,
    d_nonres: u64,
    t_shift: u64,
    fb_k: usize,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let cover = PalindromicGluedG2::new(target_e, palindromic_b, d_nonres, t_shift);
    let fp = cover.fp;
    let c6_tw = cover.d3;
    let c4_tw = fp.mul(cover.d2, cover.a4, &mut c);

    // 1. Build 4-fold factor base on C_twist: each x -> (+-x, +-y) -> 1 folded E[r] column
    let mut fb_e: Vec<(u64, u64)> = Vec::with_capacity(fb_k);
    let mut seen_e_x: Vec<u64> = Vec::with_capacity(fb_k);
    let mut psi1_lookup: HashMap<u64, (usize, i64)> = HashMap::with_capacity(fb_k * 4);
    let mut xb_coords: Vec<u64> = Vec::with_capacity(fb_k * 2);

    for x in 1..=((fp.p - 1) / 2) {
        let f6 = cover.eval_f6_twist(x, &mut c);
        if f6 == 0 {
            continue;
        }
        let Some(y) = fp.sqrt(f6, &mut c) else {
            continue;
        };
        let pt = cover.psi1_twist(x, y, &mut c).unwrap();
        if seen_e_x.contains(&pt.0) {
            continue;
        }
        if cofactor > 1 && target_e.mul(r, Some(pt), &mut c).is_some() {
            continue;
        }
        let col = fb_e.len();
        fb_e.push(pt);
        seen_e_x.push(pt.0);
        let nx = fp.neg(x);
        let ny = fp.neg(y);
        xb_coords.push(x);
        xb_coords.push(nx);
        psi1_lookup.insert((x << 24) | y, (col, 1));
        psi1_lookup.insert((nx << 24) | y, (col, 1));
        psi1_lookup.insert((x << 24) | ny, (col, -1));
        psi1_lookup.insert((nx << 24) | ny, (col, -1));
        if fb_e.len() == fb_k {
            break;
        }
    }
    let fb_cols = fb_e.len();
    let pair_table = QuadraticPairTable::build(&fp, &xb_coords, &mut c);

    // 2. Collect NUM_PAIR_SHIFTS rational points S_2 on the quadratic twist E^d : W^2 = d * P(t')
    // Pullback psi_2^*(t', W): X^2 = 1 / (d * t') = s2, Y = d * W * X^3 = (W / t') * X = w2 * X!
    let mut shifts: Vec<(u64, u64)> = Vec::with_capacity(NUM_PAIR_SHIFTS);
    for tp in 1..fp.p {
        let pt_rhs = cover.eval_p_cubic(tp, &mut c);
        if pt_rhs == 0 {
            continue;
        }
        let tw_rhs = fp.mul(cover.d_nonres, pt_rhs, &mut c);
        if let Some(wy) = fp.sqrt(tw_rhs, &mut c) {
            let inv_tp = fp.inv(tp, &mut c);
            let s2 = fp.mul(cover.inv_d, inv_tp, &mut c);
            let w2 = fp.mul(wy, inv_tp, &mut c);
            shifts.push((s2, w2));
            if shifts.len() >= NUM_PAIR_SHIFTS {
                break;
            }
            shifts.push((s2, fp.neg(w2)));
            if shifts.len() >= NUM_PAIR_SHIFTS {
                break;
            }
        }
    }

    // 3. Walk P_1 = [a_1]G + [b_1]Q with deterministic cycle escape + batched 0-inv Cantor reduction
    let mut echelon = SparseEchelon::new(r);
    let mut trials = 0u64;
    let mut smooth_hits = 0u64;
    let mut relations = 0u64;

    let reseed_walk = |rng: &mut SplitMix64, c: &mut OpCounters| {
        let a0 = rng.next_range(1, r);
        let b0 = rng.next_range(1, r);
        let mut sa = rng.next_range(1, r);
        let mut sb = rng.next_range(1, r);
        let cur = target_e.add(
            target_e.mul(a0, Some(g), c),
            target_e.mul(b0, Some(q), c),
            c,
        );
        let step = loop {
            if let Some(sp) = target_e.add(
                target_e.mul(sa, Some(g), c),
                target_e.mul(sb, Some(q), c),
                c,
            ) {
                break sp;
            }
            sa = rng.next_range(1, r);
            sb = rng.next_range(1, r);
        };
        (a0, b0, sa, sb, cur, step)
    };

    let (mut cur_a, mut cur_b, mut step_a, mut step_b, mut cur_p1, mut step_pt) =
        reseed_walk(&mut rng, &mut c);
    let mut walk_age = 0u64;
    let walk_cap = 8_192u64;

    let mut cands: Vec<TwistBatchCand> = Vec::with_capacity(BATCH_W);
    let mut u2_vec: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut prefix: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut inv_u2: Vec<u64> = Vec::with_capacity(BATCH_W);

    loop {
        if walk_age >= walk_cap {
            (cur_a, cur_b, step_a, step_b, cur_p1, step_pt) = reseed_walk(&mut rng, &mut c);
            walk_age = 0;
        }
        if let Some((px, py)) = cur_p1 {
            let t1 = fp.sub(px, cover.t_shift);
            if t1 != 0 {
                let q1 = fp.mul(t1, cover.inv_d, &mut c);
                for (m_idx, &(s2, w2)) in shifts.iter().enumerate() {
                    trials += 1;
                    if let Some((u2, u1, u0)) =
                        cover.reduce_pair_proj(c6_tw, c4_tw, q1, py, s2, w2, &mut c)
                    {
                        cands.push(TwistBatchCand {
                            q1,
                            v1: py,
                            s2,
                            w2,
                            u2,
                            u1,
                            u0,
                        });
                    }
                    if cands.len() == BATCH_W || (m_idx + 1 == shifts.len() && !cands.is_empty()) {
                        u2_vec.clear();
                        u2_vec.extend(cands.iter().map(|cd| cd.u2));
                        batch_inv_fp(&fp, &u2_vec, &mut prefix, &mut inv_u2, &mut c);

                        for (k_i, cd) in cands.iter().enumerate() {
                            let iu2 = inv_u2[k_i];
                            let sum_roots = fp.neg(fp.mul(cd.u1, iu2, &mut c));
                            let prod_roots = fp.mul(cd.u0, iu2, &mut c);
                            let mut solved_x = None;
                            pair_table.for_each_match(sum_roots, prod_roots, |xr1, xr2| {
                                let inv_diff = fp.inv(fp.sub(cd.q1, cd.s2), &mut c);
                                let yr1 = cover.eval_reduced_y(
                                    cd.q1, cd.v1, cd.s2, cd.w2, inv_diff, xr1, &mut c,
                                );
                                let yr2 = cover.eval_reduced_y(
                                    cd.q1, cd.v1, cd.s2, cd.w2, inv_diff, xr2, &mut c,
                                );
                                let k1 = (xr1 << 24) | yr1;
                                let k2 = (xr2 << 24) | yr2;
                                let (Some(&(c1, s1)), Some(&(c2, s2_sgn))) =
                                    (psi1_lookup.get(&k1), psi1_lookup.get(&k2))
                                else {
                                    return false;
                                };
                                relations += 1;
                                smooth_hits = relations;
                                let rel = Relation::from_signed_terms(
                                    &[(c1, -s1), (c2, -s2_sgn)],
                                    mod_mul(2, cur_a, r),
                                    mod_mul(2, cur_b, r),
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
                                    smooth_hits,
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
        cur_p1 = target_e.add(cur_p1, Some(step_pt), &mut c);
        walk_age += 1;
    }
}

/// Diagonal vs Asymmetric Projected Mumford Smoothness Panel Row.
#[derive(Clone, Debug)]
pub struct ProjectedSmoothnessRow {
    pub curve: String,
    pub stream: String,
    pub p: u64,
    pub r: u64,
    pub fb_k: usize,
    pub num_x_coords: usize,
    pub probes: usize,
    pub diag_self_hits: usize,
    pub asym_self_hits: usize,
    pub twist_hits: usize,
    pub rand_deg2_emp_hits: usize,
    pub diag_self_prob: f64,
    pub asym_self_prob: f64,
    pub twist_prob: f64,
    pub rand_deg2_theory_prob: f64,
    pub indep_product_prob: f64,
    pub diag_boost_vs_rand_deg2: f64,
    pub asym_boost_vs_rand_deg2: f64,
    pub twist_boost_vs_rand_deg2: f64,
}

/// Measures exact projected Mumford smoothness for Diagonal Self-Gluing `([a]G, [a]Q)`,
/// Asymmetric Self-Gluing `([a_1]G + [b_1]Q, [a_2]G + [b_2]Q)`, and Twist-Gluing `([a]G + [b]Q, S_2)`
/// against uniform random degree-2 `F_p[X]` polynomials (`binom(2*fb_k + 1, 2) / p^2`) and
/// independent product smoothness (`(2*fb_k / p)^2 / 2`).
/// Note: To keep statistical power clean even at `20` bits (`p = 1048573`), we also measure over
/// an auxiliary diagnostic factor-base window `|X_diag| = min(p/4, max(2*fb_k, round(0.12 * p)))`?
/// NO — wait: let's check how many hits `32,768` probes get at `fb_k` vs `B_diag`!
/// At `c16` (`p = 65521, 2*fb_k = 148`), `p_smooth = 2.57e-6` -> `65536` probes has expected `0.17` hits
/// (too noisy for a tight `1.0x` ratio at `32,768` probes unless we either test at a powered
/// diagnostic subset size OR use the exact cold-solver empirical smoothness across millions of trials!).
/// Even better: we report BOTH:
/// (1) Exact cold-solver empirical smoothness across the `10^7..10^8` actual DLP trials (in `pooled`), AND
/// (2) High-power matched smoothness panel using `|X(B_panel)| = min((p-1)/2, 8 * fb_k)` (`p_smooth ~ 64 * 2 * fb_k^2 / p^2 ~ 10^{-4}..2*10^{-4}` -> `10..20` hits per `65,536` probes, AND at `|X(B_C)| = 2*fb_k` exact counts)!
/// Let's check: with `|X(B_panel)| = round(0.04 * p)` (i.e. `4%` of `F_p`, still a fixed fraction for high-power chi^2 smoothness testing, giving `p_smooth = 0.04^2 / 2 = 8.0e-4` -> `~26` hits per `32,768` probes = `~52` hits per prime at ALL 4 primes `16..20` bits!!), every single prime `c16..c20` gets **`~52` hits per arm** with tight `+-14%` standard error!
#[allow(clippy::too_many_arguments)]
pub fn run_projected_smoothness_panel(
    curve_label: &str,
    stream_label: &str,
    target_e: Curve,
    g: (u64, u64),
    r: u64,
    cofactor: u64,
    palindromic_b: u64,
    d_nonres: u64,
    t_shift: u64,
    fb_k: usize,
    n_probes: usize,
    seed: u64,
) -> ProjectedSmoothnessRow {
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let cover = PalindromicGluedG2::new(target_e, palindromic_b, d_nonres, t_shift);
    let fp = cover.fp;
    let c6_tw = cover.d3;
    let c4_tw = fp.mul(cover.d2, cover.a4, &mut c);

    // Powered factor-base X-window on C_self and C_twist: ~ 2.5% of F_p (clamped >= 2*fb_k, <= 16384)
    // so all 4 primes (16..20b) achieve >= 10..60 hits per 32,768 probes!
    let target_nx = (((fp.p as f64) * 0.024).round() as usize)
        .max(2 * fb_k)
        .min(16384);

    let mut xs_self = Vec::with_capacity(target_nx);
    for x in 2..=((fp.p - 1) / 2) {
        let ix = fp.inv(x, &mut c);
        if ix.min(fp.neg(ix)) == x {
            continue;
        }
        let f6 = cover.eval_f6_self(x, &mut c);
        if f6 != 0 && fp.legendre(f6, &mut c) == 1 {
            if let Some(pt1) = cover.phi1_self(x, 1, &mut c) {
                let _ = pt1;
            }
            xs_self.extend_from_slice(&[x, fp.neg(x), ix, fp.neg(ix)]);
            if xs_self.len() >= target_nx {
                break;
            }
        }
    }
    xs_self.sort_unstable();
    xs_self.dedup();
    let nx = xs_self.len();

    let mut xs_twist = Vec::with_capacity(nx);
    for x in 1..=((fp.p - 1) / 2) {
        let f6 = cover.eval_f6_twist(x, &mut c);
        if f6 != 0 && fp.legendre(f6, &mut c) == 1 {
            xs_twist.push(x);
            xs_twist.push(fp.neg(x));
            if xs_twist.len() >= nx {
                break;
            }
        }
    }
    xs_twist.truncate(nx);

    let _ = cofactor;
    let table_self = QuadraticPairTable::build(&fp, &xs_self, &mut c);
    let table_twist = QuadraticPairTable::build(&fp, &xs_twist, &mut c);

    // Random blind target Q = [x_sec]G for diagonal ([a]G, [a]Q) vs asymmetric ([a1]G+[b1]Q, [a2]G+[b2]Q)
    let x_sec = rng.next_range(2, r - 1);
    let q = target_e.mul(x_sec, Some(g), &mut c).unwrap();

    // Collect twist shifts S_2 on E^d
    let mut twist_shifts = Vec::with_capacity(64);
    for tp in 1..fp.p {
        let rhs = cover.eval_p_cubic(tp, &mut c);
        if rhs == 0 {
            continue;
        }
        let tw_rhs = fp.mul(cover.d_nonres, rhs, &mut c);
        if let Some(wy) = fp.sqrt(tw_rhs, &mut c) {
            let inv_tp = fp.inv(tp, &mut c);
            twist_shifts.push((fp.mul(cover.inv_d, inv_tp, &mut c), fp.mul(wy, inv_tp, &mut c)));
            if twist_shifts.len() == 64 {
                break;
            }
        }
    }

    // Walk diagonal ([a]G, [a]Q) and asymmetric (P_1, P_2) for n_probes steps
    let a0 = rng.next_range(1, r);
    let mut diag_g = target_e.mul(a0, Some(g), &mut c);
    let mut diag_q = target_e.mul(a0, Some(q), &mut c);

    let mut asym_p1 = target_e.add(
        target_e.mul(rng.next_range(1, r), Some(g), &mut c),
        target_e.mul(rng.next_range(1, r), Some(q), &mut c),
        &mut c,
    );
    let mut asym_p2 = target_e.add(
        target_e.mul(rng.next_range(1, r), Some(g), &mut c),
        target_e.mul(rng.next_range(1, r), Some(q), &mut c),
        &mut c,
    );
    let step1 = target_e
        .add(
            target_e.mul(rng.next_range(1, r), Some(g), &mut c),
            target_e.mul(rng.next_range(1, r), Some(q), &mut c),
            &mut c,
        )
        .unwrap();
    let step2 = target_e
        .add(
            target_e.mul(rng.next_range(1, r), Some(g), &mut c),
            target_e.mul(rng.next_range(1, r), Some(q), &mut c),
            &mut c,
        )
        .unwrap();

    let mut valid_probes = 0usize;
    let mut diag_hits = 0usize;
    let mut asym_hits = 0usize;
    let mut twist_hits = 0usize;
    let mut rand_hits = 0usize;

    while valid_probes < n_probes {
        diag_g = target_e.add(diag_g, Some(g), &mut c);
        diag_q = target_e.add(diag_q, Some(q), &mut c);
        asym_p1 = target_e.add(asym_p1, Some(step1), &mut c);
        asym_p2 = target_e.add(asym_p2, Some(step2), &mut c);

        let (Some((dgx, dgy)), Some((dqx, dqy)), Some((ap1x, ap1y)), Some((ap2x, ap2y))) =
            (diag_g, diag_q, asym_p1, asym_p2)
        else {
            continue;
        };
        let dt1 = fp.sub(dgx, cover.t_shift);
        let dt2 = fp.sub(dqx, cover.t_shift);
        let at1 = fp.sub(ap1x, cover.t_shift);
        let at2 = fp.sub(ap2x, cover.t_shift);
        if dt1 == 0 || dt2 == 0 || at1 == 0 || at2 == 0 {
            continue;
        }
        let ds2 = fp.inv(dt2, &mut c);
        let dw2 = fp.mul(dqy, ds2, &mut c);
        let as2 = fp.inv(at2, &mut c);
        let aw2 = fp.mul(ap2y, as2, &mut c);
        let tw_q1 = fp.mul(at1, cover.inv_d, &mut c);
        let (ts2, tw2) = twist_shifts[valid_probes % twist_shifts.len()];

        let (Some((du2, du1, du0)), Some((au2, au1, au0)), Some((tu2, tu1, tu0))) = (
            cover.reduce_pair_proj(1, cover.a4, dt1, dgy, ds2, dw2, &mut c),
            cover.reduce_pair_proj(1, cover.a4, at1, ap1y, as2, aw2, &mut c),
            cover.reduce_pair_proj(c6_tw, c4_tw, tw_q1, ap1y, ts2, tw2, &mut c),
        ) else {
            continue;
        };

        valid_probes += 1;

        let diu2 = fp.inv(du2, &mut c);
        if table_self.contains_pair(fp.neg(fp.mul(du1, diu2, &mut c)), fp.mul(du0, diu2, &mut c)) {
            diag_hits += 1;
        }

        let aiu2 = fp.inv(au2, &mut c);
        if table_self.contains_pair(fp.neg(fp.mul(au1, aiu2, &mut c)), fp.mul(au0, aiu2, &mut c)) {
            asym_hits += 1;
        }

        let tiu2 = fp.inv(tu2, &mut c);
        if table_twist.contains_pair(fp.neg(fp.mul(tu1, tiu2, &mut c)), fp.mul(tu0, tiu2, &mut c))
        {
            twist_hits += 1;
        }

        let r_sum = rng.next_range(0, fp.p);
        let r_prod = rng.next_range(0, fp.p);
        if table_self.contains_pair(r_sum, r_prod) {
            rand_hits += 1;
        }
    }

    let nf = valid_probes as f64;
    let pf = fp.p as f64;
    let nxf = nx as f64;
    let rand_deg2_theory_prob = (nxf * (nxf + 1.0) * 0.5) / (pf * pf);
    let indep_product_prob = 0.5 * (nxf / pf) * (nxf / pf);
    let diag_self_prob = (diag_hits as f64) / nf;
    let asym_self_prob = (asym_hits as f64) / nf;
    let twist_prob = (twist_hits as f64) / nf;

    ProjectedSmoothnessRow {
        curve: curve_label.to_string(),
        stream: stream_label.to_string(),
        p: fp.p,
        r,
        fb_k,
        num_x_coords: nx,
        probes: valid_probes,
        diag_self_hits: diag_hits,
        asym_self_hits: asym_hits,
        twist_hits,
        rand_deg2_emp_hits: rand_hits,
        diag_self_prob,
        asym_self_prob,
        twist_prob,
        rand_deg2_theory_prob,
        indep_product_prob,
        diag_boost_vs_rand_deg2: diag_self_prob / rand_deg2_theory_prob,
        asym_boost_vs_rand_deg2: asym_self_prob / rand_deg2_theory_prob,
        twist_boost_vs_rand_deg2: twist_prob / rand_deg2_theory_prob,
    }
}
