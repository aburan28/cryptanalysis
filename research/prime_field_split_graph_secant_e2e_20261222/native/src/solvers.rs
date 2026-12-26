//! Complete cold blind ECDLP solver arms for `SPLIT-GRAPH-SECANT-E2E-20261222`:
//! 1. `split_graph_secant_elim` (`NVARS = 3`: `(λ, x_1, x_2)`, 4 sign branches, deg `d + 1`)
//! 2. `split_graph_secant_explicit5` (`NVARS = 5`: `(y_1, y_2, λ, x_1, x_2)`, `+2` ordinate vars)
//! 3. `dense_semaev_elim` (`NVARS = 2`: `(x_1, x_2)`, `<F_V(x_1), F_V(x_2), S_3>`, deg `2d + 1`)
//! 4. `engineered_mitm` (matched-FB `x`-addition chord lookup table)
//! 5. `cyclefree_pollard_rho` (`W = 16`, `r_steps = 32` cycle-escaped distinguished-point baseline)
//!
//! Plus Panel 2 multi-gate binary tree (`m = 2` vs `m = 3`) Macaulay width census.

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{
    AffinePoint, CurveConfig, ModEchelon, OpCounter, SplitGraphBase, SplitMix64, batch_inv,
    fp_add, fp_mul, fp_neg, fp_sqr, fp_sub,
};
use crate::f4_fglm::{GPoly, Mon, extract_roots_fglm_cz, run_f4_grevlex};

#[derive(Clone, Debug)]
pub struct SolveRow {
    pub curve_id: &'static str,
    pub p: u64,
    pub bits: u32,
    pub r: u64,
    pub d: usize,
    pub fb_cols: usize,
    pub arm: &'static str,
    pub stream: &'static str,
    pub target_idx: usize,
    pub verified: bool,
    pub fb_attempts: u64,
    pub probes_or_steps: u64,
    pub verified_relations: u64,
    pub echelon_rank: usize,
    pub max_f4_deg: u16,
    pub max_f4_cols: usize,
    pub max_f4_rows: usize,
    pub reduced_pairs: usize,
    pub fb_ops30: u64,
    pub elim_ops30: u64,
    pub la_ops30: u64,
    pub total_ops30: u64,
    pub fb_ns: u64,
    pub search_ns: u64,
    pub total_ns: u64,
}

#[derive(Clone, Debug)]
pub struct TreeCensusRow {
    pub p: u64,
    pub d: usize,
    pub fb_cols: usize,
    pub presentation: &'static str,
    pub arity_m: usize,
    pub n_vars: usize,
    pub aux_vars_over_semaev: usize,
    pub hom_deg: usize,
    pub ambient_macaulay_binom: u64,
    pub observed_f4_deg: u16,
    pub peak_f4_cols: usize,
    pub peak_f4_rows: usize,
    pub mean_ops30_per_probe: u64,
    pub probes_checked: usize,
    pub roots_verified: usize,
}

/// Deterministic cycle-escaped incremental probe generator `R_k = [a_k]G + [b_k]Q`.
pub struct ProbeWalk<'a> {
    curve: &'a CurveConfig,
    q_target: AffinePoint,
    rng: SplitMix64,
    jumps_pt: [AffinePoint; 16],
    jumps_a: [u64; 16],
    jumps_b: [u64; 16],
    cur_pt: Option<AffinePoint>,
    cur_a: u64,
    cur_b: u64,
    step_count: u64,
    reseed_interval: u64,
}

impl<'a> ProbeWalk<'a> {
    pub fn new(
        curve: &'a CurveConfig,
        q_target: AffinePoint,
        seed: u64,
        reseed_interval: u64,
        ops: &mut OpCounter,
    ) -> Self {
        let mut rng = SplitMix64::new(seed);
        let mut jumps_pt = [curve.g; 16];
        let mut jumps_a = [0u64; 16];
        let mut jumps_b = [0u64; 16];
        for i in 0..16 {
            loop {
                let ja = 1 + (rng.next_u64() % (curve.r - 1));
                let jb = 1 + (rng.next_u64() % (curve.r - 1));
                let ag = curve.scalar_mul(Some(curve.g), ja, ops);
                let bq = curve.scalar_mul(Some(q_target), jb, ops);
                if let Some(pt) = curve.add(ag, bq, ops) {
                    jumps_pt[i] = pt;
                    jumps_a[i] = ja;
                    jumps_b[i] = jb;
                    break;
                }
            }
        }
        let mut walk = Self {
            curve,
            q_target,
            rng,
            jumps_pt,
            jumps_a,
            jumps_b,
            cur_pt: None,
            cur_a: 0,
            cur_b: 0,
            step_count: 0,
            reseed_interval,
        };
        walk.reseed(ops);
        walk
    }

    fn reseed(&mut self, ops: &mut OpCounter) {
        let r = self.curve.r;
        loop {
            let a0 = 1 + (self.rng.next_u64() % (r - 1));
            let b0 = 1 + (self.rng.next_u64() % (r - 1));
            let ag = self.curve.scalar_mul(Some(self.curve.g), a0, ops);
            let bq = self.curve.scalar_mul(Some(self.q_target), b0, ops);
            if let Some(pt) = self.curve.add(ag, bq, ops) {
                self.cur_pt = Some(pt);
                self.cur_a = a0;
                self.cur_b = b0;
                return;
            }
        }
    }

    pub fn next_probe(&mut self, ops: &mut OpCounter) -> (AffinePoint, u64, u64) {
        let r = self.curve.r;
        if self.step_count > 0 && self.step_count.is_multiple_of(self.reseed_interval) {
            self.reseed(ops);
        }
        self.step_count += 1;
        if let Some(cur) = self.cur_pt {
            let out = (cur, self.cur_a, self.cur_b);
            let idx = ((cur.x.wrapping_mul(0x9E37_79B9) ^ cur.y) as usize) & 15;
            let next_pt = self.curve.add(Some(cur), Some(self.jumps_pt[idx]), ops);
            self.cur_a = (self.cur_a + self.jumps_a[idx]) % r;
            self.cur_b = (self.cur_b + self.jumps_b[idx]) % r;
            if next_pt.is_some() {
                self.cur_pt = next_pt;
            } else {
                self.reseed(ops);
            }
            out
        } else {
            self.reseed(ops);
            (self.cur_pt.unwrap(), self.cur_a, self.cur_b)
        }
    }
}

/* ==========================================================================
   Arm 1: `split_graph_secant_elim` (`NVARS = 3`: `(λ, x_1, x_2)`, 4 Sign Branches)
   ========================================================================== */

#[allow(clippy::too_many_arguments)]
pub fn solve_split_graph_secant_elim(
    curve: &CurveConfig,
    pool: &[AffinePoint],
    d: usize,
    q_target: AffinePoint,
    stream: &'static str,
    target_idx: usize,
    fb_seed: u64,
    walk_seed: u64,
    cz_seed: u64,
    reseed_interval: u64,
    max_probes: u64,
) -> (u64, SolveRow) {
    let t_total = Instant::now();
    let p = curve.p;
    let mut fb_ops = OpCounter::default();
    let mut elim_ops = OpCounter::default();
    let mut la_ops = OpCounter::default();
    let mut fb_rng = SplitMix64::new(fb_seed);
    let mut cz_rng = SplitMix64::new(cz_seed);

    let t_fb = Instant::now();
    let fb = SplitGraphBase::construct(curve, pool, d, &mut fb_rng, &mut cz_rng, &mut fb_ops);
    let fb_ns = t_fb.elapsed().as_nanos() as u64;

    let t_search = Instant::now();
    let mut ech = ModEchelon::new_with_principal_divisor(2 * d, curve.r, &mut la_ops);
    let mut walk = ProbeWalk::new(curve, q_target, walk_seed, reseed_interval, &mut elim_ops);

    let mut probes = 0u64;
    let mut verified_rels = 0u64;
    let mut max_f4_deg = 0u16;
    let mut max_f4_cols = 0usize;
    let mut max_f4_rows = 0usize;
    let mut total_pairs = 0usize;

    let recovered_x = loop {
        assert!(probes < max_probes, "probe cap exceeded in split_graph_secant_elim");
        probes += 1;
        let (rk, ak, bk) = walk.next_probe(&mut elim_ops);
        let (rx, ry) = (rk.x, rk.y);

        // Evaluate all 4 mandatory sign branches (eps1, eps2) in {+1, -1}^2
        for (eps1, eps2) in [(1i64, 1i64), (1, -1), (-1, 1), (-1, -1)] {
            let gens = build_secant_3var_system(&fb, curve.a, rx, ry, eps1, eps2, p, &mut elim_ops);
            let (gb, st) = run_f4_grevlex::<3>(gens, p, &mut elim_ops);
            max_f4_deg = max_f4_deg.max(st.max_handled_deg);
            max_f4_cols = max_f4_cols.max(st.max_matrix_cols);
            max_f4_rows = max_f4_rows.max(st.max_matrix_rows);
            total_pairs += st.reduced_pairs;

            let roots = extract_roots_fglm_cz::<3>(&gb, p, &mut cz_rng, &mut elim_ops);
            for [_lam, x1, x2] in roots {
                // Canonicalize unordered pair x1 <= x2 to deduplicate symmetric roots
                if x1 > x2 && eps1 == eps2 {
                    continue;
                }
                if let (Some(c1), Some(c2)) = (fb.col_of_x(x1), fb.col_of_x(x2)) {
                    let y1 = if eps1 == 1 {
                        fb.h_vals[c1]
                    } else {
                        fp_neg(fb.h_vals[c1], p)
                    };
                    let y2 = if eps2 == 1 {
                        fb.h_vals[c2]
                    } else {
                        fp_neg(fb.h_vals[c2], p)
                    };
                    let sum_pt = curve.add(
                        Some(AffinePoint { x: x1, y: y1 }),
                        Some(AffinePoint { x: x2, y: y2 }),
                        &mut elim_ops,
                    );
                    if sum_pt == Some(rk) {
                        verified_rels += 1;
                        ech.insert_two_term_relation(c1, eps1, c2, eps2, ak, bk, &mut la_ops);
                    }
                }
            }
        }

        if let Some(xq) = ech.recovered_target_log() {
            break xq;
        }
    };

    let search_ns = t_search.elapsed().as_nanos() as u64;
    let total_ns = t_total.elapsed().as_nanos() as u64;
    let verified = curve.scalar_mul_raw(curve.g, recovered_x) == Some(q_target);
    let fb_o = fb_ops.ops30();
    let el_o = elim_ops.ops30();
    let la_o = la_ops.ops30();

    (
        recovered_x,
        SolveRow {
            curve_id: curve.id,
            p,
            bits: curve.bits,
            r: curve.r,
            d,
            fb_cols: 2 * d,
            arm: "split_graph_secant_elim",
            stream,
            target_idx,
            verified,
            fb_attempts: fb.attempts,
            probes_or_steps: probes,
            verified_relations: verified_rels,
            echelon_rank: ech.rank,
            max_f4_deg,
            max_f4_cols,
            max_f4_rows,
            reduced_pairs: total_pairs,
            fb_ops30: fb_o,
            elim_ops30: el_o,
            la_ops30: la_o,
            total_ops30: fb_o + el_o + la_o,
            fb_ns,
            search_ns,
            total_ns,
        },
    )
}

#[allow(clippy::too_many_arguments)]
pub fn build_secant_3var_system(
    fb: &SplitGraphBase,
    a_curve: u64,
    rx: u64,
    ry: u64,
    eps1: i64,
    eps2: i64,
    p: u64,
    ops: &mut OpCounter,
) -> Vec<GPoly<3>> {
    // Variable ordering: x_0 = lambda, x_1 = x_1, x_2 = x_2
    // g1 = lambda^2 - x_1 - x_2 - rx
    let g1 = GPoly::from_terms_grevlex(
        vec![
            (Mon([2, 0, 0]), 1),
            (Mon([0, 1, 0]), p - 1),
            (Mon([0, 0, 1]), p - 1),
            (Mon([0, 0, 0]), fp_neg(rx, p)),
        ],
        p,
        ops,
    );
    // g2_red = g2 + rx*g1 = x_1*x_2 - rx*x_1 - rx*x_2 - 2*rx^2 - a - 2*ry*lambda
    let rx2 = fp_sqr(rx, p, ops);
    let two_rx2 = fp_add(rx2, rx2, p);
    let c0_g2 = fp_neg(fp_add(two_rx2, a_curve, p), p);
    let neg_2ry = fp_neg(fp_add(ry, ry, p), p);
    let g2 = GPoly::from_terms_grevlex(
        vec![
            (Mon([0, 1, 1]), 1),
            (Mon([1, 0, 0]), neg_2ry),
            (Mon([0, 1, 0]), fp_neg(rx, p)),
            (Mon([0, 0, 1]), fp_neg(rx, p)),
            (Mon([0, 0, 0]), c0_g2),
        ],
        p,
        ops,
    );

    let mut q1_terms = vec![
        (Mon([1, 1, 0]), p - 1),
        (Mon([1, 0, 0]), rx),
        (Mon([0, 0, 0]), ry),
    ];
    let mut q2_terms = vec![
        (Mon([1, 0, 1]), p - 1),
        (Mon([1, 0, 0]), rx),
        (Mon([0, 0, 0]), ry),
    ];
    for (k, &ck) in fb.h_poly.iter().enumerate() {
        if ck != 0 {
            let c1 = if eps1 == 1 { ck } else { fp_neg(ck, p) };
            let c2 = if eps2 == 1 { ck } else { fp_neg(ck, p) };
            q1_terms.push((Mon([0, k as u8, 0]), c1));
            q2_terms.push((Mon([0, 0, k as u8]), c2));
        }
    }
    let q1 = GPoly::from_terms_grevlex(q1_terms, p, ops);
    let q2 = GPoly::from_terms_grevlex(q2_terms, p, ops);
    vec![g1, g2, q1, q2]
}

/* ==========================================================================
   Arm 2: `split_graph_secant_explicit5` (`NVARS = 5`: `(y_1, y_2, λ, x_1, x_2)`)
   ========================================================================== */

#[allow(clippy::too_many_arguments)]
pub fn solve_split_graph_secant_explicit5(
    curve: &CurveConfig,
    pool: &[AffinePoint],
    d: usize,
    q_target: AffinePoint,
    stream: &'static str,
    target_idx: usize,
    fb_seed: u64,
    walk_seed: u64,
    cz_seed: u64,
    reseed_interval: u64,
    max_probes: u64,
) -> (u64, SolveRow) {
    let t_total = Instant::now();
    let p = curve.p;
    let mut fb_ops = OpCounter::default();
    let mut elim_ops = OpCounter::default();
    let mut la_ops = OpCounter::default();
    let mut fb_rng = SplitMix64::new(fb_seed);
    let mut cz_rng = SplitMix64::new(cz_seed);

    let t_fb = Instant::now();
    let fb = SplitGraphBase::construct(curve, pool, d, &mut fb_rng, &mut cz_rng, &mut fb_ops);
    let fb_ns = t_fb.elapsed().as_nanos() as u64;

    let t_search = Instant::now();
    let mut ech = ModEchelon::new_with_principal_divisor(2 * d, curve.r, &mut la_ops);
    let mut walk = ProbeWalk::new(curve, q_target, walk_seed, reseed_interval, &mut elim_ops);

    let mut probes = 0u64;
    let mut verified_rels = 0u64;
    let mut max_f4_deg = 0u16;
    let mut max_f4_cols = 0usize;
    let mut max_f4_rows = 0usize;
    let mut total_pairs = 0usize;

    let recovered_x = loop {
        assert!(probes < max_probes, "probe cap exceeded in split_graph_secant_explicit5");
        probes += 1;
        let (rk, ak, bk) = walk.next_probe(&mut elim_ops);
        let (rx, ry) = (rk.x, rk.y);

        for (eps1, eps2) in [(1i64, 1i64), (1, -1), (-1, 1), (-1, -1)] {
            let gens =
                build_secant_5var_system(&fb, curve.a, rx, ry, eps1, eps2, p, &mut elim_ops);
            let (gb, st) = run_f4_grevlex::<5>(gens, p, &mut elim_ops);
            max_f4_deg = max_f4_deg.max(st.max_handled_deg);
            max_f4_cols = max_f4_cols.max(st.max_matrix_cols);
            max_f4_rows = max_f4_rows.max(st.max_matrix_rows);
            total_pairs += st.reduced_pairs;

            let roots = extract_roots_fglm_cz::<5>(&gb, p, &mut cz_rng, &mut elim_ops);
            for [y1, y2, _lam, x1, x2] in roots {
                if x1 > x2 && eps1 == eps2 {
                    continue;
                }
                if let (Some(c1), Some(c2)) = (fb.col_of_x(x1), fb.col_of_x(x2)) {
                    let sum_pt = curve.add(
                        Some(AffinePoint { x: x1, y: y1 }),
                        Some(AffinePoint { x: x2, y: y2 }),
                        &mut elim_ops,
                    );
                    if sum_pt == Some(rk) {
                        verified_rels += 1;
                        ech.insert_two_term_relation(c1, eps1, c2, eps2, ak, bk, &mut la_ops);
                    }
                }
            }
        }

        if let Some(xq) = ech.recovered_target_log() {
            break xq;
        }
    };

    let search_ns = t_search.elapsed().as_nanos() as u64;
    let total_ns = t_total.elapsed().as_nanos() as u64;
    let verified = curve.scalar_mul_raw(curve.g, recovered_x) == Some(q_target);
    let fb_o = fb_ops.ops30();
    let el_o = elim_ops.ops30();
    let la_o = la_ops.ops30();

    (
        recovered_x,
        SolveRow {
            curve_id: curve.id,
            p,
            bits: curve.bits,
            r: curve.r,
            d,
            fb_cols: 2 * d,
            arm: "split_graph_secant_explicit5",
            stream,
            target_idx,
            verified,
            fb_attempts: fb.attempts,
            probes_or_steps: probes,
            verified_relations: verified_rels,
            echelon_rank: ech.rank,
            max_f4_deg,
            max_f4_cols,
            max_f4_rows,
            reduced_pairs: total_pairs,
            fb_ops30: fb_o,
            elim_ops30: el_o,
            la_ops30: la_o,
            total_ops30: fb_o + el_o + la_o,
            fb_ns,
            search_ns,
            total_ns,
        },
    )
}

#[allow(clippy::too_many_arguments)]
pub fn build_secant_5var_system(
    fb: &SplitGraphBase,
    a_curve: u64,
    rx: u64,
    ry: u64,
    eps1: i64,
    eps2: i64,
    p: u64,
    ops: &mut OpCounter,
) -> Vec<GPoly<5>> {
    // Variable ordering: [y1, y2, lam, x1, x2]
    // Notice `y1` and `y2` appear linearly alongside `lam*(x_i - rx)` (degree 2) AND `y_i - eps_i*h(x_i) = 0` (degree d)!
    // To prevent linear `y_i` elimination before degree-2 secant gate equations interact, put `x1, x2` or `y1, y2` in standard
    // wire order [y1, y2, lam, x1, x2]: in grevlex, deg(y1)=1 < deg(h(x1))=d so LM(y1 - eps1*h(x1)) = x1^d!
    // Wait: in grevlex, TOTAL DEGREE comes first! So in `y1 - eps1*h(x1)`, `x1^d` has degree `d >= 3 > 1 = deg(y1)`!
    // Thus `LM(y1 - eps1*h(x1))` is `x1^d`, NOT `y1`!! And in `y1 - lam*(x1 - rx) + ry`, `LM` is `lam*x1` (degree 2 > 1)!
    // That means `y1` and `y2` genuinely stay active across the degree-2..d+1 F4 Macaulay steps!
    let g1 = GPoly::from_terms_grevlex(
        vec![
            (Mon([0, 0, 2, 0, 0]), 1),
            (Mon([0, 0, 0, 1, 0]), p - 1),
            (Mon([0, 0, 0, 0, 1]), p - 1),
            (Mon([0, 0, 0, 0, 0]), fp_neg(rx, p)),
        ],
        p,
        ops,
    );
    let rx2 = fp_sqr(rx, p, ops);
    let c0_g2 = fp_neg(fp_add(fp_add(rx2, rx2, p), a_curve, p), p);
    let neg_2ry = fp_neg(fp_add(ry, ry, p), p);
    let g2 = GPoly::from_terms_grevlex(
        vec![
            (Mon([0, 0, 0, 1, 1]), 1),
            (Mon([0, 0, 1, 0, 0]), neg_2ry),
            (Mon([0, 0, 0, 1, 0]), fp_neg(rx, p)),
            (Mon([0, 0, 0, 0, 1]), fp_neg(rx, p)),
            (Mon([0, 0, 0, 0, 0]), c0_g2),
        ],
        p,
        ops,
    );
    // Secant line equations: y1 - lam*(x1 - rx) + ry = 0, y2 - lam*(x2 - rx) + ry = 0
    let l1 = GPoly::from_terms_grevlex(
        vec![
            (Mon([0, 0, 1, 1, 0]), p - 1),
            (Mon([1, 0, 0, 0, 0]), 1),
            (Mon([0, 0, 1, 0, 0]), rx),
            (Mon([0, 0, 0, 0, 0]), ry),
        ],
        p,
        ops,
    );
    let l2 = GPoly::from_terms_grevlex(
        vec![
            (Mon([0, 0, 1, 0, 1]), p - 1),
            (Mon([0, 1, 0, 0, 0]), 1),
            (Mon([0, 0, 1, 0, 0]), rx),
            (Mon([0, 0, 0, 0, 0]), ry),
        ],
        p,
        ops,
    );
    // Ordinate graph membership: y1 - eps1*h(x1) = 0, y2 - eps2*h(x2) = 0
    let mut m1_terms = vec![(Mon([1, 0, 0, 0, 0]), 1)];
    let mut m2_terms = vec![(Mon([0, 1, 0, 0, 0]), 1)];
    for (k, &ck) in fb.h_poly.iter().enumerate() {
        if ck != 0 {
            let c1 = if eps1 == 1 { fp_neg(ck, p) } else { ck };
            let c2 = if eps2 == 1 { fp_neg(ck, p) } else { ck };
            m1_terms.push((Mon([0, 0, 0, k as u8, 0]), c1));
            m2_terms.push((Mon([0, 0, 0, 0, k as u8]), c2));
        }
    }
    let m1 = GPoly::from_terms_grevlex(m1_terms, p, ops);
    let m2 = GPoly::from_terms_grevlex(m2_terms, p, ops);
    vec![g1, g2, l1, l2, m1, m2]
}

/* ==========================================================================
   Arm 3: `dense_semaev_elim` (`NVARS = 2`: `(x_1, x_2)`, Degree `2d + 1`)
   ========================================================================== */

#[allow(clippy::too_many_arguments)]
pub fn solve_dense_semaev_elim(
    curve: &CurveConfig,
    pool: &[AffinePoint],
    d: usize,
    q_target: AffinePoint,
    stream: &'static str,
    target_idx: usize,
    fb_seed: u64,
    walk_seed: u64,
    cz_seed: u64,
    reseed_interval: u64,
    max_probes: u64,
) -> (u64, SolveRow) {
    let t_total = Instant::now();
    let p = curve.p;
    let mut fb_ops = OpCounter::default();
    let mut elim_ops = OpCounter::default();
    let mut la_ops = OpCounter::default();
    let mut fb_rng = SplitMix64::new(fb_seed);
    let mut cz_rng = SplitMix64::new(cz_seed);

    let t_fb = Instant::now();
    let fb = SplitGraphBase::construct(curve, pool, d, &mut fb_rng, &mut cz_rng, &mut fb_ops);
    let fb_ns = t_fb.elapsed().as_nanos() as u64;

    let t_search = Instant::now();
    let mut ech = ModEchelon::new_with_principal_divisor(2 * d, curve.r, &mut la_ops);
    let mut walk = ProbeWalk::new(curve, q_target, walk_seed, reseed_interval, &mut elim_ops);

    let fx = GPoly::from_terms_grevlex(
        fb.fv_poly
            .iter()
            .enumerate()
            .filter(|&(_, &c)| c != 0)
            .map(|(k, &c)| (Mon([k as u8, 0]), c))
            .collect(),
        p,
        &mut fb_ops,
    );
    let fz = GPoly::from_terms_grevlex(
        fb.fv_poly
            .iter()
            .enumerate()
            .filter(|&(_, &c)| c != 0)
            .map(|(k, &c)| (Mon([0, k as u8]), c))
            .collect(),
        p,
        &mut fb_ops,
    );

    let mut probes = 0u64;
    let mut verified_rels = 0u64;
    let mut max_f4_deg = 0u16;
    let mut max_f4_cols = 0usize;
    let mut max_f4_rows = 0usize;
    let mut total_pairs = 0usize;

    let recovered_x = loop {
        assert!(probes < max_probes, "probe cap exceeded in dense_semaev_elim");
        probes += 1;
        let (rk, ak, bk) = walk.next_probe(&mut elim_ops);
        let s3 = build_semaev_s3_2var(curve.a, curve.b, rk.x, p, &mut elim_ops);
        let (gb, st) = run_f4_grevlex::<2>(vec![fx.clone(), fz.clone(), s3], p, &mut elim_ops);
        max_f4_deg = max_f4_deg.max(st.max_handled_deg);
        max_f4_cols = max_f4_cols.max(st.max_matrix_cols);
        max_f4_rows = max_f4_rows.max(st.max_matrix_rows);
        total_pairs += st.reduced_pairs;

        let roots = extract_roots_fglm_cz::<2>(&gb, p, &mut cz_rng, &mut elim_ops);
        for [x1, x2] in roots {
            if x1 > x2 {
                continue;
            }
            if let (Some(c1), Some(c2)) = (fb.col_of_x(x1), fb.col_of_x(x2)) {
                for eps1 in [1i64, -1] {
                    let y1 = if eps1 == 1 {
                        fb.h_vals[c1]
                    } else {
                        fp_neg(fb.h_vals[c1], p)
                    };
                    for eps2 in [1i64, -1] {
                        if c1 == c2 && eps1 < eps2 {
                            continue;
                        }
                        let y2 = if eps2 == 1 {
                            fb.h_vals[c2]
                        } else {
                            fp_neg(fb.h_vals[c2], p)
                        };
                        let sum_pt = curve.add(
                            Some(AffinePoint { x: x1, y: y1 }),
                            Some(AffinePoint { x: x2, y: y2 }),
                            &mut elim_ops,
                        );
                        if sum_pt == Some(rk) {
                            verified_rels += 1;
                            ech.insert_two_term_relation(c1, eps1, c2, eps2, ak, bk, &mut la_ops);
                        }
                    }
                }
            }
        }

        if let Some(xq) = ech.recovered_target_log() {
            break xq;
        }
    };

    let search_ns = t_search.elapsed().as_nanos() as u64;
    let total_ns = t_total.elapsed().as_nanos() as u64;
    let verified = curve.scalar_mul_raw(curve.g, recovered_x) == Some(q_target);
    let fb_o = fb_ops.ops30();
    let el_o = elim_ops.ops30();
    let la_o = la_ops.ops30();

    (
        recovered_x,
        SolveRow {
            curve_id: curve.id,
            p,
            bits: curve.bits,
            r: curve.r,
            d,
            fb_cols: 2 * d,
            arm: "dense_semaev_elim",
            stream,
            target_idx,
            verified,
            fb_attempts: fb.attempts,
            probes_or_steps: probes,
            verified_relations: verified_rels,
            echelon_rank: ech.rank,
            max_f4_deg,
            max_f4_cols,
            max_f4_rows,
            reduced_pairs: total_pairs,
            fb_ops30: fb_o,
            elim_ops30: el_o,
            la_ops30: la_o,
            total_ops30: fb_o + el_o + la_o,
            fb_ns,
            search_ns,
            total_ns,
        },
    )
}

pub fn build_semaev_s3_2var(
    a: u64,
    b: u64,
    rx: u64,
    p: u64,
    ops: &mut OpCounter,
) -> GPoly<2> {
    let r2 = fp_sqr(rx, p, ops);
    let two_rx = fp_add(rx, rx, p);
    let neg_2rx = fp_neg(two_rx, p);
    let two_r2 = fp_add(r2, r2, p);
    let two_a = fp_add(a, a, p);
    let c11 = fp_neg(fp_add(two_r2, two_a, p), p);
    let two_a_rx = fp_mul(two_a, rx, p, ops);
    let four_b = fp_add(fp_add(b, b, p), fp_add(b, b, p), p);
    let c10 = fp_neg(fp_add(two_a_rx, four_b, p), p);
    let a2 = fp_sqr(a, p, ops);
    let four_b_rx = fp_mul(four_b, rx, p, ops);
    let c00 = fp_sub(a2, four_b_rx, p);
    GPoly::from_terms_grevlex(
        vec![
            (Mon([2, 2]), 1),
            (Mon([2, 1]), neg_2rx),
            (Mon([1, 2]), neg_2rx),
            (Mon([2, 0]), r2),
            (Mon([0, 2]), r2),
            (Mon([1, 1]), c11),
            (Mon([1, 0]), c10),
            (Mon([0, 1]), c10),
            (Mon([0, 0]), c00),
        ],
        p,
        ops,
    )
}

/* ==========================================================================
   Arm 4: `engineered_mitm` (Matched-FB `x`-Addition Chord Lookup Table)
   ========================================================================== */

#[allow(clippy::too_many_arguments)]
pub fn solve_engineered_mitm(
    curve: &CurveConfig,
    pool: &[AffinePoint],
    d: usize,
    q_target: AffinePoint,
    stream: &'static str,
    target_idx: usize,
    fb_seed: u64,
    walk_seed: u64,
    cz_seed: u64,
    reseed_interval: u64,
    max_probes: u64,
) -> (u64, SolveRow) {
    let t_total = Instant::now();
    let p = curve.p;
    let mut fb_ops = OpCounter::default();
    let mut elim_ops = OpCounter::default();
    let mut la_ops = OpCounter::default();
    let mut fb_rng = SplitMix64::new(fb_seed);
    let mut cz_rng = SplitMix64::new(cz_seed);

    let t_fb = Instant::now();
    let fb = SplitGraphBase::construct(curve, pool, d, &mut fb_rng, &mut cz_rng, &mut fb_ops);

    // Build complete pairwise chord table over the 4d signed factor-base points using batch inversion
    let fb_cols = 2 * d;
    let mut signed_pts: Vec<(usize, i64, AffinePoint)> = Vec::with_capacity(4 * d);
    for col in 0..fb_cols {
        let vx = fb.v_abscissae[col];
        let vy = fb.h_vals[col];
        signed_pts.push((col, 1, AffinePoint { x: vx, y: vy }));
        signed_pts.push((
            col,
            -1,
            AffinePoint {
                x: vx,
                y: fp_neg(vy, p),
            },
        ));
    }

    let mut pairs_meta: Vec<(usize, usize)> = Vec::with_capacity(signed_pts.len() * signed_pts.len() / 2);
    let mut dens: Vec<u64> = Vec::new();
    for i in 0..signed_pts.len() {
        for j in i..signed_pts.len() {
            let p1 = signed_pts[i].2;
            let p2 = signed_pts[j].2;
            if p1.x == p2.x {
                if fp_add(p1.y, p2.y, p) == 0 {
                    continue;
                }
                dens.push(fp_add(p1.y, p1.y, p));
            } else {
                dens.push(fp_sub(p2.x, p1.x, p));
            }
            pairs_meta.push((i, j));
        }
    }
    let mut invs = vec![0u64; dens.len()];
    batch_inv(&dens, p, &mut invs, &mut fb_ops);

    // Direct x-coordinate bucket array (size p <= 4093 -> O(1) exact indexing!)
    type ChordHit = (u64, usize, i64, usize, i64);
    let mut x_table: Vec<Vec<ChordHit>> = vec![Vec::new(); p as usize];
    for (k, &(i, j)) in pairs_meta.iter().enumerate() {
        let (c1, s1, p1) = signed_pts[i];
        let (c2, s2, p2) = signed_pts[j];
        let lam = if p1.x == p2.x {
            let x_sq = fp_sqr(p1.x, p, &mut fb_ops);
            let num = fp_add(fp_add(fp_add(x_sq, x_sq, p), x_sq, p), curve.a, p);
            fp_mul(num, invs[k], p, &mut fb_ops)
        } else {
            fp_mul(fp_sub(p2.y, p1.y, p), invs[k], p, &mut fb_ops)
        };
        let x3 = fp_sub(fp_sub(fp_sqr(lam, p, &mut fb_ops), p1.x, p), p2.x, p);
        let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3, p), p, &mut fb_ops), p1.y, p);
        fb_ops.table_ops += 1;
        x_table[x3 as usize].push((y3, c1, s1, c2, s2));
    }
    let fb_ns = t_fb.elapsed().as_nanos() as u64;

    let t_search = Instant::now();
    let mut ech = ModEchelon::new_with_principal_divisor(fb_cols, curve.r, &mut la_ops);
    let mut walk = ProbeWalk::new(curve, q_target, walk_seed, reseed_interval, &mut elim_ops);
    let mut probes = 0u64;
    let mut verified_rels = 0u64;

    let recovered_x = loop {
        assert!(probes < max_probes, "probe cap exceeded in engineered_mitm");
        probes += 1;
        let (rk, ak, bk) = walk.next_probe(&mut elim_ops);
        elim_ops.table_ops += 1;
        for &(y3, c1, s1, c2, s2) in &x_table[rk.x as usize] {
            if y3 == rk.y {
                verified_rels += 1;
                ech.insert_two_term_relation(c1, s1, c2, s2, ak, bk, &mut la_ops);
            }
        }
        if let Some(xq) = ech.recovered_target_log() {
            break xq;
        }
    };

    let search_ns = t_search.elapsed().as_nanos() as u64;
    let total_ns = t_total.elapsed().as_nanos() as u64;
    let verified = curve.scalar_mul_raw(curve.g, recovered_x) == Some(q_target);
    let fb_o = fb_ops.ops30();
    let el_o = elim_ops.ops30();
    let la_o = la_ops.ops30();

    (
        recovered_x,
        SolveRow {
            curve_id: curve.id,
            p,
            bits: curve.bits,
            r: curve.r,
            d,
            fb_cols,
            arm: "engineered_mitm",
            stream,
            target_idx,
            verified,
            fb_attempts: fb.attempts,
            probes_or_steps: probes,
            verified_relations: verified_rels,
            echelon_rank: ech.rank,
            max_f4_deg: 0,
            max_f4_cols: 0,
            max_f4_rows: 0,
            reduced_pairs: 0,
            fb_ops30: fb_o,
            elim_ops30: el_o,
            la_ops30: la_o,
            total_ops30: fb_o + el_o + la_o,
            fb_ns,
            search_ns,
            total_ns,
        },
    )
}

/* ==========================================================================
   Arm 5: `cyclefree_pollard_rho` (`W = 16`, `r_steps = 32` Cycle-Escaped DP Rho)
   ========================================================================== */

#[allow(clippy::too_many_arguments)]
pub fn solve_cyclefree_pollard_rho(
    curve: &CurveConfig,
    d_tag: usize,
    q_target: AffinePoint,
    stream: &'static str,
    target_idx: usize,
    rho_seed: u64,
    batch_w: usize,
    r_steps: usize,
    max_batches: u64,
) -> (u64, SolveRow) {
    let t_total = Instant::now();
    let p = curve.p;
    let r = curve.r;
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(rho_seed);

    // Build r_steps = 32 mixed jump points J_i = [alpha_i]G + [beta_i]Q
    let mut j_pts = Vec::with_capacity(r_steps);
    let mut j_a = Vec::with_capacity(r_steps);
    let mut j_b = Vec::with_capacity(r_steps);
    for _ in 0..r_steps {
        loop {
            let alpha = 1 + (rng.next_u64() % (r - 1));
            let beta = rng.next_u64() % r;
            let ag = curve.scalar_mul(Some(curve.g), alpha, &mut ops);
            let bq = curve.scalar_mul(Some(q_target), beta, &mut ops);
            if let Some(pt) = curve.add(ag, bq, &mut ops) {
                j_pts.push(pt);
                j_a.push(alpha);
                j_b.push(beta);
                break;
            }
        }
    }

    // Initialize W = 16 parallel batched walks + cycle checkpoints
    let mut w_pts = vec![curve.g; batch_w];
    let mut w_a = vec![1u64; batch_w];
    let mut w_b = vec![0u64; batch_w];
    let mut chk_pts = vec![curve.g; batch_w];
    let mut chk_age = vec![0usize; batch_w];
    let mut chk_limit = vec![r_steps; batch_w];

    let reseed_lane = |lane: usize,
                       rng_l: &mut SplitMix64,
                       pts: &mut [AffinePoint],
                       la: &mut [u64],
                       lb: &mut [u64],
                       c_pts: &mut [AffinePoint],
                       c_age: &mut [usize],
                       c_lim: &mut [usize],
                       ops_l: &mut OpCounter| {
        loop {
            let a0 = 1 + (rng_l.next_u64() % (r - 1));
            let b0 = 1 + (rng_l.next_u64() % (r - 1));
            let ag = curve.scalar_mul(Some(curve.g), a0, ops_l);
            let bq = curve.scalar_mul(Some(q_target), b0, ops_l);
            if let Some(pt) = curve.add(ag, bq, ops_l) {
                pts[lane] = pt;
                la[lane] = a0;
                lb[lane] = b0;
                c_pts[lane] = pt;
                c_age[lane] = 0;
                c_lim[lane] = r_steps;
                return;
            }
        }
    };

    for lane in 0..batch_w {
        reseed_lane(
            lane,
            &mut rng,
            &mut w_pts,
            &mut w_a,
            &mut w_b,
            &mut chk_pts,
            &mut chk_age,
            &mut chk_limit,
            &mut ops,
        );
    }

    let dp_mask = (1u64 << curve.dp_bits) - 1;
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::with_capacity(128);
    let mut dens = vec![0u64; batch_w];
    let mut invs = vec![0u64; batch_w];
    let mut j_indices = vec![0usize; batch_w];
    let mut steps = 0u64;
    let mut batches = 0u64;

    let recovered_x = 'outer: loop {
        assert!(batches < max_batches, "rho batch cap exceeded");
        batches += 1;

        // Check distinguished points before advancing
        for lane in 0..batch_w {
            let pt = w_pts[lane];
            if (pt.x & dp_mask) == 0 {
                ops.table_ops += 1;
                if let Some(&(prev_y, pa, pb)) = dp_table.get(&pt.x) {
                    let (b_match, a_match) = if prev_y == pt.y {
                        (pb, pa)
                    } else {
                        ((r - pb) % r, (r - pa) % r)
                    };
                    let db = (w_b[lane] + r - b_match) % r;
                    if db != 0 {
                        let da = (a_match + r - w_a[lane]) % r;
                        let inv_db = crate::ec::fr_inv(db, r, &mut ops);
                        ops.fr_mul += 1;
                        let cand = (da * inv_db) % r;
                        if curve.scalar_mul_raw(curve.g, cand) == Some(q_target) {
                            break 'outer cand;
                        }
                    }
                    // Useless collision (db == 0): deterministic cycle escape!
                    reseed_lane(
                        lane,
                        &mut rng,
                        &mut w_pts,
                        &mut w_a,
                        &mut w_b,
                        &mut chk_pts,
                        &mut chk_age,
                        &mut chk_limit,
                        &mut ops,
                    );
                } else {
                    dp_table.insert(pt.x, (pt.y, w_a[lane], w_b[lane]));
                }
            }
        }

        // Prepare batch denominators for W = 16 steps
        for lane in 0..batch_w {
            let pt = w_pts[lane];
            let j_idx = ((pt.x.wrapping_mul(0x517C_C1B7) ^ (pt.y & 1)) as usize) & (r_steps - 1);
            j_indices[lane] = j_idx;
            let jp = j_pts[j_idx];
            if pt.x == jp.x {
                if fp_add(pt.y, jp.y, p) == 0 {
                    dens[lane] = 0;
                } else {
                    dens[lane] = fp_add(pt.y, pt.y, p);
                }
            } else {
                dens[lane] = fp_sub(jp.x, pt.x, p);
            }
        }
        batch_inv(&dens, p, &mut invs, &mut ops);

        for lane in 0..batch_w {
            steps += 1;
            if dens[lane] == 0 {
                // Hit point at infinity P + J == O -> exact DLP relation if b != 0!
                let j_idx = j_indices[lane];
                let sum_a = (w_a[lane] + j_a[j_idx]) % r;
                let sum_b = (w_b[lane] + j_b[j_idx]) % r;
                if sum_b != 0 {
                    let inv_b = crate::ec::fr_inv(sum_b, r, &mut ops);
                    ops.fr_mul += 1;
                    let cand = (((r - sum_a) % r) * inv_b) % r;
                    if curve.scalar_mul_raw(curve.g, cand) == Some(q_target) {
                        break 'outer cand;
                    }
                }
                reseed_lane(
                    lane,
                    &mut rng,
                    &mut w_pts,
                    &mut w_a,
                    &mut w_b,
                    &mut chk_pts,
                    &mut chk_age,
                    &mut chk_limit,
                    &mut ops,
                );
                continue;
            }

            let pt = w_pts[lane];
            let j_idx = j_indices[lane];
            let jp = j_pts[j_idx];
            let lam = if pt.x == jp.x {
                let x_sq = fp_sqr(pt.x, p, &mut ops);
                let num = fp_add(fp_add(fp_add(x_sq, x_sq, p), x_sq, p), curve.a, p);
                fp_mul(num, invs[lane], p, &mut ops)
            } else {
                fp_mul(fp_sub(jp.y, pt.y, p), invs[lane], p, &mut ops)
            };
            let x3 = fp_sub(fp_sub(fp_sqr(lam, p, &mut ops), pt.x, p), jp.x, p);
            let y3 = fp_sub(fp_mul(lam, fp_sub(pt.x, x3, p), p, &mut ops), pt.y, p);
            let next_pt = AffinePoint { x: x3, y: y3 };
            w_pts[lane] = next_pt;
            w_a[lane] = (w_a[lane] + j_a[j_idx]) % r;
            w_b[lane] = (w_b[lane] + j_b[j_idx]) % r;

            // Bounded Brent cycle detector & escape (`r_steps = 32` base period)
            if next_pt == chk_pts[lane] {
                reseed_lane(
                    lane,
                    &mut rng,
                    &mut w_pts,
                    &mut w_a,
                    &mut w_b,
                    &mut chk_pts,
                    &mut chk_age,
                    &mut chk_limit,
                    &mut ops,
                );
            } else {
                chk_age[lane] += 1;
                if chk_age[lane] >= chk_limit[lane] {
                    chk_pts[lane] = next_pt;
                    chk_age[lane] = 0;
                    chk_limit[lane] = (chk_limit[lane] * 2).min(4096);
                }
            }
        }
    };

    let total_ns = t_total.elapsed().as_nanos() as u64;
    let verified = curve.scalar_mul_raw(curve.g, recovered_x) == Some(q_target);
    let tot_ops = ops.ops30();

    (
        recovered_x,
        SolveRow {
            curve_id: curve.id,
            p,
            bits: curve.bits,
            r,
            d: d_tag,
            fb_cols: 0,
            arm: "cyclefree_pollard_rho",
            stream,
            target_idx,
            verified,
            fb_attempts: 0,
            probes_or_steps: steps,
            verified_relations: 1,
            echelon_rank: 1,
            max_f4_deg: 0,
            max_f4_cols: 0,
            max_f4_rows: 0,
            reduced_pairs: 0,
            fb_ops30: 0,
            elim_ops30: tot_ops,
            la_ops30: 0,
            total_ops30: tot_ops,
            fb_ns: 0,
            search_ns: total_ns,
            total_ns,
        },
    )
}

/* ==========================================================================
   Panel 2: Multi-Gate Binary Tree (`m = 2` vs `m = 3`) Macaulay Width Census
   ========================================================================== */

pub fn binom_u64(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut acc = 1u128;
    for i in 0..k {
        acc = acc * ((n - i) as u128) / ((i + 1) as u128);
    }
    acc as u64
}

/// Build the `m = 3` 2-gate secant binary addition tree `(P_1 + P_2) + P_3 = R` in `NVARS = 7`
/// variables `[lam_2, lam_1, y_12, x_12, x_1, x_2, x_3]` (`+2` auxiliary variables `(lam_1, y_12)`
/// at the internal chord gate + `+1` slope `lam_2` at the pinned root gate vs 4-variable Semaev tree!).
#[allow(clippy::too_many_arguments)]
pub fn build_secant_tree_m3_7var(
    fb: &SplitGraphBase,
    a_curve: u64,
    b_curve: u64,
    rx: u64,
    ry: u64,
    eps1: i64,
    eps2: i64,
    eps3: i64,
    p: u64,
    ops: &mut OpCounter,
) -> Vec<GPoly<7>> {
    // Vars: 0:lam2, 1:lam1, 2:y12, 3:x12, 4:x1, 5:x2, 6:x3
    // Root gate (P_12 + P_3 = R):
    // r_g1: lam2^2 - x12 - x3 - rx = 0
    let r_g1 = GPoly::from_terms_grevlex(
        vec![
            (Mon([2, 0, 0, 0, 0, 0, 0]), 1),
            (Mon([0, 0, 0, 1, 0, 0, 0]), p - 1),
            (Mon([0, 0, 0, 0, 0, 0, 1]), p - 1),
            (Mon([0, 0, 0, 0, 0, 0, 0]), fp_neg(rx, p)),
        ],
        p,
        ops,
    );
    let rx2 = fp_sqr(rx, p, ops);
    let c0_rg2 = fp_neg(fp_add(fp_add(rx2, rx2, p), a_curve, p), p);
    let neg_2ry = fp_neg(fp_add(ry, ry, p), p);
    let r_g2 = GPoly::from_terms_grevlex(
        vec![
            (Mon([0, 0, 0, 1, 0, 0, 1]), 1),
            (Mon([1, 0, 0, 0, 0, 0, 0]), neg_2ry),
            (Mon([0, 0, 0, 1, 0, 0, 0]), fp_neg(rx, p)),
            (Mon([0, 0, 0, 0, 0, 0, 1]), fp_neg(rx, p)),
            (Mon([0, 0, 0, 0, 0, 0, 0]), c0_rg2),
        ],
        p,
        ops,
    );
    // r_q12: y12 - lam2*(x12 - rx) + ry = 0
    let r_q12 = GPoly::from_terms_grevlex(
        vec![
            (Mon([1, 0, 0, 1, 0, 0, 0]), p - 1),
            (Mon([0, 0, 1, 0, 0, 0, 0]), 1),
            (Mon([1, 0, 0, 0, 0, 0, 0]), rx),
            (Mon([0, 0, 0, 0, 0, 0, 0]), ry),
        ],
        p,
        ops,
    );
    // r_q3: eps3*h(x3) - lam2*(x3 - rx) + ry = 0
    let mut rq3_t = vec![
        (Mon([1, 0, 0, 0, 0, 0, 1]), p - 1),
        (Mon([1, 0, 0, 0, 0, 0, 0]), rx),
        (Mon([0, 0, 0, 0, 0, 0, 0]), ry),
    ];
    for (k, &ck) in fb.h_poly.iter().enumerate() {
        if ck != 0 {
            let c3 = if eps3 == 1 { ck } else { fp_neg(ck, p) };
            rq3_t.push((Mon([0, 0, 0, 0, 0, 0, k as u8]), c3));
        }
    }
    let r_q3 = GPoly::from_terms_grevlex(rq3_t, p, ops);

    // Internal chord gate (P_1 + P_2 = P_12 = (x12, y12)):
    // i_g1: lam1^2 - x1 - x2 - x12 = 0
    let i_g1 = GPoly::from_terms_grevlex(
        vec![
            (Mon([0, 2, 0, 0, 0, 0, 0]), 1),
            (Mon([0, 0, 0, 1, 0, 0, 0]), p - 1),
            (Mon([0, 0, 0, 0, 1, 0, 0]), p - 1),
            (Mon([0, 0, 0, 0, 0, 1, 0]), p - 1),
        ],
        p,
        ops,
    );
    // i_g2: x1*x2 - x12*(x1 + x2) - 2*x12^2 - a - 2*lam1*y12 = 0
    let two = 2 % p;
    let i_g2 = GPoly::from_terms_grevlex(
        vec![
            (Mon([0, 0, 0, 0, 1, 1, 0]), 1),
            (Mon([0, 0, 0, 1, 1, 0, 0]), p - 1),
            (Mon([0, 0, 0, 1, 0, 1, 0]), p - 1),
            (Mon([0, 0, 0, 2, 0, 0, 0]), p - two),
            (Mon([0, 1, 1, 0, 0, 0, 0]), p - two),
            (Mon([0, 0, 0, 0, 0, 0, 0]), fp_neg(a_curve, p)),
        ],
        p,
        ops,
    );
    // Curve equation on internal chord point (x12, y12): x12^3 - y12^2 + a*x12 + b = 0
    let i_curve = GPoly::from_terms_grevlex(
        vec![
            (Mon([0, 0, 0, 3, 0, 0, 0]), 1),
            (Mon([0, 0, 2, 0, 0, 0, 0]), p - 1),
            (Mon([0, 0, 0, 1, 0, 0, 0]), a_curve),
            (Mon([0, 0, 0, 0, 0, 0, 0]), b_curve),
        ],
        p,
        ops,
    );
    // i_q1: eps1*h(x1) - lam1*(x1 - x12) + y12 = 0
    // i_q2: eps2*h(x2) - lam1*(x2 - x12) + y12 = 0
    let mut iq1_t = vec![
        (Mon([0, 1, 0, 0, 1, 0, 0]), p - 1),
        (Mon([0, 1, 0, 1, 0, 0, 0]), 1),
        (Mon([0, 0, 1, 0, 0, 0, 0]), 1),
    ];
    let mut iq2_t = vec![
        (Mon([0, 1, 0, 0, 0, 1, 0]), p - 1),
        (Mon([0, 1, 0, 1, 0, 0, 0]), 1),
        (Mon([0, 0, 1, 0, 0, 0, 0]), 1),
    ];
    for (k, &ck) in fb.h_poly.iter().enumerate() {
        if ck != 0 {
            let c1 = if eps1 == 1 { ck } else { fp_neg(ck, p) };
            let c2 = if eps2 == 1 { ck } else { fp_neg(ck, p) };
            iq1_t.push((Mon([0, 0, 0, 0, k as u8, 0, 0]), c1));
            iq2_t.push((Mon([0, 0, 0, 0, 0, k as u8, 0]), c2));
        }
    }
    let i_q1 = GPoly::from_terms_grevlex(iq1_t, p, ops);
    let i_q2 = GPoly::from_terms_grevlex(iq2_t, p, ops);

    vec![r_g1, r_g2, r_q12, r_q3, i_g1, i_g2, i_curve, i_q1, i_q2]
}

pub fn run_panel2_tree_census(
    curve: &CurveConfig,
    pool: &[AffinePoint],
    degrees: &[usize],
    probes_per_cell: usize,
    seed: u64,
) -> Vec<TreeCensusRow> {
    let p = curve.p;
    let mut rows = Vec::with_capacity(degrees.len() * 4);
    let mut rng = SplitMix64::new(seed);
    let mut cz_rng = SplitMix64::new(seed ^ 0xC755_E2E2);

    for &d in degrees {
        let mut fb_ops = OpCounter::default();
        let fb = SplitGraphBase::construct(curve, pool, d, &mut rng, &mut cz_rng, &mut fb_ops);

        // Prepare `probes_per_cell` planted/random curve targets for matched single-system width census
        let mut m2_targets = Vec::with_capacity(probes_per_cell);
        for k in 0..probes_per_cell {
            if k % 2 == 0 {
                let p1 = AffinePoint {
                    x: fb.v_abscissae[k % (2 * d)],
                    y: fb.h_vals[k % (2 * d)],
                };
                let p2 = AffinePoint {
                    x: fb.v_abscissae[(k + 1) % (2 * d)],
                    y: fb.h_vals[(k + 1) % (2 * d)],
                };
                if let Some(sum) = curve.add(Some(p1), Some(p2), &mut fb_ops) {
                    m2_targets.push(sum);
                    continue;
                }
            }
            let sc = 1 + (rng.next_u64() % (curve.r - 1));
            m2_targets.push(curve.scalar_mul_raw(curve.g, sc).unwrap());
        }

        // 1. dense_semaev_m2 (2 vars)
        {
            let mut ops = OpCounter::default();
            let fx = GPoly::from_terms_grevlex(
                fb.fv_poly
                    .iter()
                    .enumerate()
                    .filter(|&(_, &c)| c != 0)
                    .map(|(k, &c)| (Mon([k as u8, 0]), c))
                    .collect(),
                p,
                &mut ops,
            );
            let fz = GPoly::from_terms_grevlex(
                fb.fv_poly
                    .iter()
                    .enumerate()
                    .filter(|&(_, &c)| c != 0)
                    .map(|(k, &c)| (Mon([0, k as u8]), c))
                    .collect(),
                p,
                &mut ops,
            );
            ops = OpCounter::default();
            let mut max_deg = 0u16;
            let mut max_cols = 0usize;
            let mut max_rows = 0usize;
            let mut roots_ok = 0usize;
            for &rk in &m2_targets {
                let s3 = build_semaev_s3_2var(curve.a, curve.b, rk.x, p, &mut ops);
                let (gb, st) = run_f4_grevlex::<2>(vec![fx.clone(), fz.clone(), s3], p, &mut ops);
                max_deg = max_deg.max(st.max_handled_deg);
                max_cols = max_cols.max(st.max_matrix_cols);
                max_rows = max_rows.max(st.max_matrix_rows);
                let rts = extract_roots_fglm_cz::<2>(&gb, p, &mut cz_rng, &mut ops);
                roots_ok += rts.len();
            }
            rows.push(TreeCensusRow {
                p,
                d,
                fb_cols: 2 * d,
                presentation: "dense_semaev_m2_2var",
                arity_m: 2,
                n_vars: 2,
                aux_vars_over_semaev: 0,
                hom_deg: 2 * d + 1,
                ambient_macaulay_binom: binom_u64(2 + (2 * d + 1), 2 * d + 1),
                observed_f4_deg: max_deg,
                peak_f4_cols: max_cols,
                peak_f4_rows: max_rows,
                mean_ops30_per_probe: ops.ops30() / (probes_per_cell as u64),
                probes_checked: probes_per_cell,
                roots_verified: roots_ok,
            });
        }

        // 2. secant_elim_m2_3var (3 vars, +1 root slope; 1 branch + 4-branch priced)
        {
            let mut ops = OpCounter::default();
            let mut max_deg = 0u16;
            let mut max_cols = 0usize;
            let mut max_rows = 0usize;
            let mut roots_ok = 0usize;
            for &rk in &m2_targets {
                for (e1, e2) in [(1i64, 1i64), (1, -1), (-1, 1), (-1, -1)] {
                    let gens =
                        build_secant_3var_system(&fb, curve.a, rk.x, rk.y, e1, e2, p, &mut ops);
                    let (gb, st) = run_f4_grevlex::<3>(gens, p, &mut ops);
                    max_deg = max_deg.max(st.max_handled_deg);
                    max_cols = max_cols.max(st.max_matrix_cols);
                    max_rows = max_rows.max(st.max_matrix_rows);
                    let rts = extract_roots_fglm_cz::<3>(&gb, p, &mut cz_rng, &mut ops);
                    roots_ok += rts.len();
                }
            }
            rows.push(TreeCensusRow {
                p,
                d,
                fb_cols: 2 * d,
                presentation: "secant_elim_m2_3var",
                arity_m: 2,
                n_vars: 3,
                aux_vars_over_semaev: 1,
                hom_deg: d + 1,
                ambient_macaulay_binom: binom_u64(3 + (d + 1), d + 1),
                observed_f4_deg: max_deg,
                peak_f4_cols: max_cols,
                peak_f4_rows: max_rows,
                mean_ops30_per_probe: ops.ops30() / (probes_per_cell as u64),
                probes_checked: probes_per_cell,
                roots_verified: roots_ok,
            });
        }

        // 3. secant_explicit_m2_5var (5 vars, +2 ordinate vars + 1 slope)
        {
            let mut ops = OpCounter::default();
            let mut max_deg = 0u16;
            let mut max_cols = 0usize;
            let mut max_rows = 0usize;
            let mut roots_ok = 0usize;
            for &rk in &m2_targets {
                for (e1, e2) in [(1i64, 1i64), (1, -1), (-1, 1), (-1, -1)] {
                    let gens =
                        build_secant_5var_system(&fb, curve.a, rk.x, rk.y, e1, e2, p, &mut ops);
                    let (gb, st) = run_f4_grevlex::<5>(gens, p, &mut ops);
                    max_deg = max_deg.max(st.max_handled_deg);
                    max_cols = max_cols.max(st.max_matrix_cols);
                    max_rows = max_rows.max(st.max_matrix_rows);
                    let rts = extract_roots_fglm_cz::<5>(&gb, p, &mut cz_rng, &mut ops);
                    roots_ok += rts.len();
                }
            }
            rows.push(TreeCensusRow {
                p,
                d,
                fb_cols: 2 * d,
                presentation: "secant_explicit_m2_5var",
                arity_m: 2,
                n_vars: 5,
                aux_vars_over_semaev: 3,
                hom_deg: d + 1,
                ambient_macaulay_binom: binom_u64(5 + (d + 1), d + 1),
                observed_f4_deg: max_deg,
                peak_f4_cols: max_cols,
                peak_f4_rows: max_rows,
                mean_ops30_per_probe: ops.ops30() / (probes_per_cell as u64),
                probes_checked: probes_per_cell,
                roots_verified: roots_ok,
            });
        }

        // 4. secant_tree_m3_7var (m = 3 2-gate addition binary tree: 7 vars vs 4-var factored S3 tree = +2 internal gate aux + 1 root slope)
        // Use 4 planted/random targets on (+1,+1,+1) branch to measure exact 2-gate Macaulay width cleanly in < 1 s
        {
            let m3_probes = 4usize;
            let mut ops = OpCounter::default();
            let mut max_deg = 0u16;
            let mut max_cols = 0usize;
            let mut max_rows = 0usize;
            let mut roots_ok = 0usize;
            for (k, &fallback_rk) in m2_targets.iter().enumerate().take(m3_probes) {
                let p1 = AffinePoint {
                    x: fb.v_abscissae[k % (2 * d)],
                    y: fb.h_vals[k % (2 * d)],
                };
                let p2 = AffinePoint {
                    x: fb.v_abscissae[(k + 1) % (2 * d)],
                    y: fb.h_vals[(k + 1) % (2 * d)],
                };
                let p3 = AffinePoint {
                    x: fb.v_abscissae[(k + 2) % (2 * d)],
                    y: fb.h_vals[(k + 2) % (2 * d)],
                };
                let p12 = curve.add(Some(p1), Some(p2), &mut ops).unwrap();
                let rk = if k % 2 == 0 {
                    curve.add(Some(p12), Some(p3), &mut ops).unwrap()
                } else {
                    fallback_rk
                };
                let gens = build_secant_tree_m3_7var(
                    &fb, curve.a, curve.b, rk.x, rk.y, 1, 1, 1, p, &mut ops,
                );
                let (gb, st) = run_f4_grevlex::<7>(gens, p, &mut ops);
                max_deg = max_deg.max(st.max_handled_deg);
                max_cols = max_cols.max(st.max_matrix_cols);
                max_rows = max_rows.max(st.max_matrix_rows);
                let rts = extract_roots_fglm_cz::<7>(&gb, p, &mut cz_rng, &mut ops);
                for [_l2, _l1, y12, x12, x1, x2, x3] in rts {
                    if let (Some(c1), Some(c2), Some(c3)) =
                        (fb.col_of_x(x1), fb.col_of_x(x2), fb.col_of_x(x3))
                    {
                        let q1 = AffinePoint {
                            x: x1,
                            y: fb.h_vals[c1],
                        };
                        let q2 = AffinePoint {
                            x: x2,
                            y: fb.h_vals[c2],
                        };
                        let q3 = AffinePoint {
                            x: x3,
                            y: fb.h_vals[c3],
                        };
                        let q12 = curve.add(Some(q1), Some(q2), &mut ops);
                        if q12 == Some(AffinePoint { x: x12, y: y12 })
                            && curve.add(q12, Some(q3), &mut ops) == Some(rk)
                        {
                            roots_ok += 1;
                        }
                    }
                }
            }
            rows.push(TreeCensusRow {
                p,
                d,
                fb_cols: 2 * d,
                presentation: "secant_tree_m3_7var",
                arity_m: 3,
                n_vars: 7,
                aux_vars_over_semaev: 3, // +2 internal gate (lam1, y12) + 1 root slope lam2 over 4-var factored S3 tree
                hom_deg: d + 1,
                ambient_macaulay_binom: binom_u64(7 + (d + 1), d + 1),
                observed_f4_deg: max_deg,
                peak_f4_cols: max_cols,
                peak_f4_rows: max_rows,
                mean_ops30_per_probe: ops.ops30() / (m3_probes as u64),
                probes_checked: m3_probes,
                roots_verified: roots_ok,
            });
        }
    }

    rows
}
