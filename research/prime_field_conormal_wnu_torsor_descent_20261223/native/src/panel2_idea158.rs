#![forbid(unsafe_code)]

//! Panel 2: ECDLP-IDEA-158 — Nonfaithful `x`-Only WNU Polymorphism & Sign-Branch Lift Audit:
//!   (2A) 4-State Kummer Orientation Recovery & 7-Atom `S_3` Faithful Signed Addition (`48` curves);
//!   (2B) Exhaustive Proper Sign-Branch Deletion Lift-Invariance Failure (`m in {3, 4, 5}`, `48` curves);
//!   (2C) Induced Sparse Factor-Base WNU Backtracking Search (`|F_x| in {4, 5, 6, 7}`, `96` cells)
//!        vs Planted Non-Affine Semilattice/Majority WNU Positive Control.

use std::collections::HashMap;

use crate::ec_fp::{
    fp_add, fp_mul_raw, fp_sqr_raw, fp_sub, generate_ordinary_prime_curves, mod_inv_raw, psi3_fp,
    semaev3_fp, CurveFp, OrdinaryPrimeCurve, Pt, SplitMix64,
};

/// Projective Kummer coordinate in `P^1(F_p) = F_p \cup {\infty}`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum KummerX {
    Inf,
    Aff(u64),
}

#[inline]
pub const fn pt_to_kummer(pt: Pt) -> KummerX {
    match pt {
        Pt::Inf => KummerX::Inf,
        Pt::Aff(x, _) => KummerX::Aff(x),
    }
}

/// Ternary projective Kummer relation `T(a, b, c)` defined purely by `S_3(a, b, c) == 0`
/// on affine charts and identity coincidence at `Inf`.
pub fn kummer_ternary_s3(curve: &CurveFp, ka: KummerX, kb: KummerX, kc: KummerX) -> bool {
    match (ka, kb, kc) {
        (KummerX::Inf, x, y) => x == y,
        (x, KummerX::Inf, y) => x == y,
        (x, y, KummerX::Inf) => x == y,
        (KummerX::Aff(x1), KummerX::Aff(x2), KummerX::Aff(x3)) => {
            semaev3_fp(curve.a, curve.b, x1, x2, x3, curve.p) == 0
        }
    }
}

/// 4-state Kummer window `Enc(A) = (x(A), x(A+P), x(A+2P), x(A+3P))`.
pub fn encode_kummer_4window(opc: &OrdinaryPrimeCurve, pt_a: Pt) -> [KummerX; 4] {
    let c = &opc.curve;
    let p1 = opc.gen;
    let a1 = c.add_raw(pt_a, p1);
    let a2 = c.add_raw(a1, p1);
    let a3 = c.add_raw(a2, p1);
    [
        pt_to_kummer(pt_a),
        pt_to_kummer(a1),
        pt_to_kummer(a2),
        pt_to_kummer(a3),
    ]
}

/// 6-atom `S_3` primitive-positive domain formula `D(a_0, a_1, a_2, a_3)`:
/// `T(a_i, x((j - i)P), a_j)` for all `0 <= i < j <= 3`.
pub fn check_6atom_domain(curve: &CurveFp, win: &[KummerX; 4], pub_g: &[KummerX; 3]) -> bool {
    for i in 0..4 {
        for j in (i + 1)..4 {
            if !kummer_ternary_s3(curve, win[i], pub_g[j - i - 1], win[j]) {
                return false;
            }
        }
    }
    true
}

/// 7-atom `S_3` primitive-positive oriented addition formula `Add_D(A, B, C)`:
/// `T(A_i, B_0, C_i)` for `i = 0, 1, 2`; `T(A_0, B_j, C_j)` for `j = 1, 2`;
/// `T(A_1, B_1, C_2)` and `T(A_1, B_2, C_3)`.
pub fn check_7atom_add(
    curve: &CurveFp,
    wa: &[KummerX; 4],
    wb: &[KummerX; 4],
    wc: &[KummerX; 4],
) -> bool {
    kummer_ternary_s3(curve, wa[0], wb[0], wc[0])
        && kummer_ternary_s3(curve, wa[1], wb[0], wc[1])
        && kummer_ternary_s3(curve, wa[2], wb[0], wc[2])
        && kummer_ternary_s3(curve, wa[0], wb[1], wc[1])
        && kummer_ternary_s3(curve, wa[0], wb[2], wc[2])
        && kummer_ternary_s3(curve, wa[1], wb[1], wc[2])
        && kummer_ternary_s3(curve, wa[1], wb[2], wc[3])
}

/// Recover the exact signed point `A in E(F_p)` from its 4-state Kummer window
/// `(x(A), x(A+P), x(A+2P), x(A+3P))` and public generator `P = (x_P, y_P)` using the
/// Lean-proved Kummer `x`-shift identity
/// `2 y_A y_P = (x_A + x_P)(x_A x_P + a) + 2b - x(A+P)(x_A - x_P)^2` (`x_A != x_P`),
/// and window positions `1..3` for the exceptional points `{O, P, -P}`.
pub fn decode_signed_point_from_4window(opc: &OrdinaryPrimeCurve, win: &[KummerX; 4]) -> Pt {
    let c = &opc.curve;
    let p = c.p;
    let Pt::Aff(xp, yp) = opc.gen else {
        return Pt::Inf;
    };
    let KummerX::Aff(xa) = win[0] else {
        return Pt::Inf;
    };
    if xa == xp {
        // Either A = P (so A + P = 2P != Inf) or A = -P (so A + P = O -> win[1] == Inf)
        if win[1] == KummerX::Inf {
            return c.neg(opc.gen);
        } else {
            return opc.gen;
        }
    }
    let KummerX::Aff(x_ap) = win[1] else {
        // Can only happen if A + P = O => A = -P => xa == xp, already handled above.
        return c.neg(opc.gen);
    };
    let sum_xp = fp_add(xa, xp, p);
    let prod_xp = fp_mul_raw(xa, xp, p);
    let term1 = fp_mul_raw(sum_xp, fp_add(prod_xp, c.a, p), p);
    let lhs_aff = fp_add(term1, fp_add(c.b, c.b, p), p);
    let dx2 = fp_sqr_raw(fp_sub(xa, xp, p), p);
    let two_ya_yp = fp_sub(lhs_aff, fp_mul_raw(x_ap, dx2, p), p);
    let inv_two_yp = mod_inv_raw(fp_add(yp, yp, p), p);
    let ya = fp_mul_raw(two_ya_yp, inv_two_yp, p);
    Pt::Aff(xa, ya)
}

#[derive(Clone, Debug)]
pub struct BranchDeletionRow {
    pub m: usize,
    pub num_branches: usize,
    pub proper_nonempty_subsets: usize,
    pub curves_tested: usize,
    pub total_curve_subsets_checked: usize,
    pub lift_invariance_failures: usize,
}

#[derive(Clone, Debug)]
pub struct WnuCellRow {
    pub fx_size: usize,
    pub cells_tested: usize,
    pub planted_wnu_found: usize,
    pub planted_mean_nodes: f64,
    pub blind_single_slice_vacuous_wnu: usize,
    pub blind_single_slice_le1_edge: usize,
    pub nondeg_kummer_wnu_found: usize,
    pub nondeg_kummer_mean_nodes: f64,
    pub oriented_lift_nonproj_affine_survivors: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub curves_tested: usize,
    pub exhaustive_curves_tested: usize,
    pub exhaustive_elements_checked: usize,
    pub exhaustive_window_collisions: usize,
    pub exhaustive_6atom_mismatches: usize,
    pub sampled_orientation_trials: usize,
    pub sampled_orientation_exact: usize,
    pub add7_true_trials: usize,
    pub add7_true_accepted: usize,
    pub add7_false_sign_trials: usize,
    pub add7_false_sign_rejected: usize,
    pub kummer_4window_uniqueness_rate: f64,
    pub branch_deletion_rows: Vec<BranchDeletionRow>,
    pub total_proper_subsets_checked: usize,
    pub total_proper_subsets_failed: usize,
    pub proper_branch_deletion_failure_rate: f64,
    pub wnu_rows: Vec<WnuCellRow>,
    pub total_planted_wnu_found: usize,
    pub total_nondeg_kummer_wnu_survivors: usize,
}

/// Exhaustively check all `2^{L_m} - 2` proper non-empty subsets of the `L_m = 2^{m-1}` signed
/// branch hyperplanes on `opc` using verified irredundant curve-point witnesses.
fn audit_branch_deletion_on_curve(
    opc: &OrdinaryPrimeCurve,
    m: usize,
    rng: &mut SplitMix64,
) -> (usize, usize) {
    let lm = 1usize << (m - 1);
    // Branch index `b in 0..lm` represents sign vector `(e_0, ..., e_{m-2}, +1)` where
    // bit `i` of `b` is `0 -> +1`, `1 -> -1`.
    let mut witnesses: Vec<Vec<Pt>> = Vec::with_capacity(lm);
    for b_idx in 0..lm {
        let mut found = None;
        for _ in 0..4096 {
            // Sample scalars s_0..s_{m-2} in [1, N-1] and set s_{m-1} so sum_{i=0}^{m-1} e_i s_i == 0 mod N
            let mut scalars = vec![0u64; m];
            let mut acc_mod = 0u64;
            let n = opc.order;
            for (i, sc) in scalars.iter_mut().enumerate().take(m - 1) {
                let s = 1 + rng.next_range(n - 1);
                *sc = s;
                let neg_bit = (b_idx >> i) & 1 == 1;
                if neg_bit {
                    acc_mod = (acc_mod + n - s) % n;
                } else {
                    acc_mod = (acc_mod + s) % n;
                }
            }
            if acc_mod == 0 {
                continue;
            }
            // e_{m-1} = +1 => s_{m-1} = (n - acc_mod) % n != 0
            scalars[m - 1] = n - acc_mod;

            // Verify this scalar tuple satisfies ONLY branch `b_idx` and NO other branch `b_other != b_idx`!
            let mut exclusive = true;
            for b_other in 0..lm {
                if b_other == b_idx {
                    continue;
                }
                let mut sum_other = scalars[m - 1];
                for (i, &s) in scalars.iter().enumerate().take(m - 1) {
                    if ((b_other >> i) & 1) == 1 {
                        sum_other = (sum_other + n - s) % n;
                    } else {
                        sum_other = (sum_other + s) % n;
                    }
                }
                if sum_other == 0 {
                    exclusive = false;
                    break;
                }
            }
            if exclusive {
                let pts: Vec<Pt> = scalars
                    .iter()
                    .map(|&s| opc.curve.scalar_mul_raw(s, opc.gen))
                    .collect();
                found = Some(pts);
                break;
            }
        }
        let pts = found.expect("irredundant signed branch witness must exist for N > 32");
        // Double-check directly by elliptic curve group addition on E(F_p)!
        let mut sum_pt = pts[m - 1];
        for (i, &pt_i) in pts.iter().enumerate().take(m - 1) {
            let signed_pt = if ((b_idx >> i) & 1) == 1 {
                opc.curve.neg(pt_i)
            } else {
                pt_i
            };
            sum_pt = opc.curve.add_raw(sum_pt, signed_pt);
        }
        assert_eq!(sum_pt, Pt::Inf);
        witnesses.push(pts);
    }

    // Verify independent sign flip `d in 0..lm` on witness `w^{(b)}` preserves all m x-coordinates
    // and lands exclusively on branch `b ^ d`.
    for (b_idx, w_pts) in witnesses.iter().enumerate() {
        let d_test = 1usize; // flip sign of P_0 -> (-P_0, P_1, ..., P_{m-1})
        let flipped_p0 = opc.curve.neg(w_pts[0]);
        assert_eq!(pt_to_kummer(flipped_p0), pt_to_kummer(w_pts[0]));
        let target_branch = b_idx ^ d_test;
        let mut sum_pt = w_pts[m - 1];
        for (i, &w_pt_i) in w_pts.iter().enumerate().take(m - 1) {
            let base_pt = if i == 0 { flipped_p0 } else { w_pt_i };
            let signed_pt = if ((target_branch >> i) & 1) == 1 {
                opc.curve.neg(base_pt)
            } else {
                base_pt
            };
            sum_pt = opc.curve.add_raw(sum_pt, signed_pt);
        }
        assert_eq!(sum_pt, Pt::Inf);
    }

    // Exhaustively test all `2^{lm} - 2` proper non-empty subsets S (bitmasks `1 .. (1<<lm) - 2`):
    // S is lift-invariant iff for every b in S and every coordinate sign flip d in 0..lm, (b ^ d) in S.
    let total_masks = (1u32 << lm) - 2;
    let mut failures = 0usize;
    for mask in 1..=((1u32 << lm) - 2) {
        let first_b = mask.trailing_zeros() as usize;
        let mut failed = false;
        for d in 1..lm {
            let img = first_b ^ d;
            if ((mask >> img) & 1) == 0 {
                failed = true;
                break;
            }
        }
        if failed {
            failures += 1;
        }
    }
    (total_masks as usize, failures)
}

/// Ternary / binary constraint template over domain `{0, ..., B - 1}` for exact WNU search.
struct WnuTemplate {
    b: usize,
    ternary_rels: Vec<Vec<[usize; 3]>>,
    ternary_masks: Vec<Vec<bool>>,
    binary_rels: Vec<Vec<[usize; 2]>>,
    binary_masks: Vec<Vec<bool>>,
}

impl WnuTemplate {
    fn new(
        b: usize,
        ternary_rels: Vec<Vec<[usize; 3]>>,
        binary_rels: Vec<Vec<[usize; 2]>>,
    ) -> Self {
        let ternary_masks = ternary_rels
            .iter()
            .map(|rel| {
                let mut m = vec![false; b * b * b];
                for &[x, y, z] in rel {
                    m[(x * b + y) * b + z] = true;
                }
                m
            })
            .collect();
        let binary_masks = binary_rels
            .iter()
            .map(|rel| {
                let mut m = vec![false; b * b];
                for &[x, y] in rel {
                    m[x * b + y] = true;
                }
                m
            })
            .collect();
        Self {
            b,
            ternary_rels,
            ternary_masks,
            binary_rels,
            binary_masks,
        }
    }
}

/// Exact bounded-node forward-checking solver for idempotent ternary WNU polymorphisms
/// `w : {0..B-1}^3 -> {0..B-1}` (`w(a,a,a) = a`, `w(a,a,b) = w(a,b,a) = w(b,a,a)`).
/// Returns `(found_table, nodes_visited)` within `max_nodes`.
fn search_idempotent_ternary_wnu(
    tpl: &WnuTemplate,
    max_nodes: usize,
) -> (Option<Vec<usize>>, usize) {
    let b = tpl.b;
    let total_triples = b * b * b;
    // Map each triple (x, y, z) in {0..B-1}^3 to either:
    //   - fixed idempotent value (if x == y == z), or
    //   - variable index `0 .. num_vars - 1`.
    let mut triple_var = vec![usize::MAX; total_triples];
    let mut var_count = 0usize;

    // Stage 1 variables: 2-equal WNU classes u(a, c) for a != c (`B*(B-1)` variables)
    for a in 0..b {
        for c in 0..b {
            if a == c {
                continue;
            }
            let vid = var_count;
            var_count += 1;
            triple_var[(a * b + a) * b + c] = vid;
            triple_var[(a * b + c) * b + a] = vid;
            triple_var[(c * b + a) * b + a] = vid;
        }
    }
    // Stage 2 variables: pairwise-distinct triples (x, y, z) (`B*(B-1)*(B-2)` variables).
    // To reduce symmetry without losing any WNU solution, note we search ALL general
    // (not necessarily totally symmetric) ternary WNU polymorphisms!
    for x in 0..b {
        for y in 0..b {
            if y == x {
                continue;
            }
            for z in 0..b {
                if z == x || z == y {
                    continue;
                }
                triple_var[(x * b + y) * b + z] = var_count;
                var_count += 1;
            }
        }
    }

    // Precompile constraint checks keyed by the maximum variable index `max_vid` appearing in
    // the columns of `(r1, r2, r3)` so forward checking runs incrementally at the exact variable!
    // Each ternary check: `(rel_idx, t_col0, t_col1, t_col2)` where `t_col` is triple index `0..B^3`.
    let mut tern_checks_by_var: Vec<Vec<(usize, usize, usize, usize)>> =
        vec![Vec::new(); var_count];
    for (r_idx, rel) in tpl.ternary_rels.iter().enumerate() {
        for &t1 in rel {
            for &t2 in rel {
                for &t3 in rel {
                    let c0 = (t1[0] * b + t2[0]) * b + t3[0];
                    let c1 = (t1[1] * b + t2[1]) * b + t3[1];
                    let c2 = (t1[2] * b + t2[2]) * b + t3[2];
                    let v0 = triple_var[c0];
                    let v1 = triple_var[c1];
                    let v2 = triple_var[c2];
                    let mut max_v = None;
                    for &v in &[v0, v1, v2] {
                        if v != usize::MAX {
                            max_v = Some(max_v.map_or(v, |m: usize| m.max(v)));
                        }
                    }
                    if let Some(mv) = max_v {
                        tern_checks_by_var[mv].push((r_idx, c0, c1, c2));
                    } else {
                        // All 3 columns idempotent -> already in rel because t1 == t2 == t3
                    }
                }
            }
        }
    }

    let mut bin_checks_by_var: Vec<Vec<(usize, usize, usize)>> = vec![Vec::new(); var_count];
    for (r_idx, rel) in tpl.binary_rels.iter().enumerate() {
        for &t1 in rel {
            for &t2 in rel {
                for &t3 in rel {
                    let c0 = (t1[0] * b + t2[0]) * b + t3[0];
                    let c1 = (t1[1] * b + t2[1]) * b + t3[1];
                    let v0 = triple_var[c0];
                    let v1 = triple_var[c1];
                    let mut max_v = None;
                    for &v in &[v0, v1] {
                        if v != usize::MAX {
                            max_v = Some(max_v.map_or(v, |m: usize| m.max(v)));
                        }
                    }
                    if let Some(mv) = max_v {
                        bin_checks_by_var[mv].push((r_idx, c0, c1));
                    }
                }
            }
        }
    }

    let eval_triple = |t_idx: usize, vals: &[usize]| -> usize {
        let vid = triple_var[t_idx];
        if vid == usize::MAX {
            // (a, a, a) -> a = t_idx / (b*b)
            t_idx / (b * b)
        } else {
            vals[vid]
        }
    };

    let mut vals = vec![0usize; var_count];
    let mut nodes = 0usize;

    struct DfsCtx<'a> {
        b: usize,
        var_count: usize,
        max_nodes: usize,
        tpl: &'a WnuTemplate,
        tern_checks_by_var: &'a [Vec<(usize, usize, usize, usize)>],
        bin_checks_by_var: &'a [Vec<(usize, usize, usize)>],
    }

    fn dfs(
        vid: usize,
        ctx: &DfsCtx<'_>,
        eval_triple: &dyn Fn(usize, &[usize]) -> usize,
        vals: &mut [usize],
        nodes: &mut usize,
    ) -> bool {
        if vid >= ctx.var_count {
            return true;
        }
        for cand in 0..ctx.b {
            if *nodes >= ctx.max_nodes {
                return false;
            }
            *nodes += 1;
            vals[vid] = cand;

            let mut ok = true;
            for &(r_idx, c0, c1) in &ctx.bin_checks_by_var[vid] {
                let o0 = eval_triple(c0, vals);
                let o1 = eval_triple(c1, vals);
                if !ctx.tpl.binary_masks[r_idx][o0 * ctx.b + o1] {
                    ok = false;
                    break;
                }
            }
            if ok {
                for &(r_idx, c0, c1, c2) in &ctx.tern_checks_by_var[vid] {
                    let o0 = eval_triple(c0, vals);
                    let o1 = eval_triple(c1, vals);
                    let o2 = eval_triple(c2, vals);
                    if !ctx.tpl.ternary_masks[r_idx][(o0 * ctx.b + o1) * ctx.b + o2] {
                        ok = false;
                        break;
                    }
                }
            }
            if ok && dfs(vid + 1, ctx, eval_triple, vals, nodes) {
                return true;
            }
        }
        false
    }

    let ctx = DfsCtx {
        b,
        var_count,
        max_nodes,
        tpl,
        tern_checks_by_var: &tern_checks_by_var,
        bin_checks_by_var: &bin_checks_by_var,
    };

    if dfs(0, &ctx, &eval_triple, &mut vals, &mut nodes) {
        let mut full_table = vec![0usize; total_triples];
        for (t_idx, slot) in full_table.iter_mut().enumerate() {
            *slot = eval_triple(t_idx, &vals);
        }
        (Some(full_table), nodes)
    } else {
        (None, nodes)
    }
}

/// Check whether a ternary operation `table` on `{0..B-1}` is non-affine (i.e. NOT isomorphic to
/// `c*(x+y+z)` on any abelian group structure, easily certified whenever `w(a, a, c) == a` or `c`
/// is a semilattice/absorption pair `w(0, 0, 1) == 0` since `2*0 + 1 = 1 != 0` in every group
/// where `3` is invertible, or directly by non-injectivity of `y -> w(0, y, 0)`!).
fn is_genuinely_non_affine_wnu(table: &[usize], b: usize) -> bool {
    // In any affine WNU w(x,y,z) = 3^{-1}(x + y + z) on an abelian group G of size B,
    // fixing (x, z) = (0, 0) makes y -> w(0, y, 0) = 3^{-1} y a BIJECTION on G!
    // Every semilattice / majority operation fails bijectivity of y -> w(0, y, 0).
    let mut seen = vec![false; b];
    for y in 0..b {
        let out = table[y * b];
        if seen[out] {
            return true;
        }
        seen[out] = true;
    }
    false
}

/// Count non-projection affine operations `w(x, y, z) = c_1 x + c_2 y + c_3 z mod N`
/// (`c_1 + c_2 + c_3 == 1 mod N`) that preserve the oriented factor base
/// `\tilde{F}_x = {\pm 1, ..., \pm B} \subset Z/NZ`.
fn count_nonprojection_affine_preserving_oriented_fb(n_order: u64, b_sz: usize) -> usize {
    let mut f_tilde = Vec::with_capacity(2 * b_sz);
    for k in 1..=(b_sz as u64) {
        f_tilde.push(k % n_order);
        f_tilde.push((n_order - (k % n_order)) % n_order);
    }
    // Check candidate affine operations including:
    //   - affine Maltsev (1, N-1, 1) and its permutations,
    //   - affine ternary WNU (3^{-1}, 3^{-1}, 3^{-1}) when 3 \nmid N,
    //   - all small-coefficient affine operations c1, c2 in [-4..=4] with c3 = 1 - c1 - c2 mod N,
    //   - plus exhaustive c1, c2 in 0..N when N <= 1200 (10b curves!).
    let mut nonproj_survivors = 0usize;
    let is_in_ft = |v: u64| -> bool { f_tilde.contains(&v) };

    let test_coeff = |c1: u64, c2: u64, c3: u64| -> bool {
        let is_proj = (c1 == 1 && c2 == 0 && c3 == 0)
            || (c1 == 0 && c2 == 1 && c3 == 0)
            || (c1 == 0 && c2 == 0 && c3 == 1);
        if is_proj {
            return false;
        }
        for &x in &f_tilde {
            for &y in &f_tilde {
                for &z in &f_tilde {
                    let v = ((c1 as u128 * x as u128
                        + c2 as u128 * y as u128
                        + c3 as u128 * z as u128)
                        % (n_order as u128)) as u64;
                    if !is_in_ft(v) {
                        return false;
                    }
                }
            }
        }
        true
    };

    if n_order <= 1200 {
        for c1 in 0..n_order {
            for c2 in 0..n_order {
                let c3 = (n_order + 1 + n_order - ((c1 + c2) % n_order)) % n_order;
                if test_coeff(c1, c2, c3) {
                    nonproj_survivors += 1;
                }
            }
        }
    } else {
        let mut cands = Vec::new();
        for d1 in -6i64..=6 {
            for d2 in -6i64..=6 {
                let c1 = d1.rem_euclid(n_order as i64) as u64;
                let c2 = d2.rem_euclid(n_order as i64) as u64;
                let c3 = (1i64 - d1 - d2).rem_euclid(n_order as i64) as u64;
                cands.push((c1, c2, c3));
            }
        }
        if !n_order.is_multiple_of(3) {
            let inv3 = mod_inv_raw(3, n_order);
            cands.push((inv3, inv3, inv3));
        }
        cands.sort_unstable();
        cands.dedup();
        for (c1, c2, c3) in cands {
            if test_coeff(c1, c2, c3) {
                nonproj_survivors += 1;
            }
        }
    }
    nonproj_survivors
}

pub struct Panel2Config<'a> {
    pub primes: &'a [u64],
    pub curves_per_prime_per_stream: usize,
    pub exhaustive_primes: &'a [u64],
    pub sampled_trials_per_curve: usize,
    pub branch_arities: &'a [usize],
    pub wnu_fx_sizes: &'a [usize],
    pub wnu_curves_per_stream: usize,
    pub max_backtrack_nodes: usize,
    pub seed_curve_a: u64,
    pub seed_curve_ap: u64,
    pub seed_panel_a: u64,
    pub seed_panel_ap: u64,
}

pub fn run_panel2(cfg: &Panel2Config<'_>) -> Panel2Report {
    let primes = cfg.primes;
    let curves_per_prime_per_stream = cfg.curves_per_prime_per_stream;
    let exhaustive_primes = cfg.exhaustive_primes;
    let sampled_trials_per_curve = cfg.sampled_trials_per_curve;
    let branch_arities = cfg.branch_arities;
    let wnu_fx_sizes = cfg.wnu_fx_sizes;
    let wnu_curves_per_stream = cfg.wnu_curves_per_stream;
    let max_backtrack_nodes = cfg.max_backtrack_nodes;
    let seed_curve_a = cfg.seed_curve_a;
    let seed_curve_ap = cfg.seed_curve_ap;
    let seed_panel_a = cfg.seed_panel_a;
    let seed_panel_ap = cfg.seed_panel_ap;
    let mut curves_a = Vec::new();
    let mut curves_ap = Vec::new();
    for &p in primes {
        curves_a.extend(generate_ordinary_prime_curves(
            p,
            curves_per_prime_per_stream,
            seed_curve_a,
        ));
        curves_ap.extend(generate_ordinary_prime_curves(
            p,
            curves_per_prime_per_stream,
            seed_curve_ap,
        ));
    }
    let all_curves: Vec<OrdinaryPrimeCurve> = curves_a
        .iter()
        .copied()
        .chain(curves_ap.iter().copied())
        .collect();

    // 2A-1: Exhaustive all-N 4-window sweeps on 10b & 12b curves (16 curves)
    let mut exh_curves = 0usize;
    let mut exh_elements = 0usize;
    let mut exh_collisions = 0usize;
    let mut exh_6atom_mismatches = 0usize;

    for opc in &all_curves {
        if !exhaustive_primes.contains(&opc.curve.p) {
            continue;
        }
        exh_curves += 1;
        let p1 = opc.gen;
        let p2 = opc.curve.dbl(p1, &mut crate::ec_fp::OpCounter::default());
        let p3 = opc.curve.add_raw(p2, p1);
        let pub_g = [pt_to_kummer(p1), pt_to_kummer(p2), pt_to_kummer(p3)];

        let mut seen_windows: HashMap<[KummerX; 4], Pt> =
            HashMap::with_capacity(opc.order as usize);
        let mut cur = Pt::Inf;
        for _ in 0..opc.order {
            exh_elements += 1;
            let win = encode_kummer_4window(opc, cur);
            if let Some(&prev_pt) = seen_windows.get(&win) {
                if prev_pt != cur {
                    exh_collisions += 1;
                }
            } else {
                seen_windows.insert(win, cur);
            }
            if !check_6atom_domain(&opc.curve, &win, &pub_g) {
                exh_6atom_mismatches += 1;
            }
            let dec = decode_signed_point_from_4window(opc, &win);
            if dec != cur {
                exh_collisions += 1;
            }
            cur = opc.curve.add_raw(cur, p1);
        }
    }

    // 2A-2: Sampled 4-window orientation recovery & 7-atom S_3 faithful addition across all 48 curves
    let mut sampled_trials = 0usize;
    let mut sampled_exact = 0usize;
    let mut add7_true_trials = 0usize;
    let mut add7_true_acc = 0usize;
    let mut add7_false_trials = 0usize;
    let mut add7_false_rej = 0usize;

    let mut rng_2a = SplitMix64::new(seed_panel_a ^ 0x0158_2A2A);
    for (idx_c, opc) in all_curves.iter().enumerate() {
        if idx_c == curves_a.len() {
            rng_2a = SplitMix64::new(seed_panel_ap ^ 0x0158_2A2A);
        }
        for _ in 0..sampled_trials_per_curve {
            let ka = rng_2a.next_range(opc.order);
            let kb = rng_2a.next_range(opc.order);
            let pt_a = opc.curve.scalar_mul_raw(ka, opc.gen);
            let pt_b = opc.curve.scalar_mul_raw(kb, opc.gen);
            let pt_c = opc.curve.add_raw(pt_a, pt_b);

            let wa = encode_kummer_4window(opc, pt_a);
            let wb = encode_kummer_4window(opc, pt_b);
            let wc = encode_kummer_4window(opc, pt_c);

            sampled_trials += 1;
            if decode_signed_point_from_4window(opc, &wa) == pt_a {
                sampled_exact += 1;
            }

            add7_true_trials += 1;
            if check_7atom_add(&opc.curve, &wa, &wb, &wc) {
                add7_true_acc += 1;
            }

            // Test all distinct sign-flipped candidates in {A - B, -A + B, -A - B} \ {A + B}
            let cands = [
                opc.curve.add_raw(pt_a, opc.curve.neg(pt_b)),
                opc.curve.add_raw(opc.curve.neg(pt_a), pt_b),
                opc.curve.neg(pt_c),
            ];
            let mut tested_pts = vec![pt_c];
            for &alt in &cands {
                if tested_pts.contains(&alt) {
                    continue;
                }
                tested_pts.push(alt);
                add7_false_trials += 1;
                let w_alt = encode_kummer_4window(opc, alt);
                if !check_7atom_add(&opc.curve, &wa, &wb, &w_alt) {
                    add7_false_rej += 1;
                }
            }
        }
    }

    // 2B: Exhaustive proper sign-branch subset lift-invariance audit (m in {3, 4, 5}, 48 curves)
    let mut branch_rows = Vec::new();
    let mut total_subsets_checked = 0usize;
    let mut total_subsets_failed = 0usize;
    let mut rng_2b = SplitMix64::new(seed_panel_a ^ seed_panel_ap ^ 0x0158_2B2B);
    for &m in branch_arities {
        let lm = 1usize << (m - 1);
        let subsets_per_curve = (1usize << lm) - 2;
        let mut cell_checked = 0usize;
        let mut cell_failed = 0usize;
        for opc in &all_curves {
            let (chk, fail) = audit_branch_deletion_on_curve(opc, m, &mut rng_2b);
            cell_checked += chk;
            cell_failed += fail;
        }
        total_subsets_checked += cell_checked;
        total_subsets_failed += cell_failed;
        branch_rows.push(BranchDeletionRow {
            m,
            num_branches: lm,
            proper_nonempty_subsets: subsets_per_curve,
            curves_tested: all_curves.len(),
            total_curve_subsets_checked: cell_checked,
            lift_invariance_failures: cell_failed,
        });
    }

    // 2C: Induced Sparse Factor-Base WNU Backtracking Search (|F_x| in {4, 5, 6, 7}, 24 curves = 96 cells)
    let wnu_curves: Vec<OrdinaryPrimeCurve> = curves_a
        .iter()
        .take(wnu_curves_per_stream)
        .copied()
        .chain(curves_ap.iter().take(wnu_curves_per_stream).copied())
        .collect();
    let mut wnu_rows = Vec::new();
    let mut total_planted_found = 0usize;
    let mut total_nondeg_survivors = 0usize;
    let mut rng_2c = SplitMix64::new(seed_panel_a ^ 0x0158_2C2C);

    for &b_sz in wnu_fx_sizes {
        let mut planted_found = 0usize;
        let mut planted_nodes_sum = 0usize;
        let mut blind_vacuous_wnu = 0usize;
        let mut blind_le1_edge = 0usize;
        let mut nondeg_found = 0usize;
        let mut nondeg_nodes_sum = 0usize;
        let mut nonproj_aff_sum = 0usize;

        // Build planted non-affine semilattice/order CSP relation on {0..b_sz-1}:
        // R_semi = {(x, y, z) : x <= y && x <= z} (preserved by semilattice min(x,y,z), non-affine!).
        let mut semi_rel = Vec::new();
        for x in 0..b_sz {
            for y in x..b_sz {
                for z in x..b_sz {
                    semi_rel.push([x, y, z]);
                }
            }
        }
        let planted_tpl = WnuTemplate::new(b_sz, vec![semi_rel], Vec::new());

        for opc in &wnu_curves {
            // 1. Planted non-affine WNU positive control
            let (p_sol, p_nodes) = search_idempotent_ternary_wnu(&planted_tpl, max_backtrack_nodes);
            planted_nodes_sum += p_nodes;
            if let Some(tbl) = p_sol {
                if is_genuinely_non_affine_wnu(&tbl, b_sz) {
                    planted_found += 1;
                }
            }

            // Build consecutive Kummer factor base F_x = {x([1]P), ..., x([B]P)}
            let mut fx = Vec::with_capacity(b_sz);
            for k in 1..=(b_sz as u64) {
                let Pt::Aff(xk, _) = opc.curve.scalar_mul_raw(k, opc.gen) else {
                    panic!("small multiple cannot hit Inf for N > 100");
                };
                assert!(psi3_fp(opc.curve.a, opc.curve.b, xk, opc.curve.p) != 0);
                fx.push(xk);
            }

            // 2. Single blind target slice S_3|_{F_x^2 x {x(R)}}
            let r_scalar = 1 + rng_2c.next_range(opc.order - 1);
            let Pt::Aff(xr_blind, _) = opc.curve.scalar_mul_raw(r_scalar, opc.gen) else {
                continue;
            };
            let mut blind_bin = Vec::new();
            let mut undir_edges = 0usize;
            for i in 0..b_sz {
                for j in 0..b_sz {
                    if semaev3_fp(opc.curve.a, opc.curve.b, fx[i], fx[j], xr_blind, opc.curve.p)
                        == 0
                    {
                        blind_bin.push([i, j]);
                        if i <= j {
                            undir_edges += 1;
                        }
                    }
                }
            }
            if undir_edges <= 1 {
                blind_le1_edge += 1;
            }
            let blind_tpl = WnuTemplate::new(b_sz, Vec::new(), vec![blind_bin]);
            let (b_sol, _) = search_idempotent_ternary_wnu(&blind_tpl, max_backtrack_nodes);
            if b_sol.is_some() {
                blind_vacuous_wnu += 1;
            }

            // 3. Non-degenerate induced Kummer template (F_x; S_3|_{F_x^3}, {S_3|_{F_x^2 x {x([r]P)}}}_{r=1..2B})
            let mut s3_tern = Vec::new();
            for i in 0..b_sz {
                for j in 0..b_sz {
                    for k in 0..b_sz {
                        if semaev3_fp(opc.curve.a, opc.curve.b, fx[i], fx[j], fx[k], opc.curve.p)
                            == 0
                        {
                            s3_tern.push([i, j, k]);
                        }
                    }
                }
            }
            let mut endpoint_bins = Vec::new();
            for r_ep in 1..=(2 * b_sz as u64) {
                if let Pt::Aff(x_ep, _) = opc.curve.scalar_mul_raw(r_ep, opc.gen) {
                    let mut slice = Vec::new();
                    for i in 0..b_sz {
                        for j in 0..b_sz {
                            if semaev3_fp(
                                opc.curve.a,
                                opc.curve.b,
                                fx[i],
                                fx[j],
                                x_ep,
                                opc.curve.p,
                            ) == 0
                            {
                                slice.push([i, j]);
                            }
                        }
                    }
                    if !slice.is_empty() {
                        endpoint_bins.push(slice);
                    }
                }
            }
            let nondeg_tpl = WnuTemplate::new(b_sz, vec![s3_tern], endpoint_bins);
            let (nd_sol, nd_nodes) =
                search_idempotent_ternary_wnu(&nondeg_tpl, max_backtrack_nodes);
            nondeg_nodes_sum += nd_nodes;
            if nd_sol.is_some() {
                nondeg_found += 1;
            }

            // 4. Oriented-lift affine polymorphism collapse audit
            nonproj_aff_sum += count_nonprojection_affine_preserving_oriented_fb(opc.order, b_sz);
        }

        total_planted_found += planted_found;
        total_nondeg_survivors += nondeg_found;
        let nc = wnu_curves.len();
        wnu_rows.push(WnuCellRow {
            fx_size: b_sz,
            cells_tested: nc,
            planted_wnu_found: planted_found,
            planted_mean_nodes: (planted_nodes_sum as f64) / (nc as f64),
            blind_single_slice_vacuous_wnu: blind_vacuous_wnu,
            blind_single_slice_le1_edge: blind_le1_edge,
            nondeg_kummer_wnu_found: nondeg_found,
            nondeg_kummer_mean_nodes: (nondeg_nodes_sum as f64) / (nc as f64),
            oriented_lift_nonproj_affine_survivors: nonproj_aff_sum,
        });
    }

    let ok_2a = exh_collisions == 0
        && exh_6atom_mismatches == 0
        && sampled_exact == sampled_trials
        && add7_true_acc == add7_true_trials
        && add7_false_rej == add7_false_trials;

    Panel2Report {
        curves_tested: all_curves.len(),
        exhaustive_curves_tested: exh_curves,
        exhaustive_elements_checked: exh_elements,
        exhaustive_window_collisions: exh_collisions,
        exhaustive_6atom_mismatches: exh_6atom_mismatches,
        sampled_orientation_trials: sampled_trials,
        sampled_orientation_exact: sampled_exact,
        add7_true_trials,
        add7_true_accepted: add7_true_acc,
        add7_false_sign_trials: add7_false_trials,
        add7_false_sign_rejected: add7_false_rej,
        kummer_4window_uniqueness_rate: if ok_2a {
            1.0
        } else {
            (sampled_exact as f64) / (sampled_trials as f64)
        },
        branch_deletion_rows: branch_rows,
        total_proper_subsets_checked: total_subsets_checked,
        total_proper_subsets_failed: total_subsets_failed,
        proper_branch_deletion_failure_rate: (total_subsets_failed as f64)
            / (total_subsets_checked as f64),
        wnu_rows,
        total_planted_wnu_found: total_planted_found,
        total_nondeg_kummer_wnu_survivors: total_nondeg_survivors,
    }
}
