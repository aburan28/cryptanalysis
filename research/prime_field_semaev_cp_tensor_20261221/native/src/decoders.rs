//! Exact arity m in {2, 3, 4} prime-field factor-base decomposition decoders:
//! 1. `direct_semaev`: direct S_3 / S_4 tuple evaluation (`O(B^m)`),
//! 2. `subproduct_semaev`: batch-shifted Bostan-Lecerf-Schost Karatsuba subproduct-tree
//!    multipoint evaluation (`O(B^{m-1} log^2 B)`),
//! 3. `esym_quotient_horner`: elementary-symmetric `(e_1, e_2, e_3)` specialization +
//!    quotient-ring Horner reduction `P_{V_{>j}} mod g_{i,j}` + GCD root extraction,
//! 4. `pair_table_mitm`: non-IC generic pair-table MITM reference (`O(B)` at m=3, `O(B^2)` at m=4),
//!
//! plus exhaustive signed-tuple ground truth.

use std::collections::BTreeMap;

use crate::ec::{Curve, Point};
use crate::fp::{CounterField, Ops};
use crate::semaev::{
    EsymBasis35, UniversalEsymS4, bezout_res2_counted, eval_s3_counted, s3_quad_coeffs_counted,
};

/// Canonical signed distinct-abscissa relation `((i_1, s_1), ..., (i_m, s_m))`
/// with `0 <= i_1 < ... < i_m < B` and `s_t in {-1, +1}`.
pub type SignedRel = Vec<(usize, i8)>;

#[derive(Clone, Debug)]
pub struct DecodeOutcome {
    pub relations: Vec<SignedRel>,
    pub online_ops: Ops,
    pub setup_ops: Ops,
}

impl DecodeOutcome {
    pub fn online_field_ops(&self) -> u64 {
        self.online_ops.charged_field_ops()
    }

    pub fn amortized_field_ops(&self, b_size: usize) -> f64 {
        self.online_field_ops() as f64 + (self.setup_ops.charged_field_ops() as f64) / (b_size as f64)
    }
}

fn signed_point(curve: &Curve, pt: (u64, u64), sign: i8) -> Point {
    if sign >= 0 {
        Point::Affine(pt.0, pt.1)
    } else {
        Point::Affine(pt.0, (curve.p - pt.1) % curve.p)
    }
}

fn signed_point_counted(cf: &mut CounterField, pt: (u64, u64), sign: i8) -> Point {
    if sign >= 0 {
        Point::Affine(pt.0, pt.1)
    } else {
        Point::Affine(pt.0, cf.neg(pt.1))
    }
}

/// Exhaustive ground-truth enumeration of all `2^m * C(B, m)` signed distinct-abscissa tuples.
pub fn solve_ground_truth(
    curve: &Curve,
    base: &[(u64, u64)],
    target: (u64, u64),
    arity: usize,
) -> Vec<SignedRel> {
    let b = base.len();
    let want = Point::Affine(target.0, target.1);
    let mut out = Vec::new();
    match arity {
        2 => {
            for (i, &bi) in base.iter().enumerate() {
                for s1 in [-1i8, 1] {
                    let p1 = signed_point(curve, bi, s1);
                    for (j, &bj) in base.iter().enumerate().skip(i + 1) {
                        for s2 in [-1i8, 1] {
                            let sum = curve.add_uncharged(p1, signed_point(curve, bj, s2));
                            if sum == want {
                                out.push(vec![(i, s1), (j, s2)]);
                            }
                        }
                    }
                }
            }
        }
        3 => {
            for (i, &bi) in base.iter().enumerate() {
                for s1 in [-1i8, 1] {
                    let p1 = signed_point(curve, bi, s1);
                    for (j, &bj) in base.iter().enumerate().skip(i + 1) {
                        for s2 in [-1i8, 1] {
                            let p12 = curve.add_uncharged(p1, signed_point(curve, bj, s2));
                            for (k, &bk) in base.iter().enumerate().skip(j + 1) {
                                for s3 in [-1i8, 1] {
                                    let sum = curve.add_uncharged(p12, signed_point(curve, bk, s3));
                                    if sum == want {
                                        out.push(vec![(i, s1), (j, s2), (k, s3)]);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        4 => {
            // Precompute all 4*C(B,2) exact affine pair sums `s1*P_i + s2*P_j` and
            // `want - (s3*P_k + s4*P_l)`, then scan all 16*C(B,4) ordered index quadruples
            // `0 <= i < j < k < l < B` by exact group identity `(s1 P_i + s2 P_j) == want - (s3 P_k + s4 P_l)`.
            let mut pair_sum = vec![vec![[[Point::Infinity; 2]; 2]; b]; b];
            let mut rhs_diff = vec![vec![[[Point::Infinity; 2]; 2]; b]; b];
            for u in 0..b {
                for su_idx in 0..2 {
                    let su = if su_idx == 0 { -1i8 } else { 1i8 };
                    let pu = signed_point(curve, base[u], su);
                    for v in (u + 1)..b {
                        for sv_idx in 0..2 {
                            let sv = if sv_idx == 0 { -1i8 } else { 1i8 };
                            let pv = signed_point(curve, base[v], sv);
                            let puv = curve.add_uncharged(pu, pv);
                            pair_sum[u][v][su_idx][sv_idx] = puv;
                            rhs_diff[u][v][su_idx][sv_idx] =
                                curve.add_uncharged(want, curve.neg_point(puv));
                        }
                    }
                }
            }
            for (i, ps_i) in pair_sum.iter().enumerate() {
                for (j, ps_ij) in ps_i.iter().enumerate().skip(i + 1) {
                    for (k, rd_k) in rhs_diff.iter().enumerate().skip(j + 1) {
                        for (l, rd_kl) in rd_k.iter().enumerate().skip(k + 1) {
                            for (s1_idx, ps_ij_s1) in ps_ij.iter().enumerate() {
                                let s1 = if s1_idx == 0 { -1i8 } else { 1i8 };
                                for (s2_idx, &lhs) in ps_ij_s1.iter().enumerate() {
                                    let s2 = if s2_idx == 0 { -1i8 } else { 1i8 };
                                    for (s3_idx, rd_kl_s3) in rd_kl.iter().enumerate() {
                                        let s3 = if s3_idx == 0 { -1i8 } else { 1i8 };
                                        for (s4_idx, &rhs) in rd_kl_s3.iter().enumerate() {
                                            if lhs == rhs {
                                                let s4 = if s4_idx == 0 { -1i8 } else { 1i8 };
                                                out.push(vec![
                                                    (i, s1),
                                                    (j, s2),
                                                    (k, s3),
                                                    (l, s4),
                                                ]);
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        _ => panic!("unsupported arity {}", arity),
    }
    out.sort();
    out
}

#[allow(clippy::too_many_arguments)]
fn verify_and_push_pair(
    curve: &Curve,
    cf: &mut CounterField,
    base: &[(u64, u64)],
    want: Point,
    i: usize,
    j: usize,
    suffix: &[(usize, i8)],
    out: &mut Vec<SignedRel>,
) {
    for s1 in [-1i8, 1] {
        let p1 = signed_point_counted(cf, base[i], s1);
        for s2 in [-1i8, 1] {
            let p2 = signed_point_counted(cf, base[j], s2);
            if curve.add_counted(cf, p1, p2) == want {
                let mut rel = vec![(i, s1), (j, s2)];
                rel.extend_from_slice(suffix);
                out.push(rel);
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn verify_and_push_triple(
    curve: &Curve,
    cf: &mut CounterField,
    base: &[(u64, u64)],
    want: Point,
    i: usize,
    j: usize,
    k: usize,
    suffix: &[(usize, i8)],
    out: &mut Vec<SignedRel>,
) {
    for s1 in [-1i8, 1] {
        let p1 = signed_point_counted(cf, base[i], s1);
        for s2 in [-1i8, 1] {
            let p2 = signed_point_counted(cf, base[j], s2);
            let p12 = curve.add_counted(cf, p1, p2);
            for s3 in [-1i8, 1] {
                let p3 = signed_point_counted(cf, base[k], s3);
                if curve.add_counted(cf, p12, p3) == want {
                    let mut rel = vec![(i, s1), (j, s2), (k, s3)];
                    rel.extend_from_slice(suffix);
                    out.push(rel);
                }
            }
        }
    }
}

// ============================================================================
// Arm 1: Direct S_3 / S_4 evaluation (`direct_semaev`)
// ============================================================================

pub fn decode_direct_semaev(
    curve: &Curve,
    base: &[(u64, u64)],
    target: (u64, u64),
    arity: usize,
) -> DecodeOutcome {
    let mut cf = CounterField::new(curve.p);
    let b = base.len();
    let mut rels = Vec::new();
    match arity {
        2 => {
            let want = Point::Affine(target.0, target.1);
            for i in 0..b {
                for j in (i + 1)..b {
                    if eval_s3_counted(&mut cf, curve.a, curve.b, base[i].0, base[j].0, target.0)
                        == 0
                    {
                        verify_and_push_pair(curve, &mut cf, base, want, i, j, &[], &mut rels);
                    }
                }
            }
        }
        3 => {
            decode_direct_m3_into(curve, &mut cf, base, b, target, &[], &mut rels);
        }
        4 => {
            // Shift target R -> R - s_4 P_l for l = 3..b-1, s_4 in {-1, +1}, then run direct S_4 on prefix 0..l.
            let mut shift_pts = Vec::with_capacity(2 * (b.saturating_sub(3)));
            let mut shift_meta = Vec::with_capacity(2 * (b.saturating_sub(3)));
            for (l, &pt) in base.iter().enumerate().skip(3) {
                // R - (-1)*P_l = R + P_l (s4 = -1)
                shift_pts.push(pt);
                shift_meta.push((l, -1i8));
                // R - (+1)*P_l = R - P_l (s4 = +1)
                let neg_y = cf.neg(pt.1);
                shift_pts.push((pt.0, neg_y));
                shift_meta.push((l, 1i8));
            }
            let shifted = curve.batch_shifts_counted(&mut cf, target, &shift_pts);
            // Precompute pair z-coefficients A(v_i, v_j) ONCE across all shifts!
            let mut pair_coeffs = Vec::with_capacity(b * (b - 1) / 2);
            for i in 0..b {
                for j in (i + 1)..b {
                    let c =
                        s3_quad_coeffs_counted(&mut cf, curve.a, curve.b, base[i].0, base[j].0);
                    pair_coeffs.push((i, j, c));
                }
            }
            for (s_idx, &sp) in shifted.iter().enumerate() {
                let (l, s4) = shift_meta[s_idx];
                match sp {
                    Point::Affine(x_sub, y_sub) => {
                        let mut k_coeffs = vec![[0u64; 3]; l];
                        for k in 2..l {
                            k_coeffs[k] = s3_quad_coeffs_counted(
                                &mut cf, curve.a, curve.b, base[k].0, x_sub,
                            );
                        }
                        let want = Point::Affine(x_sub, y_sub);
                        for &(i, j, [a0, a1, a2]) in &pair_coeffs {
                            if j + 1 >= l {
                                continue;
                            }
                            for (k, &[b0, b1, b2]) in
                                k_coeffs.iter().enumerate().take(l).skip(j + 1)
                            {
                                if bezout_res2_counted(&mut cf, a0, a1, a2, b0, b1, b2) == 0 {
                                    verify_and_push_triple(
                                        curve,
                                        &mut cf,
                                        base,
                                        want,
                                        i,
                                        j,
                                        k,
                                        &[(l, s4)],
                                        &mut rels,
                                    );
                                }
                            }
                        }
                    }
                    Point::Infinity => {
                        // R = s_4 P_l => remaining triple must satisfy s_1 P_i + s_2 P_j + s_3 P_k = O,
                        // whose exact algebraic condition is S_3(v_i, v_j, v_k) == 0.
                        for &(i, j, [a0, a1, a2]) in &pair_coeffs {
                            if j + 1 >= l {
                                continue;
                            }
                            for (k, &(vk, _)) in base.iter().enumerate().take(l).skip(j + 1) {
                                if cf.poly_eval(&[a0, a1, a2], vk) == 0 {
                                    verify_and_push_triple(
                                        curve,
                                        &mut cf,
                                        base,
                                        Point::Infinity,
                                        i,
                                        j,
                                        k,
                                        &[(l, s4)],
                                        &mut rels,
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
        _ => panic!("unsupported arity {}", arity),
    }
    rels.sort();
    rels.dedup();
    DecodeOutcome {
        relations: rels,
        online_ops: cf.ops,
        setup_ops: Ops::default(),
    }
}

fn decode_direct_m3_into(
    curve: &Curve,
    cf: &mut CounterField,
    base: &[(u64, u64)],
    limit: usize,
    target: (u64, u64),
    suffix: &[(usize, i8)],
    rels: &mut Vec<SignedRel>,
) {
    let want = Point::Affine(target.0, target.1);
    let mut k_coeffs = vec![[0u64; 3]; limit];
    for k in 2..limit {
        k_coeffs[k] = s3_quad_coeffs_counted(cf, curve.a, curve.b, base[k].0, target.0);
    }
    for i in 0..limit {
        for j in (i + 1)..limit {
            if j + 1 >= limit {
                continue;
            }
            let [a0, a1, a2] = s3_quad_coeffs_counted(cf, curve.a, curve.b, base[i].0, base[j].0);
            for (k, &[b0, b1, b2]) in k_coeffs.iter().enumerate().take(limit).skip(j + 1) {
                if bezout_res2_counted(cf, a0, a1, a2, b0, b1, b2) == 0 {
                    verify_and_push_triple(curve, cf, base, want, i, j, k, suffix, rels);
                }
            }
        }
    }
}

// ============================================================================
// Arm 2: Subproduct-Tree Multipoint Evaluation (`subproduct_semaev`)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SubproductPrecomp {
    /// `prefix_polys[k]` = monic `prod_{i=0}^{k-1} (x - v_i)` of degree `k` (`0 <= k <= B`).
    pub prefix_polys: Vec<Vec<u64>>,
    pub abscissa_to_idx: BTreeMap<u64, usize>,
    pub setup_ops: Ops,
}

impl SubproductPrecomp {
    pub fn build(curve: &Curve, base: &[(u64, u64)]) -> Self {
        let mut cf = CounterField::new(curve.p);
        let b = base.len();
        let mut prefix_polys = Vec::with_capacity(b + 1);
        prefix_polys.push(vec![1u64]);
        for &(v, _) in base {
            let neg_v = cf.neg(v);
            let lin = [neg_v, 1u64];
            let next = cf.poly_mul(prefix_polys.last().unwrap(), &lin);
            prefix_polys.push(next);
        }
        let abscissa_to_idx = base.iter().enumerate().map(|(i, &(v, _))| (v, i)).collect();
        Self {
            prefix_polys,
            abscissa_to_idx,
            setup_ops: cf.ops,
        }
    }

    /// Solve `s_1 P_i + s_2 P_j = target` with `0 <= i < j < limit` in `O(limit * log^2 limit)`
    /// field ops via 1 batch-inversion shift + Bostan-Lecerf-Schost Karatsuba multipoint evaluation.
    #[allow(clippy::too_many_arguments)]
    fn solve_m2_prefix(
        &self,
        curve: &Curve,
        cf: &mut CounterField,
        base: &[(u64, u64)],
        limit: usize,
        target: (u64, u64),
        suffix: &[(usize, i8)],
        rels: &mut Vec<SignedRel>,
    ) {
        if limit < 2 {
            return;
        }
        let poly = &self.prefix_polys[limit];
        let (minus_xs, plus_xs) =
            curve.batch_shift_abscissae_both_signs(cf, target, &base[..limit]);
        let want = Point::Affine(target.0, target.1);

        for (sign_s2, xs) in [(1i8, &minus_xs), (-1i8, &plus_xs)] {
            // `xs[j]` is `x(target - sign_s2 * P_j)` for `0 <= j < limit`.
            // Note: we only need `j in 1..limit`; collect non-None points into a dense batch.
            let mut query_pts = Vec::with_capacity(limit - 1);
            let mut query_js = Vec::with_capacity(limit - 1);
            for (j, slot) in xs.iter().enumerate().take(limit).skip(1) {
                if let Some(xval) = *slot {
                    query_pts.push(xval);
                    query_js.push(j);
                }
            }
            if query_pts.is_empty() {
                continue;
            }
            // Pad up to `query_pts.len()` (fast_multipoint_eval handles any deg(poly) vs query_pts.len()).
            let evals = cf.fast_multipoint_eval(poly, &query_pts);
            for (q_idx, &val) in evals.iter().enumerate() {
                if val == 0 {
                    let x_hit = query_pts[q_idx];
                    let j = query_js[q_idx];
                    if let Some(&i) = self.abscissa_to_idx.get(&x_hit) {
                        if i < j {
                            let p2 = signed_point_counted(cf, base[j], sign_s2);
                            for s1 in [-1i8, 1] {
                                let p1 = signed_point_counted(cf, base[i], s1);
                                if curve.add_counted(cf, p1, p2) == want {
                                    let mut rel = vec![(i, s1), (j, sign_s2)];
                                    rel.extend_from_slice(suffix);
                                    rels.push(rel);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    pub fn decode(
        &self,
        curve: &Curve,
        base: &[(u64, u64)],
        target: (u64, u64),
        arity: usize,
    ) -> DecodeOutcome {
        let mut cf = CounterField::new(curve.p);
        let b = base.len();
        let mut rels = Vec::new();
        match arity {
            2 => {
                self.solve_m2_prefix(curve, &mut cf, base, b, target, &[], &mut rels);
            }
            3 => {
                // Batch-shift R -> R - s_3 P_k for k = 2..b-1, s_3 in {-1, +1}, then solve m=2 on prefix 0..k.
                let mut shift_pts = Vec::with_capacity(2 * b.saturating_sub(2));
                let mut shift_meta = Vec::with_capacity(2 * b.saturating_sub(2));
                for (k, &pt) in base.iter().enumerate().skip(2) {
                    shift_pts.push(pt);
                    shift_meta.push((k, -1i8));
                    let neg_y = cf.neg(pt.1);
                    shift_pts.push((pt.0, neg_y));
                    shift_meta.push((k, 1i8));
                }
                let shifted = curve.batch_shifts_counted(&mut cf, target, &shift_pts);
                for (idx, &sp) in shifted.iter().enumerate() {
                    if let Point::Affine(xs, ys) = sp {
                        let (k, s3) = shift_meta[idx];
                        self.solve_m2_prefix(
                            curve,
                            &mut cf,
                            base,
                            k,
                            (xs, ys),
                            &[(k, s3)],
                            &mut rels,
                        );
                    }
                }
            }
            4 => {
                // Outer shift over l = 3..b-1, inner batch-shift over k = 2..l-1, inner m=2 subproduct tree on 0..k.
                let mut outer_pts = Vec::with_capacity(2 * b.saturating_sub(3));
                let mut outer_meta = Vec::with_capacity(2 * b.saturating_sub(3));
                for (l, &pt) in base.iter().enumerate().skip(3) {
                    outer_pts.push(pt);
                    outer_meta.push((l, -1i8));
                    let neg_y = cf.neg(pt.1);
                    outer_pts.push((pt.0, neg_y));
                    outer_meta.push((l, 1i8));
                }
                let outer_shifted = curve.batch_shifts_counted(&mut cf, target, &outer_pts);
                for (oidx, &osp) in outer_shifted.iter().enumerate() {
                    let (l, s4) = outer_meta[oidx];
                    match osp {
                        Point::Affine(xo, yo) => {
                            let mut inner_pts = Vec::with_capacity(2 * l.saturating_sub(2));
                            let mut inner_meta = Vec::with_capacity(2 * l.saturating_sub(2));
                            for (k, &pt) in base.iter().enumerate().take(l).skip(2) {
                                inner_pts.push(pt);
                                inner_meta.push((k, -1i8));
                                let neg_y = cf.neg(pt.1);
                                inner_pts.push((pt.0, neg_y));
                                inner_meta.push((k, 1i8));
                            }
                            let inner_shifted =
                                curve.batch_shifts_counted(&mut cf, (xo, yo), &inner_pts);
                            for (iidx, &isp) in inner_shifted.iter().enumerate() {
                                if let Point::Affine(xi, yi) = isp {
                                    let (k, s3) = inner_meta[iidx];
                                    self.solve_m2_prefix(
                                        curve,
                                        &mut cf,
                                        base,
                                        k,
                                        (xi, yi),
                                        &[(k, s3), (l, s4)],
                                        &mut rels,
                                    );
                                }
                            }
                        }
                        Point::Infinity => {
                            // R = s_4 P_l => s_1 P_i + s_2 P_j = -s_3 P_k for 0 <= i < j < k < l.
                            for (k, &pt) in base.iter().enumerate().take(l).skip(2) {
                                let neg_y = cf.neg(pt.1);
                                self.solve_m2_prefix(
                                    curve,
                                    &mut cf,
                                    base,
                                    k,
                                    pt,
                                    &[(k, -1i8), (l, s4)],
                                    &mut rels,
                                );
                                self.solve_m2_prefix(
                                    curve,
                                    &mut cf,
                                    base,
                                    k,
                                    (pt.0, neg_y),
                                    &[(k, 1i8), (l, s4)],
                                    &mut rels,
                                );
                            }
                        }
                    }
                }
            }
            _ => panic!("unsupported arity {}", arity),
        }
        rels.sort();
        rels.dedup();
        DecodeOutcome {
            relations: rels,
            online_ops: cf.ops,
            setup_ops: self.setup_ops,
        }
    }
}

// ============================================================================
// Arm 3: Elementary-Symmetric Quotient-Ring Horner (`esym_quotient_horner`)
// ============================================================================

#[derive(Clone, Debug)]
pub struct EsymQuotientPrecomp {
    pub univ_s4: UniversalEsymS4,
    /// `interval_polys[start][end]` = monic `prod_{t=start}^{end-1} (x - v_t)` (`0 <= start <= end <= B`).
    pub interval_polys: Vec<Vec<Vec<u64>>>,
    pub abscissa_to_idx: BTreeMap<u64, usize>,
    pub setup_ops: Ops,
}

impl EsymQuotientPrecomp {
    pub fn build(curve: &Curve, base: &[(u64, u64)], basis: &EsymBasis35) -> Self {
        let mut cf = CounterField::new(curve.p);
        let univ_s4 = UniversalEsymS4::build(curve.a, curve.b, curve.p, basis);
        let b = base.len();
        let mut interval_polys = vec![vec![Vec::new(); b + 1]; b + 1];
        for (start, row) in interval_polys.iter_mut().enumerate().take(b + 1) {
            row[start] = vec![1u64];
            for end in (start + 1)..=b {
                let neg_v = cf.neg(base[end - 1].0);
                let lin = [neg_v, 1u64];
                row[end] = cf.poly_mul(&row[end - 1], &lin);
            }
        }
        let abscissa_to_idx = base.iter().enumerate().map(|(i, &(v, _))| (v, i)).collect();
        Self {
            univ_s4,
            interval_polys,
            abscissa_to_idx,
            setup_ops: cf.ops,
        }
    }

    /// Extract all roots of monic `gcd_poly` (degree 1..=4) that lie in `base[(j+1)..limit]`.
    fn extract_factor_base_roots(
        &self,
        cf: &mut CounterField,
        gcd_poly: &[u64],
        base: &[(u64, u64)],
        j: usize,
        limit: usize,
    ) -> Vec<usize> {
        let deg = gcd_poly.len().saturating_sub(1);
        match deg {
            0 => Vec::new(),
            1 => {
                // Monic x + c0 = 0 => x = -c0.
                let root = cf.neg(gcd_poly[0]);
                if let Some(&k) = self.abscissa_to_idx.get(&root) {
                    if k > j && k < limit {
                        return vec![k];
                    }
                }
                Vec::new()
            }
            2 => {
                // Monic x^2 + c1 x + c0 = 0: quadratic formula via Tonelli-Shanks.
                let c1 = gcd_poly[1];
                let c0 = gcd_poly[0];
                let c1_sq = cf.mul(c1, c1);
                let four_c0 = {
                    let two = cf.add(c0, c0);
                    cf.add(two, two)
                };
                let disc = cf.sub(c1_sq, four_c0);
                let Some(s) = cf.sqrt(disc) else {
                    return Vec::new();
                };
                let inv2 = cf.p.div_ceil(2);
                let neg_c1 = cf.neg(c1);
                let sum1 = cf.add(neg_c1, s);
                let diff2 = cf.sub(neg_c1, s);
                let r1 = cf.mul(sum1, inv2);
                let r2 = cf.mul(diff2, inv2);
                let mut ks = Vec::new();
                for r in [r1, r2] {
                    if let Some(&k) = self.abscissa_to_idx.get(&r) {
                        if k > j && k < limit && !ks.contains(&k) {
                            ks.push(k);
                        }
                    }
                }
                ks
            }
            _ => {
                // Degree 3 or 4 split completely in `base[(j+1)..limit]` (since gcd divides P_interval!):
                let mut ks = Vec::new();
                for (k, &(vk, _)) in base.iter().enumerate().take(limit).skip(j + 1) {
                    if cf.poly_eval(gcd_poly, vk) == 0 {
                        ks.push(k);
                    }
                }
                ks
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn solve_m3_prefix(
        &self,
        curve: &Curve,
        cf: &mut CounterField,
        base: &[(u64, u64)],
        limit: usize,
        target: (u64, u64),
        suffix: &[(usize, i8)],
        rels: &mut Vec<SignedRel>,
    ) {
        if limit < 3 {
            return;
        }
        let esym_coeffs = self.univ_s4.eval_at_xr_counted(cf, target.0);
        let want = Point::Affine(target.0, target.1);
        for i in 0..limit {
            for j in (i + 1)..limit {
                if j + 1 >= limit {
                    continue;
                }
                let s = cf.add(base[i].0, base[j].0);
                let p12 = cf.mul(base[i].0, base[j].0);
                let g = self.univ_s4.specialize_pair_counted(cf, &esym_coeffs, s, p12);
                if g.is_empty() {
                    // Identically zero polynomial (only possible if all x_3 are roots, impossible for distinct points,
                    // but handle soundly by checking all k in (j+1)..limit):
                    for k in (j + 1)..limit {
                        verify_and_push_triple(curve, cf, base, want, i, j, k, suffix, rels);
                    }
                    continue;
                }
                if g.len() == 1 {
                    // Nonzero constant => no roots.
                    continue;
                }
                let gm = cf.make_monic(&g);
                // Quotient-ring Horner reduction: reduce `P_{V_{(j+1)..limit}}(x_3) mod gm(x_3)`,
                // then take monic GCD with `gm(x_3)`.
                let p_tail = &self.interval_polys[j + 1][limit];
                let rem = cf.poly_rem_monic(p_tail, &gm);
                let gcd = if rem.is_empty() {
                    gm
                } else {
                    cf.poly_gcd_monic(&gm, &rem)
                };
                if gcd.len() > 1 {
                    let ks = self.extract_factor_base_roots(cf, &gcd, base, j, limit);
                    for k in ks {
                        verify_and_push_triple(curve, cf, base, want, i, j, k, suffix, rels);
                    }
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn solve_m3_infinity_prefix(
        &self,
        curve: &Curve,
        cf: &mut CounterField,
        base: &[(u64, u64)],
        limit: usize,
        suffix: &[(usize, i8)],
        rels: &mut Vec<SignedRel>,
    ) {
        if limit < 3 {
            return;
        }
        for i in 0..limit {
            for j in (i + 1)..limit {
                if j + 1 >= limit {
                    continue;
                }
                let [c0, c1, c2] =
                    s3_quad_coeffs_counted(cf, curve.a, curve.b, base[i].0, base[j].0);
                let mut g = vec![c0, c1, c2];
                crate::fp::trim_poly(&mut g);
                if g.len() <= 1 {
                    continue;
                }
                let gm = cf.make_monic(&g);
                let p_tail = &self.interval_polys[j + 1][limit];
                let rem = cf.poly_rem_monic(p_tail, &gm);
                let gcd = if rem.is_empty() {
                    gm
                } else {
                    cf.poly_gcd_monic(&gm, &rem)
                };
                if gcd.len() > 1 {
                    let ks = self.extract_factor_base_roots(cf, &gcd, base, j, limit);
                    for k in ks {
                        verify_and_push_triple(
                            curve,
                            cf,
                            base,
                            Point::Infinity,
                            i,
                            j,
                            k,
                            suffix,
                            rels,
                        );
                    }
                }
            }
        }
    }

    pub fn decode(
        &self,
        curve: &Curve,
        base: &[(u64, u64)],
        target: (u64, u64),
        arity: usize,
    ) -> DecodeOutcome {
        let mut cf = CounterField::new(curve.p);
        let b = base.len();
        let mut rels = Vec::new();
        match arity {
            3 => {
                self.solve_m3_prefix(curve, &mut cf, base, b, target, &[], &mut rels);
            }
            4 => {
                let mut shift_pts = Vec::with_capacity(2 * b.saturating_sub(3));
                let mut shift_meta = Vec::with_capacity(2 * b.saturating_sub(3));
                for (l, &pt) in base.iter().enumerate().skip(3) {
                    shift_pts.push(pt);
                    shift_meta.push((l, -1i8));
                    let neg_y = cf.neg(pt.1);
                    shift_pts.push((pt.0, neg_y));
                    shift_meta.push((l, 1i8));
                }
                let shifted = curve.batch_shifts_counted(&mut cf, target, &shift_pts);
                for (idx, &sp) in shifted.iter().enumerate() {
                    let (l, s4) = shift_meta[idx];
                    match sp {
                        Point::Affine(xs, ys) => {
                            self.solve_m3_prefix(
                                curve,
                                &mut cf,
                                base,
                                l,
                                (xs, ys),
                                &[(l, s4)],
                                &mut rels,
                            );
                        }
                        Point::Infinity => {
                            // R = s_4 P_l => s_1 P_i + s_2 P_j + s_3 P_k = O, solved via elementary-symmetric
                            // S_3(s, p_12; x_3) = (s^2 - 4 p_12) x_3^2 - 2(s(p_12 + A) + 2 B) x_3 + (p_12 - A)^2 - 4 B s
                            // quotient-ring Horner reduction modulo P_{V_{(j+1)..l}}(x_3) + GCD.
                            self.solve_m3_infinity_prefix(
                                curve,
                                &mut cf,
                                base,
                                l,
                                &[(l, s4)],
                                &mut rels,
                            );
                        }
                    }
                }
            }
            _ => panic!("esym_quotient_horner supports arities 3 and 4"),
        }
        rels.sort();
        rels.dedup();
        DecodeOutcome {
            relations: rels,
            online_ops: cf.ops,
            setup_ops: self.setup_ops,
        }
    }
}

// ============================================================================
// Arm 4: Generic Pair-Table MITM Reference (`pair_table_mitm`, non-IC reference)
// ============================================================================

#[derive(Clone, Debug)]
struct PairEntry {
    y: u64,
    i: usize,
    j: usize,
    s1: i8,
    s2: i8,
}

#[derive(Clone, Debug)]
pub struct PairTableMitm {
    by_x: BTreeMap<u64, Vec<PairEntry>>,
    pub setup_ops: Ops,
}

impl PairTableMitm {
    /// Precompute all `4 * C(B, 2)` signed distinct-abscissa pair sums `s_1 P_i + s_2 P_j`
    /// using ONE Montgomery batch inversion across all `C(B, 2)` secant denominators `v_j - v_i`.
    pub fn build(curve: &Curve, base: &[(u64, u64)]) -> Self {
        let mut cf = CounterField::new(curve.p);
        let b = base.len();
        let num_pairs = b * b.saturating_sub(1) / 2;
        let mut dxs = Vec::with_capacity(num_pairs);
        let mut pairs = Vec::with_capacity(num_pairs);
        for i in 0..b {
            for j in (i + 1)..b {
                dxs.push(cf.sub(base[j].0, base[i].0));
                pairs.push((i, j));
            }
        }
        let inv_dxs = cf.batch_inv(&dxs);
        let mut by_x: BTreeMap<u64, Vec<PairEntry>> = BTreeMap::new();
        for (p_idx, &(i, j)) in pairs.iter().enumerate() {
            let (xi, yi) = base[i];
            let (xj, yj) = base[j];
            let inv_dx = inv_dxs[p_idx];
            let sum_x = cf.add(xi, xj);
            let neg_yi = cf.neg(yi);
            let neg_yj = cf.neg(yj);
            for (s1, y1) in [(1i8, yi), (-1i8, neg_yi)] {
                for (s2, y2) in [(1i8, yj), (-1i8, neg_yj)] {
                    let dy = cf.sub(y2, y1);
                    let m = cf.mul(dy, inv_dx);
                    let m2 = cf.mul(m, m);
                    let x3 = cf.sub(m2, sum_x);
                    let dx3 = cf.sub(xi, x3);
                    let mdx = cf.mul(m, dx3);
                    let y3 = cf.sub(mdx, y1);
                    by_x.entry(x3).or_default().push(PairEntry {
                        y: y3,
                        i,
                        j,
                        s1,
                        s2,
                    });
                }
            }
        }
        Self {
            by_x,
            setup_ops: cf.ops,
        }
    }

    pub fn decode(
        &self,
        curve: &Curve,
        base: &[(u64, u64)],
        target: (u64, u64),
        arity: usize,
    ) -> DecodeOutcome {
        let mut cf = CounterField::new(curve.p);
        let b = base.len();
        let mut rels = Vec::new();
        match arity {
            3 => {
                // Online O(B): batch-shift R -> R - s_3 P_k for k = 2..b-1, s_3 in {-1, +1}
                // and look up x(R - s_3 P_k) in `by_x` requiring `i < j < k`.
                let mut shift_pts = Vec::with_capacity(2 * b.saturating_sub(2));
                let mut shift_meta = Vec::with_capacity(2 * b.saturating_sub(2));
                for (k, &pt) in base.iter().enumerate().skip(2) {
                    shift_pts.push(pt);
                    shift_meta.push((k, -1i8));
                    let neg_y = cf.neg(pt.1);
                    shift_pts.push((pt.0, neg_y));
                    shift_meta.push((k, 1i8));
                }
                let shifted = curve.batch_shifts_counted(&mut cf, target, &shift_pts);
                for (idx, &sp) in shifted.iter().enumerate() {
                    if let Point::Affine(xs, ys) = sp {
                        let (k, s3) = shift_meta[idx];
                        if let Some(bucket) = self.by_x.get(&xs) {
                            for e in bucket {
                                if e.j < k && e.y == ys {
                                    rels.push(vec![(e.i, e.s1), (e.j, e.s2), (k, s3)]);
                                }
                            }
                        }
                    }
                }
            }
            4 => {
                // Online O(B^2): compute all 4*C(B, 2) shifted targets R - s_3 P_k - s_4 P_l (`2 <= k < l < B`)
                // using batch shifts from R - s_4 P_l, then look up in `by_x` requiring `j < k`.
                let mut outer_pts = Vec::with_capacity(2 * b.saturating_sub(3));
                let mut outer_meta = Vec::with_capacity(2 * b.saturating_sub(3));
                for (l, &pt) in base.iter().enumerate().skip(3) {
                    outer_pts.push(pt);
                    outer_meta.push((l, -1i8));
                    let neg_y = cf.neg(pt.1);
                    outer_pts.push((pt.0, neg_y));
                    outer_meta.push((l, 1i8));
                }
                let outer_shifted = curve.batch_shifts_counted(&mut cf, target, &outer_pts);
                for (oidx, &osp) in outer_shifted.iter().enumerate() {
                    let (l, s4) = outer_meta[oidx];
                    match osp {
                        Point::Affine(xo, yo) => {
                            let mut inner_pts = Vec::with_capacity(2 * l.saturating_sub(2));
                            let mut inner_meta = Vec::with_capacity(2 * l.saturating_sub(2));
                            for (k, &pt) in base.iter().enumerate().take(l).skip(2) {
                                inner_pts.push(pt);
                                inner_meta.push((k, -1i8));
                                let neg_y = cf.neg(pt.1);
                                inner_pts.push((pt.0, neg_y));
                                inner_meta.push((k, 1i8));
                            }
                            let inner_shifted =
                                curve.batch_shifts_counted(&mut cf, (xo, yo), &inner_pts);
                            for (iidx, &isp) in inner_shifted.iter().enumerate() {
                                if let Point::Affine(xi, yi) = isp {
                                    let (k, s3) = inner_meta[iidx];
                                    if let Some(bucket) = self.by_x.get(&xi) {
                                        for e in bucket {
                                            if e.j < k && e.y == yi {
                                                rels.push(vec![
                                                    (e.i, e.s1),
                                                    (e.j, e.s2),
                                                    (k, s3),
                                                    (l, s4),
                                                ]);
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        Point::Infinity => {
                            for (k, &(xk, yk)) in base.iter().enumerate().take(l).skip(2) {
                                let neg_yk = cf.neg(yk);
                                for (s3, want_y) in [(-1i8, yk), (1i8, neg_yk)] {
                                    if let Some(bucket) = self.by_x.get(&xk) {
                                        for e in bucket {
                                            if e.j < k && e.y == want_y {
                                                rels.push(vec![
                                                    (e.i, e.s1),
                                                    (e.j, e.s2),
                                                    (k, s3),
                                                    (l, s4),
                                                ]);
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            _ => panic!("pair_table_mitm supports arities 3 and 4"),
        }
        rels.sort();
        rels.dedup();
        DecodeOutcome {
            relations: rels,
            online_ops: cf.ops,
            setup_ops: self.setup_ops,
        }
    }
}
