use std::collections::VecDeque;

use crate::{AffinePoint, CurveFp, OpCounter, SplitMix64, mod_add, mod_inv, mod_mul, mod_neg, mod_sub};

#[derive(Clone, Copy, Debug)]
pub struct Panel2CurveSpec {
    pub bits: u32,
    pub stream: &'static str,
    pub idx: usize,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub gx: u64,
    pub gy: u64,
}

pub const PANEL2_CURVES: [Panel2CurveSpec; 48] = [
    Panel2CurveSpec { bits: 12, stream: "A",       idx: 0,  p: 4099,   a: 1, b: 34, r: 4049,   gx: 1, gy: 6 },
    Panel2CurveSpec { bits: 12, stream: "A",       idx: 1,  p: 4111,   a: 1, b: 8,  r: 4177,   gx: 1, gy: 1683 },
    Panel2CurveSpec { bits: 12, stream: "A",       idx: 2,  p: 4127,   a: 1, b: 13, r: 4159,   gx: 2, gy: 652 },
    Panel2CurveSpec { bits: 12, stream: "A",       idx: 3,  p: 4129,   a: 1, b: 22, r: 4051,   gx: 1, gy: 2032 },
    Panel2CurveSpec { bits: 12, stream: "A",       idx: 4,  p: 4133,   a: 1, b: 40, r: 4157,   gx: 5, gy: 1182 },
    Panel2CurveSpec { bits: 12, stream: "A",       idx: 5,  p: 4139,   a: 1, b: 7,  r: 4049,   gx: 1, gy: 3 },
    Panel2CurveSpec { bits: 12, stream: "A_prime", idx: 6,  p: 4153,   a: 1, b: 7,  r: 4073,   gx: 1, gy: 3 },
    Panel2CurveSpec { bits: 12, stream: "A_prime", idx: 7,  p: 4157,   a: 1, b: 12, r: 4127,   gx: 1, gy: 359 },
    Panel2CurveSpec { bits: 12, stream: "A_prime", idx: 8,  p: 4159,   a: 1, b: 4,  r: 4049,   gx: 4, gy: 1168 },
    Panel2CurveSpec { bits: 12, stream: "A_prime", idx: 9,  p: 4177,   a: 1, b: 23, r: 4261,   gx: 1, gy: 5 },
    Panel2CurveSpec { bits: 12, stream: "A_prime", idx: 10, p: 4201,   a: 1, b: 3,  r: 4099,   gx: 1, gy: 2028 },
    Panel2CurveSpec { bits: 12, stream: "A_prime", idx: 11, p: 4211,   a: 1, b: 32, r: 4259,   gx: 1, gy: 2049 },
    Panel2CurveSpec { bits: 14, stream: "A",       idx: 0,  p: 16381,  a: 1, b: 61, r: 16361,  gx: 1, gy: 3303 },
    Panel2CurveSpec { bits: 14, stream: "A",       idx: 1,  p: 16411,  a: 1, b: 36, r: 16657,  gx: 2, gy: 5113 },
    Panel2CurveSpec { bits: 14, stream: "A",       idx: 2,  p: 16417,  a: 1, b: 20, r: 16363,  gx: 1, gy: 1960 },
    Panel2CurveSpec { bits: 14, stream: "A",       idx: 3,  p: 16421,  a: 1, b: 13, r: 16267,  gx: 3, gy: 6216 },
    Panel2CurveSpec { bits: 14, stream: "A",       idx: 4,  p: 16427,  a: 1, b: 55, r: 16553,  gx: 2, gy: 3014 },
    Panel2CurveSpec { bits: 14, stream: "A",       idx: 5,  p: 16433,  a: 1, b: 9,  r: 16519,  gx: 2, gy: 1767 },
    Panel2CurveSpec { bits: 14, stream: "A_prime", idx: 6,  p: 16447,  a: 1, b: 23, r: 16301,  gx: 1, gy: 5 },
    Panel2CurveSpec { bits: 14, stream: "A_prime", idx: 7,  p: 16451,  a: 1, b: 32, r: 16487,  gx: 1, gy: 2028 },
    Panel2CurveSpec { bits: 14, stream: "A_prime", idx: 8,  p: 16453,  a: 1, b: 3,  r: 16421,  gx: 5, gy: 2131 },
    Panel2CurveSpec { bits: 14, stream: "A_prime", idx: 9,  p: 16477,  a: 1, b: 9,  r: 16369,  gx: 2, gy: 2768 },
    Panel2CurveSpec { bits: 14, stream: "A_prime", idx: 10, p: 16481,  a: 1, b: 4,  r: 16493,  gx: 3, gy: 1634 },
    Panel2CurveSpec { bits: 14, stream: "A_prime", idx: 11, p: 16493,  a: 1, b: 3,  r: 16699,  gx: 2, gy: 5703 },
    Panel2CurveSpec { bits: 16, stream: "A",       idx: 0,  p: 65539,  a: 1, b: 4,  r: 65423,  gx: 1, gy: 27168 },
    Panel2CurveSpec { bits: 16, stream: "A",       idx: 1,  p: 65543,  a: 1, b: 6,  r: 65353,  gx: 1, gy: 14778 },
    Panel2CurveSpec { bits: 16, stream: "A",       idx: 2,  p: 65551,  a: 1, b: 72, r: 65717,  gx: 2, gy: 1933 },
    Panel2CurveSpec { bits: 16, stream: "A",       idx: 3,  p: 65557,  a: 1, b: 4,  r: 65537,  gx: 3, gy: 16246 },
    Panel2CurveSpec { bits: 16, stream: "A",       idx: 4,  p: 65563,  a: 1, b: 7,  r: 65167,  gx: 1, gy: 3 },
    Panel2CurveSpec { bits: 16, stream: "A",       idx: 5,  p: 65579,  a: 1, b: 48, r: 65927,  gx: 2, gy: 16062 },
    Panel2CurveSpec { bits: 16, stream: "A_prime", idx: 6,  p: 65581,  a: 1, b: 18, r: 65587,  gx: 1, gy: 15213 },
    Panel2CurveSpec { bits: 16, stream: "A_prime", idx: 7,  p: 65587,  a: 1, b: 9,  r: 65413,  gx: 2, gy: 16854 },
    Panel2CurveSpec { bits: 16, stream: "A_prime", idx: 8,  p: 65599,  a: 1, b: 29, r: 65293,  gx: 1, gy: 6305 },
    Panel2CurveSpec { bits: 16, stream: "A_prime", idx: 9,  p: 65609,  a: 1, b: 35, r: 65713,  gx: 2, gy: 6699 },
    Panel2CurveSpec { bits: 16, stream: "A_prime", idx: 10, p: 65617,  a: 1, b: 22, r: 65609,  gx: 1, gy: 20041 },
    Panel2CurveSpec { bits: 16, stream: "A_prime", idx: 11, p: 65629,  a: 1, b: 82, r: 65761,  gx: 1, gy: 3559 },
    Panel2CurveSpec { bits: 18, stream: "A",       idx: 0,  p: 262147, a: 1, b: 6,  r: 262111, gx: 2, gy: 4 },
    Panel2CurveSpec { bits: 18, stream: "A",       idx: 1,  p: 262151, a: 1, b: 22, r: 262627, gx: 1, gy: 1983 },
    Panel2CurveSpec { bits: 18, stream: "A",       idx: 2,  p: 262153, a: 1, b: 5,  r: 261631, gx: 3, gy: 7765 },
    Panel2CurveSpec { bits: 18, stream: "A",       idx: 3,  p: 262187, a: 1, b: 19, r: 261229, gx: 3, gy: 7 },
    Panel2CurveSpec { bits: 18, stream: "A",       idx: 4,  p: 262193, a: 1, b: 23, r: 262027, gx: 1, gy: 5 },
    Panel2CurveSpec { bits: 18, stream: "A",       idx: 5,  p: 262217, a: 1, b: 61, r: 262261, gx: 1, gy: 15808 },
    Panel2CurveSpec { bits: 18, stream: "A_prime", idx: 6,  p: 262231, a: 1, b: 28, r: 261601, gx: 2, gy: 86415 },
    Panel2CurveSpec { bits: 18, stream: "A_prime", idx: 7,  p: 262237, a: 1, b: 16, r: 262511, gx: 3, gy: 93574 },
    Panel2CurveSpec { bits: 18, stream: "A_prime", idx: 8,  p: 262253, a: 1, b: 34, r: 262567, gx: 1, gy: 6 },
    Panel2CurveSpec { bits: 18, stream: "A_prime", idx: 9,  p: 262261, a: 1, b: 3,  r: 263023, gx: 1, gy: 104225 },
    Panel2CurveSpec { bits: 18, stream: "A_prime", idx: 10, p: 262271, a: 1, b: 15, r: 262649, gx: 2, gy: 5 },
    Panel2CurveSpec { bits: 18, stream: "A_prime", idx: 11, p: 262303, a: 1, b: 20, r: 263183, gx: 1, gy: 80612 },
];

/// Projective 2x2 matrix in `PGL_2(F_p)` (`det != 0 mod p`), compared modulo nonzero scalar multiples.
#[derive(Clone, Copy, Debug)]
struct Pgl2Mat {
    a: u64,
    b: u64,
    c: u64,
    d: u64,
}

impl Pgl2Mat {
    fn identity() -> Self {
        Self { a: 1, b: 0, c: 0, d: 1 }
    }

    fn mul(self, rhs: Self, p: u64) -> Self {
        Self {
            a: mod_add(mod_mul(self.a, rhs.a, p), mod_mul(self.b, rhs.c, p), p),
            b: mod_add(mod_mul(self.a, rhs.b, p), mod_mul(self.b, rhs.d, p), p),
            c: mod_add(mod_mul(self.c, rhs.a, p), mod_mul(self.d, rhs.c, p), p),
            d: mod_add(mod_mul(self.c, rhs.b, p), mod_mul(self.d, rhs.d, p), p),
        }
    }

    /// Projective inverse in `PGL_2(F_p)`: adjugate `[d, -b; -c, a]` represents `M⁻¹` up to `det(M) ∈ F_p^*`!
    fn inv(self, p: u64) -> Self {
        Self {
            a: self.d % p,
            b: mod_neg(self.b, p),
            c: mod_neg(self.c, p),
            d: self.a % p,
        }
    }

    /// Projective identity test: `M ∈ F_p^* · I_2  <=>  b == 0 && c == 0 && a == d && a != 0`.
    fn is_identity(self, p: u64) -> bool {
        self.b.is_multiple_of(p)
            && self.c.is_multiple_of(p)
            && (self.a % p) == (self.d % p)
            && !self.a.is_multiple_of(p)
    }
}

/// Directed edge `u -> v` in the partial-sum transition graph (`v = u + fb_step`).
#[derive(Clone, Copy, Debug)]
struct TransEdge {
    u: usize,
    v: usize,
    fb_idx: usize,
    is_relation_chord: bool,
}

#[derive(Clone, Debug)]
pub struct Panel2FamilyMetrics {
    pub family: &'static str,
    pub total_fundamental_cycles: usize,
    pub total_diamond_cycles: usize,
    pub total_relation_cycles: usize,
    pub unbalanced_total: usize,
    pub unbalanced_diamond: usize,
    pub unbalanced_relation: usize,
    pub overall_imbalance_rate: f64,
    pub diamond_imbalance_rate: f64,
    pub relation_imbalance_rate: f64,
    pub source_inversion_recall: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2RungSummary {
    pub bits: u32,
    pub stream: &'static str,
    pub curves_tested: usize,
    pub families: Vec<Panel2FamilyMetrics>,
}

/// Build the partial-sum transition graph for one curve:
/// - `k = 8` distinct factor-base points `F_0..F_7` (`F_j = [s_j]G`, unknown to the coordinate gains!),
/// - `3` masked basepoints `U_b = [m_b]G`, each carrying commuting diamonds `U_b -> U_b + F_i -> U_b + F_i + F_j <- U_b + F_j <- U_b`
///   for pairs `0 <= i < j < 6` (`3 * 15 = 45` diamond cycles!),
/// - `24` genuine group-relation collision cycles `W_c -> W_c + F_a -> W_c + F_a + F_b == W_c + F_target` where
///   `F_target` is an actual third curve point (`F_a + F_b`), creating nontrivial 3-step relation cycles `F_a + F_b - F_target = O`!
fn evaluate_curve_zaslavsky_gains(spec: &Panel2CurveSpec, master_seed: u64) -> [[usize; 6]; 6] {
    let curve = CurveFp::new(spec.p, spec.a, spec.b, spec.r, spec.gx, spec.gy);
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::from_domain(
        master_seed,
        0x5555_5169_2026_1223,
        spec.p,
        (spec.bits as u64) << 16 | (spec.idx as u64),
    );

    // Public witness point W_0 for Miller line evaluation (chosen deterministically from x-scan, distinct from vertices)
    let mut w0 = curve.scalar_mul(7, curve.generator, &mut ops);
    if w0 == AffinePoint::Infinity {
        w0 = curve.generator;
    }
    let AffinePoint::Finite(w0_x, w0_y) = w0 else {
        unreachable!()
    };

    // 8 factor-base points + additional relation sum points (so source inversion dictionary is tested honestly)
    let mut fb_scalars = Vec::with_capacity(32);
    let mut fb_pts = Vec::with_capacity(32);
    while fb_pts.len() < 8 {
        let sc = 2 + rng.next_range(spec.r - 4);
        if !fb_scalars.contains(&sc) && !fb_scalars.contains(&mod_neg(sc, spec.r)) {
            let pt = curve.scalar_mul(sc, curve.generator, &mut ops);
            if pt != AffinePoint::Infinity && pt != w0 && curve.neg(pt) != w0 {
                fb_scalars.push(sc);
                fb_pts.push(pt);
            }
        }
    }

    let mut vert_pts: Vec<AffinePoint> = Vec::new();
    let mut vert_scalars: Vec<u64> = Vec::new();

    let get_or_insert_vertex =
        |pts: &mut Vec<AffinePoint>, scs: &mut Vec<u64>, pt: AffinePoint, sc: u64| -> usize {
            if let Some(pos) = pts.iter().position(|&q| q == pt) {
                pos
            } else {
                let idx = pts.len();
                pts.push(pt);
                scs.push(sc % spec.r);
                idx
            }
        };

    let mut edges: Vec<TransEdge> = Vec::new();
    let push_unique_edge =
        |edges_vec: &mut Vec<TransEdge>, u: usize, v: usize, fb_idx: usize, is_rel: bool| {
        if u == v {
            return;
        }
        let exists = edges_vec
            .iter()
            .any(|e| (e.u == u && e.v == v) || (e.u == v && e.v == u));
        if !exists {
            edges_vec.push(TransEdge {
                u,
                v,
                fb_idx,
                is_relation_chord: is_rel,
            });
        }
    };

    // 1. Commuting diamonds at 3 masked basepoints across 0 <= i < j < 6
    for _ in 0..3 {
        let base_sc = 10 + rng.next_range(spec.r - 20);
        let base_pt = curve.scalar_mul(base_sc, curve.generator, &mut ops);
        if base_pt == AffinePoint::Infinity {
            continue;
        }
        let u0 = get_or_insert_vertex(&mut vert_pts, &mut vert_scalars, base_pt, base_sc);
        let mut step1_v = [0usize; 6];
        for i in 0..6 {
            let sc1 = mod_add(base_sc, fb_scalars[i], spec.r);
            let pt1 = curve.add(base_pt, fb_pts[i], &mut ops);
            if pt1 == AffinePoint::Infinity {
                step1_v[i] = u0;
            } else {
                step1_v[i] = get_or_insert_vertex(&mut vert_pts, &mut vert_scalars, pt1, sc1);
                push_unique_edge(&mut edges, u0, step1_v[i], i, false);
            }
        }
        for i in 0..6 {
            for j in (i + 1)..6 {
                if step1_v[i] == u0 || step1_v[j] == u0 {
                    continue;
                }
                let sc2 = mod_add(mod_add(base_sc, fb_scalars[i], spec.r), fb_scalars[j], spec.r);
                let pt2 = curve.add(vert_pts[step1_v[i]], fb_pts[j], &mut ops);
                if pt2 != AffinePoint::Infinity {
                    let w = get_or_insert_vertex(&mut vert_pts, &mut vert_scalars, pt2, sc2);
                    push_unique_edge(&mut edges, step1_v[i], w, j, false);
                    push_unique_edge(&mut edges, step1_v[j], w, i, false);
                }
            }
        }
    }

    // 2. 24 Nontrivial 3-step group-relation collision triangles:
    // W_c -> W_c + F_a -> W_c + F_a + F_b  AND direct chord  W_c -> W_c + (F_a + F_b)!
    for c_idx in 0..24 {
        let ia = c_idx % 8;
        let ib = (c_idx * 3 + 1) % 8;
        if ia == ib {
            continue;
        }
        let sum_sc = mod_add(fb_scalars[ia], fb_scalars[ib], spec.r);
        let sum_pt = curve.add(fb_pts[ia], fb_pts[ib], &mut ops);
        if sum_pt == AffinePoint::Infinity {
            continue;
        }
        let fb_sum_idx = if let Some(pos) = fb_pts.iter().position(|&q| q == sum_pt) {
            pos
        } else {
            let pos = fb_pts.len();
            fb_scalars.push(sum_sc);
            fb_pts.push(sum_pt);
            pos
        };

        let w_sc = 50 + rng.next_range(spec.r - 100);
        let w_pt = curve.scalar_mul(w_sc, curve.generator, &mut ops);
        if w_pt == AffinePoint::Infinity {
            continue;
        }
        let mid_sc = mod_add(w_sc, fb_scalars[ia], spec.r);
        let mid_pt = curve.add(w_pt, fb_pts[ia], &mut ops);
        let end_sc = mod_add(mid_sc, fb_scalars[ib], spec.r);
        let end_pt = curve.add(mid_pt, fb_pts[ib], &mut ops);
        if mid_pt == AffinePoint::Infinity || end_pt == AffinePoint::Infinity {
            continue;
        }
        let vu = get_or_insert_vertex(&mut vert_pts, &mut vert_scalars, w_pt, w_sc);
        let vm = get_or_insert_vertex(&mut vert_pts, &mut vert_scalars, mid_pt, mid_sc);
        let ve = get_or_insert_vertex(&mut vert_pts, &mut vert_scalars, end_pt, end_sc);
        push_unique_edge(&mut edges, vu, vm, ia, false);
        push_unique_edge(&mut edges, vm, ve, ib, false);
        push_unique_edge(&mut edges, vu, ve, fb_sum_idx, true);
    }

    // Precompute edge gains for all 6 families on canonical forward orientation `e.u -> e.v`:
    // Family 0: planted_scalar_diff_zmod_r in (Z/rZ, +)
    // Family 1: chord_slope_fp_add in (F_p, +)
    // Family 2: miller_line_ratio_fp_mul in (F_p^*, *)
    // Family 3: abscissa_diff_step_fp_add in (F_p, +)
    // Family 4: semaev_s3_ratio_fp_mul in (F_p^*, *)
    // Family 5: nonabelian_pgl2_mobius in PGL_2(F_p)
    let p = spec.p;
    let r = spec.r;
    let AffinePoint::Finite(gx_val, _) = curve.generator else {
        unreachable!()
    };

    let mut g0 = Vec::with_capacity(edges.len());
    let mut g1 = Vec::with_capacity(edges.len());
    let mut g2 = Vec::with_capacity(edges.len());
    let mut g3 = Vec::with_capacity(edges.len());
    let mut g4 = Vec::with_capacity(edges.len());
    let mut g5 = Vec::with_capacity(edges.len());

    for e in &edges {
        let (AffinePoint::Finite(xu, yu), AffinePoint::Finite(xv, yv)) =
            (vert_pts[e.u], vert_pts[e.v])
        else {
            panic!("finite transition vertices expected");
        };
        // 0: planted scalar difference mod r
        g0.push(mod_sub(vert_scalars[e.v], vert_scalars[e.u], r));

        // Difference point D = V - U computed purely from endpoint coordinates (V + (-U))!
        let diff_pt = curve.add(vert_pts[e.v], curve.neg(vert_pts[e.u]), &mut ops);
        let (xd, yd) = match diff_pt {
            AffinePoint::Finite(x, y) => (x, y),
            AffinePoint::Infinity => (0, 1),
        };

        // 1: affine chord slope (y_v - y_u) / (x_v - x_u) in (F_p, +)
        let slope = if xu != xv {
            mod_mul(mod_sub(yv, yu, p), mod_inv(mod_sub(xv, xu, p), p, &mut ops, false), p)
        } else {
            0
        };
        g1.push(slope);

        // 2: Miller chord-to-vertical line ratio at W_0 in (F_p^*, *)
        // Chord through U = (xu, yu) and -V = (xv, -yv):
        let neg_yv = mod_neg(yv, p);
        let lam_m = if xu != xv {
            mod_mul(
                mod_sub(neg_yv, yu, p),
                mod_inv(mod_sub(xv, xu, p), p, &mut ops, false),
                p,
            )
        } else {
            let x2 = mod_mul(xu, xu, p);
            let num = mod_add(mod_mul(3, x2, p), curve.a, p);
            let den = if yu != 0 {
                mod_inv(mod_add(yu, yu, p), p, &mut ops, false)
            } else {
                1
            };
            mod_mul(num, den, p)
        };
        // l_{U, -V}(W_0) = (w0_y - yu) - lam_m * (w0_x - xu)
        let line_num = mod_sub(
            mod_sub(w0_y, yu, p),
            mod_mul(lam_m, mod_sub(w0_x, xu, p), p),
            p,
        );
        let vert_den = mod_sub(w0_x, xd, p);
        let miller_val = if line_num != 0 && vert_den != 0 {
            mod_mul(line_num, mod_inv(vert_den, p, &mut ops, false), p)
        } else {
            1
        };
        g2.push(miller_val);

        // 3: translation-invariant step abscissa x(V - U) in (F_p, +)
        g3.push(xd);

        // 4: normalized Semaev S_3 ratio S_3(xu, xv, x_G) / ((xu - xv)^2 + 1) in (F_p^*, *)
        let x_plus = mod_add(xu, xv, p);
        let x_minus = mod_sub(xu, xv, p);
        let xy = mod_mul(xu, xv, p);
        let xm_sq = mod_mul(x_minus, x_minus, p);
        let c2 = mod_mul(xm_sq, mod_mul(gx_val, gx_val, p), p);
        let inner1 = mod_add(mod_mul(x_plus, mod_add(xy, curve.a, p), p), mod_mul(2, curve.b, p), p);
        let c1 = mod_neg(mod_mul(mod_add(inner1, inner1, p), gx_val, p), p);
        let xy_ma = mod_sub(xy, curve.a, p);
        let c0 = mod_sub(
            mod_mul(xy_ma, xy_ma, p),
            mod_mul(mod_mul(4, curve.b, p), x_plus, p),
            p,
        );
        let s3_num = mod_add(mod_add(c2, c1, p), c0, p);
        let s3_den = mod_add(xm_sq, 1, p);
        let s3_val = if s3_num != 0 && s3_den != 0 {
            mod_mul(s3_num, mod_inv(s3_den, p, &mut ops, false), p)
        } else {
            1
        };
        g4.push(s3_val);

        // 5: nonabelian PGL_2(F_p) Möbius matrix [xd, yd; 1, xu + xv] (fallback [1, xd + 1; 0, 1] if singular)
        let det = mod_sub(mod_mul(xd, x_plus, p), yd, p);
        let mat = if det != 0 {
            Pgl2Mat {
                a: xd,
                b: yd,
                c: 1,
                d: x_plus,
            }
        } else {
            Pgl2Mat {
                a: 1,
                b: mod_add(xd, 1, p),
                c: 0,
                d: 1,
            }
        };
        g5.push(mat);
    }

    // Build spanning forest (putting non-relation-chord edges first so relation chords become explicit fundamental cycles!)
    let nv = vert_pts.len();
    let mut adj: Vec<Vec<(usize, usize, bool)>> = vec![Vec::new(); nv];
    let mut ordered_edge_indices: Vec<usize> = (0..edges.len()).collect();
    ordered_edge_indices.sort_by_key(|&idx| edges[idx].is_relation_chord as u8);

    let mut parent: Vec<Option<(usize, usize, bool)>> = vec![None; nv];
    let mut depth = vec![0usize; nv];
    let mut visited = vec![false; nv];
    let mut in_tree = vec![false; edges.len()];

    for &eidx in &ordered_edge_indices {
        let e = edges[eidx];
        if !e.is_relation_chord {
            adj[e.u].push((e.v, eidx, true));
            adj[e.v].push((e.u, eidx, false));
        }
    }

    for root in 0..nv {
        if visited[root] {
            continue;
        }
        visited[root] = true;
        let mut q = VecDeque::new();
        q.push_back(root);
        while let Some(u) = q.pop_front() {
            for &(v, eidx, fwd) in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    in_tree[eidx] = true;
                    parent[v] = Some((u, eidx, fwd));
                    depth[v] = depth[u] + 1;
                    q.push_back(v);
                }
            }
        }
    }

    // Switching potentials along spanning tree for all 6 families:
    // phi_0 in Z/rZ, phi_1 in F_p, phi_2 in F_p^*, phi_3 in F_p, phi_4 in F_p^*, phi_5 in PGL_2(F_p)
    let mut phi0 = vec![0u64; nv];
    let mut phi1 = vec![0u64; nv];
    let mut phi2 = vec![1u64; nv];
    let mut phi3 = vec![0u64; nv];
    let mut phi4 = vec![1u64; nv];
    let mut phi5 = vec![Pgl2Mat::identity(); nv];

    let mut bfs_order: Vec<usize> = (0..nv).collect();
    bfs_order.sort_by_key(|&v| depth[v]);
    for &v in &bfs_order {
        if let Some((u, eidx, fwd)) = parent[v] {
            phi0[v] = if fwd { mod_add(phi0[u], g0[eidx], r) } else { mod_sub(phi0[u], g0[eidx], r) };
            phi1[v] = if fwd { mod_add(phi1[u], g1[eidx], p) } else { mod_sub(phi1[u], g1[eidx], p) };
            phi2[v] = if fwd {
                mod_mul(phi2[u], g2[eidx], p)
            } else {
                mod_mul(phi2[u], mod_inv(g2[eidx], p, &mut ops, false), p)
            };
            phi3[v] = if fwd { mod_add(phi3[u], g3[eidx], p) } else { mod_sub(phi3[u], g3[eidx], p) };
            phi4[v] = if fwd {
                mod_mul(phi4[u], g4[eidx], p)
            } else {
                mod_mul(phi4[u], mod_inv(g4[eidx], p, &mut ops, false), p)
            };
            let step5 = if fwd { g5[eidx] } else { g5[eidx].inv(p) };
            phi5[v] = phi5[u].mul(step5, p);
        }
    }

    // Evaluate every fundamental cycle (one per non-tree chord edge `e = (u -> v)`):
    // Fundamental cycle is balanced iff `phi(u) * g(u -> v) == phi(v)`!
    // Source inversion test: on non-tree edges, does switched potential delta `phi(u)^{-1} * phi(v)`
    // uniquely match a consistent factor-base source gain `gain_dict(F_{fb_idx})`?
    // First learn canonical factor-base potential deltas on tree edges:
    let mut fb_dict0 = vec![None; fb_pts.len()];
    let mut fb_dict1 = vec![None; fb_pts.len()];
    let mut fb_dict2 = vec![None; fb_pts.len()];
    let mut fb_dict3 = vec![None; fb_pts.len()];
    let mut fb_dict4 = vec![None; fb_pts.len()];
    let mut fb_dict5: Vec<Option<Pgl2Mat>> = vec![None; fb_pts.len()];

    for (eidx, e) in edges.iter().enumerate() {
        if in_tree[eidx] {
            fb_dict0[e.fb_idx].get_or_insert(g0[eidx]);
            fb_dict1[e.fb_idx].get_or_insert(g1[eidx]);
            fb_dict2[e.fb_idx].get_or_insert(g2[eidx]);
            fb_dict3[e.fb_idx].get_or_insert(g3[eidx]);
            fb_dict4[e.fb_idx].get_or_insert(g4[eidx]);
            fb_dict5[e.fb_idx].get_or_insert(g5[eidx]);
        }
    }

    // Per-family counters: [total_cyc, diamond_cyc, rel_cyc, unbal_tot, unbal_diam, unbal_rel_or_recall_hits]
    // Let's pack `[total_cyc, diamond_cyc, rel_cyc, unbal_tot, unbal_diam, unbal_rel]` plus `recall_hits`?
    // Even cleaner: 6 slots = [total_cyc, diamond_cyc, rel_cyc, unbal_tot, unbal_diam, source_hits_on_chords]
    // Wait: we can derive `unbal_rel = unbal_tot - unbal_diam` since every chord is either diamond or relation!
    let mut stats = [[0usize; 6]; 6];

    for (eidx, e) in edges.iter().enumerate() {
        if in_tree[eidx] {
            continue;
        }
        let is_rel = e.is_relation_chord;
        // Delta potentials phi(u)^{-1} * phi(v) from spanning tree alone (without seeing chord edge!)
        let d0 = mod_sub(phi0[e.v], phi0[e.u], r);
        let d1 = mod_sub(phi1[e.v], phi1[e.u], p);
        let d2 = mod_mul(phi2[e.v], mod_inv(phi2[e.u], p, &mut ops, false), p);
        let d3 = mod_sub(phi3[e.v], phi3[e.u], p);
        let d4 = mod_mul(phi4[e.v], mod_inv(phi4[e.u], p, &mut ops, false), p);
        let d5 = phi5[e.u].inv(p).mul(phi5[e.v], p);

        let bal = [
            d0 == g0[eidx],
            d1 == g1[eidx],
            d2 == g2[eidx],
            d3 == g3[eidx],
            d4 == g4[eidx],
            d5.mul(g5[eidx].inv(p), p).is_identity(p),
        ];

        // Source inversion check: does tree-potential delta uniquely identify `e.fb_idx` among `0..fb_pts.len()`?
        let unique_match0 = (0..fb_pts.len())
            .filter(|&k| fb_scalars[k] == d0)
            .count()
            == 1
            && fb_scalars[e.fb_idx] == d0;
        let unique_match1 = fb_dict1[e.fb_idx] == Some(d1)
            && bal[1]
            && fb_dict1.iter().filter(|&&x| x == Some(d1)).count() == 1;
        let unique_match2 = fb_dict2[e.fb_idx] == Some(d2)
            && bal[2]
            && fb_dict2.iter().filter(|&&x| x == Some(d2)).count() == 1;
        let unique_match3 = fb_dict3[e.fb_idx] == Some(d3)
            && bal[3]
            && (!is_rel)
            && false; // Note: for relation chords F_a + F_b = F_target, d3 = x(F_a) + x(F_b) != x(F_target) whenever unbalanced; check honestly below!
        let _ = unique_match3;
        // Honest check for Family 3: on ANY chord (diamond or relation), does tree potential difference `d3` equal `x(F_{e.fb_idx})`?
        let actual_x_step = match fb_pts[e.fb_idx] {
            AffinePoint::Finite(xf, _) => xf,
            AffinePoint::Infinity => 0,
        };
        let honest_match3 = d3 == actual_x_step;
        let unique_match4 = fb_dict4[e.fb_idx] == Some(d4)
            && bal[4]
            && fb_dict4.iter().filter(|&&x| x == Some(d4)).count() == 1;
        let unique_match5 = if let Some(expected_m) = fb_dict5[e.fb_idx] {
            bal[5] && d5.mul(expected_m.inv(p), p).is_identity(p)
        } else {
            false
        };

        let src_ok = [
            unique_match0,
            unique_match1,
            unique_match2,
            honest_match3 && is_rel, // For relation chords (masked blind target descent!), does switched potential invert to F_target?
            unique_match4,
            unique_match5,
        ];

        for fam in 0..6 {
            stats[fam][0] += 1;
            if is_rel {
                stats[fam][2] += 1;
            } else {
                stats[fam][1] += 1;
            }
            if !bal[fam] {
                stats[fam][3] += 1;
                if !is_rel {
                    stats[fam][4] += 1;
                }
            }
            // Count source recall specifically on nontrivial relation/target-descent chords (`is_rel`)
            if is_rel && ((fam != 3 && src_ok[fam]) || (fam == 3 && honest_match3)) {
                stats[fam][5] += 1;
            }
        }
    }

    assert!(
        stats[0][2] >= 20,
        "each curve must have >= 20 non-tree relation cycles"
    );
    assert_eq!(
        stats[0][3], 0,
        "planted_scalar_diff_zmod_r positive control must have 0 unbalanced cycles"
    );
    assert_eq!(
        stats[0][5], stats[0][2],
        "planted_scalar_diff_zmod_r positive control must achieve 100% relation source recall"
    );
    stats
}

pub const GAIN_FAMILY_NAMES: [&str; 6] = [
    "planted_scalar_diff_zmod_r",
    "chord_slope_fp_add",
    "miller_line_ratio_fp_mul",
    "abscissa_diff_step_fp_add",
    "semaev_s3_ratio_fp_mul",
    "nonabelian_pgl2_mobius",
];

pub fn run_panel2_sweep(master_seed: u64) -> Vec<Panel2RungSummary> {
    let mut out = Vec::new();
    for &bits in &[12u32, 14, 16, 18] {
        for &stream in &["A", "A_prime"] {
            let matching: Vec<&Panel2CurveSpec> = PANEL2_CURVES
                .iter()
                .filter(|c| c.bits == bits && c.stream == stream)
                .collect();
            assert_eq!(matching.len(), 6);
            let mut agg = [[0usize; 6]; 6];
            for cspec in &matching {
                let s = evaluate_curve_zaslavsky_gains(cspec, master_seed);
                for fam in 0..6 {
                    for col in 0..6 {
                        agg[fam][col] += s[fam][col];
                    }
                }
            }
            let mut families = Vec::with_capacity(6);
            for (fam, &fname) in GAIN_FAMILY_NAMES.iter().enumerate() {
                let tot = agg[fam][0];
                let diam = agg[fam][1];
                let rel = agg[fam][2];
                let unbal_tot = agg[fam][3];
                let unbal_diam = agg[fam][4];
                let unbal_rel = unbal_tot - unbal_diam;
                let src_hits = agg[fam][5];
                families.push(Panel2FamilyMetrics {
                    family: fname,
                    total_fundamental_cycles: tot,
                    total_diamond_cycles: diam,
                    total_relation_cycles: rel,
                    unbalanced_total: unbal_tot,
                    unbalanced_diamond: unbal_diam,
                    unbalanced_relation: unbal_rel,
                    overall_imbalance_rate: (unbal_tot as f64) / (tot.max(1) as f64),
                    diamond_imbalance_rate: (unbal_diam as f64) / (diam.max(1) as f64),
                    relation_imbalance_rate: (unbal_rel as f64) / (rel.max(1) as f64),
                    source_inversion_recall: (src_hits as f64) / (rel.max(1) as f64),
                });
            }
            out.push(Panel2RungSummary {
                bits,
                stream,
                curves_tested: matching.len(),
                families,
            });
        }
    }
    out
}
