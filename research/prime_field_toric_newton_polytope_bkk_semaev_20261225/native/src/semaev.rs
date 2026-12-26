#![forbid(unsafe_code)]

use crate::fp::{
    EcFp, Fp3, Fp3Field, PolyFp, PtFp, fp_add, fp_legendre, fp_mul, fp_mul_counted, fp_neg, fp_sub,
    generate_prime_order_curve,
};
use crate::polytope::{
    Pt2, Pt3, convex_hull_2d, convex_hull_3d, mixed_volume_2d, mixed_volume_3d, normalized_area_2d,
};
use crate::toric_solver::{Poly2, Poly3};
use crate::SplitMix64;

/// Exact Semaev `S_3(x_1, x_2, x_3)` over `F_p` for `y^2 = x^3 + a*x + b`.
pub fn build_s3_poly3(p: u64, a: u64, b: u64) -> Poly3 {
    let mut s = Poly3::new(p);
    let m2 = fp_neg(2 % p, p);
    let m2a = fp_neg(fp_mul(2 % p, a, p), p);
    let m4b = fp_neg(fp_mul(4 % p, b, p), p);
    let a2 = fp_mul(a, a, p);

    // (x1 - x2)^2 x3^2 = x1^2 x3^2 - 2 x1 x2 x3^2 + x2^2 x3^2
    s.add_term(2, 0, 2, 1);
    s.add_term(1, 1, 2, m2);
    s.add_term(0, 2, 2, 1);
    // -2 ((x1 + x2)(x1 x2 + a) + 2 b) x3
    s.add_term(2, 1, 1, m2);
    s.add_term(1, 2, 1, m2);
    s.add_term(1, 0, 1, m2a);
    s.add_term(0, 1, 1, m2a);
    s.add_term(0, 0, 1, m4b);
    // (x1 x2 - a)^2 - 4 b (x1 + x2)
    s.add_term(2, 2, 0, 1);
    s.add_term(1, 1, 0, m2a);
    s.add_term(0, 0, 0, a2);
    s.add_term(1, 0, 0, m4b);
    s.add_term(0, 1, 0, m4b);
    s
}

/// Exact 2D slice `S_3(x_1, x_2, x_Q)` over `F_p`.
pub fn build_s3_slice_poly2(p: u64, a: u64, b: u64, xq: u64) -> Poly2 {
    let s3 = build_s3_poly3(p, a, b);
    let mut out = Poly2::new(p);
    for (&(i, j, k), &c) in &s3.terms {
        let xqk = crate::fp::fp_pow(xq, u64::from(k), p);
        out.add_term(i, j, fp_mul(c, xqk, p));
    }
    out
}

/// Exact `S_4(x_1, x_2, x_3, x_Q) = Res_z(S_3(x_1, x_2, z), S_3(x_3, x_Q, z))` over `F_p`
/// computed directly in exact 3D polynomial arithmetic (max degree 4 per variable).
pub fn build_s4_slice_poly3(p: u64, a: u64, b: u64, xq: u64) -> Poly3 {
    // S_3(x1, x2, z) = c2(x1,x2) z^2 + c1(x1,x2) z + c0(x1,x2)
    let mut c2 = Poly3::new(p);
    c2.add_term(2, 0, 0, 1);
    c2.add_term(1, 1, 0, fp_neg(2 % p, p));
    c2.add_term(0, 2, 0, 1);

    let mut c1 = Poly3::new(p);
    let m2 = fp_neg(2 % p, p);
    let m2a = fp_neg(fp_mul(2 % p, a, p), p);
    let m4b = fp_neg(fp_mul(4 % p, b, p), p);
    c1.add_term(2, 1, 0, m2);
    c1.add_term(1, 2, 0, m2);
    c1.add_term(1, 0, 0, m2a);
    c1.add_term(0, 1, 0, m2a);
    c1.add_term(0, 0, 0, m4b);

    let mut c0 = Poly3::new(p);
    c0.add_term(2, 2, 0, 1);
    c0.add_term(1, 1, 0, m2a);
    c0.add_term(0, 0, 0, fp_mul(a, a, p));
    c0.add_term(1, 0, 0, m4b);
    c0.add_term(0, 1, 0, m4b);

    // S_3(x3, xq, z) = d2(x3) z^2 + d1(x3) z + d0(x3)
    let xq2 = fp_mul(xq, xq, p);
    let mut d2 = Poly3::new(p);
    d2.add_term(0, 0, 2, 1);
    d2.add_term(0, 0, 1, fp_neg(fp_mul(2 % p, xq, p), p));
    d2.add_term(0, 0, 0, xq2);

    let mut d1 = Poly3::new(p);
    d1.add_term(0, 0, 2, fp_mul(m2, xq, p));
    d1.add_term(0, 0, 1, fp_add(fp_mul(m2, xq2, p), m2a, p));
    d1.add_term(0, 0, 0, fp_add(fp_mul(m2a, xq, p), m4b, p));

    let mut d0 = Poly3::new(p);
    d0.add_term(0, 0, 2, xq2);
    d0.add_term(0, 0, 1, fp_add(fp_mul(m2a, xq, p), m4b, p));
    d0.add_term(
        0,
        0,
        0,
        fp_add(fp_mul(a, a, p), fp_mul(m4b, xq, p), p),
    );

    // Exact 4x4 Sylvester determinant of two quadratics:
    // (c2 d0 - c0 d2)^2 - (c2 d1 - c1 d2)(c1 d0 - c0 d1)
    let mul3 = |u: &Poly3, v: &Poly3| -> Poly3 {
        let mut res = Poly3::new(p);
        for (&(i1, j1, k1), &v1) in &u.terms {
            for (&(i2, j2, k2), &v2) in &v.terms {
                res.add_term(i1 + i2, j1 + j2, k1 + k2, fp_mul(v1, v2, p));
            }
        }
        res
    };
    let sub3 = |u: &Poly3, v: &Poly3| -> Poly3 {
        let mut res = u.clone();
        for (&(i, j, k), &val) in &v.terms {
            res.add_term(i, j, k, fp_neg(val, p));
        }
        res
    };

    let t1 = sub3(&mul3(&c2, &d0), &mul3(&c0, &d2));
    let t2 = sub3(&mul3(&c2, &d1), &mul3(&c1, &d2));
    let t3 = sub3(&mul3(&c1, &d0), &mul3(&c0, &d1));
    sub3(&mul3(&t1, &t1), &mul3(&t2, &t3))
}

/// Evaluate `S_3(x1, x2, x3)` directly over `F_{p^3}`.
pub fn eval_s3_fp3(field: Fp3Field, a: Fp3, b: Fp3, x1: Fp3, x2: Fp3, x3: Fp3) -> Fp3 {
    let p = field.p;
    let two = Fp3::from_fp(2 % p);
    let four = Fp3::from_fp(4 % p);
    let diff = field.sub(x1, x2);
    let t1 = field.mul(field.mul(diff, diff), field.mul(x3, x3));
    let sum12 = field.add(x1, x2);
    let prod12 = field.mul(x1, x2);
    let mid = field.add(field.mul(sum12, field.add(prod12, a)), field.mul(two, b));
    let t2 = field.mul(two, field.mul(mid, x3));
    let pma = field.sub(prod12, a);
    let t3 = field.sub(field.mul(pma, pma), field.mul(four, field.mul(b, sum12)));
    field.add(field.sub(t1, t2), t3)
}

/// Exact `F_{p^3}` Weil-descent expansion of `S_3(x_1, x_2, x_3) = 0` into 3 `Poly3` equations over `F_p`.
/// Supports both:
/// - `3-line` parameterization: `x_i = alpha_i * u_i + beta_i` (`u_1, u_2, u_3 in F_p`)
/// - `fixed-target` parameterization: `x_1 = u_0 + u_1 * t`, `x_2 = v_0`, `x_3 = x_Q` (`u_0, u_1, v_0 in F_p`)
pub fn weil_descent_s3_fp3_polytopes(
    p: u64,
    rng: &mut SplitMix64,
) -> (WeilDescentAuditRow, WeilDescentAuditRow) {
    let field = Fp3Field::new(p);
    let a = Fp3::new(
        rng.next_nonzero_fp(p),
        rng.next_nonzero_fp(p),
        rng.next_nonzero_fp(p),
    );
    let b = Fp3::new(
        rng.next_nonzero_fp(p),
        rng.next_nonzero_fp(p),
        rng.next_nonzero_fp(p),
    );

    // Helper: polynomial arithmetic over F_{p^3}[u1, u2, u3] represented as BTreeMap<(u32,u32,u32), Fp3>
    type Poly3Ext = std::collections::BTreeMap<(u32, u32, u32), Fp3>;
    let add_ext = |u: &Poly3Ext, v: &Poly3Ext| -> Poly3Ext {
        let mut out = u.clone();
        for (&k, &val) in v {
            let cur = out.get(&k).copied().unwrap_or(Fp3::ZERO);
            let s = field.add(cur, val);
            if s.is_zero() {
                out.remove(&k);
            } else {
                out.insert(k, s);
            }
        }
        out
    };
    let sub_ext = |u: &Poly3Ext, v: &Poly3Ext| -> Poly3Ext {
        let mut out = u.clone();
        for (&k, &val) in v {
            let cur = out.get(&k).copied().unwrap_or(Fp3::ZERO);
            let s = field.sub(cur, val);
            if s.is_zero() {
                out.remove(&k);
            } else {
                out.insert(k, s);
            }
        }
        out
    };
    let mul_ext = |u: &Poly3Ext, v: &Poly3Ext| -> Poly3Ext {
        let mut out: Poly3Ext = Poly3Ext::new();
        for (&(i1, j1, k1), &v1) in u {
            for (&(i2, j2, k2), &v2) in v {
                let prod = field.mul(v1, v2);
                if prod.is_zero() {
                    continue;
                }
                let key = (i1 + i2, j1 + j2, k1 + k2);
                let cur = out.get(&key).copied().unwrap_or(Fp3::ZERO);
                let s = field.add(cur, prod);
                if s.is_zero() {
                    out.remove(&key);
                } else {
                    out.insert(key, s);
                }
            }
        }
        out
    };
    let scale_ext = |u: &Poly3Ext, sc: Fp3| -> Poly3Ext {
        let mut out = Poly3Ext::new();
        for (&k, &v) in u {
            let prod = field.mul(v, sc);
            if !prod.is_zero() {
                out.insert(k, prod);
            }
        }
        out
    };
    let const_ext = |c: Fp3| -> Poly3Ext {
        let mut out = Poly3Ext::new();
        if !c.is_zero() {
            out.insert((0, 0, 0), c);
        }
        out
    };

    let build_s3_ext = |x1: &Poly3Ext, x2: &Poly3Ext, x3: &Poly3Ext| -> [Poly3; 3] {
        let two = Fp3::from_fp(2 % p);
        let four = Fp3::from_fp(4 % p);
        let diff = sub_ext(x1, x2);
        let t1 = mul_ext(&mul_ext(&diff, &diff), &mul_ext(x3, x3));
        let sum12 = add_ext(x1, x2);
        let prod12 = mul_ext(x1, x2);
        let mid = add_ext(
            &mul_ext(&sum12, &add_ext(&prod12, &const_ext(a))),
            &const_ext(field.mul(two, b)),
        );
        let t2 = scale_ext(&mul_ext(&mid, x3), two);
        let pma = sub_ext(&prod12, &const_ext(a));
        let t3 = sub_ext(&mul_ext(&pma, &pma), &scale_ext(&sum12, field.mul(four, b)));
        let total = add_ext(&sub_ext(&t1, &t2), &t3);

        let mut coords = [Poly3::new(p), Poly3::new(p), Poly3::new(p)];
        for (&(i, j, k), &val) in &total {
            for (coord, poly) in coords.iter_mut().enumerate() {
                poly.add_term(i, j, k, val.c[coord]);
            }
        }
        coords
    };

    // Setup 1: 3-line Weil descent x_i = alpha_i * u_i (three 1D F_p-subspaces in F_{p^3}, preserving Newt(S_3))
    let mut x1 = Poly3Ext::new();
    x1.insert(
        (1, 0, 0),
        Fp3::new(rng.next_nonzero_fp(p), rng.next_nonzero_fp(p), rng.next_nonzero_fp(p)),
    );
    let mut x2 = Poly3Ext::new();
    x2.insert(
        (0, 1, 0),
        Fp3::new(rng.next_nonzero_fp(p), 0, rng.next_nonzero_fp(p)),
    );
    let mut x3 = Poly3Ext::new();
    x3.insert(
        (0, 0, 1),
        Fp3::new(0, rng.next_nonzero_fp(p), rng.next_nonzero_fp(p)),
    );

    let f_lines = build_s3_ext(&x1, &x2, &x3);
    let mv_lines = mixed_volume_3d(
        &f_lines[0].newton_polytope(),
        &f_lines[1].newton_polytope(),
        &f_lines[2].newton_polytope(),
    );
    let bez_lines = u128::from(f_lines[0].total_degree())
        * u128::from(f_lines[1].total_degree())
        * u128::from(f_lines[2].total_degree());

    let row_lines = WeilDescentAuditRow {
        p,
        mode: "fp3_s3_3line".to_string(),
        monomial_counts: [
            f_lines[0].terms.len(),
            f_lines[1].terms.len(),
            f_lines[2].terms.len(),
        ],
        total_degrees: [
            f_lines[0].total_degree(),
            f_lines[1].total_degree(),
            f_lines[2].total_degree(),
        ],
        bezout: bez_lines,
        mixed_volume: mv_lines,
        bkk_compression: (bez_lines as f64) / (mv_lines as f64),
    };

    // Setup 2: Fixed-target Weil descent S_3(u_0 + u_1 * t, v_0, x_Q) = 0
    let mut y1 = Poly3Ext::new();
    y1.insert((1, 0, 0), Fp3::new(1, 0, 0));
    y1.insert((0, 1, 0), Fp3::new(0, 1, 0));
    let mut y2 = Poly3Ext::new();
    y2.insert((0, 0, 1), Fp3::new(1, 0, 0));
    let xq = Fp3::new(
        rng.next_nonzero_fp(p),
        rng.next_nonzero_fp(p),
        rng.next_nonzero_fp(p),
    );
    let y3 = const_ext(xq);
    let f_tgt = build_s3_ext(&y1, &y2, &y3);
    let mv_tgt = mixed_volume_3d(
        &f_tgt[0].newton_polytope(),
        &f_tgt[1].newton_polytope(),
        &f_tgt[2].newton_polytope(),
    );
    let bez_tgt = u128::from(f_tgt[0].total_degree())
        * u128::from(f_tgt[1].total_degree())
        * u128::from(f_tgt[2].total_degree());

    let row_tgt = WeilDescentAuditRow {
        p,
        mode: "fp3_s3_fixed_target".to_string(),
        monomial_counts: [
            f_tgt[0].terms.len(),
            f_tgt[1].terms.len(),
            f_tgt[2].terms.len(),
        ],
        total_degrees: [
            f_tgt[0].total_degree(),
            f_tgt[1].total_degree(),
            f_tgt[2].total_degree(),
        ],
        bezout: bez_tgt,
        mixed_volume: mv_tgt,
        bkk_compression: (bez_tgt as f64) / (mv_tgt as f64),
    };

    (row_lines, row_tgt)
}

#[derive(Clone, Debug)]
pub struct WeilDescentAuditRow {
    pub p: u64,
    pub mode: String,
    pub monomial_counts: [usize; 3],
    pub total_degrees: [u32; 3],
    pub bezout: u128,
    pub mixed_volume: u128,
    pub bkk_compression: f64,
}

/// Exact Newton Polytope Census entry for `S_3`, `S_3|_{x_Q}`, or `S_4|_{x_Q}`.
#[derive(Clone, Debug)]
pub struct PolytopeCensusEntry {
    pub curve_family: String,
    pub poly_name: String,
    pub dim: u32,
    pub monomials: usize,
    pub extreme_vertices: usize,
    pub total_degree: u32,
    pub normalized_vol: u128,
    pub dense_simplex_vol: u128,
    pub cube_vol: u128,
    pub ratio_vs_dense: f64,
    pub corner_max_present: bool,
}

#[derive(Clone, Debug)]
pub struct FactorBaseMvRow {
    pub curve_family: String,
    pub fb_size: u64,
    pub mv2_s3_slice: u128,
    pub bez2_s3_slice: u128,
    pub mv3_s3: u128,
    pub bez3_s3: u128,
    pub mv3_s4_slice: u128,
    pub bez3_s4_slice: u128,
}

pub fn run_polytope_census_and_fb_scaling(
    fb_sizes: &[u64],
) -> (Vec<PolytopeCensusEntry>, Vec<FactorBaseMvRow>) {
    let p = 65521u64;
    let xq = 12345u64;
    let families = [
        ("generic_ab_nonzero", 7u64, 13u64),
        ("j0_a_zero", 0u64, 13u64),
        ("j1728_b_zero", 7u64, 0u64),
    ];

    let mut census = Vec::new();
    let mut fb_rows = Vec::new();

    for &(fam_name, a, b) in &families {
        let s3 = build_s3_poly3(p, a, b);
        let h_s3 = convex_hull_3d(&s3.newton_polytope());
        let d_s3 = u128::from(s3.total_degree());
        census.push(PolytopeCensusEntry {
            curve_family: fam_name.to_string(),
            poly_name: "Newt(S_3)".to_string(),
            dim: 3,
            monomials: s3.terms.len(),
            extreme_vertices: h_s3.extreme_vertices.len(),
            total_degree: s3.total_degree(),
            normalized_vol: h_s3.normalized_volume,
            dense_simplex_vol: d_s3.pow(3),
            cube_vol: 6 * 8,
            ratio_vs_dense: (d_s3.pow(3) as f64) / (h_s3.normalized_volume as f64),
            corner_max_present: s3.terms.contains_key(&(2, 2, 2)),
        });

        let s3_2d = build_s3_slice_poly2(p, a, b, xq);
        let pts_2d = s3_2d.newton_polytope();
        let h_2d = convex_hull_2d(&pts_2d);
        let area2 = normalized_area_2d(&pts_2d);
        let d_2d = u128::from(s3_2d.total_degree());
        census.push(PolytopeCensusEntry {
            curve_family: fam_name.to_string(),
            poly_name: "Newt(S_3|x_Q)".to_string(),
            dim: 2,
            monomials: s3_2d.terms.len(),
            extreme_vertices: h_2d.len(),
            total_degree: s3_2d.total_degree(),
            normalized_vol: area2,
            dense_simplex_vol: d_2d * d_2d,
            cube_vol: 8,
            ratio_vs_dense: ((d_2d * d_2d) as f64) / (area2 as f64),
            corner_max_present: s3_2d.terms.contains_key(&(2, 2)),
        });

        let s4 = build_s4_slice_poly3(p, a, b, xq);
        let h_s4 = convex_hull_3d(&s4.newton_polytope());
        let d_s4 = u128::from(s4.total_degree());
        census.push(PolytopeCensusEntry {
            curve_family: fam_name.to_string(),
            poly_name: "Newt(S_4|x_Q)".to_string(),
            dim: 3,
            monomials: s4.terms.len(),
            extreme_vertices: h_s4.extreme_vertices.len(),
            total_degree: s4.total_degree(),
            normalized_vol: h_s4.normalized_volume,
            dense_simplex_vol: d_s4.pow(3),
            cube_vol: 6 * 64,
            ratio_vs_dense: (d_s4.pow(3) as f64) / (h_s4.normalized_volume as f64),
            corner_max_present: s4.terms.contains_key(&(4, 4, 4)),
        });

        let s3_pts = s3.newton_polytope();
        let s4_pts = s4.newton_polytope();
        for &fb in fb_sizes {
            let seg2 = vec![Pt2::new(0, 0), Pt2::new(fb as i64, 0)];
            let mv2 = mixed_volume_2d(&pts_2d, &seg2);
            let seg3_1 = vec![Pt3::new(0, 0, 0), Pt3::new(fb as i64, 0, 0)];
            let seg3_2 = vec![Pt3::new(0, 0, 0), Pt3::new(0, fb as i64, 0)];
            let mv3_s3 = mixed_volume_3d(&s3_pts, &seg3_1, &seg3_2);
            let mv3_s4 = mixed_volume_3d(&s4_pts, &seg3_1, &seg3_2);
            fb_rows.push(FactorBaseMvRow {
                curve_family: fam_name.to_string(),
                fb_size: fb,
                mv2_s3_slice: mv2,
                bez2_s3_slice: 4 * u128::from(fb),
                mv3_s3,
                bez3_s3: 4 * u128::from(fb) * u128::from(fb),
                mv3_s4_slice: mv3_s4,
                bez3_s4_slice: 12 * u128::from(fb) * u128::from(fb),
            });
        }
    }

    (census, fb_rows)
}

/// Exact BKK sharpness & face-system non-degeneracy summary across `9,600` cold `E(F_p)` instances.
#[derive(Clone, Debug)]
pub struct BkkSharpnessSummary {
    pub total_curves: usize,
    pub total_cold_instances: usize,
    pub fb_size: usize,
    pub mv_per_instance: usize,
    pub cold_exact_bkk_sharp_count: usize,
    pub cold_exact_bkk_sharp_rate: f64,
    pub cold_face_inf_drops: usize,
    pub cold_face_zero_drops: usize,
    pub null_exact_bkk_sharp_count: usize,
    pub null_exact_bkk_sharp_rate: f64,
    pub cold_mean_fp_torus_ratio: f64,
    pub cold_std_fp_torus_ratio: f64,
    pub null_mean_fp_torus_ratio: f64,
    pub null_std_fp_torus_ratio: f64,
    pub welch_z_fp_torus_ratio: f64,
    pub max_roots_exceeding_mv: usize,
}

/// Evaluate quadratic in `x_2`: `c2 * x_2^2 + c1 * x_2 + c0 = 0 mod p` for fixed `x_1 = b`.
/// Returns `(alg_closure_torus_roots_count, fp_torus_roots_count, inf_drop, zero_drop)`.
fn fiber_torus_roots_quadratic(c2: u64, c1: u64, c0: u64, p: u64) -> (usize, usize, bool, bool) {
    if c2 == 0 {
        if c1 == 0 {
            return (0, 0, true, c0 == 0);
        }
        // Degree dropped from 2 to 1 (1 root escaped to infinity).
        if c0 == 0 {
            return (0, 0, true, true);
        }
        return (1, 1, true, false);
    }
    if c0 == 0 {
        // x_2 = 0 is a root (escaped torus along x_2 = 0 face).
        if c1 == 0 {
            return (0, 0, false, true);
        }
        return (1, 1, false, true);
    }
    // Generic non-degenerate quadratic with c2 != 0, c0 != 0 -> exactly 2 roots in overline(F_p)^*!
    let disc = fp_sub(fp_mul(c1, c1, p), fp_mul(4 % p, fp_mul(c2, c0, p), p), p);
    let fp_roots = match fp_legendre(disc, p) {
        1 => 2,
        0 => 1,
        _ => 0,
    };
    (2, fp_roots, false, false)
}

/// Run the `9,600`-instance BKK sharpness & face-system non-degeneracy audit on cold `E(F_p)`
/// (`12b..20b`) vs matched random sparse polynomials with identical `Newt(S_3|_{x_Q})` support.
pub fn run_bkk_sharpness_audit(
    bit_lengths: &[u32],
    curves_per_bit: usize,
    trials_per_curve: usize,
    fb_size: usize,
    curve_rng: &mut SplitMix64,
    trial_rng: &mut SplitMix64,
) -> BkkSharpnessSummary {
    let mut curves: Vec<EcFp> = Vec::new();
    for &bits in bit_lengths {
        for _ in 0..curves_per_bit {
            curves.push(generate_prime_order_curve(bits, curve_rng));
        }
    }

    let mv = 2 * fb_size;
    let mut total_inst = 0usize;
    let mut cold_sharp = 0usize;
    let mut cold_inf_drops = 0usize;
    let mut cold_zero_drops = 0usize;
    let mut null_sharp = 0usize;
    let mut max_viol = 0usize;

    let mut cold_ratios: Vec<f64> = Vec::with_capacity(curves.len() * trials_per_curve);
    let mut null_ratios: Vec<f64> = Vec::with_capacity(curves.len() * trials_per_curve);

    for curve in &curves {
        let p = curve.p;
        let g = curve.generator();
        let a = curve.a;
        let b = curve.b;

        for _ in 0..trials_per_curve {
            let k = 1 + trial_rng.next_range(curve.order - 1);
            let q_pt = curve.mul(g, k);
            let PtFp::Aff(xq, _) = q_pt else {
                continue;
            };
            // Deterministic offset interval factor base x_1 in [offset, offset + fb_size - 1]
            let offset = 1 + trial_rng.next_range(p - (fb_size as u64) - 2);
            let mut cold_alg_roots = 0usize;
            let mut cold_fp_roots = 0usize;
            let mut had_inf_drop = false;
            let mut had_zero_drop = false;

            // Matched random sparse polynomial with identical Newt(S_3|_{x_Q}) = [0,2]^2 support
            let mut rc = [[0u64; 3]; 3];
            for row in &mut rc {
                for cell in row.iter_mut() {
                    *cell = trial_rng.next_nonzero_fp(p);
                }
            }
            let mut null_alg_roots = 0usize;
            let mut null_fp_roots = 0usize;

            for idx in 0..fb_size {
                let x1 = offset + (idx as u64);
                // S_3(x1, x2, xq) as quadratic in x2:
                let c2 = {
                    let d = fp_sub(x1, xq, p);
                    fp_mul(d, d, p)
                };
                let c1 = {
                    let s = fp_add(x1, xq, p);
                    let prod = fp_mul(x1, xq, p);
                    let inner = fp_add(fp_mul(s, fp_add(prod, a, p), p), fp_mul(2 % p, b, p), p);
                    fp_neg(fp_mul(2 % p, inner, p), p)
                };
                let c0 = {
                    let pm = fp_sub(fp_mul(x1, xq, p), a, p);
                    fp_sub(
                        fp_mul(pm, pm, p),
                        fp_mul(4 % p, fp_mul(b, fp_add(x1, xq, p), p), p),
                        p,
                    )
                };
                let (ar, fr, idr, zdr) = fiber_torus_roots_quadratic(c2, c1, c0, p);
                cold_alg_roots += ar;
                cold_fp_roots += fr;
                had_inf_drop |= idr;
                had_zero_drop |= zdr;

                // Matched random sparse polynomial evaluated at x1:
                let x1_2 = fp_mul(x1, x1, p);
                let nc2 = fp_add(
                    fp_add(rc[0][2], fp_mul(rc[1][2], x1, p), p),
                    fp_mul(rc[2][2], x1_2, p),
                    p,
                );
                let nc1 = fp_add(
                    fp_add(rc[0][1], fp_mul(rc[1][1], x1, p), p),
                    fp_mul(rc[2][1], x1_2, p),
                    p,
                );
                let nc0 = fp_add(
                    fp_add(rc[0][0], fp_mul(rc[1][0], x1, p), p),
                    fp_mul(rc[2][0], x1_2, p),
                    p,
                );
                let (nar, nfr, _, _) = fiber_torus_roots_quadratic(nc2, nc1, nc0, p);
                null_alg_roots += nar;
                null_fp_roots += nfr;
            }

            if cold_alg_roots == mv {
                cold_sharp += 1;
            }
            if had_inf_drop {
                cold_inf_drops += 1;
            }
            if had_zero_drop {
                cold_zero_drops += 1;
            }
            if null_alg_roots == mv {
                null_sharp += 1;
            }
            if cold_alg_roots > mv || cold_fp_roots > mv || null_alg_roots > mv {
                max_viol += 1;
            }
            cold_ratios.push((cold_fp_roots as f64) / (mv as f64));
            null_ratios.push((null_fp_roots as f64) / (mv as f64));
            total_inst += 1;
        }
    }

    let n = total_inst as f64;
    let mean = |v: &[f64]| v.iter().sum::<f64>() / (v.len() as f64);
    let var = |v: &[f64], m: f64| {
        v.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / ((v.len() - 1) as f64)
    };
    let cm = mean(&cold_ratios);
    let nm = mean(&null_ratios);
    let cv = var(&cold_ratios, cm);
    let nv = var(&null_ratios, nm);
    let se = ((cv + nv) / n).sqrt();
    let z = if se > 0.0 { (cm - nm) / se } else { 0.0 };

    BkkSharpnessSummary {
        total_curves: curves.len(),
        total_cold_instances: total_inst,
        fb_size,
        mv_per_instance: mv,
        cold_exact_bkk_sharp_count: cold_sharp,
        cold_exact_bkk_sharp_rate: (cold_sharp as f64) / n,
        cold_face_inf_drops: cold_inf_drops,
        cold_face_zero_drops: cold_zero_drops,
        null_exact_bkk_sharp_count: null_sharp,
        null_exact_bkk_sharp_rate: (null_sharp as f64) / n,
        cold_mean_fp_torus_ratio: cm,
        cold_std_fp_torus_ratio: cv.sqrt(),
        null_mean_fp_torus_ratio: nm,
        null_std_fp_torus_ratio: nv.sqrt(),
        welch_z_fp_torus_ratio: z,
        max_roots_exceeding_mv: max_viol,
    }
}

/// Exact banded sparse Sylvester resultant `Res_{x_1}(S_3(x_1, x_2, x_R), Phi_B(x_1))` of degree `2 |B|`
/// evaluated at `x_2 = y` via exact polynomial remainder `Phi_B(x_1) mod (c_2 x_1^2 + c_1 x_1 + c_0)`,
/// which is algebraically identical to banded Gaussian elimination on the `(|B|+2) x (|B|+2)` Sylvester matrix.
pub fn eval_s3_phi_resultant_sparse(
    phi_b: &PolyFp,
    c2: u64,
    c1: u64,
    c0: u64,
    p: u64,
    fmuls: &mut u64,
) -> u64 {
    let d = phi_b.degree().unwrap_or(0);
    if c2 == 0 {
        return 0;
    }
    // Exact subresultant/Sylvester elimination of degree-d Phi_B by quadratic q(x) = c2 x^2 + c1 x + c0:
    // Res(q, Phi_B) = c2^d * Res(monic q, Phi_B) = c2^d * (r0^2 - r0*r1*(c1/c2) + r1^2*(c0/c2))
    let inv_c2 = crate::fp::fp_inv(c2, p);
    let q1 = fp_mul_counted(c1, inv_c2, p, fmuls);
    let q0 = fp_mul_counted(c0, inv_c2, p, fmuls);
    // Horner reduction of Phi_B(x) mod (x^2 + q1 x + q0): maintain (r1 * x + r0)
    let mut r1 = 0u64;
    let mut r0 = 0u64;
    for &coeff in phi_b.coeffs.iter().rev() {
        // Multiply (r1 x + r0) by x = r1 x^2 + r0 x == (r0 - r1 q1) x + (-r1 q0)
        let new_r1 = fp_sub(r0, fp_mul_counted(r1, q1, p, fmuls), p);
        let new_r0 = fp_sub(coeff, fp_mul_counted(r1, q0, p, fmuls), p);
        r1 = new_r1;
        r0 = new_r0;
    }
    // Resultant of (x^2 + q1 x + q0) and (r1 x + r0) is r0^2 - q1 r0 r1 + q0 r1^2
    let r0_sq = fp_mul_counted(r0, r0, p, fmuls);
    let r1_sq = fp_mul_counted(r1, r1, p, fmuls);
    let cross = fp_mul_counted(q1, fp_mul_counted(r0, r1, p, fmuls), p, fmuls);
    let res_monic = fp_add(
        fp_sub(r0_sq, cross, p),
        fp_mul_counted(q0, r1_sq, p, fmuls),
        p,
    );
    let c2_pow = crate::fp::fp_pow(c2, d as u64, p);
    fp_mul_counted(c2_pow, res_monic, p, fmuls)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_s3_s4_census_and_weil_descent() {
        let (census, fb_rows) = run_polytope_census_and_fb_scaling(&[4, 8, 16]);
        let gen_s3 = census
            .iter()
            .find(|e| e.curve_family == "generic_ab_nonzero" && e.poly_name == "Newt(S_3)")
            .unwrap();
        assert_eq!(gen_s3.monomials, 13);
        assert_eq!(gen_s3.extreme_vertices, 7);
        assert_eq!(gen_s3.normalized_vol, 28);
        assert!(!gen_s3.corner_max_present);

        let j0_s3 = census
            .iter()
            .find(|e| e.curve_family == "j0_a_zero" && e.poly_name == "Newt(S_3)")
            .unwrap();
        assert_eq!(j0_s3.normalized_vol, 27);

        let j1728_s3 = census
            .iter()
            .find(|e| e.curve_family == "j1728_b_zero" && e.poly_name == "Newt(S_3)")
            .unwrap();
        assert_eq!(j1728_s3.normalized_vol, 16);

        for row in &fb_rows {
            assert_eq!(row.mv2_s3_slice, 2 * u128::from(row.fb_size));
            assert_eq!(
                row.mv3_s3,
                2 * u128::from(row.fb_size) * u128::from(row.fb_size)
            );
            assert_eq!(
                row.mv3_s4_slice,
                4 * u128::from(row.fb_size) * u128::from(row.fb_size)
            );
        }

        // Check F_{p^3} Weil descent MV is O(1) < 64
        let mut rng = SplitMix64::new(999);
        let (r1, r2) = weil_descent_s3_fp3_polytopes(101, &mut rng);
        assert_eq!(r1.mixed_volume, 28);
        assert!(r2.mixed_volume <= 24);
        assert_eq!(r1.bezout, 64);
        assert_eq!(r2.bezout, 64);
    }

    #[test]
    fn test_s3_and_s4_vanish_on_curve_sums() {
        let mut rng = SplitMix64::new(31415);
        let c = generate_prime_order_curve(12, &mut rng);
        let g = c.generator();
        let p1 = c.mul(g, 5);
        let p2 = c.mul(g, 11);
        let p3 = c.mul(g, 23);
        let q2 = c.add(p1, p2);
        let q3 = c.add(q2, p3);
        if let (
            PtFp::Aff(x1, _),
            PtFp::Aff(x2, _),
            PtFp::Aff(x3, _),
            PtFp::Aff(xq2, _),
            PtFp::Aff(xq3, _),
        ) = (p1, p2, p3, q2, q3)
        {
            let s3 = build_s3_poly3(c.p, c.a, c.b);
            assert_eq!(s3.eval(x1, x2, xq2), 0);
            let s4 = build_s4_slice_poly3(c.p, c.a, c.b, xq3);
            assert_eq!(s4.eval(x1, x2, x3), 0);
        } else {
            panic!("unexpected point at infinity");
        }
    }
}
