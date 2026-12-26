#![forbid(unsafe_code)]

use crate::ec::{Curve, Point};
use crate::field::{ExtField, Fpn};

#[derive(Clone, Debug)]
pub struct CoverResult {
    pub label: String,
    pub q: u64,
    pub genus: usize,
    pub ram_count: usize,
    pub curve_a: u64,
    pub curve_b: u64,
    pub line_lam: u64,
    pub line_c0: u64,
    pub p_e: Vec<i64>,
    pub point_counts: Vec<u64>,
    pub l_poly: Vec<i64>,
    pub pe_divides_pc: bool,
    pub quotient: Vec<i64>,
    pub max_root_err: f64,
    pub weil_ok: bool,
}

/// Compute L-polynomial coefficients [c_0, c_1, ..., c_{2g}] of P_C(T) = prod (1 - alpha_i T)
/// from point counts N_1, ..., N_g using Newton identities and the functional equation
/// c_{2g - i} = q^{g - i} * c_i.
pub fn l_poly_from_counts(q: u64, g: usize, counts: &[u64]) -> Vec<i64> {
    assert_eq!(counts.len(), g);
    let mut s = vec![0i128; g + 1];
    let mut qpow = 1i128;
    for k in 1..=g {
        qpow *= q as i128;
        s[k] = qpow + 1 - counts[k - 1] as i128;
    }
    // Elementary symmetric polynomials e_0 = 1, e_k = (1/k) * sum_{j=1}^k (-1)^{j-1} e_{k-j} s_j
    // and P_C(T) = sum_{k=0}^{2g} (-1)^k e_k T^k
    let mut e = vec![0i128; g + 1];
    e[0] = 1;
    for k in 1..=g {
        let mut sum = 0i128;
        for j in 1..=k {
            let sign = if (j - 1) % 2 == 0 { 1i128 } else { -1i128 };
            sum += sign * e[k - j] * s[j];
        }
        assert!(sum % (k as i128) == 0, "Newton identity non-integer at k={k}: {sum}");
        e[k] = sum / (k as i128);
    }
    let mut c = vec![0i64; 2 * g + 1];
    for k in 0..=g {
        let sign = if k % 2 == 0 { 1i128 } else { -1i128 };
        c[k] = (sign * e[k]) as i64;
    }
    let mut q_fac = 1i128;
    for i in (0..g).rev() {
        q_fac *= q as i128;
        c[2 * g - i] = (c[i] as i128 * q_fac) as i64;
    }
    c
}

/// Exact polynomial division a(T) / b(T) in Z[T] (ascending degree).
/// Returns Some(quotient) iff b divides a exactly with zero remainder.
pub fn poly_div_exact_z(a: &[i64], b: &[i64]) -> Option<Vec<i64>> {
    if b.is_empty() || *b.last().unwrap() == 0 {
        return None;
    }
    if a.len() < b.len() {
        return None;
    }
    let mut rem: Vec<i128> = a.iter().map(|&x| x as i128).collect();
    let b_lead = *b.last().unwrap() as i128;
    let q_len = a.len() - b.len() + 1;
    let mut quot = vec![0i64; q_len];
    for i in (0..q_len).rev() {
        let cur = rem[i + b.len() - 1];
        if cur % b_lead != 0 {
            return None;
        }
        let q_i = cur / b_lead;
        quot[i] = q_i as i64;
        for (j, &bj) in b.iter().enumerate() {
            rem[i + j] -= q_i * bj as i128;
        }
    }
    if rem.iter().all(|&r| r == 0) {
        Some(quot)
    } else {
        None
    }
}

/// Verify all complex roots of P(T) (ascending degree) lie on |T| = q^{-1/2}
/// using Durand-Kerner iteration. Returns (ok, max_abs_error).
pub fn verify_weil_roots(poly: &[i64], q: u64) -> (bool, f64) {
    let deg = poly.len() - 1;
    if deg == 0 {
        return (true, 0.0);
    }
    let lead = poly[deg] as f64;
    let coeffs: Vec<f64> = poly.iter().map(|&c| (c as f64) / lead).collect();
    let target_r = (q as f64).powf(-0.5);

    // Initialize roots on slightly perturbed circle of radius target_r
    let mut roots: Vec<(f64, f64)> = (0..deg)
        .map(|k| {
            let ang = 2.0 * std::f64::consts::PI * (k as f64) / (deg as f64) + 0.37;
            let rad = target_r * (1.0 + 0.07 * ((k as f64).sin()));
            (rad * ang.cos(), rad * ang.sin())
        })
        .collect();

    let eval_c = |z: (f64, f64)| -> (f64, f64) {
        let mut acc = (coeffs[deg], 0.0);
        for &c in coeffs[..deg].iter().rev() {
            acc = (acc.0 * z.0 - acc.1 * z.1 + c, acc.0 * z.1 + acc.1 * z.0);
        }
        acc
    };

    for _ in 0..4000 {
        let mut max_step = 0.0f64;
        for i in 0..deg {
            let fz = eval_c(roots[i]);
            let mut denom = (1.0, 0.0);
            for j in 0..deg {
                if i == j {
                    continue;
                }
                let dr = roots[i].0 - roots[j].0;
                let di = roots[i].1 - roots[j].1;
                denom = (denom.0 * dr - denom.1 * di, denom.0 * di + denom.1 * dr);
            }
            let norm2 = denom.0 * denom.0 + denom.1 * denom.1;
            if norm2 < 1e-30 {
                continue;
            }
            let step = (
                (fz.0 * denom.0 + fz.1 * denom.1) / norm2,
                (fz.1 * denom.0 - fz.0 * denom.1) / norm2,
            );
            roots[i].0 -= step.0;
            roots[i].1 -= step.1;
            max_step = max_step.max((step.0 * step.0 + step.1 * step.1).sqrt());
        }
        if max_step < 1e-13 {
            break;
        }
    }

    let mut max_err = 0.0f64;
    for r in roots {
        let mag = (r.0 * r.0 + r.1 * r.1).sqrt();
        max_err = max_err.max((mag - target_r).abs());
    }
    (max_err < 1e-6, max_err)
}

/// Count points on superelliptic genus-2 curve y^3 = (x - r1)(x - r2)(x - r3)^2 over F_{q^k}.
fn count_trigonal_g2(f: &ExtField, r1: u64, r2: u64, r3: u64) -> u64 {
    let e1 = f.embed_fp(r1);
    let e2 = f.embed_fp(r2);
    let e3 = f.embed_fp(r3);
    // Point at infinity is totally ramified (deg = 4, gcd(3, 4) = 1) => 1 point.
    let mut n = 1u64;
    for idx in 0..f.order {
        let x = f.elem_from_index(idx);
        let d1 = f.sub(x, e1);
        let d2 = f.sub(x, e2);
        let d3 = f.sub(x, e3);
        let val = f.mul(f.mul(d1, d2), f.sqr(d3));
        n += f.cube_root_count(val);
    }
    n
}

/// Count points on cyclic d = 3 cover C : z^3 = y - lam*x - c0 of E : y^2 = x^3 + a*x + b
/// over F_{q^k}. The line ell(x, y) = y - lam*x - c0 has a pole of order 3 at O_E
/// with leading term 1 in uniformizer t = x/y, so above O_E there are gcd(3, q^k - 1) points.
fn count_cyclic3_on_elliptic(f: &ExtField, a: u64, b: u64, lam: u64, c0: u64) -> u64 {
    let curve = Curve {
        a: f.embed_fp(a),
        b: f.embed_fp(b),
    };
    let e_lam = f.embed_fp(lam);
    let e_c0 = f.embed_fp(c0);
    // Points above O_E
    let mut n = if (f.order - 1).is_multiple_of(3) { 3u64 } else { 1u64 };
    for idx in 0..f.order {
        let x = f.elem_from_index(idx);
        let rhs = curve.eval_rhs(f, x);
        if rhs.is_zero() {
            let ell_val = f.sub(f.sub(Fpn::ZERO, f.mul(e_lam, x)), e_c0);
            n += f.cube_root_count(ell_val);
        } else if f.legendre(rhs) == 1 {
            let y = crate::ec::tonelli_shanks(f, rhs).unwrap();
            let neg_y = f.neg(y);
            let ell1 = f.sub(f.sub(y, f.mul(e_lam, x)), e_c0);
            let ell2 = f.sub(f.sub(neg_y, f.mul(e_lam, x)), e_c0);
            n += f.cube_root_count(ell1);
            n += f.cube_root_count(ell2);
        }
    }
    n
}

/// Find an ordinary elliptic curve E / F_q with points for g = 3 tangent cover and g = 4 secant cover.
pub fn run_d3_cover_family(q: u64) -> Vec<CoverResult> {
    let f1 = ExtField::new(q, 1);
    let mut out = Vec::new();

    // 1. Genus-2 trigonal superelliptic reference y^3 = (x - 0)(x - 1)(x - 2)^2
    let mut n_g2 = Vec::new();
    for k in 1..=2 {
        let fk = ExtField::new(q, k);
        n_g2.push(count_trigonal_g2(&fk, 0, 1, 2));
    }
    let l_g2 = l_poly_from_counts(q, 2, &n_g2);
    let (weil_ok_g2, err_g2) = verify_weil_roots(&l_g2, q);
    out.push(CoverResult {
        label: "g2_trigonal_superelliptic".to_string(),
        q,
        genus: 2,
        ram_count: 4,
        curve_a: 0,
        curve_b: 0,
        line_lam: 0,
        line_c0: 0,
        p_e: vec![1],
        point_counts: n_g2,
        l_poly: l_g2.clone(),
        pe_divides_pc: true,
        quotient: l_g2,
        max_root_err: err_g2,
        weil_ok: weil_ok_g2,
    });

    // Find an ordinary non-special curve E(F_q) with >= 6 rational points
    let mut chosen: Option<(u64, u64, u64, Vec<Point>)> = None;
    'search: for a in 1..q {
        for b in 1..q {
            let c = Curve {
                a: f1.embed_fp(a),
                b: f1.embed_fp(b),
            };
            if !c.is_nonsingular(&f1) {
                continue;
            }
            let n_e = c.count_points_exact(&f1);
            let trace = (q as i64) + 1 - (n_e as i64);
            if trace % (q as i64) == 0 {
                continue; // skip supersingular
            }
            let mut pts = Vec::new();
            for x in 0..q {
                let xf = f1.embed_fp(x);
                let rhs = c.eval_rhs(&f1, xf);
                if rhs.is_zero() {
                    pts.push(Point::Aff(xf, Fpn::ZERO));
                } else if f1.legendre(rhs) == 1 {
                    let y = crate::ec::tonelli_shanks(&f1, rhs).unwrap();
                    pts.push(Point::Aff(xf, y));
                    pts.push(Point::Aff(xf, f1.neg(y)));
                }
            }
            if pts.len() >= 6 {
                chosen = Some((a, b, n_e, pts));
                break 'search;
            }
        }
    }
    let (a, b, n_e, pts) = chosen.expect("found ordinary elliptic curve");
    let c_e = Curve {
        a: f1.embed_fp(a),
        b: f1.embed_fp(b),
    };
    let a1 = (q as i64) + 1 - (n_e as i64);
    let p_e = vec![1i64, -a1, q as i64];

    // 2. Genus-3 cyclic d = 3 cover (r = 2): tangent line at P2 with 2*P2 != O, 3*P2 != O
    let mut tan_params = None;
    for &p2 in &pts {
        if let Point::Aff(x2, y2) = p2 {
            if y2.is_zero() {
                continue;
            }
            let p1 = c_e.neg(&f1, c_e.add(&f1, p2, p2));
            if p1 == Point::Inf || p1 == p2 {
                continue;
            }
            let num = f1.add(f1.mul(f1.embed_fp(3), f1.sqr(x2)), c_e.a);
            let den = f1.mul(f1.embed_fp(2), y2);
            let lam = f1.mul(num, f1.inv(den));
            let c0 = f1.sub(y2, f1.mul(lam, x2));
            tan_params = Some((lam.c[0], c0.c[0]));
            break;
        }
    }
    let (t_lam, t_c0) = tan_params.expect("found tangent line for g = 3 cover");
    let mut n_g3 = Vec::new();
    for k in 1..=3 {
        let fk = ExtField::new(q, k);
        n_g3.push(count_cyclic3_on_elliptic(&fk, a, b, t_lam, t_c0));
    }
    let l_g3 = l_poly_from_counts(q, 3, &n_g3);
    let q_g3 = poly_div_exact_z(&l_g3, &p_e);
    let (weil_ok_g3, err_g3) = match &q_g3 {
        Some(quot) => verify_weil_roots(quot, q),
        None => (false, 1.0),
    };
    out.push(CoverResult {
        label: "g3_cyclic3_tangent_cover".to_string(),
        q,
        genus: 3,
        ram_count: 2,
        curve_a: a,
        curve_b: b,
        line_lam: t_lam,
        line_c0: t_c0,
        p_e: p_e.clone(),
        point_counts: n_g3,
        l_poly: l_g3,
        pe_divides_pc: q_g3.is_some(),
        quotient: q_g3.unwrap_or_default(),
        max_root_err: err_g3,
        weil_ok: weil_ok_g3,
    });

    // 3. Genus-4 cyclic d = 3 cover (r = 3): secant line through 3 distinct rational points
    let mut sec_params = None;
    'sec: for i in 0..pts.len() {
        for j in (i + 1)..pts.len() {
            if let (Point::Aff(x1, y1), Point::Aff(x2, y2)) = (pts[i], pts[j]) {
                if x1 == x2 {
                    continue;
                }
                let p3 = c_e.neg(&f1, c_e.add(&f1, pts[i], pts[j]));
                if p3 == Point::Inf || p3 == pts[i] || p3 == pts[j] {
                    continue;
                }
                let lam = f1.mul(f1.sub(y2, y1), f1.inv(f1.sub(x2, x1)));
                let c0 = f1.sub(y1, f1.mul(lam, x1));
                sec_params = Some((lam.c[0], c0.c[0]));
                break 'sec;
            }
        }
    }
    if let Some((s_lam, s_c0)) = sec_params {
        let mut n_g4 = Vec::new();
        for k in 1..=4 {
            let fk = ExtField::new(q, k);
            n_g4.push(count_cyclic3_on_elliptic(&fk, a, b, s_lam, s_c0));
        }
        let l_g4 = l_poly_from_counts(q, 4, &n_g4);
        let q_g4 = poly_div_exact_z(&l_g4, &p_e);
        let (weil_ok_g4, err_g4) = match &q_g4 {
            Some(quot) => verify_weil_roots(quot, q),
            None => (false, 1.0),
        };
        out.push(CoverResult {
            label: "g4_cyclic3_secant_cover".to_string(),
            q,
            genus: 4,
            ram_count: 3,
            curve_a: a,
            curve_b: b,
            line_lam: s_lam,
            line_c0: s_c0,
            p_e,
            point_counts: n_g4,
            l_poly: l_g4,
            pe_divides_pc: q_g4.is_some(),
            quotient: q_g4.unwrap_or_default(),
            max_root_err: err_g4,
            weil_ok: weil_ok_g4,
        });
    }

    out
}
