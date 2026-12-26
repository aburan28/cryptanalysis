#![forbid(unsafe_code)]

use crate::curve::{Curve, PellConic, Point};
use crate::field::{right_kernel_mod_p, CostCounter, Fp, Poly};
use crate::rng::Rng;

/// Canonical monomial in the Riemann–Roch basis `L(d * O)`:
/// represents `x^x_pow * y^y_pow` (`y_pow in {0, 1}`), pole order `2 * x_pow + 3 * y_pow <= d`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Monomial {
    pub x_pow: usize,
    pub y_pow: usize,
    pub pole_order: usize,
}

/// Constructs the canonical ordered monomial basis of `L(d * O)` on `E(F_p)` (`d >= 2`).
/// Guaranteed exact dimension `d`: `floor(d/2) + 1` even-pole + `floor((d-3)/2) + 1` odd-pole.
pub fn rr_basis(d: usize) -> Vec<Monomial> {
    assert!(d >= 2, "L(d*O) requires d >= 2");
    let mut basis = Vec::with_capacity(d);
    basis.push(Monomial {
        x_pow: 0,
        y_pow: 0,
        pole_order: 0,
    });
    for pole in 2..=d {
        if pole % 2 == 0 {
            basis.push(Monomial {
                x_pow: pole / 2,
                y_pow: 0,
                pole_order: pole,
            });
        } else {
            basis.push(Monomial {
                x_pow: (pole - 3) / 2,
                y_pow: 1,
                pole_order: pole,
            });
        }
    }
    debug_assert_eq!(basis.len(), d);
    basis
}

/// Function `f(x, y) = A(x) + B(x) * y` in `L(d * O)`.
#[derive(Clone, Debug)]
pub struct RrFunc {
    pub d: usize,
    pub a_poly: Poly,
    pub b_poly: Poly,
    pub coeffs: Vec<u64>,
}

impl RrFunc {
    pub fn from_basis_coeffs(d: usize, coeffs: Vec<u64>) -> Self {
        let basis = rr_basis(d);
        assert_eq!(coeffs.len(), basis.len());
        let mut a_c = vec![0u64; d / 2 + 1];
        let mut b_c = if d >= 3 {
            vec![0u64; (d - 3) / 2 + 1]
        } else {
            Vec::new()
        };
        for (m, &val) in basis.iter().zip(coeffs.iter()) {
            if m.y_pow == 0 {
                a_c[m.x_pow] = val;
            } else {
                b_c[m.x_pow] = val;
            }
        }
        Self {
            d,
            a_poly: Poly::from_coeffs(a_c),
            b_poly: Poly::from_coeffs(b_c),
            coeffs,
        }
    }

    pub fn eval_at(&self, pt: Point, f: Fp, c: &mut CostCounter) -> u64 {
        match pt {
            Point::Inf => 0,
            Point::Aff(x, y) => {
                let av = self.a_poly.eval(x, f, c);
                let bv = self.b_poly.eval(x, f, c);
                f.add(av, f.mul(bv, y, c))
            }
        }
    }

    /// Computes exact norm polynomial `N(f)(x) = A(x)^2 - (x^3 + A x + B) B(x)^2`.
    pub fn norm_poly(&self, curve: &Curve, c: &mut CostCounter) -> Poly {
        let f = curve.f;
        let a2 = self.a_poly.mul(&self.a_poly, f, c);
        if self.b_poly.is_zero() {
            return a2;
        }
        let b2 = self.b_poly.mul(&self.b_poly, f, c);
        let rhs = Poly::from_coeffs(vec![curve.b, curve.a, 0, 1]);
        let rhs_b2 = rhs.mul(&b2, f, c);
        a2.sub(&rhs_b2, f)
    }
}

/// Computes local jet expansion `y(t) = sum_{j=0}^{m-1} alpha_j t^j mod t^m`
/// around `P = (x0, y0)` with `y0 != 0`, where `t = x - x0` is the local uniformizer.
pub fn y_jet_series(curve: &Curve, x0: u64, y0: u64, m: usize, c: &mut CostCounter) -> Vec<u64> {
    assert!(m >= 1 && y0 != 0);
    let f = curve.f;
    let mut alpha = vec![0u64; m];
    alpha[0] = y0;
    if m == 1 {
        return alpha;
    }
    // (x0 + t)^3 + A(x0 + t) + B = y0^2 + c1 t + c2 t^2 + c3 t^3
    let x0_2 = f.sqr(x0, c);
    let c1 = f.add(f.add(f.add(x0_2, x0_2), x0_2), curve.a);
    let c2 = f.add(f.add(x0, x0), x0);
    let c3 = 1u64;
    let inv_2y0 = f.inv(f.add(y0, y0), c).expect("2*y0 nonzero");

    for j in 1..m {
        let rhs_j = match j {
            1 => c1,
            2 => c2,
            3 => c3,
            _ => 0,
        };
        let mut conv = 0u64;
        for i in 1..j {
            let prod = f.mul(alpha[i], alpha[j - i], c);
            conv = f.add(conv, prod);
        }
        let diff = f.sub(rhs_j, conv);
        alpha[j] = f.mul(diff, inv_2y0, c);
    }
    alpha
}

/// Appends `m` linear equations encoding `ord_P(f) >= m` for `P = (x0, y0)` (`y0 != 0`).
pub fn append_jet_rows(
    curve: &Curve,
    basis: &[Monomial],
    x0: u64,
    y0: u64,
    m: usize,
    mat: &mut Vec<Vec<u64>>,
    c: &mut CostCounter,
) {
    let f = curve.f;
    let d = basis.len();
    let max_x_pow = basis.iter().map(|mon| mon.x_pow).max().unwrap_or(0);

    // Precompute power series `(x0 + t)^k mod t^m` for `k = 0..=max_x_pow`.
    let mut x_jets = vec![vec![0u64; m]; max_x_pow + 1];
    x_jets[0][0] = 1;
    for k in 1..=max_x_pow {
        for j in 0..m {
            let mut v = f.mul(x_jets[k - 1][j], x0, c);
            if j > 0 {
                v = f.add(v, x_jets[k - 1][j - 1]);
            }
            x_jets[k][j] = v;
        }
    }

    let y_jet = y_jet_series(curve, x0, y0, m, c);

    // Build `m` rows (one per t^j coefficient, j = 0..m).
    let start_row = mat.len();
    for _ in 0..m {
        mat.push(vec![0u64; d]);
    }

    for (col, mon) in basis.iter().enumerate() {
        if mon.y_pow == 0 {
            for j in 0..m {
                mat[start_row + j][col] = x_jets[mon.x_pow][j];
            }
        } else {
            // Multiply `x_jets[mon.x_pow]` by `y_jet` mod `t^m`.
            for j in 0..m {
                let mut acc = 0u64;
                for i in 0..=j {
                    let xi = x_jets[mon.x_pow][i];
                    if xi != 0 {
                        let prod = f.mul(xi, y_jet[j - i], c);
                        acc = f.add(acc, prod);
                    }
                }
                mat[start_row + j][col] = acc;
            }
        }
    }
}

/// Computes exact vanishing order `ord_P(f)` up to `max_order` for affine `P = (x0, y0)` (`y0 != 0`).
pub fn vanishing_order_at(
    curve: &Curve,
    func: &RrFunc,
    x0: u64,
    y0: u64,
    max_order: usize,
    c: &mut CostCounter,
) -> usize {
    let basis = rr_basis(func.d);
    let mut rows = Vec::new();
    append_jet_rows(curve, &basis, x0, y0, max_order, &mut rows, c);
    for (j, row) in rows.iter().enumerate() {
        let mut acc = 0u64;
        for (&r_val, &coef) in row.iter().zip(func.coeffs.iter()) {
            if r_val != 0 && coef != 0 {
                let prod = curve.f.mul(r_val, coef, c);
                acc = curve.f.add(acc, prod);
            }
        }
        if acc != 0 {
            return j;
        }
    }
    max_order
}

/// Computes the right kernel basis of `L(d * O - sum m_i P_i)`.
/// Optionally appends extra linear constraints (e.g., `a_0 = 0` or top-pole coefficient `= 0`).
pub fn rr_kernel(
    curve: &Curve,
    d: usize,
    prescribed: &[(Point, usize)],
    extra_rows: &[Vec<u64>],
    c: &mut CostCounter,
) -> Vec<RrFunc> {
    let basis = rr_basis(d);
    let mut mat = Vec::new();
    for &(pt, mult) in prescribed {
        match pt {
            Point::Aff(x0, y0) => {
                assert!(y0 != 0, "prescribed affine point must have y0 != 0");
                append_jet_rows(curve, &basis, x0, y0, mult, &mut mat, c);
            }
            Point::Inf => {}
        }
    }
    for row in extra_rows {
        assert_eq!(row.len(), d);
        mat.push(row.clone());
    }
    let (_, ker) = right_kernel_mod_p(mat, d, curve.f, c);
    ker.into_iter()
        .map(|v| RrFunc::from_basis_coeffs(d, v))
        .collect()
}

/// Forms linear combination `sum_i weights[i] * basis_funcs[i]` in `L(d * O)`.
pub fn combine_funcs(d: usize, funcs: &[RrFunc], weights: &[u64], f: Fp, c: &mut CostCounter) -> RrFunc {
    let mut coeffs = vec![0u64; d];
    for (func, &w) in funcs.iter().zip(weights.iter()) {
        if w == 0 {
            continue;
        }
        for (slot, &fc) in coeffs.iter_mut().zip(func.coeffs.iter()) {
            if fc != 0 {
                let prod = f.mul(w, fc, c);
                *slot = f.add(*slot, prod);
            }
        }
    }
    RrFunc::from_basis_coeffs(d, coeffs)
}

/// Output of extracting the residual divisor of `f in L(d * O - sum m_i P_i)`.
#[derive(Clone, Debug)]
pub struct ResidualExtraction {
    pub rem_is_zero: bool,
    pub is_primitive: bool,
    pub norm_deg: usize,
    pub residual_deg: usize,
    pub splits_completely: bool,
    pub residual_points: Vec<Point>,
    pub all_f_zero: bool,
    pub abel_jacobi_ok: bool,
}

/// Exact norm division, Cantor–Zassenhaus splitting, `y`-sign lifting, and Abel–Jacobi check.
pub fn extract_residual_divisor(
    curve: &Curve,
    func: &RrFunc,
    prescribed: &[(Point, usize)],
    rng: &mut Rng,
    c: &mut CostCounter,
) -> ResidualExtraction {
    let f = curve.f;
    let is_primitive = if func.b_poly.is_zero() {
        func.a_poly.deg().unwrap_or(0) == 0
    } else {
        Poly::gcd(&func.a_poly, &func.b_poly, f, c).deg().unwrap_or(0) == 0
    };
    let norm = func.norm_poly(curve, c);
    let norm_deg = norm.deg().unwrap_or(0);

    // Build prescribed x-divisor polynomial prod (x - x_i)^{m_i}
    let mut pres_poly = Poly::from_coeffs(vec![1]);
    for &(pt, mult) in prescribed {
        if let Point::Aff(x0, _) = pt {
            let lin = Poly::from_coeffs(vec![f.neg(x0), 1]);
            for _ in 0..mult {
                pres_poly = pres_poly.mul(&lin, f, c);
            }
        }
    }

    let (res_poly, rem) = norm.div_rem(&pres_poly, f, c);
    let rem_is_zero = rem.is_zero();
    let residual_deg = res_poly.deg().unwrap_or(0);

    if !rem_is_zero || res_poly.is_zero() {
        return ResidualExtraction {
            rem_is_zero,
            is_primitive,
            norm_deg,
            residual_deg,
            splits_completely: false,
            residual_points: Vec::new(),
            all_f_zero: false,
            abel_jacobi_ok: false,
        };
    }

    let (roots, splits_poly) = res_poly.roots_with_multiplicity(f, rng, c);
    if !splits_poly {
        return ResidualExtraction {
            rem_is_zero,
            is_primitive,
            norm_deg,
            residual_deg,
            splits_completely: false,
            residual_points: Vec::new(),
            all_f_zero: false,
            abel_jacobi_ok: false,
        };
    }

    let mut res_pts = Vec::with_capacity(residual_deg);
    for (x_r, mult) in roots {
        let bv = func.b_poly.eval(x_r, f, c);
        if bv != 0 {
            let av = func.a_poly.eval(x_r, f, c);
            let inv_b = f.inv(bv, c).expect("bv != 0");
            let y_r = f.mul(f.neg(av), inv_b, c);
            let q = Point::Aff(x_r, y_r);
            for _ in 0..mult {
                res_pts.push(q);
            }
        } else {
            // Vertical-line factor `(x - x_r)` divides gcd(A, B).
            let rhs = curve.eval_rhs_raw(x_r);
            if rhs == 0 {
                return ResidualExtraction {
                    rem_is_zero,
                    is_primitive,
                    norm_deg,
                    residual_deg,
                    splits_completely: false,
                    residual_points: Vec::new(),
                    all_f_zero: false,
                    abel_jacobi_ok: false,
                };
            }
            let Some(y_pos) = f.sqrt(rhs, c) else {
                // Conjugate F_{p^2} points -> does not split over E(F_p).
                return ResidualExtraction {
                    rem_is_zero,
                    is_primitive,
                    norm_deg,
                    residual_deg,
                    splits_completely: false,
                    residual_points: Vec::new(),
                    all_f_zero: false,
                    abel_jacobi_ok: false,
                };
            };
            let y_neg = f.neg(y_pos);
            let mut pres_pos = 0usize;
            let mut pres_neg = 0usize;
            for &(pt, m) in prescribed {
                if pt == Point::Aff(x_r, y_pos) {
                    pres_pos += m;
                } else if pt == Point::Aff(x_r, y_neg) {
                    pres_neg += m;
                }
            }
            let max_ord = mult + pres_pos + pres_neg + 1;
            let ord_pos = vanishing_order_at(curve, func, x_r, y_pos, max_ord, c);
            let ord_neg = vanishing_order_at(curve, func, x_r, y_neg, max_ord, c);
            let rem_pos = ord_pos.saturating_sub(pres_pos);
            let rem_neg = ord_neg.saturating_sub(pres_neg);
            if rem_pos + rem_neg != mult {
                return ResidualExtraction {
                    rem_is_zero,
                    is_primitive,
                    norm_deg,
                    residual_deg,
                    splits_completely: false,
                    residual_points: Vec::new(),
                    all_f_zero: false,
                    abel_jacobi_ok: false,
                };
            }
            for _ in 0..rem_pos {
                res_pts.push(Point::Aff(x_r, y_pos));
            }
            for _ in 0..rem_neg {
                res_pts.push(Point::Aff(x_r, y_neg));
            }
        }
    }

    // Verify all residual points lie on curve and satisfy f(Q) == 0, and check Abel-Jacobi sum == O.
    let mut all_f_zero = true;
    let mut sum = Point::Inf;
    for &(pt, mult) in prescribed {
        for _ in 0..mult {
            sum = curve.add_raw(sum, pt);
        }
    }
    let mut dummy = CostCounter::default();
    for &q in &res_pts {
        if !curve.is_on_curve(q) || func.eval_at(q, f, &mut dummy) != 0 {
            all_f_zero = false;
        }
        sum = curve.add_raw(sum, q);
    }
    let abel_jacobi_ok = sum == Point::Inf;

    ResidualExtraction {
        rem_is_zero,
        is_primitive,
        norm_deg,
        residual_deg,
        splits_completely: true,
        residual_points: res_pts,
        all_f_zero,
        abel_jacobi_ok,
    }
}

/// Fast `r = 2` pencil precomputation for `L(d * O - sum_{i=1}^{d-2} P_i) = span{f1, f2}`:
/// For `f_lam = f1 + lam * f2`, the exact degree-<=2 residual polynomial is
/// `R_lam(x) = r11(x) + lam * r12(x) + lam^2 * r22(x)`.
#[derive(Clone, Debug)]
pub struct PencilR2 {
    pub f1: RrFunc,
    pub f2: RrFunc,
    pub r11: [u64; 3],
    pub r12: [u64; 3],
    pub r22: [u64; 3],
}

impl PencilR2 {
    pub fn build(
        curve: &Curve,
        f1: RrFunc,
        f2: RrFunc,
        prescribed: &[(Point, usize)],
        c: &mut CostCounter,
    ) -> Option<Self> {
        let f = curve.f;
        let mut pres_poly = Poly::from_coeffs(vec![1]);
        for &(pt, mult) in prescribed {
            if let Point::Aff(x0, _) = pt {
                let lin = Poly::from_coeffs(vec![f.neg(x0), 1]);
                for _ in 0..mult {
                    pres_poly = pres_poly.mul(&lin, f, c);
                }
            }
        }
        let n11 = f1.norm_poly(curve, c);
        let n22 = f2.norm_poly(curve, c);
        // Cross term: 2 * (A1 A2 - (x^3 + Ax + B) B1 B2)
        let a1a2 = f1.a_poly.mul(&f2.a_poly, f, c);
        let b1b2 = f1.b_poly.mul(&f2.b_poly, f, c);
        let rhs = Poly::from_coeffs(vec![curve.b, curve.a, 0, 1]);
        let rhs_b1b2 = rhs.mul(&b1b2, f, c);
        let cross_half = a1a2.sub(&rhs_b1b2, f);
        let n12 = cross_half.add(&cross_half, f);

        let (q11, rem11) = n11.div_rem(&pres_poly, f, c);
        let (q12, rem12) = n12.div_rem(&pres_poly, f, c);
        let (q22, rem22) = n22.div_rem(&pres_poly, f, c);
        if !rem11.is_zero() || !rem12.is_zero() || !rem22.is_zero() {
            return None;
        }
        if q11.coeffs.len() > 3 || q12.coeffs.len() > 3 || q22.coeffs.len() > 3 {
            return None;
        }
        let to3 = |p: &Poly| -> [u64; 3] {
            [
                p.coeffs.first().copied().unwrap_or(0),
                p.coeffs.get(1).copied().unwrap_or(0),
                p.coeffs.get(2).copied().unwrap_or(0),
            ]
        };
        Some(Self {
            f1,
            f2,
            r11: to3(&q11),
            r12: to3(&q12),
            r22: to3(&q22),
        })
    }

    /// Evaluates quadratic `c2 x^2 + c1 x + c0` at `lam`, checks if it splits over `F_p`,
    /// and returns the two roots `(x1, x2)` if degree == 2 and discriminant is QR.
    pub fn split_roots_at(&self, lam: u64, f: Fp, c: &mut CostCounter) -> Option<(u64, u64)> {
        let lam2 = f.sqr(lam, c);
        let c0 = f.add(
            f.add(self.r11[0], f.mul(lam, self.r12[0], c)),
            f.mul(lam2, self.r22[0], c),
        );
        let c1 = f.add(
            f.add(self.r11[1], f.mul(lam, self.r12[1], c)),
            f.mul(lam2, self.r22[1], c),
        );
        let c2 = f.add(
            f.add(self.r11[2], f.mul(lam, self.r12[2], c)),
            f.mul(lam2, self.r22[2], c),
        );
        if c2 == 0 {
            return None;
        }
        // Discriminant = c1^2 - 4 c2 c0
        let c1_2 = f.sqr(c1, c);
        let c2c0 = f.mul(c2, c0, c);
        let four_ac = f.add(f.add(c2c0, c2c0), f.add(c2c0, c2c0));
        let disc = f.sub(c1_2, four_ac);
        let s = f.sqrt(disc, c)?;
        let two_a = f.add(c2, c2);
        let inv_2a = f.inv(two_a, c)?;
        let neg_b = f.neg(c1);
        let x1 = f.mul(f.add(neg_b, s), inv_2a, c);
        let x2 = f.mul(f.sub(neg_b, s), inv_2a, c);
        Some((x1, x2))
    }
}

/// Genus-0 Pell conic degree-`d` rational-function divisor splitting (`r = 1`):
/// Solves the `d x (d + 1)` linear system imposing `F(t_i) = 0` for `d - 1` stereographic points
/// `t_i = v_i / (u_i - 1)` plus the norm-identity condition `Im(F(-sqrt(D))) = 0`, divides out
/// `prod (t - t_i)`, and returns the residual point `(u_d, v_d)` on `C(F_p)`.
pub fn conic_rr_split_r1(
    conic: &PellConic,
    d: usize,
    prescribed: &[(u64, u64)],
    c: &mut CostCounter,
) -> Option<(u64, u64)> {
    assert_eq!(prescribed.len(), d - 1);
    let f = conic.f;
    // Stereographic parameter t = (u + 1) / v (valid for all points with v != 0, i.e., != (+/-1, 0)).
    // Check: ((t^2 + D)/(t^2 - D), 2t/(t^2 - D)) has (u+1)/v = (2t^2)/(2t) = t!
    let mut ts = Vec::with_capacity(d - 1);
    for &(u, v) in prescribed {
        let inv_v = f.inv(v, c)?;
        ts.push(f.mul(f.add(u, 1), inv_v, c));
    }

    // Build d x (d + 1) linear system over F_p for F(t) = sum_{k=0}^d c_k t^k.
    let cols = d + 1;
    let mut mat = Vec::with_capacity(d);
    for &t in &ts {
        let mut row = vec![0u64; cols];
        let mut pw = 1u64;
        for slot in &mut row {
            *slot = pw;
            pw = f.mul(pw, t, c);
        }
        mat.push(row);
    }
    // Im(F(-sqrt(D))) = 0 => sum_{j odd <= d} c_j * D^{(j-1)/2} = 0
    let mut norm_row = vec![0u64; cols];
    let mut d_pw = 1u64;
    let mut j = 1usize;
    while j <= d {
        norm_row[j] = d_pw;
        d_pw = f.mul(d_pw, conic.d_param, c);
        j += 2;
    }
    mat.push(norm_row);

    let (_, ker) = right_kernel_mod_p(mat, cols, f, c);
    let vec_c = ker.first()?;
    let poly_f = Poly::from_coeffs(vec_c.clone());
    if poly_f.deg().unwrap_or(0) < d {
        // Residual point is the identity (1, 0) (t = infinity).
        return Some((1, 0));
    }
    let mut pres_poly = Poly::from_coeffs(vec![1]);
    for &t in &ts {
        let lin = Poly::from_coeffs(vec![f.neg(t), 1]);
        pres_poly = pres_poly.mul(&lin, f, c);
    }
    let (res, rem) = poly_f.div_rem(&pres_poly, f, c);
    if !rem.is_zero() || res.deg() != Some(1) {
        return None;
    }
    let inv_lead = f.inv(res.coeffs[1], c)?;
    let t_d = f.mul(f.neg(res.coeffs[0]), inv_lead, c);
    // Map t_d back to conic: (u_d, v_d) = ((t_d^2 + D)/(t_d^2 - D), 2 t_d / (t_d^2 - D))
    let t2 = f.sqr(t_d, c);
    let den = f.sub(t2, conic.d_param);
    let inv_den = f.inv(den, c)?;
    let u_d = f.mul(f.add(t2, conic.d_param), inv_den, c);
    let v_d = f.mul(f.add(t_d, t_d), inv_den, c);
    Some((u_d, v_d))
}
