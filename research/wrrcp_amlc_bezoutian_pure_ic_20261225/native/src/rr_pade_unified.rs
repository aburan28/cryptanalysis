//! Unified Principal-Divisor Riemann-Roch Padé Factor Base (`0%` graph rejections)
//! and Unified Chart-Boundary-Stripped `RR-Padé-m` Remainder System (`v_0 | R_0(w)`)
//! across all three higher arities `m in {3, 4, 5}` (`S_4`, `S_5`, `S_6`) under
//! pole-deficit grading `(m - 1, ..., 2, 1)`.

use std::collections::{BTreeMap, BTreeSet};

use crate::fp_curve::{
    addmod, invmod, mulmod, negmod, sqrt_mod_p_det, submod, uni_eval, uni_taylor_shift, uni_trim,
    AffinePoint, UniPoly, VerifiedOrdinaryCurveFp,
};

pub type Mono = [u8; 4];
pub type MultiMap = BTreeMap<Mono, u64>;

#[inline]
pub fn mono_add(a: Mono, b: Mono) -> Mono {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}

#[inline]
pub fn mono_ord_deg(m: Mono, n_vars: usize) -> u32 {
    m[..n_vars].iter().map(|&e| e as u32).sum()
}

#[inline]
pub fn mono_wt_deg(m: Mono, weights: &[u32]) -> u32 {
    m.iter()
        .zip(weights.iter())
        .map(|(&e, &w)| (e as u32) * w)
        .sum()
}

pub fn mmap_const(c: u64, p: u64) -> MultiMap {
    let mut out = MultiMap::new();
    let v = c % p;
    if v != 0 {
        out.insert([0, 0, 0, 0], v);
    }
    out
}

pub fn mmap_var(var_idx: usize, coeff: u64, p: u64) -> MultiMap {
    let mut out = MultiMap::new();
    let v = coeff % p;
    if v != 0 {
        let mut e = [0u8; 4];
        e[var_idx] = 1;
        out.insert(e, v);
    }
    out
}

pub fn mmap_scale(a: &MultiMap, s: u64, p: u64) -> MultiMap {
    let sc = s % p;
    if sc == 0 || a.is_empty() {
        return MultiMap::new();
    }
    if sc == 1 {
        return a.clone();
    }
    let mut out = MultiMap::new();
    for (&k, &v) in a {
        let nv = mulmod(v, sc, p);
        if nv != 0 {
            out.insert(k, nv);
        }
    }
    out
}

pub fn mmap_add(a: &MultiMap, b: &MultiMap, p: u64) -> MultiMap {
    let mut out = a.clone();
    for (&k, &bv) in b {
        let nv = match out.get(&k) {
            Some(&av) => addmod(av, bv, p),
            None => bv % p,
        };
        if nv == 0 {
            out.remove(&k);
        } else {
            out.insert(k, nv);
        }
    }
    out
}

pub fn mmap_sub(a: &MultiMap, b: &MultiMap, p: u64) -> MultiMap {
    let mut out = a.clone();
    for (&k, &bv) in b {
        let nv = match out.get(&k) {
            Some(&av) => submod(av, bv, p),
            None => negmod(bv, p),
        };
        if nv == 0 {
            out.remove(&k);
        } else {
            out.insert(k, nv);
        }
    }
    out
}

pub fn mmap_mul(a: &MultiMap, b: &MultiMap, p: u64) -> MultiMap {
    if a.is_empty() || b.is_empty() {
        return MultiMap::new();
    }
    let mut out = MultiMap::new();
    for (&ea, &ca) in a {
        for (&eb, &cb) in b {
            let k = mono_add(ea, eb);
            let prod = mulmod(ca, cb, p);
            let nv = match out.get(&k) {
                Some(&cur) => addmod(cur, prod, p),
                None => prod,
            };
            if nv == 0 {
                out.remove(&k);
            } else {
                out.insert(k, nv);
            }
        }
    }
    out
}

pub fn mmap_eval(poly: &MultiMap, vals: &[u64], p: u64) -> u64 {
    let mut max_exp = [0usize; 4];
    for k in poly.keys() {
        for (i, slot) in max_exp.iter_mut().enumerate().take(vals.len()) {
            *slot = (*slot).max(k[i] as usize);
        }
    }
    let mut pow_tab: Vec<Vec<u64>> = Vec::with_capacity(vals.len());
    for (i, &vi) in vals.iter().enumerate() {
        let mx = max_exp[i];
        let mut pw = Vec::with_capacity(mx + 1);
        pw.push(1u64);
        for _ in 0..mx {
            pw.push(mulmod(*pw.last().unwrap(), vi, p));
        }
        pow_tab.push(pw);
    }
    let mut acc = 0u64;
    for (&e, &c) in poly {
        let mut term = c;
        for (i, pws) in pow_tab.iter().enumerate() {
            let ei = e[i] as usize;
            if ei > 0 {
                term = mulmod(term, pws[ei], p);
            }
        }
        acc = addmod(acc, term, p);
    }
    acc
}

fn poly_z_mul(az: &[MultiMap], bz: &[MultiMap], p: u64) -> Vec<MultiMap> {
    let mut out = vec![MultiMap::new(); az.len() + bz.len() - 1];
    for (i, a) in az.iter().enumerate() {
        if a.is_empty() {
            continue;
        }
        for (j, b) in bz.iter().enumerate() {
            if !b.is_empty() {
                let prod = mmap_mul(a, b, p);
                out[i + j] = mmap_add(&out[i + j], &prod, p);
            }
        }
    }
    out
}

fn poly_z_sub(az: &[MultiMap], bz: &[MultiMap], p: u64) -> Vec<MultiMap> {
    let len = az.len().max(bz.len());
    let empty = MultiMap::new();
    (0..len)
        .map(|i| mmap_sub(az.get(i).unwrap_or(&empty), bz.get(i).unwrap_or(&empty), p))
        .collect()
}

fn poly_z_rem_monic(pz: &[MultiMap], modulus_low: &[MultiMap], p: u64) -> Vec<MultiMap> {
    let m = modulus_low.len();
    let mut cur = pz.to_vec();
    if cur.len() <= m {
        cur.resize(m, MultiMap::new());
        return cur;
    }
    for deg in (m..cur.len()).rev() {
        let lead = std::mem::take(&mut cur[deg]);
        if lead.is_empty() {
            continue;
        }
        let shift = deg - m;
        for (j, cj) in modulus_low.iter().enumerate() {
            if !cj.is_empty() {
                let prod = mmap_mul(&lead, cj, p);
                cur[shift + j] = mmap_sub(&cur[shift + j], &prod, p);
            }
        }
    }
    cur.truncate(m);
    while cur.len() < m {
        cur.push(MultiMap::new());
    }
    cur
}

// ── Principal-Divisor Riemann-Roch Padé Factor Base (`sum_{i=1}^B P_i = O`) ──

#[derive(Clone, Debug)]
pub struct PrincipalPadeBase {
    pub label: String,
    pub points: Vec<(u64, u64)>,
    pub index_by_x: BTreeMap<u64, usize>,
    pub a0: UniPoly,
    pub b0: UniPoly,
}

pub fn build_small_x_principal_base(
    curve: &VerifiedOrdinaryCurveFp,
    b_size: usize,
) -> PrincipalPadeBase {
    assert!(
        b_size >= 6 && b_size.is_multiple_of(2),
        "even B >= 6 required"
    );
    curve.assert_pure_ic_fb_bound(b_size);
    let p = curve.p;

    let mut pts = Vec::with_capacity(b_size);
    let mut used_x = BTreeSet::new();
    let mut running_sum: AffinePoint = None;
    let mut x = 1u64;

    while pts.len() < b_size - 2 && x < p {
        if let Some(y) = sqrt_mod_p_det(curve.eval_rhs(x), p) {
            if y != 0 {
                pts.push((x, y));
                used_x.insert(x);
                running_sum = curve.add(running_sum, Some((x, y)));
            }
        }
        x += 1;
    }
    assert_eq!(pts.len(), b_size - 2);

    let mut closed = false;
    while x < p && !closed {
        if !used_x.contains(&x) {
            if let Some(y) = sqrt_mod_p_det(curve.eval_rhs(x), p) {
                if y != 0 {
                    for cy in [y, p - y] {
                        let p_bm1 = (x, cy);
                        if let Some(s_all) = curve.add(running_sum, Some(p_bm1)) {
                            let p_b = (s_all.0, negmod(s_all.1, p));
                            if p_b.1 != 0 && p_b.0 != x && !used_x.contains(&p_b.0) {
                                pts.push(p_bm1);
                                pts.push(p_b);
                                closed = true;
                                break;
                            }
                        }
                    }
                }
            }
        }
        x += 1;
    }
    assert!(closed, "SmallX_Principal closure must succeed");
    compute_rr_pade_kernel(curve, format!("SmallX_Principal_B{b_size}"), pts)
}

pub fn compute_rr_pade_kernel(
    curve: &VerifiedOrdinaryCurveFp,
    label: String,
    points: Vec<(u64, u64)>,
) -> PrincipalPadeBase {
    let b_size = points.len();
    curve.assert_pure_ic_fb_bound(b_size);
    let p = curve.p;

    let mut sum_pt: AffinePoint = None;
    let mut index_by_x = BTreeMap::new();
    for (idx, &(xi, yi)) in points.iter().enumerate() {
        assert!(curve.on_curve(Some((xi, yi))) && yi != 0);
        assert!(index_by_x.insert(xi, idx).is_none());
        sum_pt = curve.add(sum_pt, Some((xi, yi)));
    }
    assert!(sum_pt.is_none(), "sum_{{i=1}}^B P_i must equal O");

    let d_a = b_size / 2;
    let d_b = (b_size - 3) / 2;
    assert_eq!((d_a + 1) + (d_b + 1), b_size);

    let mut mat = vec![vec![0u64; b_size]; b_size - 1];
    for (r_idx, &(xi, yi)) in points[..b_size - 1].iter().enumerate() {
        let mut xp = 1u64;
        for col in 0..=d_a {
            mat[r_idx][col] = xp;
            xp = mulmod(xp, xi, p);
        }
        let mut xpb = 1u64;
        let neg_y = negmod(yi, p);
        for k in 0..=d_b {
            mat[r_idx][d_a + 1 + k] = mulmod(neg_y, xpb, p);
            xpb = mulmod(xpb, xi, p);
        }
    }

    let mut piv_cols = Vec::with_capacity(b_size - 1);
    let mut r = 0usize;
    for c in 0..b_size {
        if let Some(piv) = (r..b_size - 1).find(|&i| mat[i][c] != 0) {
            mat.swap(r, piv);
            let iv = invmod(mat[r][c], p);
            for v in &mut mat[r] {
                if *v != 0 {
                    *v = mulmod(*v, iv, p);
                }
            }
            let prow = mat[r].clone();
            for (i, row) in mat.iter_mut().enumerate() {
                if i != r && row[c] != 0 {
                    let f = row[c];
                    for (j, slot) in row.iter_mut().enumerate().skip(c) {
                        if prow[j] != 0 {
                            *slot = submod(*slot, mulmod(f, prow[j], p), p);
                        }
                    }
                }
            }
            piv_cols.push(c);
            r += 1;
            if r == b_size - 1 {
                break;
            }
        }
    }
    assert_eq!(piv_cols.len(), b_size - 1, "1D RR-Padé kernel required");
    let free_col = (0..b_size).find(|c| !piv_cols.contains(c)).unwrap();
    let mut ker = vec![0u64; b_size];
    ker[free_col] = 1;
    for (row_idx, &pc) in piv_cols.iter().enumerate() {
        ker[pc] = negmod(mat[row_idx][free_col], p);
    }

    let a0 = uni_trim(ker[..=d_a].to_vec());
    let b0 = uni_trim(ker[d_a + 1..].to_vec());
    for &(xi, yi) in &points {
        let av = uni_eval(&a0, xi, p);
        let bv = uni_eval(&b0, xi, p);
        assert!(bv != 0 && av == mulmod(yi, bv, p));
    }

    PrincipalPadeBase {
        label,
        points,
        index_by_x,
        a0,
        b0,
    }
}

// ── Unified Stripped `RR-Padé-m` (`m in {3, 4, 5}`) Pole-Deficit Remainder System ──

#[derive(Clone, Debug)]
pub struct RrPadeUnifiedSystem {
    pub arity_m: usize,
    pub n_vars: usize,
    pub pole_deficit_weights: Vec<u32>,
    pub target_r: (u64, u64),
    /// Stripped remainder equations in ascending `z^j` order: `[R_0_tilde, R_1, ..., R_{m-1}]`.
    pub remainders_asc: Vec<MultiMap>,
    /// Monic witness norm low coefficients `[c_0(w), ..., c_{m-1}(w)]` of `N_tilde_w(z) = z^m + sum c_j(w) z^j`.
    pub norm_low_coeffs: Vec<MultiMap>,
    pub u_z_maps: Vec<MultiMap>,
    pub v_z_maps: Vec<MultiMap>,
    pub ordinary_degrees_asc: Vec<u32>,
    pub weighted_degrees_asc: Vec<u32>,
}

/// Build the exact chart-boundary-stripped `RR-Padé-m` system for `m in {3, 4, 5}`:
/// - `m = 3` (`S_4`): `w = (u_1, v_0)`, weights `(2, 1)`, `U_w(z) = -y_R v_0 + u_1 z + z^2`, `V_w(z) = v_0`,
///   stripped weights `(R_0_tilde, R_1, R_2) = (B - 3, B - 1, B - 3)`.
/// - `m = 4` (`S_5`): `w = (u_1, v_0, u_2)`, weights `(3, 2, 1)`, `U_w(z) = -y_R v_0 + u_1 z + u_2 z^2`, `V_w(z) = v_0 + z`,
///   stripped weights `(R_0_tilde, R_1, R_2, R_3) = (B - 3, B, B - 2, B - 4)`.
/// - `m = 5` (`S_6`): `w = (u_1, v_0, u_2, v_1)`, weights `(4, 3, 2, 1)`, `U_w(z) = -y_R v_0 + u_1 z + u_2 z^2 + z^3`, `V_w(z) = v_0 + v_1 z`,
///   stripped weights `(R_0_tilde, R_1, R_2, R_3, R_4) = (B - 3, B + 1, B - 1, B - 3, B - 5)`.
pub fn build_rr_pade_unified_system(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    target_r: (u64, u64),
    arity_m: usize,
) -> RrPadeUnifiedSystem {
    let p = curve.p;
    let (x_r, y_r) = target_r;
    assert!(curve.on_curve(Some(target_r)));
    let neg_yr = negmod(y_r, p);

    let (n_vars, weights, u_z, v_z) = match arity_m {
        3 => (
            2usize,
            vec![2u32, 1],
            vec![mmap_var(1, neg_yr, p), mmap_var(0, 1, p), mmap_const(1, p)],
            vec![mmap_var(1, 1, p)],
        ),
        4 => (
            3usize,
            vec![3u32, 2, 1],
            vec![mmap_var(1, neg_yr, p), mmap_var(0, 1, p), mmap_var(2, 1, p)],
            vec![mmap_var(1, 1, p), mmap_const(1, p)],
        ),
        5 => (
            4usize,
            vec![4u32, 3, 2, 1],
            vec![
                mmap_var(1, neg_yr, p),
                mmap_var(0, 1, p),
                mmap_var(2, 1, p),
                mmap_const(1, p),
            ],
            vec![mmap_var(1, 1, p), mmap_var(3, 1, p)],
        ),
        _ => panic!("arity_m must be 3, 4, or 5, got {arity_m}"),
    };

    let alpha2 = mulmod(3 % p, x_r, p);
    let alpha1 = addmod(mulmod(alpha2, x_r, p), curve.a, p);
    let yr2 = mulmod(y_r, y_r, p);
    let f_shift_z = vec![
        mmap_const(yr2, p),
        mmap_const(alpha1, p),
        mmap_const(alpha2, p),
        mmap_const(1, p),
    ];

    let u_sq = poly_z_mul(&u_z, &u_z, p);
    let v_sq = poly_z_mul(&v_z, &v_z, p);
    let fv_sq = poly_z_mul(&f_shift_z, &v_sq, p);
    let diff = poly_z_sub(&u_sq, &fv_sq, p);
    assert_eq!(diff.len(), arity_m + 2);
    assert!(diff[0].is_empty(), "constant z^0 term must cancel at -R");

    let (&top_exp, &top_coeff) = diff[arity_m + 1].iter().next().unwrap();
    assert_eq!(top_exp, [0, 0, 0, 0]);
    assert!(top_coeff == 1 || top_coeff == p - 1);
    let scale_top = if top_coeff == 1 { 1 } else { p - 1 };
    let norm_low_coeffs: Vec<MultiMap> = diff[1..=arity_m]
        .iter()
        .map(|mj| mmap_scale(mj, scale_top, p))
        .collect();

    let a_sh = uni_taylor_shift(&base.a0, x_r, p);
    let b_sh = uni_taylor_shift(&base.b0, x_r, p);
    let a_sh_z: Vec<MultiMap> = a_sh.iter().map(|&c| mmap_const(c, p)).collect();
    let b_sh_z: Vec<MultiMap> = b_sh.iter().map(|&c| mmap_const(c, p)).collect();
    let av = poly_z_mul(&a_sh_z, &v_z, p);
    let bu = poly_z_mul(&b_sh_z, &u_z, p);
    let pw = poly_z_sub(&av, &bu, p);

    let mut rems = poly_z_rem_monic(&pw, &norm_low_coeffs, p);

    // Strip exact chart-boundary factor `v_0` (variable index 1) from `R_0(w) = v_0 * R_0_tilde(w)`.
    let mut r0_stripped = MultiMap::new();
    for (&exp, &coeff) in &rems[0] {
        assert!(exp[1] >= 1, "R_0(w) must be divisible by v_0");
        let mut e2 = exp;
        e2[1] -= 1;
        r0_stripped.insert(e2, coeff);
    }
    rems[0] = r0_stripped;

    let ordinary_degrees_asc = rems
        .iter()
        .map(|rm| {
            rm.keys()
                .map(|&e| mono_ord_deg(e, n_vars))
                .max()
                .unwrap_or(0)
        })
        .collect();
    let weighted_degrees_asc = rems
        .iter()
        .map(|rm| {
            rm.keys()
                .map(|&e| mono_wt_deg(e, &weights))
                .max()
                .unwrap_or(0)
        })
        .collect();

    RrPadeUnifiedSystem {
        arity_m,
        n_vars,
        pole_deficit_weights: weights,
        target_r,
        remainders_asc: rems,
        norm_low_coeffs,
        u_z_maps: u_z,
        v_z_maps: v_z,
        ordinary_degrees_asc,
        weighted_degrees_asc,
    }
}

/// Generic `(m - 1)`-equation stripped affine quotient dimension:
/// - `m = 2`: `B - 2`
/// - `m = 3`: `((B - 2) * (B - 4)) / 2 = ((B - 3)^2 - 1) / 2` (weighted `(2, 1)` Bezout `(B - 3)^2 / 2`
///   minus `1/2` for the odd-weight `v_0 = 0` common root `[1 : 0]` on `P(2, 1)_inf` of `<R_0_tilde, R_2>`)
/// - `m = 4`: `C(B - 2, 3) = ((B - 2) * (B - 3) * (B - 4)) / 6` (zero roots on `P(3, 2, 1)_inf` for `<R_3, R_0_tilde, R_2>`)
pub fn stripped_complete_intersection_quotient_dim(b_size: usize, arity_m: usize) -> usize {
    assert!(b_size >= 6 && b_size.is_multiple_of(2));
    match arity_m {
        2 => b_size - 2,
        3 => ((b_size - 2) * (b_size - 4)) / 2,
        4 => ((b_size - 2) * (b_size - 3) * (b_size - 4)) / 6,
        _ => panic!("unsupported complete-intersection arity_m={arity_m}"),
    }
}
