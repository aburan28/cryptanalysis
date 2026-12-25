//! Principal-divisor Riemann-Roch Padé factor-base construction (`0%` rejections),
//! higher-arity `RR-Padé-m` (`m in {4, 5}`) pole-deficit remainder synthesis,
//! exact chart-boundary stripping `R_0 = v_0 * R_0_tilde`, and programmatic audit
//! of the Pigeonhole Monic `u_1`- and `v_0`-Anchor Theorems.

use std::collections::{BTreeMap, BTreeSet};

use crate::fp_curve::{
    addmod, invmod, mulmod, negmod, powmod, sqrt_mod_p_det, submod, uni_eval, uni_gcd, uni_monic,
    uni_mul, uni_sub, uni_taylor_shift, uni_trim, AffinePoint, CertifiedOrdinaryCurveFp, UniPoly,
};

/// Packed exponent vector `[e_0, e_1, e_2, e_3]` for up to 4 witness variables.
pub type Mono = [u8; 4];

/// Sparse multivariate polynomial map `Mono -> coeff` over `F_p`.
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
    let mut m = MultiMap::new();
    let v = c % p;
    if v != 0 {
        m.insert([0, 0, 0, 0], v);
    }
    m
}

pub fn mmap_var(idx: usize, coeff: u64, p: u64) -> MultiMap {
    let mut m = MultiMap::new();
    let v = coeff % p;
    if v != 0 {
        let mut e = [0u8; 4];
        e[idx] = 1;
        m.insert(e, v);
    }
    m
}

pub fn mmap_add(a: &MultiMap, b: &MultiMap, p: u64) -> MultiMap {
    let mut out = a.clone();
    for (&e, &cb) in b {
        let nv = addmod(out.get(&e).copied().unwrap_or(0), cb, p);
        if nv == 0 {
            out.remove(&e);
        } else {
            out.insert(e, nv);
        }
    }
    out
}

pub fn mmap_sub(a: &MultiMap, b: &MultiMap, p: u64) -> MultiMap {
    let mut out = a.clone();
    for (&e, &cb) in b {
        let nv = submod(out.get(&e).copied().unwrap_or(0), cb, p);
        if nv == 0 {
            out.remove(&e);
        } else {
            out.insert(e, nv);
        }
    }
    out
}

pub fn mmap_scale(a: &MultiMap, s: u64, p: u64) -> MultiMap {
    let sr = s % p;
    if sr == 0 {
        return MultiMap::new();
    }
    let mut out = MultiMap::new();
    for (&e, &c) in a {
        let nv = mulmod(c, sr, p);
        if nv != 0 {
            out.insert(e, nv);
        }
    }
    out
}

pub fn mmap_mul(a: &MultiMap, b: &MultiMap, p: u64) -> MultiMap {
    let mut out = MultiMap::new();
    for (&ea, &ca) in a {
        if ca == 0 {
            continue;
        }
        for (&eb, &cb) in b {
            if cb == 0 {
                continue;
            }
            let e = mono_add(ea, eb);
            let prod = mulmod(ca, cb, p);
            let nv = addmod(out.get(&e).copied().unwrap_or(0), prod, p);
            if nv == 0 {
                out.remove(&e);
            } else {
                out.insert(e, nv);
            }
        }
    }
    out
}

pub fn mmap_eval(poly: &MultiMap, pt: &[u64], p: u64) -> u64 {
    let mut acc = 0u64;
    for (&e, &c) in poly {
        let mut term = c;
        for (idx, &val) in pt.iter().enumerate() {
            let exp = e[idx];
            if exp > 0 {
                term = mulmod(term, powmod(val, exp as u64, p), p);
            }
        }
        acc = addmod(acc, term, p);
    }
    acc
}

fn poly_z_mul(az: &[MultiMap], bz: &[MultiMap], p: u64) -> Vec<MultiMap> {
    if az.is_empty() || bz.is_empty() {
        return Vec::new();
    }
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
        .map(|i| {
            let a = az.get(i).unwrap_or(&empty);
            let b = bz.get(i).unwrap_or(&empty);
            mmap_sub(a, b, p)
        })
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

// ── Principal-Divisor Riemann-Roch Padé Factor Base ──

#[derive(Clone, Debug)]
pub struct PrincipalPadeBase {
    pub label: String,
    pub points: Vec<(u64, u64)>,
    pub index_by_x: BTreeMap<u64, usize>,
    pub a0: UniPoly,
    pub b0: UniPoly,
}

impl PrincipalPadeBase {
    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }
}

pub fn build_small_x_principal_base(
    curve: &CertifiedOrdinaryCurveFp,
    b_size: usize,
) -> PrincipalPadeBase {
    assert!(b_size >= 6, "higher-arity RR-Padé requires B >= 6");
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
    curve: &CertifiedOrdinaryCurveFp,
    label: String,
    points: Vec<(u64, u64)>,
) -> PrincipalPadeBase {
    let b_size = points.len();
    curve.assert_pure_ic_fb_bound(b_size);
    let p = curve.p;

    let mut sum_pt: AffinePoint = None;
    let mut index_by_x = BTreeMap::new();
    for (idx, &(xi, yi)) in points.iter().enumerate() {
        assert!(curve.on_curve(Some((xi, yi))));
        assert!(yi != 0);
        assert!(
            index_by_x.insert(xi, idx).is_none(),
            "distinct FB x_i required"
        );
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
                    let fac = row[c];
                    for (slot, &pv) in row.iter_mut().zip(&prow) {
                        if pv != 0 {
                            *slot = submod(*slot, mulmod(fac, pv, p), p);
                        }
                    }
                }
            }
            piv_cols.push(c);
            r += 1;
        }
    }
    assert_eq!(r, b_size - 1);
    let free_col = (0..b_size).find(|c| !piv_cols.contains(c)).unwrap();
    let mut ker = vec![0u64; b_size];
    ker[free_col] = 1;
    for (i, &pc) in piv_cols.iter().enumerate() {
        ker[pc] = negmod(mat[i][free_col], p);
    }
    let a0 = uni_trim(ker[..=d_a].to_vec());
    let b0 = uni_trim(ker[d_a + 1..].to_vec());
    assert_eq!(uni_gcd(&a0, &b0, p), vec![1u64]);

    let mut prod_x = vec![1u64];
    for &(xi, yi) in &points {
        let av = uni_eval(&a0, xi, p);
        let bv = uni_eval(&b0, xi, p);
        assert_ne!(bv, 0);
        assert_eq!(submod(av, mulmod(yi, bv, p), p), 0);
        prod_x = uni_mul(&prod_x, &[negmod(xi, p), 1], p);
    }
    let f_curve = vec![curve.b, curve.a, 0, 1];
    let norm = uni_sub(
        &uni_mul(&a0, &a0, p),
        &uni_mul(&f_curve, &uni_mul(&b0, &b0, p), p),
        p,
    );
    assert_eq!(uni_monic(&norm, p), prod_x);

    PrincipalPadeBase {
        label,
        points,
        index_by_x,
        a0,
        b0,
    }
}

// ── Higher-Arity `RR-Padé-m` (`m in {4, 5}`) Pole-Deficit Remainder System ──

#[derive(Clone, Debug)]
pub struct RrPadeHigherSystem {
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

/// Receipt verifying the Pigeonhole Monic `u_1`- and `v_0`-Anchor Theorems at `m = 4`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MonicAnchorAudit {
    pub b_size: usize,
    pub wdegs_r0t_r1_r2_r3: [u32; 4],
    pub u1_anchor_eq: &'static str,
    pub u1_anchor_exp: u8,
    pub u1_anchor_scalar_coeff: u64,
    pub v0_r3_scalar_coeff: u64,
    pub v0_r2_scalar_coeff: u64,
    pub u2_r3_scalar_coeff: u64,
    pub theoretical_bezout_quotient_dim: usize,
}

pub fn build_rr_pade_higher_system(
    curve: &CertifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    target_r: (u64, u64),
    arity_m: usize,
) -> RrPadeHigherSystem {
    let p = curve.p;
    let (x_r, y_r) = target_r;
    assert!(curve.on_curve(Some(target_r)));
    let neg_yr = negmod(y_r, p);

    let (n_vars, weights, u_z, v_z) = match arity_m {
        4 => {
            // w = (u_1, v_0, u_2) with pole-deficit weights (3, 2, 1);
            // U_w(z) = -y_R v_0 + u_1 z + u_2 z^2, V_w(z) = v_0 + z.
            (
                3usize,
                vec![3u32, 2, 1],
                vec![mmap_var(1, neg_yr, p), mmap_var(0, 1, p), mmap_var(2, 1, p)],
                vec![mmap_var(1, 1, p), mmap_const(1, p)],
            )
        }
        5 => {
            // w = (u_1, v_0, u_2, v_1) with pole-deficit weights (4, 3, 2, 1);
            // U_w(z) = -y_R v_0 + u_1 z + u_2 z^2 + z^3, V_w(z) = v_0 + v_1 z.
            (
                4usize,
                vec![4u32, 3, 2, 1],
                vec![
                    mmap_var(1, neg_yr, p),
                    mmap_var(0, 1, p),
                    mmap_var(2, 1, p),
                    mmap_const(1, p),
                ],
                vec![mmap_var(1, 1, p), mmap_var(3, 1, p)],
            )
        }
        _ => panic!("arity_m must be 4 or 5, got {arity_m}"),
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
    let inv_top = invmod(top_coeff, p);
    let norm_low_coeffs: Vec<MultiMap> = diff[1..=arity_m]
        .iter()
        .map(|mj| mmap_scale(mj, inv_top, p))
        .collect();

    let a_sh = uni_taylor_shift(&base.a0, x_r, p);
    let b_sh = uni_taylor_shift(&base.b0, x_r, p);
    let a_sh_z: Vec<MultiMap> = a_sh.iter().map(|&c| mmap_const(c, p)).collect();
    let b_sh_z: Vec<MultiMap> = b_sh.iter().map(|&c| mmap_const(c, p)).collect();
    let av = poly_z_mul(&a_sh_z, &v_z, p);
    let bu = poly_z_mul(&b_sh_z, &u_z, p);
    let pw = poly_z_sub(&av, &bu, p);

    let mut rems = poly_z_rem_monic(&pw, &norm_low_coeffs, p);

    // Strip exact boundary factor v_0 (variable index 1) from R_0(w) = v_0 * R_0_tilde(w).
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

    RrPadeHigherSystem {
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

/// Programmatically verifies Theorems 6, 7, 8, and 9 on a constructed `m = 4` `RR-Padé-4` system.
pub fn audit_m4_monic_anchors(sys: &RrPadeHigherSystem, b_size: usize) -> MonicAnchorAudit {
    assert_eq!(sys.arity_m, 4);
    assert!(b_size >= 6 && b_size.is_multiple_of(2));
    let w = &sys.weighted_degrees_asc;
    let w_arr = [w[0], w[1], w[2], w[3]];
    let b32 = b_size as u32;
    assert_eq!(
        w_arr,
        [b32 - 3, b32, b32 - 2, b32 - 4],
        "expected (R_0_tilde, R_1, R_2, R_3) weights (B-3, B, B-2, B-4)"
    );

    let (u1_idx, u1_name) = if (b_size - 4).is_multiple_of(3) {
        (3usize, "R_3")
    } else if (b_size - 3).is_multiple_of(3) {
        (0usize, "R_0_tilde")
    } else {
        assert!((b_size - 2).is_multiple_of(3));
        (2usize, "R_2")
    };
    let u1_exp = (w_arr[u1_idx] / 3) as u8;
    let u1_coeff = sys.remainders_asc[u1_idx]
        .get(&[u1_exp, 0, 0, 0])
        .copied()
        .unwrap_or(0);
    assert_ne!(u1_coeff, 0, "Pigeonhole Monic u_1-anchor must be nonzero");

    let v0_r3_exp = ((b_size - 4) / 2) as u8;
    let v0_r2_exp = ((b_size - 2) / 2) as u8;
    let u2_r3_exp = (b_size - 4) as u8;
    let v0_r3_coeff = sys.remainders_asc[3]
        .get(&[0, v0_r3_exp, 0, 0])
        .copied()
        .unwrap_or(0);
    let v0_r2_coeff = sys.remainders_asc[2]
        .get(&[0, v0_r2_exp, 0, 0])
        .copied()
        .unwrap_or(0);
    let u2_r3_coeff = sys.remainders_asc[3]
        .get(&[0, 0, u2_r3_exp, 0])
        .copied()
        .unwrap_or(0);
    assert_ne!(
        v0_r3_coeff, 0,
        "R_3 pure v_0^((B-4)/2) anchor must be nonzero"
    );
    assert_ne!(
        v0_r2_coeff, 0,
        "R_2 pure v_0^((B-2)/2) anchor must be nonzero"
    );
    assert_ne!(u2_r3_coeff, 0, "R_3 pure u_2^(B-4) anchor must be nonzero");

    let bezout_dim = (b_size - 4) * (b_size - 3) * (b_size - 2) / 6;

    MonicAnchorAudit {
        b_size,
        wdegs_r0t_r1_r2_r3: w_arr,
        u1_anchor_eq: u1_name,
        u1_anchor_exp: u1_exp,
        u1_anchor_scalar_coeff: u1_coeff,
        v0_r3_scalar_coeff: v0_r3_coeff,
        v0_r2_scalar_coeff: v0_r2_coeff,
        u2_r3_scalar_coeff: u2_r3_coeff,
        theoretical_bezout_quotient_dim: bezout_dim,
    }
}
