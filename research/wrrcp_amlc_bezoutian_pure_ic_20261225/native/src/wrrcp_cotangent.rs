//! Weierstrass Riemann-Roch Cotangent Precompilation (`WRRCP`), Shared Subproduct-Tree
//! Fast Multipoint Evaluation (`WRRCP-FME`), Dual-Orientation `+-R_t` Cotangent Butterfly,
//! and `O(m * B)` 1D Scalar Univariate Witness Verification.
//!
//! Compiles the stripped `RR-Pade-m` (`m in {3, 4, 5}`) remainder system once per factor base
//! over the truncated elliptic coordinate ring `R_E = F_p[x] (+) y * F_p[x]` (`y^2 = x^3 + a x + b`),
//! auditing the Weierstrass Curve-Weight Reciprocity inequality (`2 deg_x f_0 <= W_q - |alpha|_wt`,
//! `2 deg_x f_1 + 3 <= W_q - |alpha|_wt`) and Genus-1 Pole-1 Weierstrass Gap target-invariance
//! (`|alpha|_wt in {W_q, W_q - 1} => constant`) across 100% of monomials.

use std::collections::BTreeMap;

use crate::fp_curve::{
    addmod, cz_rational_roots, invmod, mulmod, negmod, submod, uni_add, uni_divrem, uni_eval,
    uni_mul, uni_sub, uni_taylor_shift, uni_trim, with_op_counting, AffinePoint, FieldOpCounts,
    UniPoly, VerifiedOrdinaryCurveFp,
};
use crate::rr_pade_unified::{
    mono_add, mono_ord_deg, mono_wt_deg, Mono, MultiMap, PrincipalPadeBase, RrPadeUnifiedSystem,
};
use crate::subproduct_tree::PolyProductTree;

/// Element `even(x) + y * odd(x)` of `R_E = F_p[x, y] / (y^2 - (x^3 + a x + b))`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct CurvePoly {
    pub even: UniPoly,
    pub odd: UniPoly,
}

impl CurvePoly {
    #[inline]
    pub fn zero() -> Self {
        Self {
            even: Vec::new(),
            odd: Vec::new(),
        }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.even.is_empty() && self.odd.is_empty()
    }

    #[inline]
    pub fn is_constant(&self) -> bool {
        self.odd.is_empty() && self.even.len() <= 1
    }

    #[inline]
    pub fn const_val(&self) -> u64 {
        self.even.first().copied().unwrap_or(0)
    }

    pub fn from_const(c: u64, p: u64) -> Self {
        let v = c % p;
        Self {
            even: if v == 0 { Vec::new() } else { vec![v] },
            odd: Vec::new(),
        }
    }

    pub fn add(&self, other: &Self, p: u64) -> Self {
        Self {
            even: uni_add(&self.even, &other.even, p),
            odd: uni_add(&self.odd, &other.odd, p),
        }
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        Self {
            even: uni_sub(&self.even, &other.even, p),
            odd: uni_sub(&self.odd, &other.odd, p),
        }
    }

    pub fn scale(&self, s: u64, p: u64) -> Self {
        let sc = s % p;
        if sc == 0 || self.is_zero() {
            return Self::zero();
        }
        if sc == 1 {
            return self.clone();
        }
        let scale_u = |u: &[u64]| -> UniPoly {
            uni_trim(
                u.iter()
                    .map(|&c| if c == 0 { 0 } else { mulmod(c, sc, p) })
                    .collect(),
            )
        };
        Self {
            even: scale_u(&self.even),
            odd: scale_u(&self.odd),
        }
    }

    pub fn mul(&self, other: &Self, f_rhs: &[u64], p: u64) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let e0 = uni_mul(&self.even, &other.even, p);
        let o_prod = uni_mul(&self.odd, &other.odd, p);
        let e_odd = if o_prod.is_empty() {
            Vec::new()
        } else {
            uni_mul(&o_prod, f_rhs, p)
        };
        let even = uni_add(&e0, &e_odd, p);
        let o1 = uni_mul(&self.even, &other.odd, p);
        let o2 = uni_mul(&self.odd, &other.even, p);
        let odd = uni_add(&o1, &o2, p);
        Self { even, odd }
    }

    #[inline]
    pub fn eval_at_point(&self, x: u64, y: u64, p: u64) -> u64 {
        let ev = if self.even.is_empty() {
            0
        } else {
            uni_eval(&self.even, x, p)
        };
        if self.odd.is_empty() {
            ev
        } else {
            let od = mulmod(y, uni_eval(&self.odd, x, p), p);
            if ev == 0 {
                od
            } else {
                addmod(ev, od, p)
            }
        }
    }
}

type CurveMultiMap = BTreeMap<Mono, CurvePoly>;

fn cmap_var(var_idx: usize, coeff: CurvePoly) -> CurveMultiMap {
    let mut out = CurveMultiMap::new();
    if !coeff.is_zero() {
        let mut e = [0u8; 4];
        e[var_idx] = 1;
        out.insert(e, coeff);
    }
    out
}

fn cmap_const(coeff: CurvePoly) -> CurveMultiMap {
    let mut out = CurveMultiMap::new();
    if !coeff.is_zero() {
        out.insert([0, 0, 0, 0], coeff);
    }
    out
}

fn cmap_scale(a: &CurveMultiMap, s: u64, p: u64) -> CurveMultiMap {
    let mut out = CurveMultiMap::new();
    for (&k, v) in a {
        let nv = v.scale(s, p);
        if !nv.is_zero() {
            out.insert(k, nv);
        }
    }
    out
}

fn cmap_add(a: &CurveMultiMap, b: &CurveMultiMap, p: u64) -> CurveMultiMap {
    let mut out = a.clone();
    for (&k, bv) in b {
        let nv = match out.get(&k) {
            Some(av) => av.add(bv, p),
            None => bv.clone(),
        };
        if nv.is_zero() {
            out.remove(&k);
        } else {
            out.insert(k, nv);
        }
    }
    out
}

fn cmap_sub(a: &CurveMultiMap, b: &CurveMultiMap, p: u64) -> CurveMultiMap {
    let mut out = a.clone();
    let zero = CurvePoly::zero();
    for (&k, bv) in b {
        let nv = match out.get(&k) {
            Some(av) => av.sub(bv, p),
            None => zero.sub(bv, p),
        };
        if nv.is_zero() {
            out.remove(&k);
        } else {
            out.insert(k, nv);
        }
    }
    out
}

fn cmap_mul(a: &CurveMultiMap, b: &CurveMultiMap, f_rhs: &[u64], p: u64) -> CurveMultiMap {
    if a.is_empty() || b.is_empty() {
        return CurveMultiMap::new();
    }
    let mut out = CurveMultiMap::new();
    for (&ea, ca) in a {
        for (&eb, cb) in b {
            let k = mono_add(ea, eb);
            let prod = ca.mul(cb, f_rhs, p);
            if prod.is_zero() {
                continue;
            }
            let nv = match out.get(&k) {
                Some(cur) => cur.add(&prod, p),
                None => prod,
            };
            if nv.is_zero() {
                out.remove(&k);
            } else {
                out.insert(k, nv);
            }
        }
    }
    out
}

fn cpoly_z_mul(
    az: &[CurveMultiMap],
    bz: &[CurveMultiMap],
    f_rhs: &[u64],
    p: u64,
) -> Vec<CurveMultiMap> {
    let mut out = vec![CurveMultiMap::new(); az.len() + bz.len() - 1];
    for (i, a) in az.iter().enumerate() {
        if a.is_empty() {
            continue;
        }
        for (j, b) in bz.iter().enumerate() {
            if !b.is_empty() {
                let prod = cmap_mul(a, b, f_rhs, p);
                out[i + j] = cmap_add(&out[i + j], &prod, p);
            }
        }
    }
    out
}

fn cpoly_z_sub(az: &[CurveMultiMap], bz: &[CurveMultiMap], p: u64) -> Vec<CurveMultiMap> {
    let len = az.len().max(bz.len());
    let empty = CurveMultiMap::new();
    (0..len)
        .map(|i| cmap_sub(az.get(i).unwrap_or(&empty), bz.get(i).unwrap_or(&empty), p))
        .collect()
}

fn cpoly_z_rem_monic(
    pz: &[CurveMultiMap],
    modulus_low: &[CurveMultiMap],
    f_rhs: &[u64],
    p: u64,
) -> Vec<CurveMultiMap> {
    let m = modulus_low.len();
    let mut cur = pz.to_vec();
    if cur.len() <= m {
        cur.resize(m, CurveMultiMap::new());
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
                let prod = cmap_mul(&lead, cj, f_rhs, p);
                cur[shift + j] = cmap_sub(&cur[shift + j], &prod, p);
            }
        }
    }
    cur.truncate(m);
    while cur.len() < m {
        cur.push(CurveMultiMap::new());
    }
    cur
}

/// Expand `f(x + z) = sum_{k=0}^{deg f} f_k(x) z^k` symbolically over `F_p[x]`.
fn expand_bivariate_shift_x_plus_z(f: &[u64], p: u64) -> Vec<CurveMultiMap> {
    if f.is_empty() {
        return vec![CurveMultiMap::new()];
    }
    // Horner in `z`: `acc(x, z) <- acc(x, z) * (x + z) + c`
    let mut acc: Vec<UniPoly> = vec![vec![*f.last().unwrap()]];
    let x_poly = vec![0u64, 1u64];
    for &c in f.iter().rev().skip(1) {
        let mut nxt = vec![Vec::new(); acc.len() + 1];
        for (k, uk) in acc.iter().enumerate() {
            if !uk.is_empty() {
                let x_uk = uni_mul(uk, &x_poly, p);
                nxt[k] = uni_add(&nxt[k], &x_uk, p);
                nxt[k + 1] = uni_add(&nxt[k + 1], uk, p);
            }
        }
        if c != 0 {
            nxt[0] = uni_add(&nxt[0], &[c], p);
        }
        acc = nxt;
    }
    acc.into_iter()
        .map(|u| {
            cmap_const(CurvePoly {
                even: u,
                odd: Vec::new(),
            })
        })
        .collect()
}

#[derive(Clone, Debug)]
pub struct LiveInputSpec {
    pub eq_idx: usize,
    pub col_idx: usize,
    pub mono: Mono,
    pub poly: CurvePoly,
}

#[derive(Clone, Debug)]
pub struct CompiledWrrcpCotangent {
    pub arity_m: usize,
    pub n_vars: usize,
    pub b_size: usize,
    pub pole_deficit_weights: Vec<u32>,
    pub eq_target_weights: Vec<u32>,
    pub remainders_curve_asc: Vec<CurveMultiMap>,
    pub norm_low_curve: Vec<CurveMultiMap>,
    pub u_z_curve: Vec<CurveMultiMap>,
    pub v_z_curve: Vec<CurveMultiMap>,
    pub max_even_x_deg: usize,
    pub max_odd_x_deg: usize,
    pub total_monomials_audited: usize,
    pub weierstrass_gap_constants: usize,
    pub reciprocity_violations: usize,
    pub compile_counts: FieldOpCounts,
}

/// Compile the `RR-Pade-m` (`m in {3, 4, 5}`) cotangent representation once per factor base.
pub fn compile_wrrcp_cotangent(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    arity_m: usize,
) -> CompiledWrrcpCotangent {
    let p = curve.p;
    let b_size = base.points.len();
    let f_rhs = vec![curve.b, curve.a, 0u64, 1u64];

    let (
        (
            n_vars,
            weights,
            eq_target_weights,
            rems,
            norm_low_curve,
            u_z,
            v_z,
            max_even,
            max_odd,
            tot_monos,
            gap_consts,
            violations,
        ),
        counts,
    ) = with_op_counting(|| {
        let neg_y = CurvePoly {
            even: Vec::new(),
            odd: vec![p - 1],
        };
        let one_cp = CurvePoly::from_const(1, p);
        let (n_vars, weights, eq_wts, u_z, v_z) = match arity_m {
            3 => (
                2usize,
                vec![2u32, 1],
                vec![b_size as u32, (b_size - 1) as u32, (b_size - 3) as u32],
                vec![
                    cmap_var(1, neg_y),
                    cmap_var(0, one_cp.clone()),
                    cmap_const(one_cp.clone()),
                ],
                vec![cmap_var(1, one_cp)],
            ),
            4 => (
                3usize,
                vec![3u32, 2, 1],
                vec![
                    b_size as u32,
                    b_size as u32,
                    (b_size - 2) as u32,
                    (b_size - 4) as u32,
                ],
                vec![
                    cmap_var(1, neg_y),
                    cmap_var(0, one_cp.clone()),
                    cmap_var(2, one_cp.clone()),
                ],
                vec![cmap_var(1, one_cp.clone()), cmap_const(one_cp)],
            ),
            5 => (
                4usize,
                vec![4u32, 3, 2, 1],
                vec![
                    b_size as u32,
                    (b_size + 1) as u32,
                    (b_size - 1) as u32,
                    (b_size - 3) as u32,
                    (b_size - 5) as u32,
                ],
                vec![
                    cmap_var(1, neg_y),
                    cmap_var(0, one_cp.clone()),
                    cmap_var(2, one_cp.clone()),
                    cmap_const(one_cp.clone()),
                ],
                vec![cmap_var(1, one_cp.clone()), cmap_var(3, one_cp)],
            ),
            _ => panic!("arity_m must be 3, 4, or 5"),
        };

        // f(x + z) = (x^3 + a x + b) + (3 x^2 + a) z + (3 x) z^2 + z^3
        let f_shift_z = vec![
            cmap_const(CurvePoly {
                even: f_rhs.clone(),
                odd: Vec::new(),
            }),
            cmap_const(CurvePoly {
                even: uni_trim(vec![curve.a, 0, 3 % p]),
                odd: Vec::new(),
            }),
            cmap_const(CurvePoly {
                even: uni_trim(vec![0, 3 % p]),
                odd: Vec::new(),
            }),
            cmap_const(CurvePoly::from_const(1, p)),
        ];

        let u_sq = cpoly_z_mul(&u_z, &u_z, &f_rhs, p);
        let v_sq = cpoly_z_mul(&v_z, &v_z, &f_rhs, p);
        let fv_sq = cpoly_z_mul(&f_shift_z, &v_sq, &f_rhs, p);
        let diff = cpoly_z_sub(&u_sq, &fv_sq, p);
        assert!(diff[0].is_empty(), "symbolic z^0 term must cancel in R_E");

        let (&top_exp, top_cp) = diff[arity_m + 1].iter().next().unwrap();
        assert_eq!(top_exp, [0, 0, 0, 0]);
        assert!(top_cp.is_constant());
        let tc = top_cp.const_val();
        assert!(tc == 1 || tc == p - 1);
        let scale_top = if tc == 1 { 1 } else { p - 1 };
        let norm_low: Vec<CurveMultiMap> = diff[1..=arity_m]
            .iter()
            .map(|mj| cmap_scale(mj, scale_top, p))
            .collect();

        let a_sh_z = expand_bivariate_shift_x_plus_z(&base.a0, p);
        let b_sh_z = expand_bivariate_shift_x_plus_z(&base.b0, p);
        let av = cpoly_z_mul(&a_sh_z, &v_z, &f_rhs, p);
        let bu = cpoly_z_mul(&b_sh_z, &u_z, &f_rhs, p);
        let pw = cpoly_z_sub(&av, &bu, p);
        let mut rems = cpoly_z_rem_monic(&pw, &norm_low, &f_rhs, p);

        // Strip `v_0` (variable index 1) from `rems[0]`
        let mut r0_stripped = CurveMultiMap::new();
        for (&exp, cp) in &rems[0] {
            assert!(exp[1] >= 1, "symbolic R_0(w) must be divisible by v_0");
            let mut e2 = exp;
            e2[1] -= 1;
            r0_stripped.insert(e2, cp.clone());
        }
        rems[0] = r0_stripped;

        let mut max_even = 0usize;
        let mut max_odd = 0usize;
        let mut tot_monos = 0usize;
        let mut gap_consts = 0usize;
        let mut violations = 0usize;

        for (q, rm) in rems.iter().enumerate() {
            let w_eq = eq_wts[q];
            for (&mono, cp) in rm {
                tot_monos += 1;
                let w_m = mono_wt_deg(mono, &weights);
                if w_m > w_eq {
                    violations += 1;
                    continue;
                }
                let budget = (w_eq - w_m) as usize;
                if !cp.even.is_empty() {
                    let de = cp.even.len() - 1;
                    max_even = max_even.max(de);
                    if 2 * de > budget {
                        violations += 1;
                    }
                }
                if !cp.odd.is_empty() {
                    let do_deg = cp.odd.len() - 1;
                    max_odd = max_odd.max(do_deg);
                    if 2 * do_deg + 3 > budget {
                        violations += 1;
                    }
                }
                if budget <= 1 {
                    if cp.is_constant() {
                        gap_consts += 1;
                    } else {
                        violations += 1;
                    }
                }
            }
        }
        (
            n_vars, weights, eq_wts, rems, norm_low, u_z, v_z, max_even, max_odd, tot_monos,
            gap_consts, violations,
        )
    });

    assert_eq!(
        violations, 0,
        "Weierstrass Curve-Weight Reciprocity & Pole-1 Gap Theorem violated!"
    );

    CompiledWrrcpCotangent {
        arity_m,
        n_vars,
        b_size,
        pole_deficit_weights: weights,
        eq_target_weights,
        remainders_curve_asc: rems,
        norm_low_curve,
        u_z_curve: u_z,
        v_z_curve: v_z,
        max_even_x_deg: max_even,
        max_odd_x_deg: max_odd,
        total_monomials_audited: tot_monos,
        weierstrass_gap_constants: gap_consts,
        reciprocity_violations: violations,
        compile_counts: counts,
    }
}

impl CompiledWrrcpCotangent {
    /// Materialize a full `RrPadeUnifiedSystem` at `target_r = (x_r, y_r)` directly from `WRRCP`
    /// without running multivariate polynomial division (used for 2-probe compilation & rare fallbacks).
    pub fn eval_full_system_at_target(
        &self,
        curve: &VerifiedOrdinaryCurveFp,
        target_r: (u64, u64),
    ) -> RrPadeUnifiedSystem {
        let p = curve.p;
        let (xr, yr) = target_r;
        let eval_cmap = |cm: &CurveMultiMap| -> MultiMap {
            let mut out = MultiMap::new();
            for (&m, cp) in cm {
                let v = cp.eval_at_point(xr, yr, p);
                if v != 0 {
                    out.insert(m, v);
                }
            }
            out
        };
        let rems: Vec<MultiMap> = self.remainders_curve_asc.iter().map(eval_cmap).collect();
        let norm_low: Vec<MultiMap> = self.norm_low_curve.iter().map(eval_cmap).collect();
        let u_z: Vec<MultiMap> = self.u_z_curve.iter().map(eval_cmap).collect();
        let v_z: Vec<MultiMap> = self.v_z_curve.iter().map(eval_cmap).collect();
        let ordinary_degrees_asc = rems
            .iter()
            .map(|rm| {
                rm.keys()
                    .map(|&e| mono_ord_deg(e, self.n_vars))
                    .max()
                    .unwrap_or(0)
            })
            .collect();
        let weighted_degrees_asc = rems
            .iter()
            .map(|rm| {
                rm.keys()
                    .map(|&e| mono_wt_deg(e, &self.pole_deficit_weights))
                    .max()
                    .unwrap_or(0)
            })
            .collect();
        RrPadeUnifiedSystem {
            arity_m: self.arity_m,
            n_vars: self.n_vars,
            pole_deficit_weights: self.pole_deficit_weights.clone(),
            target_r,
            remainders_asc: rems,
            norm_low_coeffs: norm_low,
            u_z_maps: u_z,
            v_z_maps: v_z,
            ordinary_degrees_asc,
            weighted_degrees_asc,
        }
    }

    /// Evaluate ONLY the `AMLC`-live input entries across `targets` via triangular Riemann-Roch
    /// power-basis dot products (`O(B)` power setup per target, `0` ops on Weierstrass-gap constants!).
    /// When `dual_pm == true`, emits `2 * targets.len()` rows (`2*t` for `+R_t`, `2*t + 1` for `-R_t`)
    /// via a single `(even + odd, even - odd)` butterfly per live monomial!
    pub fn eval_live_inputs_trimat_batch(
        &self,
        targets: &[(u64, u64)],
        live_specs: &[LiveInputSpec],
        dual_pm: bool,
        p: u64,
    ) -> Vec<Vec<u64>> {
        let t_in = targets.len();
        let t_out = if dual_pm { 2 * t_in } else { t_in };
        let n_live = live_specs.len();
        let max_pow = self.max_even_x_deg.max(self.max_odd_x_deg);

        // Precompute `[1, x_t, x_t^2, ..., x_t^max_pow]` per input target `t`
        let mut x_pows: Vec<Vec<u64>> = Vec::with_capacity(t_in);
        for &(xt, _) in targets {
            let mut pw = Vec::with_capacity(max_pow + 1);
            pw.push(1u64);
            for _ in 0..max_pow {
                pw.push(mulmod(*pw.last().unwrap(), xt, p));
            }
            x_pows.push(pw);
        }

        let mut out = vec![vec![0u64; n_live]; t_out];
        for (l_idx, spec) in live_specs.iter().enumerate() {
            let cp = &spec.poly;
            if cp.is_constant() {
                let cv = cp.const_val();
                if cv != 0 {
                    for row in &mut out {
                        row[l_idx] = cv;
                    }
                }
                continue;
            }
            for (t, &(_, yt)) in targets.iter().enumerate() {
                let pws = &x_pows[t];
                let mut ev = 0u64;
                for (d, &c) in cp.even.iter().enumerate() {
                    if c != 0 {
                        let term = if d == 0 { c } else { mulmod(c, pws[d], p) };
                        ev = if ev == 0 { term } else { addmod(ev, term, p) };
                    }
                }
                if cp.odd.is_empty() {
                    if dual_pm {
                        out[2 * t][l_idx] = ev;
                        out[2 * t + 1][l_idx] = ev;
                    } else {
                        out[t][l_idx] = ev;
                    }
                } else {
                    let mut od_x = 0u64;
                    for (d, &c) in cp.odd.iter().enumerate() {
                        if c != 0 {
                            let term = if d == 0 { c } else { mulmod(c, pws[d], p) };
                            od_x = if od_x == 0 {
                                term
                            } else {
                                addmod(od_x, term, p)
                            };
                        }
                    }
                    let od = if od_x == 0 { 0 } else { mulmod(yt, od_x, p) };
                    if dual_pm {
                        out[2 * t][l_idx] = addmod(ev, od, p);
                        out[2 * t + 1][l_idx] = submod(ev, od, p);
                    } else {
                        out[t][l_idx] = addmod(ev, od, p);
                    }
                }
            }
        }
        out
    }

    /// Evaluate ONLY the `AMLC`-live input entries across `targets` using ONE shared binary
    /// subproduct tree `prod_{t=0}^{T-1} (X - x_t)` (`WRRCP-FME`), breaking `Theta(B^m)` per-target
    /// system construction to `O~(B^(m-1))` amortized per target for large batches `T >= B`.
    pub fn eval_live_inputs_fme_batch(
        &self,
        targets: &[(u64, u64)],
        live_specs: &[LiveInputSpec],
        dual_pm: bool,
        p: u64,
    ) -> Vec<Vec<u64>> {
        if targets.is_empty() {
            return Vec::new();
        }
        let t_in = targets.len();
        let t_out = if dual_pm { 2 * t_in } else { t_in };
        let n_live = live_specs.len();
        let xs: Vec<u64> = targets.iter().map(|&(x, _)| x).collect();
        let tree = PolyProductTree::from_points(&xs, p).unwrap();

        let mut out = vec![vec![0u64; n_live]; t_out];
        for (l_idx, spec) in live_specs.iter().enumerate() {
            let cp = &spec.poly;
            if cp.is_constant() {
                let cv = cp.const_val();
                if cv != 0 {
                    for row in &mut out {
                        row[l_idx] = cv;
                    }
                }
                continue;
            }
            let evs = if cp.even.is_empty() {
                vec![0u64; t_in]
            } else {
                tree.multipoint_eval(&cp.even, t_in, p)
            };
            if cp.odd.is_empty() {
                for (t, &ev) in evs.iter().enumerate() {
                    if dual_pm {
                        out[2 * t][l_idx] = ev;
                        out[2 * t + 1][l_idx] = ev;
                    } else {
                        out[t][l_idx] = ev;
                    }
                }
            } else {
                let ods_x = tree.multipoint_eval(&cp.odd, t_in, p);
                for t in 0..t_in {
                    let od = if ods_x[t] == 0 {
                        0
                    } else {
                        mulmod(targets[t].1, ods_x[t], p)
                    };
                    if dual_pm {
                        out[2 * t][l_idx] = addmod(evs[t], od, p);
                        out[2 * t + 1][l_idx] = submod(evs[t], od, p);
                    } else {
                        out[t][l_idx] = addmod(evs[t], od, p);
                    }
                }
            }
        }
        out
    }
}

pub enum Scalar1dWitnessOutcome {
    Unsat,
    SatTuple(Vec<usize>),
    NeedsFallback,
}

/// Verify a candidate witness `w_star in F_p^(m-1)` in `O(m * B)` 1D scalar univariate operations
/// by shifting ONLY the degree-`<= m` witness polynomials `(U_{w*}, V_{w*}, N_{w*})` to global `X`
/// coordinates (`z = X - x_r`) and dividing `A_0(X) V(X - x_r) - B_0(X) U(X - x_r)` by monic
/// degree-`m` `N_{w*}(X - x_r)` (zero multivariate polynomial evaluations!).
pub fn verify_and_lift_1d_scalar_witness(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    target_r: (u64, u64),
    arity_m: usize,
    w_star: &[u64],
) -> Scalar1dWitnessOutcome {
    let p = curve.p;
    let (xr, yr) = target_r;
    let neg_yr = negmod(yr, p);

    // Chart-boundary guard: if `v_0 == 0`, defer to full stripped system fallback so `R_0 = v_0 * R_0_tilde`
    // cannot mask a nonzero `R_0_tilde` at `v_0 = 0`.
    let v0_val = w_star[1];
    if v0_val == 0 {
        return Scalar1dWitnessOutcome::NeedsFallback;
    }

    let (u_z, v_z): (UniPoly, UniPoly) = match arity_m {
        3 => (
            uni_trim(vec![mulmod(neg_yr, v0_val, p), w_star[0], 1]),
            uni_trim(vec![v0_val]),
        ),
        4 => (
            uni_trim(vec![mulmod(neg_yr, v0_val, p), w_star[0], w_star[2]]),
            uni_trim(vec![v0_val, 1]),
        ),
        5 => (
            uni_trim(vec![mulmod(neg_yr, v0_val, p), w_star[0], w_star[2], 1]),
            uni_trim(vec![v0_val, w_star[3]]),
        ),
        _ => panic!("unsupported arity_m"),
    };

    let alpha2 = mulmod(3 % p, xr, p);
    let alpha1 = addmod(mulmod(alpha2, xr, p), curve.a, p);
    let yr2 = mulmod(yr, yr, p);
    let f_shift_z = vec![yr2, alpha1, alpha2, 1u64];

    let u_sq = uni_mul(&u_z, &u_z, p);
    let v_sq = uni_mul(&v_z, &v_z, p);
    let fv_sq = uni_mul(&f_shift_z, &v_sq, p);
    let diff = uni_sub(&u_sq, &fv_sq, p);
    if diff.len() != arity_m + 2 || diff[0] != 0 {
        return Scalar1dWitnessOutcome::NeedsFallback;
    }
    let top_c = diff[arity_m + 1];
    let scale = if top_c == 1 { 1 } else { p - 1 };
    let norm_z: UniPoly = diff[1..=arity_m + 1]
        .iter()
        .map(|&c| {
            if scale == 1 || c == 0 {
                c
            } else {
                mulmod(c, scale, p)
            }
        })
        .collect();

    // Shift degree-`<= 3` `u_z, v_z` and degree-`m` `norm_z` to global `X` (`z = X - xr`),
    // avoiding `O(B^2)` Taylor shifts of degree-`B/2` `A_0(X), B_0(X)`!
    let neg_xr = negmod(xr, p);
    let u_x = uni_taylor_shift(&u_z, neg_xr, p);
    let v_x = uni_taylor_shift(&v_z, neg_xr, p);
    let norm_x = uni_taylor_shift(&norm_z, neg_xr, p);

    let av_x = uni_mul(&base.a0, &v_x, p);
    let bu_x = uni_mul(&base.b0, &u_x, p);
    let pw_x = uni_sub(&av_x, &bu_x, p);
    let (_, rem_x) = uni_divrem(&pw_x, &norm_x, p);

    if !rem_x.is_empty() {
        return Scalar1dWitnessOutcome::Unsat;
    }

    // `rem_x == 0`: `w_star` is an exact root of all `m` stripped equations! Extract `m` roots in `F_p`.
    let z_roots = cz_rational_roots(&norm_z, p);
    if z_roots.len() != arity_m {
        return Scalar1dWitnessOutcome::Unsat;
    }
    let mut indices = Vec::with_capacity(arity_m);
    let mut acc_pt: AffinePoint = None;
    for &zk in &z_roots {
        let uz = uni_eval(&u_z, zk, p);
        let vz = uni_eval(&v_z, zk, p);
        if vz == 0 {
            return Scalar1dWitnessOutcome::Unsat;
        }
        let yk = mulmod(uz, invmod(vz, p), p);
        let xk = addmod(zk, xr, p);
        let Some(&fb_idx) = base.index_by_x.get(&xk) else {
            return Scalar1dWitnessOutcome::Unsat;
        };
        if base.points[fb_idx].1 != yk {
            return Scalar1dWitnessOutcome::Unsat;
        }
        indices.push(fb_idx);
        acc_pt = curve.add(acc_pt, Some((xk, yk)));
    }
    if acc_pt != Some(target_r) {
        return Scalar1dWitnessOutcome::Unsat;
    }
    indices.sort_unstable();
    Scalar1dWitnessOutcome::SatTuple(indices)
}
