//! Stratum-specific gluing & Weil-descent engines:
//! - Stratum 1 (`F_p`, `3 | t_E`): Universal `(2,2)` `delta`-twist-gluing & zero-sqrt 0-inversion
//!   projective `(2,2)`-self-gluing (`\tilde{C}_{EE}`), plus classic `ICM-23` `C_c -> E_1` check.
//! - Stratum 2 (`F_{q^2}`, `q in {31, 61, 101, 151}`, `3 | t_E`): Non-square `C_1` complement
//!   `E : y^2 = x(x^2 + B_1 x + C_1)` (`#E = 2 * n`, `C_1` & `Delta_1` non-squares in `F_{q^2}`,
//!   blocking `(2,2)` conjugate gluing even under odd Vélu walks), paired with admissible
//!   `F_{q^2} -> F_q` reciprocal `(2,2)` conjugate-gluing Weil descent for any odd prime `q`.
//! - Stratum 3 (`F_{q^3}`, `q in {11, 17, 23, 31}`):
//!   * Sub-panel 3A (`4 not | #E(F_{q^3})`, `3 | t_E`, non-square `C_1` complement, `0` Ciani
//!     escapes under exhaustive `F_{q^3}` Vélu `ell in {2, 3, 5}` scan);
//!   * Sub-panel 3B (`4 | #E(F_{q^3})`, non-Ciani / cyclic-`Z/4Z` or Vélu-stepped origin `E_0`
//!     routed cold via `F_{q^3}` Vélu isogeny `psi : E_0 -> E_Ciani` into Ciani `(2,2,2)` smooth
//!     plane-quartic genus-3 Weil descent over `F_q`).

use std::collections::HashMap;
use std::time::Instant;

use crate::curves_and_torsion::{
    count_points_exact, enumerate_velu_neighbors, eval_velu_isogeny_pt, find_first_prime_order_trace3_fp,
    EcPt, SwCurve,
};
use crate::fields::{
    derive_secret_scalar, is_prime_u64, rref_homog_mod_n, FieldCtx, Fp, Fq2, Fq2Elem, Fq3, Fq3Elem,
    OpMetrics,
};
use crate::solvers_generic::{
    cantor_reduce, p_add, p_divmod, p_monic, p_mul, p_neg, p_sub, p_xgcd, solve_kuhn_deg3_coset_ic,
    solve_native_s3_ic, solve_pollard_rho, ArmMetrics, Poly7,
};

// ============================================================================
// STRATUM 1: Prime-Field F_p (3 | t_E) Universal (2,2)-Twist & (2,2)-Self Gluing
// ============================================================================

fn frobenius_cubic_mod_f(curve: &SwCurve<Fp>, m: &mut OpMetrics) -> [u64; 3] {
    let fp = &curve.ctx;
    let poly3_mul = |x: [u64; 3], y: [u64; 3], m: &mut OpMetrics| -> [u64; 3] {
        let mut c0 = fp.mul_u(x[0], y[0], m);
        let mut c1 = fp.add_u(fp.mul_u(x[0], y[1], m), fp.mul_u(x[1], y[0], m), m);
        let mut c2 = fp.add_u(
            fp.add_u(fp.mul_u(x[0], y[2], m), fp.mul_u(x[1], y[1], m), m),
            fp.mul_u(x[2], y[0], m),
            m,
        );
        let c3 = fp.add_u(fp.mul_u(x[1], y[2], m), fp.mul_u(x[2], y[1], m), m);
        let c4 = fp.mul_u(x[2], y[2], m);
        c2 = fp.sub_u(c2, fp.mul_u(curve.a, c4, m), m);
        c1 = fp.sub_u(c1, fp.mul_u(curve.b, c4, m), m);
        c1 = fp.sub_u(c1, fp.mul_u(curve.a, c3, m), m);
        c0 = fp.sub_u(c0, fp.mul_u(curve.b, c3, m), m);
        [c0, c1, c2]
    };
    let mut res = [1u64, 0, 0];
    let mut cur = [0u64, 1, 0];
    let mut exp = fp.p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = poly3_mul(res, cur, m);
        }
        exp >>= 1;
        if exp > 0 {
            cur = poly3_mul(cur, cur, m);
        }
    }
    res
}

#[derive(Clone, Copy)]
struct SelfFbEntry {
    yt_can: u64,
    col1: usize,
    sign1: i8,
    col2: usize,
    sign2: i8,
}

#[derive(Clone, Copy)]
struct CachedSelfProbe {
    us: u64,
    vs: u64,
    s1: u64,
    yt1: u64,
    yt1_sq: u64,
    s2: u64,
    k2: u64,
    k2_sq: u64,
}

#[inline]
fn eval_minus_v_proj(
    fp: &Fp,
    params: (u64, u64, u64, u64),
    inv_ds: u64,
    x: u64,
    m: &mut OpMetrics,
) -> u64 {
    let (k2, yt1, s1, s2) = params;
    let t1 = fp.sub_u(fp.mul_u(k2, x, m), yt1, m);
    let t2 = fp.sub_u(fp.mul_u(t1, x, m), fp.mul_u(k2, s1, m), m);
    let v_num = fp.add_u(fp.mul_u(t2, x, m), fp.mul_u(yt1, s2, m), m);
    fp.neg_u(fp.mul_u(v_num, inv_ds, m), m)
}

/// Runs universal `(2,2)` `delta`-twist-gluing and zero-sqrt 0-inversion projective `(2,2)`-self-gluing
/// on `curve` (`E/F_p`, `#E = n` odd prime), returning `(twist_arm, self_arm, matched_fb_size)`.
pub fn solve_stratum1_gluing22(
    curve: &SwCurve<Fp>,
    target_q: (u64, u64),
) -> (ArmMetrics, ArmMetrics, usize) {
    let p = curve.ctx.p;
    let n = curve.n;
    let fp = &curve.ctx;
    let fn_ctx = Fp::new(n);

    let max_fb = ((0.43 * (n as f64).sqrt()) as usize).max(6);
    let m_tot = (max_fb / 3).max(2);
    let b_size = 3 * m_tot;
    assert!((b_size as f64) < 0.45 * (n as f64).sqrt());

    let mut m_setup = OpMetrics::default();
    let [u0, u1, u2] = frobenius_cubic_mod_f(curve, &mut m_setup);
    assert_ne!(u2, 0);
    let inv_u2 = fp.inv_u(u2, &mut m_setup).unwrap();
    let x0 = fp.mul_u(u1, inv_u2, &mut m_setup);
    let alpha = fp.sub_u(
        fp.sub_u(u0, fp.mul_u(u1, x0, &mut m_setup), &mut m_setup),
        fp.mul_u(curve.a, u2, &mut m_setup),
        &mut m_setup,
    );
    let d_diff = fp.sub_u(alpha, x0, &mut m_setup);
    let inv_d = fp.inv_u(d_diff, &mut m_setup).unwrap();
    let delta_qnr = fp.qnr;
    let inv_delta = fp.inv_u(delta_qnr, &mut m_setup).unwrap();
    let delta2 = fp.sqr_u(delta_qnr, &mut m_setup);
    let d_delta3 = fp.mul_u(d_diff, fp.mul_u(delta2, delta_qnr, &mut m_setup), &mut m_setup);
    let three_x0 = fp.mul_u(3 % p, x0, &mut m_setup);
    let three_x0_delta2 = fp.mul_u(three_x0, delta2, &mut m_setup);

    let mobius_t = |z: u64, m: &mut OpMetrics| -> Option<u64> {
        if z == x0 {
            return None;
        }
        let inv = fp.inv_u(fp.sub_u(z, x0, m), m)?;
        let d2 = fp.sqr_u(d_diff, m);
        Some(fp.sub_u(alpha, fp.mul_u(d2, inv, m), m))
    };

    // Build T-closed 3-cycle factor base for (2,2)-self-gluing
    let t0_self = Instant::now();
    let mut ops_self = m_setup;
    let mut visited = vec![false; p as usize];
    let mut triples = Vec::with_capacity(m_tot);
    for z0 in 0..p {
        if visited[z0 as usize] || z0 == x0 || z0 == alpha {
            continue;
        }
        let Some(z1) = mobius_t(z0, &mut ops_self) else {
            continue;
        };
        if z1 == x0 || z1 == alpha {
            continue;
        }
        let Some(z2) = mobius_t(z1, &mut ops_self) else {
            continue;
        };
        if z2 == x0 || z2 == alpha || mobius_t(z2, &mut ops_self) != Some(z0) {
            continue;
        }
        if z0 == z1 || z1 == z2 || z0 == z2 {
            continue;
        }
        visited[z0 as usize] = true;
        visited[z1 as usize] = true;
        visited[z2 as usize] = true;
        let mut ok_lift = true;
        for zk in [z0, z1, z2] {
            let fk = curve.eval_f(zk, &mut ops_self);
            let sk = fp.mul_u(fp.sub_u(x0, zk, &mut ops_self), inv_d, &mut ops_self);
            if !fp.is_square_non_zero(fk, &mut ops_self) || !fp.is_square_non_zero(sk, &mut ops_self)
            {
                ok_lift = false;
                break;
            }
        }
        if ok_lift {
            triples.push([z0, z1, z2]);
            if triples.len() == m_tot {
                break;
            }
        }
    }
    assert_eq!(triples.len(), m_tot);

    let mut x_self_map: HashMap<u64, SelfFbEntry> = HashMap::with_capacity(6 * m_tot);
    for (ti, &[z0, z1, z2]) in triples.iter().enumerate() {
        let zs = [z0, z1, z2];
        let mut ps = [(0u64, 0u64); 3];
        for k in 0..3 {
            let yk = fp.sqrt_u(curve.eval_f(zs[k], &mut ops_self), &mut ops_self).unwrap();
            ps[k] = (zs[k], yk);
        }
        let base = 3 * ti;
        for k in 0..3 {
            let (zk, yk) = ps[k];
            let sk = fp.mul_u(fp.sub_u(x0, zk, &mut ops_self), inv_d, &mut ops_self);
            let mut xk = fp.sqrt_u(sk, &mut ops_self).unwrap();
            if xk > (p - 1) / 2 {
                xk = fp.neg_u(xk, &mut ops_self);
            }
            let ytk = fp.mul_u(yk, inv_d, &mut ops_self);
            let inv_x = fp.inv_u(xk, &mut ops_self).unwrap();
            let inv_x3 = fp.mul_u(fp.sqr_u(inv_x, &mut ops_self), inv_x, &mut ops_self);
            let y2_img = fp.mul_u(yk, inv_x3, &mut ops_self);
            let s2 = if y2_img == ps[(k + 1) % 3].1 { 1i8 } else { -1i8 };
            x_self_map.insert(
                xk,
                SelfFbEntry {
                    yt_can: ytk,
                    col1: base + k,
                    sign1: 1,
                    col2: base + ((k + 1) % 3),
                    sign2: s2,
                },
            );
            x_self_map.insert(
                fp.neg_u(xk, &mut ops_self),
                SelfFbEntry {
                    yt_can: ytk,
                    col1: base + k,
                    sign1: 1,
                    col2: base + ((k + 1) % 3),
                    sign2: -s2,
                },
            );
        }
    }

    let ncols = b_size + 2;
    let col_g = b_size;
    let col_q = b_size + 1;
    let mut rows_self = Vec::new();
    let mut trials_self = 0u64;
    let mut probes = Vec::new();
    let mut ua = 1u64;
    let mut va = 0u64;
    let mut pa: EcPt<u64> = Some(curve.gen);
    let mut ub = 0u64;
    let mut vb = 1u64;
    let mut pb: EcPt<u64> = Some(target_q);
    let mut step = 0u64;

    let ker_self = loop {
        step += 1;
        if step.is_multiple_of((n / 2).max(64)) {
            pa = curve.ec_add(pa, Some(target_q), &mut ops_self);
            va = (va + 1) % n;
        }
        let (us_n, vs_n, pt_n) = if (step & 1) == 1 {
            pa = curve.ec_add(pa, Some(curve.gen), &mut ops_self);
            ua = (ua + 1) % n;
            (ua, va, pa)
        } else {
            pb = curve.ec_add(pb, pa, &mut ops_self);
            ub = (ub + ua) % n;
            vb = (vb + va) % n;
            (ub, vb, pb)
        };
        let Some((zx, zy)) = pt_n else {
            continue;
        };
        if zx == x0 || zx == alpha {
            continue;
        }
        let s1 = fp.mul_u(fp.sub_u(x0, zx, &mut ops_self), inv_d, &mut ops_self);
        let yt1 = fp.mul_u(zy, inv_d, &mut ops_self);
        let yt1_sq = fp.sqr_u(yt1, &mut ops_self);
        let inv_za = fp.inv_u(fp.sub_u(zx, alpha, &mut ops_self), &mut ops_self).unwrap();
        let s2 = fp.mul_u(d_diff, inv_za, &mut ops_self);
        let k2 = fp.mul_u(zy, inv_za, &mut ops_self);
        let k2_sq = fp.sqr_u(k2, &mut ops_self);
        probes.push(CachedSelfProbe {
            us: us_n,
            vs: vs_n,
            s1,
            yt1,
            yt1_sq,
            s2,
            k2,
            k2_sq,
        });
        if probes.len() < 2 {
            continue;
        }
        let p1 = *probes.last().unwrap();
        let mut solved = None;
        for &p2 in &probes[..probes.len() - 1] {
            let ds = fp.sub_u(p2.s2, p1.s1, &mut ops_self);
            if ds == 0 {
                continue;
            }
            trials_self += 1;
            let ds_sq = fp.sqr_u(ds, &mut ops_self);
            let u2_n = fp.sub_u(
                fp.neg_u(fp.mul_u(d_diff, ds_sq, &mut ops_self), &mut ops_self),
                p2.k2_sq,
                &mut ops_self,
            );
            if u2_n == 0 {
                continue;
            }
            let u1_n = fp.mul_u(fp.add_u(p2.k2, p2.k2, &mut ops_self), p1.yt1, &mut ops_self);
            let t_3x0 = fp.mul_u(three_x0, ds_sq, &mut ops_self);
            let two_k2_sq_s1 = fp.mul_u(
                fp.add_u(p2.k2_sq, p2.k2_sq, &mut ops_self),
                p1.s1,
                &mut ops_self,
            );
            let s12_u2 = fp.mul_u(fp.add_u(p1.s1, p2.s2, &mut ops_self), u2_n, &mut ops_self);
            let u0_n = fp.add_u(
                fp.add_u(fp.sub_u(t_3x0, p1.yt1_sq, &mut ops_self), two_k2_sq_s1, &mut ops_self),
                s12_u2,
                &mut ops_self,
            );
            let two_u2 = fp.add_u(u2_n, u2_n, &mut ops_self);
            let four_u2 = fp.add_u(two_u2, two_u2, &mut ops_self);
            let disc = fp.sub_u(
                fp.sqr_u(u1_n, &mut ops_self),
                fp.mul_u(four_u2, u0_n, &mut ops_self),
                &mut ops_self,
            );
            let Some(sq) = fp.sqrt_u(disc, &mut ops_self) else {
                continue;
            };
            if sq == 0 {
                continue;
            }
            let inv_2u2 = fp.inv_u(two_u2, &mut ops_self).unwrap();
            let xa = fp.mul_u(fp.sub_u(sq, u1_n, &mut ops_self), inv_2u2, &mut ops_self);
            let xb = fp.mul_u(
                fp.sub_u(fp.neg_u(u1_n, &mut ops_self), sq, &mut ops_self),
                inv_2u2,
                &mut ops_self,
            );
            let (Some(&ea), Some(&eb)) = (x_self_map.get(&xa), x_self_map.get(&xb)) else {
                continue;
            };
            let inv_ds = fp.inv_u(ds, &mut ops_self).unwrap();
            let yta = eval_minus_v_proj(
                fp,
                (p2.k2, p1.yt1, p1.s1, p2.s2),
                inv_ds,
                xa,
                &mut ops_self,
            );
            let ytb = eval_minus_v_proj(
                fp,
                (p2.k2, p1.yt1, p1.s1, p2.s2),
                inv_ds,
                xb,
                &mut ops_self,
            );

            let mut r1 = vec![0u64; ncols];
            let mut r2 = vec![0u64; ncols];
            for (ytr, ent) in [(yta, ea), (ytb, eb)] {
                let ys: i128 = if ytr == ent.yt_can { 1 } else { -1 };
                r1[ent.col1] = (r1[ent.col1] + fn_ctx.norm(ys * (ent.sign1 as i128))) % n;
                r2[ent.col2] = (r2[ent.col2] + fn_ctx.norm(ys * (ent.sign2 as i128))) % n;
            }
            r1[col_g] = fn_ctx.norm(-2 * (p1.us as i128));
            r1[col_q] = fn_ctx.norm(-2 * (p1.vs as i128));
            r2[col_g] = fn_ctx.norm(-2 * (p2.us as i128));
            r2[col_q] = fn_ctx.norm(-2 * (p2.vs as i128));
            rows_self.push(r1);
            rows_self.push(r2);
            if rows_self.len() >= ncols - 1 {
                if let (_, Some(kv)) = rref_homog_mod_n(&rows_self, ncols, col_g, n, &mut ops_self) {
                    solved = Some(kv);
                    break;
                }
            }
        }
        if let Some(kv) = solved {
            break kv;
        }
    };
    let mut m_ver = OpMetrics::default();
    let x_rec_self = fn_ctx.mul_u(
        ker_self[col_q],
        fn_ctx.inv_u(ker_self[col_g], &mut m_ver).unwrap(),
        &mut m_ver,
    );
    let ok_self = curve.ec_mul(x_rec_self, Some(curve.gen), &mut m_ver) == Some(target_q);
    assert!(ok_self);
    let wall_self = t0_self.elapsed().as_micros() as u64;

    // Arm: Universal delta-Twist-Gluing (2,2)
    let t0_tw = Instant::now();
    let mut ops_tw = m_setup;
    let inv_d_delta = fp.mul_u(inv_d, inv_delta, &mut ops_tw);
    let d_inv_delta = fp.mul_u(d_diff, inv_delta, &mut ops_tw);
    let mut x_tw_map: HashMap<u64, (u64, usize)> = HashMap::with_capacity(2 * b_size);
    let mut tw_fb_cnt = 0usize;
    for z in 0..p {
        if z == x0 {
            continue;
        }
        let fz = curve.eval_f(z, &mut ops_tw);
        let s_tw = fp.mul_u(fp.sub_u(x0, z, &mut ops_tw), inv_d_delta, &mut ops_tw);
        if fp.is_square_non_zero(fz, &mut ops_tw) && fp.is_square_non_zero(s_tw, &mut ops_tw) {
            let y = fp.sqrt_u(fz, &mut ops_tw).unwrap();
            let yt = fp.mul_u(y, inv_d, &mut ops_tw);
            let mut xk = fp.sqrt_u(s_tw, &mut ops_tw).unwrap();
            if xk > (p - 1) / 2 {
                xk = fp.neg_u(xk, &mut ops_tw);
            }
            x_tw_map.insert(xk, (yt, tw_fb_cnt));
            x_tw_map.insert(fp.neg_u(xk, &mut ops_tw), (yt, tw_fb_cnt));
            tw_fb_cnt += 1;
            if tw_fb_cnt == b_size {
                break;
            }
        }
    }
    assert_eq!(tw_fb_cnt, b_size);

    let mut tw_pts: Vec<(u64, u64, u64)> = Vec::new();
    for z2 in 0..p {
        if z2 == alpha {
            continue;
        }
        let fz2 = curve.eval_f(z2, &mut ops_tw);
        let rhs_y2 = fp.mul_u(fz2, inv_delta, &mut ops_tw);
        if !fp.is_square_non_zero(rhs_y2, &mut ops_tw) {
            continue;
        }
        let y2 = fp.sqrt_u(rhs_y2, &mut ops_tw).unwrap();
        let inv_za = fp.inv_u(fp.sub_u(z2, alpha, &mut ops_tw), &mut ops_tw).unwrap();
        let s2_hat = fp.mul_u(d_inv_delta, inv_za, &mut ops_tw);
        let k2_pos = fp.mul_u(fp.mul_u(delta_qnr, y2, &mut ops_tw), inv_za, &mut ops_tw);
        let k2_sq = fp.sqr_u(k2_pos, &mut ops_tw);
        tw_pts.push((s2_hat, k2_pos, k2_sq));
        tw_pts.push((s2_hat, fp.neg_u(k2_pos, &mut ops_tw), k2_sq));
        if tw_pts.len() >= 512 {
            break;
        }
    }

    let mut rows_tw = Vec::new();
    let mut trials_tw = 0u64;
    let mut ua = 1u64;
    let mut va = 0u64;
    let mut pa: EcPt<u64> = Some(curve.gen);
    let mut ub = 0u64;
    let mut vb = 1u64;
    let mut pb: EcPt<u64> = Some(target_q);
    let mut step = 0u64;
    let ker_tw = loop {
        step += 1;
        if step.is_multiple_of((n / 2).max(64)) {
            pa = curve.ec_add(pa, Some(target_q), &mut ops_tw);
            va = (va + 1) % n;
        }
        let (u1s, v1s, r_cur) = if (step & 1) == 1 {
            pa = curve.ec_add(pa, Some(curve.gen), &mut ops_tw);
            ua = (ua + 1) % n;
            (ua, va, pa)
        } else {
            pb = curve.ec_add(pb, pa, &mut ops_tw);
            ub = (ub + ua) % n;
            vb = (vb + va) % n;
            (ub, vb, pb)
        };
        let Some((z1, y1)) = r_cur else {
            continue;
        };
        if z1 == x0 {
            continue;
        }
        let s1 = fp.mul_u(fp.sub_u(x0, z1, &mut ops_tw), inv_d_delta, &mut ops_tw);
        let yt1 = fp.mul_u(y1, inv_d, &mut ops_tw);
        let yt1_sq = fp.sqr_u(yt1, &mut ops_tw);
        let mut solved = None;
        for &(s2, k2, k2_sq) in &tw_pts {
            let ds = fp.sub_u(s2, s1, &mut ops_tw);
            if ds == 0 {
                continue;
            }
            trials_tw += 1;
            let ds_sq = fp.sqr_u(ds, &mut ops_tw);
            let u2_n = fp.sub_u(
                fp.neg_u(fp.mul_u(d_delta3, ds_sq, &mut ops_tw), &mut ops_tw),
                k2_sq,
                &mut ops_tw,
            );
            if u2_n == 0 {
                continue;
            }
            let u1_n = fp.mul_u(fp.add_u(k2, k2, &mut ops_tw), yt1, &mut ops_tw);
            let t_3x0 = fp.mul_u(three_x0_delta2, ds_sq, &mut ops_tw);
            let two_k2_sq_s1 = fp.mul_u(fp.add_u(k2_sq, k2_sq, &mut ops_tw), s1, &mut ops_tw);
            let s12_u2 = fp.mul_u(fp.add_u(s1, s2, &mut ops_tw), u2_n, &mut ops_tw);
            let u0_n = fp.add_u(
                fp.add_u(fp.sub_u(t_3x0, yt1_sq, &mut ops_tw), two_k2_sq_s1, &mut ops_tw),
                s12_u2,
                &mut ops_tw,
            );
            let two_u2 = fp.add_u(u2_n, u2_n, &mut ops_tw);
            let four_u2 = fp.add_u(two_u2, two_u2, &mut ops_tw);
            let disc = fp.sub_u(
                fp.sqr_u(u1_n, &mut ops_tw),
                fp.mul_u(four_u2, u0_n, &mut ops_tw),
                &mut ops_tw,
            );
            let Some(sq) = fp.sqrt_u(disc, &mut ops_tw) else {
                continue;
            };
            if sq == 0 {
                continue;
            }
            let inv_2u2 = fp.inv_u(two_u2, &mut ops_tw).unwrap();
            let xa = fp.mul_u(fp.sub_u(sq, u1_n, &mut ops_tw), inv_2u2, &mut ops_tw);
            let xb = fp.mul_u(
                fp.sub_u(fp.neg_u(u1_n, &mut ops_tw), sq, &mut ops_tw),
                inv_2u2,
                &mut ops_tw,
            );
            let (Some(&(ytca, c1)), Some(&(ytcb, c2))) = (x_tw_map.get(&xa), x_tw_map.get(&xb))
            else {
                continue;
            };
            let inv_ds = fp.inv_u(ds, &mut ops_tw).unwrap();
            let yta = eval_minus_v_proj(fp, (k2, yt1, s1, s2), inv_ds, xa, &mut ops_tw);
            let ytb = eval_minus_v_proj(fp, (k2, yt1, s1, s2), inv_ds, xb, &mut ops_tw);
            let mut r1 = vec![0u64; ncols];
            for (ytr, ytc, col) in [(yta, ytca, c1), (ytb, ytcb, c2)] {
                let d_sgn = fn_ctx.norm(if ytr == ytc { 1 } else { -1 });
                r1[col] = (r1[col] + d_sgn) % n;
            }
            r1[col_g] = fn_ctx.norm(-2 * (u1s as i128));
            r1[col_q] = fn_ctx.norm(-2 * (v1s as i128));
            rows_tw.push(r1);
            if rows_tw.len() >= ncols - 1 {
                if let (_, Some(kv)) = rref_homog_mod_n(&rows_tw, ncols, col_g, n, &mut ops_tw) {
                    solved = Some(kv);
                    break;
                }
            }
        }
        if let Some(kv) = solved {
            break kv;
        }
    };
    let x_rec_tw = fn_ctx.mul_u(
        ker_tw[col_q],
        fn_ctx.inv_u(ker_tw[col_g], &mut m_ver).unwrap(),
        &mut m_ver,
    );
    let ok_tw = curve.ec_mul(x_rec_tw, Some(curve.gen), &mut m_ver) == Some(target_q);
    assert!(ok_tw && x_rec_tw == x_rec_self);
    let wall_tw = t0_tw.elapsed().as_micros() as u64;

    (
        ArmMetrics {
            arm_name: "twist_gluing_22_g2",
            fb_size: b_size,
            residual_degree: 2,
            extra_unknowns: tw_pts.len() / 2,
            trials: trials_tw,
            rows_collected: rows_tw.len(),
            recovered_scalar: x_rec_tw,
            verified: ok_tw,
            ops: ops_tw,
            wall_us: wall_tw,
        },
        ArmMetrics {
            arm_name: "self_gluing_22_g2",
            fb_size: b_size,
            residual_degree: 2,
            extra_unknowns: 0,
            trials: trials_self,
            rows_collected: rows_self.len(),
            recovered_scalar: x_rec_self,
            verified: ok_self,
            ops: ops_self,
            wall_us: wall_self,
        },
        b_size,
    )
}

#[derive(Clone, Debug)]
pub struct Stratum1CellResult {
    pub p: u64,
    pub n: u64,
    pub trace: i64,
    pub j: u64,
    pub rep: u64,
    pub secret_scalar: u64,
    pub kuhn_deg3: ArmMetrics,
    pub twist_22: ArmMetrics,
    pub self_22: ArmMetrics,
    pub native_s3: ArmMetrics,
    pub pollard_rho: ArmMetrics,
}

pub fn run_stratum1_fp_cell(p: u64, rep: u64, root_seed: u64) -> Stratum1CellResult {
    let curve = find_first_prime_order_trace3_fp(p);
    assert_eq!(curve.trace.rem_euclid(3), 0);
    let secret = derive_secret_scalar(root_seed, 1, p, rep, curve.n);
    let mut dummy = OpMetrics::default();
    let target_q = curve.ec_mul(secret, Some(curve.gen), &mut dummy).unwrap();

    let (twist_22, self_22, fb_size) = solve_stratum1_gluing22(&curve, target_q);
    let kuhn_deg3 =
        solve_kuhn_deg3_coset_ic(&curve, target_q, Some(fb_size), "kuhn_deg3_coset_g2");
    let native_s3 = solve_native_s3_ic(&curve, target_q, Some(fb_size), "native_s3_g1");
    let pollard_rho = solve_pollard_rho(
        &curve,
        target_q,
        root_seed ^ (p << 8) ^ rep,
        "pollard_rho",
    );

    assert_eq!(kuhn_deg3.recovered_scalar, secret);
    assert_eq!(twist_22.recovered_scalar, secret);
    assert_eq!(self_22.recovered_scalar, secret);
    assert_eq!(native_s3.recovered_scalar, secret);
    assert_eq!(pollard_rho.recovered_scalar, secret);

    Stratum1CellResult {
        p,
        n: curve.n,
        trace: curve.trace,
        j: curve.j,
        rep,
        secret_scalar: secret,
        kuhn_deg3,
        twist_22,
        self_22,
        native_s3,
        pollard_rho,
    }
}

/// Classic `ICM-23` cross-check on `C_c : Y^2 = (X^2 - 4)(X^3 - 3 X - c) -> E_1 : y^2 = (x^2 - 4)(x - c)`.
pub fn verify_classic_icm23_kuhn_cover(p: u64) -> bool {
    let fp = Fp::new(p);
    let mut m = OpMetrics::default();
    let c_param = 5 % p;
    let f5 = Poly7::from_slice(
        &fp,
        &[
            fp.mul_u(4, c_param, &mut m),
            12 % p,
            fp.neg_u(c_param, &mut m),
            fp.from_i64(-7),
            0,
            1,
        ],
    );
    let mut checked = 0usize;
    for x in 0..p {
        let fval = f5.eval(&fp, x, &mut m);
        if fp.is_square_non_zero(fval, &mut m) {
            let y = fp.sqrt_u(fval, &mut m).unwrap();
            let x2 = fp.sqr_u(x, &mut m);
            let x1 = fp.sub_u(fp.mul_u(x2, x, &mut m), fp.mul_u(3, x, &mut m), &mut m);
            let y1 = fp.mul_u(y, fp.sub_u(x2, 1, &mut m), &mut m);
            let rhs = fp.mul_u(
                fp.sub_u(fp.sqr_u(x1, &mut m), 4 % p, &mut m),
                fp.sub_u(x1, c_param, &mut m),
                &mut m,
            );
            if fp.sqr_u(y1, &mut m) != rhs {
                return false;
            }
            checked += 1;
        }
    }
    let _ = cantor_reduce(&fp, Poly7::one(&fp), Poly7::zero(&fp), &f5, &mut m);
    checked > 0
}

// ============================================================================
// STRATUM 2: Quadratic Extension F_{q^2} (3 | t_E, Non-Square C_1 Complement)
// ============================================================================

/// Finds the first certified ordinary curve `E/F_{q^2}` transformed from `y^2 = x(x^2 + B_1 x + C_1)`
/// where `C_1` is a non-square in `F_{q^2}`, `Delta_1 = B_1^2 - 4 C_1` is a non-square in `F_{q^2}`
/// (`#E(F_{q^2}) = 2 * n` with odd prime `n > 100`, `#E == 2 mod 4`), `j(E) not in F_q`, and `3 | t_E`.
pub fn find_first_fq2_nonsquare_c1_trace3(q: u64) -> (SwCurve<Fq2>, Fq2Elem, Fq2Elem) {
    let f2 = Fq2::new(q);
    let mut m = OpMetrics::default();
    let inv3 = f2.inv(f2.from_u64(3), &mut m).unwrap();
    let inv27 = f2.inv(f2.from_u64(27), &mut m).unwrap();

    for idx_c in 1..f2.q2 {
        let c1 = f2.index_to_elem(idx_c);
        if f2.in_base_field(c1) || f2.is_square_non_zero(c1, &mut m) {
            continue;
        }
        for idx_b in 1..f2.q2 {
            let b1 = f2.index_to_elem(idx_b);
            let disc1 = f2.sub(
                f2.sqr(b1, &mut m),
                f2.mul(f2.from_u64(4), c1, &mut m),
                &mut m,
            );
            if disc1 == f2.zero() || f2.is_square_non_zero(disc1, &mut m) {
                continue;
            }
            // Shift x = xs - B1/3 => y^2 = xs^3 + a xs + b
            let b1_sq = f2.sqr(b1, &mut m);
            let b1_cu = f2.mul(b1_sq, b1, &mut m);
            let a_sw = f2.sub(c1, f2.mul(b1_sq, inv3, &mut m), &mut m);
            let b_sw = f2.sub(
                f2.mul(f2.mul(f2.from_u64(2), b1_cu, &mut m), inv27, &mut m),
                f2.mul(f2.mul(b1, c1, &mut m), inv3, &mut m),
                &mut m,
            );
            let ord = count_points_exact(&f2, a_sw, b_sw, &mut m);
            if ord % 4 != 2 {
                continue;
            }
            let tr = (f2.q2 as i64) + 1 - (ord as i64);
            if tr.rem_euclid(3) != 0 {
                continue;
            }
            let n = ord / 2;
            if n <= 100 || !is_prime_u64(n) {
                continue;
            }
            let mut gen = None;
            for idx_x in 0..f2.q2 {
                let xv = f2.index_to_elem(idx_x);
                let rhs = f2.add(
                    f2.add(f2.mul(f2.sqr(xv, &mut m), xv, &mut m), f2.mul(a_sw, xv, &mut m), &mut m),
                    b_sw,
                    &mut m,
                );
                if f2.is_square_non_zero(rhs, &mut m) {
                    let yv = f2.sqrt(rhs, &mut m).unwrap();
                    let tmp = SwCurve {
                        ctx: f2.clone(),
                        a: a_sw,
                        b: b_sw,
                        full_order: ord,
                        cofactor: 2,
                        n,
                        j: [1, 1],
                        trace: tr,
                        gen: (xv, yv),
                    };
                    if let Some(g2) = tmp.ec_mul(2, Some((xv, yv)), &mut m) {
                        if g2.1 != f2.zero() && tmp.ec_mul(n, Some(g2), &mut m).is_none() {
                            gen = Some(g2);
                            break;
                        }
                    }
                }
            }
            if let Some(g) = gen {
                if let Ok(certified) = SwCurve::new_certified(f2.clone(), a_sw, b_sw, ord, n, g, false)
                {
                    return (certified, b1, c1);
                }
            }
        }
    }
    panic!("No non-square-C1 trace-div-by-3 curve found over F_{{q^2}} at q={q}");
}

// Balanced GHM genus-2 divisor arithmetic over F_q for general non-square d_ns (both q == 1, 3 mod 4)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct GhmDiv {
    u: Poly7<u64>,
    v: Poly7<u64>,
    cw: (i32, i32),
}

struct GhmCtx {
    fp: Fp,
    f6: Poly7<u64>,
    v_inf: Poly7<u64>,
}

impl GhmCtx {
    fn new(f6_slice: [u64; 7], q: u64) -> Self {
        let fp = Fp::new(q);
        let f6 = Poly7::from_slice(&fp, &f6_slice);
        let mut m = OpMetrics::default();
        let inv2 = fp.inv_u(2, &mut m).unwrap();
        let v3 = 1u64;
        let v2 = fp.mul_u(f6.c[5], inv2, &mut m);
        let v1 = fp.mul_u(fp.sub_u(f6.c[4], fp.sqr_u(v2, &mut m), &mut m), inv2, &mut m);
        let v0 = fp.mul_u(
            fp.sub_u(f6.c[3], fp.mul_u(2, fp.mul_u(v2, v1, &mut m), &mut m), &mut m),
            inv2,
            &mut m,
        );
        let v_inf = Poly7::from_slice(&fp, &[v0, v1, v2, v3]);
        Self { fp, f6, v_inf }
    }

    fn reduce_step(&self, u: &Poly7<u64>, v: &Poly7<u64>, cw: (i32, i32), m: &mut OpMetrics) -> GhmDiv {
        let deg_u = u.deg() as i32;
        let (_, v_red) = p_divmod(&self.fp, v, u, m);
        let v3_c = if v_red.len > 3 { v_red.c[3] } else { 0 };
        let q = self.fp.p;

        if deg_u == 4 && v3_c != 1 && v3_c != q - 1 {
            let num = p_sub(&self.fp, &self.f6, &p_mul(&self.fp, &v_red, &v_red, m), m);
            let (u_raw, _) = p_divmod(&self.fp, &num, u, m);
            let u_new = p_monic(&self.fp, &u_raw, m);
            let (_, v_new) = p_divmod(&self.fp, &p_neg(&self.fp, &v_red, m), &u_new, m);
            let du = u_new.deg() as i32;
            return GhmDiv {
                u: u_new,
                v: v_new,
                cw: (cw.0 + du - 3, cw.1 + du - 3),
            };
        }
        if deg_u == 3 {
            let (_, diff_mod) = p_divmod(&self.fp, &p_sub(&self.fp, &self.v_inf, &v_red, m), u, m);
            let v_plus = p_sub(&self.fp, &self.v_inf, &diff_mod, m);
            let num = p_sub(&self.fp, &self.f6, &p_mul(&self.fp, &v_plus, &v_plus, m), m);
            if num.is_zero(&self.fp) {
                return GhmDiv {
                    u: Poly7::one(&self.fp),
                    v: Poly7::zero(&self.fp),
                    cw: (0, 0),
                };
            }
            let (u_raw, _) = p_divmod(&self.fp, &num, u, m);
            let u_new = p_monic(&self.fp, &u_raw, m);
            let (_, v_new) = p_divmod(&self.fp, &p_neg(&self.fp, &v_plus, m), &u_new, m);
            let du = u_new.deg() as i32;
            let p_plus = du + deg_u - 3;
            return GhmDiv {
                u: u_new,
                v: v_new,
                cw: (cw.0 + du - p_plus, cw.1 + du - 3),
            };
        }
        if deg_u == 4 {
            let num = p_sub(&self.fp, &self.f6, &p_mul(&self.fp, &v_red, &v_red, m), m);
            let (u_raw, _) = p_divmod(&self.fp, &num, u, m);
            let u_new = p_monic(&self.fp, &u_raw, m);
            let (_, v_new) = p_divmod(&self.fp, &p_neg(&self.fp, &v_red, m), &u_new, m);
            let du = u_new.deg() as i32;
            let (pp, pm) = if v3_c == 1 { (du + 1, 3) } else { (3, du + 1) };
            return GhmDiv {
                u: u_new,
                v: v_new,
                cw: (cw.0 + du - pp, cw.1 + du - pm),
            };
        }
        GhmDiv {
            u: *u,
            v: v_red,
            cw,
        }
    }

    fn rebalance(&self, mut div: GhmDiv, m: &mut OpMetrics) -> GhmDiv {
        loop {
            let du = div.u.deg() as i32;
            let (cp, cm) = div.cw;
            if du <= 2 && (0..=2).contains(&cp) && (0..=2).contains(&cm) && !(du == 2 && cp != 1) {
                return div;
            }
            if cp < cm - 1 {
                let (_, diff) =
                    p_divmod(&self.fp, &p_sub(&self.fp, &self.v_inf, &div.v, m), &div.u, m);
                let vp = p_sub(&self.fp, &self.v_inf, &diff, m);
                let num = p_sub(&self.fp, &self.f6, &p_mul(&self.fp, &vp, &vp, m), m);
                let (u_raw, _) = p_divmod(&self.fp, &num, &div.u, m);
                let u_new = p_monic(&self.fp, &u_raw, m);
                let (_, v_new) = p_divmod(&self.fp, &p_neg(&self.fp, &vp, m), &u_new, m);
                let du_n = u_new.deg() as i32;
                let pp = du_n + du - 3;
                div = GhmDiv {
                    u: u_new,
                    v: v_new,
                    cw: (cp + du_n - pp, cm + du_n - 3),
                };
            } else if cm < cp - 1 {
                let mv_inf = p_neg(&self.fp, &self.v_inf, m);
                let (_, diff) = p_divmod(&self.fp, &p_sub(&self.fp, &mv_inf, &div.v, m), &div.u, m);
                let vm = p_sub(&self.fp, &mv_inf, &diff, m);
                let num = p_sub(&self.fp, &self.f6, &p_mul(&self.fp, &vm, &vm, m), m);
                let (u_raw, _) = p_divmod(&self.fp, &num, &div.u, m);
                let u_new = p_monic(&self.fp, &u_raw, m);
                let (_, v_new) = p_divmod(&self.fp, &p_neg(&self.fp, &vm, m), &u_new, m);
                let du_n = u_new.deg() as i32;
                let pm = du_n + du - 3;
                div = GhmDiv {
                    u: u_new,
                    v: v_new,
                    cw: (cp + du_n - 3, cm + du_n - pm),
                };
            } else {
                return div;
            }
        }
    }

    fn add(&self, d1: &GhmDiv, d2: &GhmDiv, m: &mut OpMetrics) -> GhmDiv {
        let (g1, e1, e2) = p_xgcd(&self.fp, &d1.u, &d2.u, m);
        let (dd, mut u, mut v) = if g1.is_one(&self.fp) {
            let (_, tmp) = p_divmod(
                &self.fp,
                &p_mul(&self.fp, &e1, &p_sub(&self.fp, &d2.v, &d1.v, m), m),
                &d2.u,
                m,
            );
            let v_out = p_add(&self.fp, &d1.v, &p_mul(&self.fp, &d1.u, &tmp, m), m);
            let u_out = p_mul(&self.fp, &d1.u, &d2.u, m);
            (0i32, u_out, v_out)
        } else {
            let v_sum = p_add(&self.fp, &d1.v, &d2.v, m);
            let (d, c1, c2) = p_xgcd(&self.fp, &g1, &v_sum, m);
            let s1 = p_mul(&self.fp, &c1, &e1, m);
            let s2 = p_mul(&self.fp, &c1, &e2, m);
            let (u1d, _) = p_divmod(&self.fp, &d1.u, &d, m);
            let (u2d, _) = p_divmod(&self.fp, &d2.u, &d, m);
            let u_out = p_monic(&self.fp, &p_mul(&self.fp, &u1d, &u2d, m), m);
            let v1v2_f6 = p_add(&self.fp, &p_mul(&self.fp, &d1.v, &d2.v, m), &self.f6, m);
            let (v1v2_d, _) = p_divmod(&self.fp, &v1v2_f6, &d, m);
            let (_, s1m) = p_divmod(&self.fp, &s1, &u_out, m);
            let (_, s2m) = p_divmod(&self.fp, &s2, &u_out, m);
            let (_, c2m) = p_divmod(&self.fp, &c2, &u_out, m);
            let (_, t1a) = p_divmod(&self.fp, &p_mul(&self.fp, &s1m, &u1d, m), &u_out, m);
            let (_, t1) = p_divmod(&self.fp, &p_mul(&self.fp, &t1a, &d2.v, m), &u_out, m);
            let (_, t2a) = p_divmod(&self.fp, &p_mul(&self.fp, &s2m, &u2d, m), &u_out, m);
            let (_, t2) = p_divmod(&self.fp, &p_mul(&self.fp, &t2a, &d1.v, m), &u_out, m);
            let (_, rf) = p_divmod(&self.fp, &v1v2_d, &u_out, m);
            let (_, t3) = p_divmod(&self.fp, &p_mul(&self.fp, &c2m, &rf, m), &u_out, m);
            let v_out = p_add(&self.fp, &p_add(&self.fp, &t1, &t2, m), &t3, m);
            (d.deg() as i32, u_out, v_out)
        };
        let mut cw = (d1.cw.0 + d2.cw.0 - dd, d1.cw.1 + d2.cw.1 - dd);
        while u.deg() > 2 {
            let nxt = self.reduce_step(&u, &v, cw, m);
            u = nxt.u;
            v = nxt.v;
            cw = nxt.cw;
        }
        let (_, vf) = p_divmod(&self.fp, &v, &u, m);
        self.rebalance(GhmDiv { u, v: vf, cw }, m)
    }
}

/// Runs the paired admissible `F_{q^2} -> F_q` reciprocal `(2,2)` conjugate-gluing Weil descent
/// control (`admissible_conj22_fq_g2` vs `admissible_native_s3_fq2_g1`) for ANY odd prime `q`.
pub fn run_admissible_fq2_conj22_control(q: u64, rep: u64, root_seed: u64) -> (ArmMetrics, ArmMetrics) {
    let f2 = Fq2::new(q);
    let fp = &f2.fp;
    let d_ns = f2.d_ns;
    let mut ms = OpMetrics::default();
    let inv3 = [fp.inv_u(3, &mut ms).unwrap(), 0];
    let inv27 = [fp.inv_u(27 % q, &mut ms).unwrap(), 0];
    let delta: Fq2Elem = [0, 1];

    let mut found = None;
    'search: for c5 in 1..q {
        for c4 in 1..q {
            for c3 in 1..q {
                let d2 = fp.sqr_u(d_ns, &mut ms);
                let d3 = fp.mul_u(d2, d_ns, &mut ms);
                let f6_arr = [
                    d3,
                    fp.mul_u(c5, d2, &mut ms),
                    fp.mul_u(c4, d_ns, &mut ms),
                    c3,
                    c4,
                    c5,
                    1,
                ];
                let f6_p = Poly7::from_slice(fp, &f6_arr);
                let f6_der = Poly7::from_slice(
                    fp,
                    &[
                        f6_arr[1],
                        fp.mul_u(2, f6_arr[2], &mut ms),
                        fp.mul_u(3 % q, f6_arr[3], &mut ms),
                        fp.mul_u(4 % q, f6_arr[4], &mut ms),
                        fp.mul_u(5 % q, f6_arr[5], &mut ms),
                        6 % q,
                    ],
                );
                let (g_chk, _, _) = p_xgcd(fp, &f6_p, &f6_der, &mut ms);
                if g_chk.len > 1 {
                    continue;
                }
                let a2 = [c5, 0];
                let a1 = [fp.sub_u(c4, fp.mul_u(3 % q, d_ns, &mut ms), &mut ms), 0];
                let a0 = [
                    fp.sub_u(c3, fp.mul_u(2, fp.mul_u(c5, d_ns, &mut ms), &mut ms), &mut ms),
                    0,
                ];
                let u0 = [0, q - 2]; // -2 delta
                let u0_2 = f2.sqr(u0, &mut ms);
                let u0_3 = f2.mul(u0_2, u0, &mut ms);
                let g0 = f2.add(
                    f2.add(u0_3, f2.mul(a2, u0_2, &mut ms), &mut ms),
                    f2.add(f2.mul(a1, u0, &mut ms), a0, &mut ms),
                    &mut ms,
                );
                if g0 == [0, 0] {
                    continue;
                }
                let g1 = f2.add(
                    f2.add(
                        f2.mul([3 % q, 0], u0_2, &mut ms),
                        f2.mul(f2.mul([2 % q, 0], a2, &mut ms), u0, &mut ms),
                        &mut ms,
                    ),
                    a1,
                    &mut ms,
                );
                let g2 = f2.add(f2.mul([3 % q, 0], u0, &mut ms), a2, &mut ms);
                let a_e = f2.sub(
                    f2.mul(g2, g0, &mut ms),
                    f2.mul(f2.sqr(g1, &mut ms), inv3, &mut ms),
                    &mut ms,
                );
                let b_e = f2.add(
                    f2.sub(
                        f2.sqr(g0, &mut ms),
                        f2.mul(f2.mul(g1, f2.mul(g2, g0, &mut ms), &mut ms), inv3, &mut ms),
                        &mut ms,
                    ),
                    f2.mul(
                        f2.mul([2 % q, 0], f2.mul(f2.sqr(g1, &mut ms), g1, &mut ms), &mut ms),
                        inv27,
                        &mut ms,
                    ),
                    &mut ms,
                );
                let ord = count_points_exact(&f2, a_e, b_e, &mut ms);
                if (ord & 1) == 0 || !is_prime_u64(ord) {
                    continue;
                }
                let mut gen = None;
                for idx in 0..f2.q2 {
                    let xv = f2.index_to_elem(idx);
                    let rhs = f2.add(
                        f2.add(f2.mul(f2.sqr(xv, &mut ms), xv, &mut ms), f2.mul(a_e, xv, &mut ms), &mut ms),
                        b_e,
                        &mut ms,
                    );
                    if f2.is_square_non_zero(rhs, &mut ms) {
                        gen = Some((xv, f2.sqrt(rhs, &mut ms).unwrap()));
                        break;
                    }
                }
                if let Some(g_pt) = gen {
                    if let Ok(curve) =
                        SwCurve::new_certified(f2.clone(), a_e, b_e, ord, ord, g_pt, false)
                    {
                        found = Some((f6_arr, curve, g0, g1));
                        break 'search;
                    }
                }
            }
        }
    }
    let (f6_arr, curve, g0, g1) = found.expect("admissible reciprocal (2,2) curve exists");
    let ctx_ghm = GhmCtx::new(f6_arr, q);
    let n = curve.n;
    let secret = derive_secret_scalar(root_seed, 20, q, rep, n);
    let target_q = curve.ec_mul(secret, Some(curve.gen), &mut ms).unwrap();

    let mut aff_c = Vec::new();
    for xv in 0..q {
        let val = ctx_ghm.f6.eval(fp, xv, &mut ms);
        if fp.is_square_non_zero(val, &mut ms) {
            aff_c.push((xv, fp.sqrt_u(val, &mut ms).unwrap()));
        }
    }
    let b_size = aff_c.len().min((0.43 * (n as f64).sqrt()) as usize);
    assert!(b_size >= 6);

    let t0_gl = Instant::now();
    let mut ops_gl = OpMetrics::default();
    let map_to_jac = |pt: (Fq2Elem, Fq2Elem), m: &mut OpMetrics| -> GhmDiv {
        let (xv, yv) = pt;
        let gz = f2.sub(xv, f2.mul(g1, inv3, m), m);
        let zv = f2.mul(gz, f2.inv(g0, m).unwrap(), m);
        let uv = f2.add([0, q - 2], f2.inv(zv, m).unwrap(), m);
        let wp = f2.mul(yv, f2.inv(f2.mul(g0, f2.sqr(zv, m), m), m).unwrap(), m);
        let two_d = fp.mul_u(2, d_ns, m);
        let c_den = f2.neg(f2.add([two_d, 0], f2.mul(uv, delta, m), m), m);
        let inv_cden = f2.inv(c_den, m).unwrap();
        let vp1 = f2.mul(
            wp,
            f2.mul(f2.neg(f2.add(f2.mul(delta, uv, m), [d_ns, 0], m), m), inv_cden, m),
            m,
        );
        let vp0 = f2.mul(wp, f2.mul([0, d_ns], inv_cden, m), m);
        let inv_u1 = fp.inv_u(uv[1], m).unwrap();
        let inv_d = fp.inv_u(d_ns, m).unwrap();
        let c3_v = fp.mul_u(fp.neg_u(vp0[1], m), fp.mul_u(inv_d, inv_u1, m), m);
        let uv2 = f2.sqr(uv, m);
        let c2_v = fp.mul_u(fp.sub_u(vp1[1], fp.mul_u(uv2[1], c3_v, m), m), inv_u1, m);
        let c0_v = fp.add_u(
            fp.add_u(vp0[0], fp.mul_u(d_ns, c2_v, m), m),
            fp.mul_u(uv[0], fp.mul_u(d_ns, c3_v, m), m),
            m,
        );
        let c1_v = fp.sub_u(
            fp.sub_u(vp1[0], fp.mul_u(uv[0], c2_v, m), m),
            fp.mul_u(fp.sub_u(uv2[0], d_ns, m), c3_v, m),
            m,
        );
        let v4 = Poly7::from_slice(fp, &[c0_v, c1_v, c2_v, c3_v]);
        let norm_uv = f2.norm_fq(uv, m);
        let u4 = Poly7::from_slice(
            fp,
            &[
                fp.sqr_u(d_ns, m),
                fp.neg_u(fp.mul_u(2, fp.mul_u(d_ns, uv[0], m), m), m),
                fp.add_u(fp.mul_u(2, d_ns, m), norm_uv, m),
                fp.neg_u(fp.mul_u(2, uv[0], m), m),
                1,
            ],
        );
        let red = ctx_ghm.reduce_step(&u4, &v4, (2, 2), m);
        let (_, vf) = p_divmod(fp, &red.v, &red.u, m);
        ctx_ghm.rebalance(
            GhmDiv {
                u: red.u,
                v: vf,
                cw: red.cw,
            },
            m,
        )
    };

    let dg = map_to_jac(curve.gen, &mut ops_gl);
    let dq = map_to_jac(target_q, &mut ops_gl);
    let mut pair_map: HashMap<(u64, u64), (usize, usize)> =
        HashMap::with_capacity(b_size * (b_size - 1) / 2);
    for i in 0..b_size {
        for j in (i + 1)..b_size {
            let s_neg = fp.neg_u(fp.add_u(aff_c[i].0, aff_c[j].0, &mut ops_gl), &mut ops_gl);
            let pr = fp.mul_u(aff_c[i].0, aff_c[j].0, &mut ops_gl);
            pair_map.insert((s_neg, pr), (i, j));
        }
    }

    let fn_ctx = Fp::new(n);
    let ncols = b_size + 2;
    let col_g = b_size;
    let col_q = b_size + 1;
    let mut rows_gl = Vec::new();
    let mut trials_gl = 0u64;
    let mut ua = 1u64;
    let mut va = 0u64;
    let mut da = dg;
    let mut ub = 0u64;
    let mut vb = 1u64;
    let mut db = dq;
    let mut step = 0u64;

    let ker_gl = loop {
        step += 1;
        trials_gl += 1;
        if step.is_multiple_of((n / 2).max(128)) {
            da = ctx_ghm.add(&da, &dq, &mut ops_gl);
            va = (va + 1) % n;
        }
        let (us, vs, d_cur) = if (step & 1) == 1 {
            da = ctx_ghm.add(&da, &dg, &mut ops_gl);
            ua = (ua + 1) % n;
            (ua, va, da)
        } else {
            db = ctx_ghm.add(&db, &da, &mut ops_gl);
            ub = (ub + ua) % n;
            vb = (vb + va) % n;
            (ub, vb, db)
        };
        if d_cur.u.len == 3 && d_cur.cw == (1, 1) {
            if let Some(&(i1, i2)) = pair_map.get(&(d_cur.u.c[1], d_cur.u.c[0])) {
                let v0 = d_cur.v.c[0];
                let v1 = if d_cur.v.len > 1 { d_cur.v.c[1] } else { 0 };
                let vy1 = fp.add_u(v0, fp.mul_u(v1, aff_c[i1].0, &mut ops_gl), &mut ops_gl);
                let vy2 = fp.add_u(v0, fp.mul_u(v1, aff_c[i2].0, &mut ops_gl), &mut ops_gl);
                let s1: i128 = if vy1 == aff_c[i1].1 { 1 } else { -1 };
                let s2: i128 = if vy2 == aff_c[i2].1 { 1 } else { -1 };
                let mut row = vec![0u64; ncols];
                row[i1] = (row[i1] + fn_ctx.norm(-s1)) % n;
                row[i2] = (row[i2] + fn_ctx.norm(-s2)) % n;
                row[col_g] = us % n;
                row[col_q] = vs % n;
                rows_gl.push(row);
                if rows_gl.len() >= ncols - 1 {
                    if let (_, Some(kv)) = rref_homog_mod_n(&rows_gl, ncols, col_g, n, &mut ops_gl)
                    {
                        break kv;
                    }
                }
            }
        }
    };
    let mut mv = OpMetrics::default();
    let x_rec = fn_ctx.mul_u(
        ker_gl[col_q],
        fn_ctx.inv_u(ker_gl[col_g], &mut mv).unwrap(),
        &mut mv,
    );
    let ok = curve.ec_mul(x_rec, Some(curve.gen), &mut mv) == Some(target_q) && x_rec == secret;
    assert!(ok);
    let arm_conj = ArmMetrics {
        arm_name: "admissible_conj22_fq_g2",
        fb_size: b_size,
        residual_degree: 2,
        extra_unknowns: 0,
        trials: trials_gl,
        rows_collected: rows_gl.len(),
        recovered_scalar: x_rec,
        verified: ok,
        ops: ops_gl,
        wall_us: t0_gl.elapsed().as_micros() as u64,
    };
    let arm_s3 = solve_native_s3_ic(&curve, target_q, Some(b_size), "admissible_native_s3_fq2_g1");
    assert_eq!(arm_s3.recovered_scalar, secret);
    (arm_conj, arm_s3)
}

#[derive(Clone, Debug)]
pub struct Stratum2CellResult {
    pub q: u64,
    pub q_mod_3: u64,
    pub fq2_card: u64,
    pub full_order: u64,
    pub n: u64,
    pub trace: i64,
    pub c1_is_square: bool,
    pub delta1_is_square: bool,
    pub level3_conj_galois_admissible: bool,
    pub velu_odd_neighbors_checked: usize,
    pub velu_escapes_to_4_div_order: usize,
    pub rep: u64,
    pub secret_scalar: u64,
    pub kuhn_deg3_fq2: ArmMetrics,
    pub native_s3_fq2: ArmMetrics,
    pub pollard_rho_fq2: ArmMetrics,
    pub admissible_conj22_control: ArmMetrics,
    pub admissible_s3_control: ArmMetrics,
}

pub fn run_stratum2_fq2_cell(q: u64, rep: u64, root_seed: u64) -> Stratum2CellResult {
    let (curve, b1, c1) = find_first_fq2_nonsquare_c1_trace3(q);
    let mut m_chk = OpMetrics::default();
    let c1_sq = curve.ctx.is_square_non_zero(c1, &mut m_chk);
    let disc1 = curve.ctx.sub(
        curve.ctx.sqr(b1, &mut m_chk),
        curve.ctx.mul(curve.ctx.from_u64(4), c1, &mut m_chk),
        &mut m_chk,
    );
    let delta1_sq = curve.ctx.is_square_non_zero(disc1, &mut m_chk);
    assert!(!c1_sq && !delta1_sq);
    assert_eq!(curve.trace.rem_euclid(3), 0);

    let nbrs = enumerate_velu_neighbors(&curve, &[2, 3, 5], &mut m_chk);
    let escapes = nbrs
        .iter()
        .filter(|iso| iso.target.full_order.is_multiple_of(4))
        .count();
    assert_eq!(escapes, 0);

    let secret = derive_secret_scalar(root_seed, 2, q, rep, curve.n);
    let target_q = curve.ec_mul(secret, Some(curve.gen), &mut m_chk).unwrap();

    let native_s3_fq2 = solve_native_s3_ic(&curve, target_q, None, "native_s3_fq2_g1");
    let kuhn_deg3_fq2 = solve_kuhn_deg3_coset_ic(
        &curve,
        target_q,
        Some(native_s3_fq2.fb_size),
        "kuhn_deg3_fq2_coset_g2",
    );
    let pollard_rho_fq2 = solve_pollard_rho(
        &curve,
        target_q,
        root_seed ^ (0x20000 | (q << 8) | rep),
        "pollard_rho_fq2",
    );
    assert_eq!(kuhn_deg3_fq2.recovered_scalar, secret);
    assert_eq!(native_s3_fq2.recovered_scalar, secret);
    assert_eq!(pollard_rho_fq2.recovered_scalar, secret);

    let (admissible_conj22_control, admissible_s3_control) =
        run_admissible_fq2_conj22_control(q, rep, root_seed);

    Stratum2CellResult {
        q,
        q_mod_3: q % 3,
        fq2_card: curve.ctx.q2,
        full_order: curve.full_order,
        n: curve.n,
        trace: curve.trace,
        c1_is_square: c1_sq,
        delta1_is_square: delta1_sq,
        level3_conj_galois_admissible: q % 3 == 1,
        velu_odd_neighbors_checked: nbrs.len(),
        velu_escapes_to_4_div_order: escapes,
        rep,
        secret_scalar: secret,
        kuhn_deg3_fq2,
        native_s3_fq2,
        pollard_rho_fq2,
        admissible_conj22_control,
        admissible_s3_control,
    }
}

// ============================================================================
// STRATUM 3: Cubic Extension F_{q^3} (Non-Square C_1 vs Vélu-Routed Ciani (2,2,2))
// ============================================================================

const MON4: [(u32, u32, u32); 15] = [
    (4, 0, 0),
    (3, 1, 0),
    (3, 0, 1),
    (2, 2, 0),
    (2, 1, 1),
    (2, 0, 2),
    (1, 3, 0),
    (1, 2, 1),
    (1, 1, 2),
    (1, 0, 3),
    (0, 4, 0),
    (0, 3, 1),
    (0, 2, 2),
    (0, 1, 3),
    (0, 0, 4),
];

const MON3: [(u32, u32, u32); 10] = [
    (3, 0, 0),
    (2, 1, 0),
    (2, 0, 1),
    (1, 2, 0),
    (1, 1, 1),
    (1, 0, 2),
    (0, 3, 0),
    (0, 2, 1),
    (0, 1, 2),
    (0, 0, 3),
];

#[derive(Clone, Debug)]
struct CertifiedCianiModel {
    alpha1: Fq3Elem,
    beta2: Fq3Elem,
    beta3: Fq3Elem,
    coeffs_fq: [u64; 15],
    big_a1: Fq3Elem,
    gamma: Fq3Elem,
    c2: Fq3Elem,
    curve: SwCurve<Fq3>,
    pts_c: Vec<(u64, u64, u64)>,
}

fn mat3_inv_fq3(mat: [[Fq3Elem; 3]; 3], f3: &Fq3, m: &mut OpMetrics) -> [[Fq3Elem; 3]; 3] {
    let [a, b, c] = mat[0];
    let [d, e, f] = mat[1];
    let [g, h, i] = mat[2];
    let ca = f3.sub(f3.mul(e, i, m), f3.mul(f, h, m), m);
    let cb = f3.sub(f3.mul(f, g, m), f3.mul(d, i, m), m);
    let cc = f3.sub(f3.mul(d, h, m), f3.mul(e, g, m), m);
    let cd = f3.sub(f3.mul(c, h, m), f3.mul(b, i, m), m);
    let ce = f3.sub(f3.mul(a, i, m), f3.mul(c, g, m), m);
    let cf = f3.sub(f3.mul(b, g, m), f3.mul(a, h, m), m);
    let cg = f3.sub(f3.mul(b, f, m), f3.mul(c, e, m), m);
    let ch = f3.sub(f3.mul(c, d, m), f3.mul(a, f, m), m);
    let ci = f3.sub(f3.mul(a, e, m), f3.mul(b, d, m), m);
    let det = f3.add(f3.add(f3.mul(a, ca, m), f3.mul(b, cb, m), m), f3.mul(c, cc, m), m);
    let idet = f3.inv(det, m).unwrap();
    [
        [f3.mul(ca, idet, m), f3.mul(cd, idet, m), f3.mul(cg, idet, m)],
        [f3.mul(cb, idet, m), f3.mul(ce, idet, m), f3.mul(ch, idet, m)],
        [f3.mul(cc, idet, m), f3.mul(cf, idet, m), f3.mul(ci, idet, m)],
    ]
}

fn build_ciani_quartic_fq(alpha1: Fq3Elem, beta1: Fq3Elem, f3: &Fq3, m: &mut OpMetrics) -> [u64; 15] {
    let t1 = Fq3::THETA;
    let t2 = f3.theta_q;
    let t3 = f3.theta_q2;
    let forms = [
        [Fq3::ONE, t1, f3.sqr(t1, m)],
        [Fq3::ONE, t2, f3.sqr(t2, m)],
        [Fq3::ONE, t3, f3.sqr(t3, m)],
    ];
    let alpha2 = f3.frob(alpha1, m);
    let alpha3 = f3.frob(alpha2, m);
    let beta2 = f3.frob(beta1, m);
    let beta3 = f3.frob(beta2, m);
    let mon2: [(u32, u32, u32); 6] = [(2, 0, 0), (1, 1, 0), (1, 0, 1), (0, 2, 0), (0, 1, 1), (0, 0, 2)];
    let mut xk_sq = [[Fq3::ZERO; 6]; 3];
    for k in 0..3 {
        let [lu, lv, lw] = forms[k];
        let two = 2 % f3.fp.p;
        xk_sq[k][0] = f3.sqr(lu, m);
        xk_sq[k][1] = f3.scale(two, f3.mul(lu, lv, m), m);
        xk_sq[k][2] = f3.scale(two, f3.mul(lu, lw, m), m);
        xk_sq[k][3] = f3.sqr(lv, m);
        xk_sq[k][4] = f3.scale(two, f3.mul(lv, lw, m), m);
        xk_sq[k][5] = f3.sqr(lw, m);
    }
    let mul_q2 = |p: &[Fq3Elem; 6], r: &[Fq3Elem; 6], m: &mut OpMetrics| -> [Fq3Elem; 15] {
        let mut out = [Fq3::ZERO; 15];
        for (i, &(i1, j1, k1)) in mon2.iter().enumerate() {
            for (j, &(i2, j2, k2)) in mon2.iter().enumerate() {
                let idx = MON4
                    .iter()
                    .position(|&x| x == (i1 + i2, j1 + j2, k1 + k2))
                    .unwrap();
                let prod = f3.mul(p[i], r[j], m);
                out[idx] = f3.add(out[idx], prod, m);
            }
        }
        out
    };
    let x1_4 = mul_q2(&xk_sq[0], &xk_sq[0], m);
    let x2_4 = mul_q2(&xk_sq[1], &xk_sq[1], m);
    let x3_4 = mul_q2(&xk_sq[2], &xk_sq[2], m);
    let x23 = mul_q2(&xk_sq[1], &xk_sq[2], m);
    let x31 = mul_q2(&xk_sq[2], &xk_sq[0], m);
    let x12 = mul_q2(&xk_sq[0], &xk_sq[1], m);
    let mut coeffs = [0u64; 15];
    for (idx, slot) in coeffs.iter_mut().enumerate() {
        let mut acc = Fq3::ZERO;
        for (sc, arr) in [
            (alpha1, &x1_4),
            (alpha2, &x2_4),
            (alpha3, &x3_4),
            (beta1, &x23),
            (beta2, &x31),
            (beta3, &x12),
        ] {
            let term = f3.mul(sc, arr[idx], m);
            acc = f3.add(acc, term, m);
        }
        assert_eq!(acc[1], 0);
        assert_eq!(acc[2], 0);
        *slot = acc[0];
    }
    coeffs
}

#[inline]
fn eval_quartic_fq(coeffs: &[u64; 15], u: u64, v: u64, w: u64, fp: &Fp, m: &mut OpMetrics) -> u64 {
    let mut up = [1u64; 5];
    let mut vp = [1u64; 5];
    let mut wp = [1u64; 5];
    for d in 1..=4 {
        up[d] = fp.mul_u(up[d - 1], u, m);
        vp[d] = fp.mul_u(vp[d - 1], v, m);
        wp[d] = fp.mul_u(wp[d - 1], w, m);
    }
    let mut acc = 0u64;
    for (idx, &(i, j, k)) in MON4.iter().enumerate() {
        let c = coeffs[idx];
        if c != 0 {
            let mon = fp.mul_u(fp.mul_u(up[i as usize], vp[j as usize], m), wp[k as usize], m);
            acc = fp.add_u(acc, fp.mul_u(c, mon, m), m);
        }
    }
    acc
}

fn canon_proj(u: u64, v: u64, w: u64, fp: &Fp, m: &mut OpMetrics) -> (u64, u64, u64) {
    if w != 0 {
        let iw = fp.inv_u(w, m).unwrap();
        return (fp.mul_u(u, iw, m), fp.mul_u(v, iw, m), 1);
    }
    if v != 0 {
        let iv = fp.inv_u(v, m).unwrap();
        return (fp.mul_u(u, iv, m), 1, 0);
    }
    (1, 0, 0)
}

fn rref_full_mod(
    rows: &[Vec<u64>],
    ncols: usize,
    p_mod: u64,
    m: &mut OpMetrics,
) -> (usize, Vec<usize>, Vec<Vec<u64>>) {
    let fp = Fp::new(p_mod);
    let mut mat = rows.to_vec();
    let mut r = 0usize;
    let mut pivs = Vec::with_capacity(ncols);
    for c in 0..ncols {
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r) {
            if !row[c].is_multiple_of(p_mod) {
                piv = Some(i);
                break;
            }
        }
        let Some(p_row) = piv else {
            continue;
        };
        mat.swap(r, p_row);
        let inv = fp.inv_u(mat[r][c], m).unwrap();
        for slot in mat[r].iter_mut().take(ncols).skip(c) {
            *slot = fp.mul_u(*slot, inv, m);
        }
        let prow = mat[r].clone();
        for (i, row) in mat.iter_mut().enumerate() {
            if i != r && row[c] != 0 {
                let fac = row[c];
                for (j, &pv) in prow.iter().enumerate().skip(c) {
                    let prod = fp.mul_u(fac, pv, m);
                    row[j] = fp.sub_u(row[j], prod, m);
                }
            }
        }
        pivs.push(c);
        r += 1;
    }
    (r, pivs, mat)
}

/// Counts rational 2-torsion points (`f(x) == 0`) on `curve`.
fn count_rational_2torsion_fq3(curve: &SwCurve<Fq3>, m: &mut OpMetrics) -> usize {
    let mut cnt = 0usize;
    for idx in 0..curve.ctx.q3 {
        let x = curve.ctx.index_to_elem(idx);
        if curve.eval_f(x, m) == Fq3::ZERO {
            cnt += 1;
        }
    }
    cnt
}

/// Finds a certified Ciani `(2,2,2)` genus-3 curve `C_Ciani/F_q` -> `E_Ciani/F_{q^3}` (`#E = 4 * n`,
/// full 2-torsion `3` roots) together with a non-direct-Ciani origin curve `E_0/F_{q^3}` at 1 Vélu step:
/// prefers a cyclic-`Z/4Z` 2-isogeny neighbor `E_0` (which has only `1` rational 2-torsion point, so
/// `E_0[2]` has `0` indecomposable Ciani Lagrangians directly and REQUIRES the cold Vélu 2-isogeny
/// step `E_0 -> E_Ciani` to unblock full 2-torsion!), falling back to an odd `ell in {3, 5}` Vélu neighbor.
fn find_velu_routed_ciani_pair_fq3(q: u64) -> (SwCurve<Fq3>, CertifiedCianiModel, u64) {
    let f3 = Fq3::new(q);
    let fp = &f3.fp;
    let mut ms = OpMetrics::default();
    let inv3 = fp.inv_u(3 % q, &mut ms).unwrap();
    let inv27 = fp.inv_u(27 % q, &mut ms).unwrap();

    for a1 in 1..q {
        for a0 in 0..q {
            let alpha1 = [a0, a1, 0];
            let alpha2 = f3.frob(alpha1, &mut ms);
            let alpha3 = f3.frob(alpha2, &mut ms);
            for b0 in 0..q {
                for b1 in 0..q {
                    let beta1 = [b0, b1, 1];
                    let beta2 = f3.frob(beta1, &mut ms);
                    let beta3 = f3.frob(beta2, &mut ms);
                    let big_a1 = f3.sub(
                        f3.sqr(beta3, &mut ms),
                        f3.scale(4 % q, f3.mul(alpha1, alpha2, &mut ms), &mut ms),
                        &mut ms,
                    );
                    let big_b1 = f3.sub(
                        f3.scale(2 % q, f3.mul(beta2, beta3, &mut ms), &mut ms),
                        f3.scale(4 % q, f3.mul(alpha1, beta1, &mut ms), &mut ms),
                        &mut ms,
                    );
                    let big_c1 = f3.sub(
                        f3.sqr(beta2, &mut ms),
                        f3.scale(4 % q, f3.mul(alpha1, alpha3, &mut ms), &mut ms),
                        &mut ms,
                    );
                    if big_a1 == Fq3::ZERO || big_c1 == Fq3::ZERO {
                        continue;
                    }
                    let disc_quad = f3.sub(
                        f3.sqr(big_b1, &mut ms),
                        f3.scale(4 % q, f3.mul(big_a1, big_c1, &mut ms), &mut ms),
                        &mut ms,
                    );
                    if disc_quad == Fq3::ZERO || !f3.is_square_non_zero(big_c1, &mut ms) {
                        continue;
                    }
                    let gamma = f3.sqrt(big_c1, &mut ms).unwrap();
                    let c2 = big_b1;
                    let c1 = f3.neg(
                        f3.scale(4 % q, f3.mul(big_c1, big_a1, &mut ms), &mut ms),
                        &mut ms,
                    );
                    let c0 = f3.mul(c1, big_b1, &mut ms);
                    let c2_sq = f3.sqr(c2, &mut ms);
                    let c2_cu = f3.mul(c2_sq, c2, &mut ms);
                    let a_e = f3.sub(c1, f3.scale(inv3, c2_sq, &mut ms), &mut ms);
                    let b_e = f3.add(
                        f3.sub(c0, f3.scale(inv3, f3.mul(c1, c2, &mut ms), &mut ms), &mut ms),
                        f3.scale((2 * inv27) % q, c2_cu, &mut ms),
                        &mut ms,
                    );

                    let n_full = count_points_exact(&f3, a_e, b_e, &mut ms);
                    if n_full % 4 != 0 {
                        continue;
                    }
                    let n_e = n_full / 4;
                    if n_e <= 80 || (n_e & 1) == 0 || !is_prime_u64(n_e) {
                        continue;
                    }

                    // Find generator of order n_e on E_Ciani
                    let mut gen_ciani = None;
                    for idx in 0..f3.q3 {
                        let xv = f3.index_to_elem(idx);
                        let rhs = f3.add(
                            f3.add(f3.mul(f3.sqr(xv, &mut ms), xv, &mut ms), f3.mul(a_e, xv, &mut ms), &mut ms),
                            b_e,
                            &mut ms,
                        );
                        if f3.is_square_non_zero(rhs, &mut ms) {
                            let yv = f3.sqrt(rhs, &mut ms).unwrap();
                            let tmp = SwCurve {
                                ctx: f3.clone(),
                                a: a_e,
                                b: b_e,
                                full_order: n_full,
                                cofactor: 4,
                                n: n_e,
                                j: [1, 1, 0],
                                trace: 0,
                                gen: (xv, yv),
                            };
                            if let Some(g4) = tmp.ec_mul(4, Some((xv, yv)), &mut ms) {
                                if g4.1 != Fq3::ZERO && tmp.ec_mul(n_e, Some(g4), &mut ms).is_none() {
                                    gen_ciani = Some(g4);
                                    break;
                                }
                            }
                        }
                    }
                    let Some(g_pt) = gen_ciani else {
                        continue;
                    };
                    let Ok(e_ciani) =
                        SwCurve::new_certified(f3.clone(), a_e, b_e, n_full, n_e, g_pt, false)
                    else {
                        continue;
                    };

                    let coeffs_fq = build_ciani_quartic_fq(alpha1, beta1, &f3, &mut ms);
                    let mut pts_c = Vec::new();
                    for u in 0..q {
                        for v in 0..q {
                            if eval_quartic_fq(&coeffs_fq, u, v, 1, fp, &mut ms) == 0 {
                                pts_c.push((u, v, 1u64));
                            }
                        }
                    }
                    for u in 0..q {
                        if eval_quartic_fq(&coeffs_fq, u, 1, 0, fp, &mut ms) == 0 {
                            pts_c.push((u, 1u64, 0u64));
                        }
                    }
                    if eval_quartic_fq(&coeffs_fq, 1, 0, 0, fp, &mut ms) == 0 {
                        pts_c.push((1u64, 0u64, 0u64));
                    }
                    let min_fb = ((0.43 * (n_e as f64).sqrt()) as usize).min(pts_c.len());
                    if min_fb < 7 || pts_c.len() < 8 {
                        continue;
                    }
                    // Verify Phase-1 secant-line connectivity has >= 6 active hubs before accepting
                    let b_pts = &pts_c[..min_fb];
                    let mut pt_idx = HashMap::new();
                    for (i, &pt) in b_pts.iter().enumerate() {
                        pt_idx.insert(pt, i);
                    }
                    let inv2 = fp.inv_u(2, &mut ms).unwrap();
                    let inv6 = fp.inv_u(6 % q, &mut ms).unwrap();
                    let mut active = vec![false; min_fb];
                    for i in 0..min_fb {
                        let p1 = b_pts[i];
                        for j in (i + 1)..min_fb {
                            let p2 = b_pts[j];
                            let v1 = eval_quartic_fq(
                                &coeffs_fq,
                                fp.add_u(p1.0, p2.0, &mut ms),
                                fp.add_u(p1.1, p2.1, &mut ms),
                                fp.add_u(p1.2, p2.2, &mut ms),
                                fp,
                                &mut ms,
                            );
                            let vm1 = eval_quartic_fq(
                                &coeffs_fq,
                                fp.sub_u(p1.0, p2.0, &mut ms),
                                fp.sub_u(p1.1, p2.1, &mut ms),
                                fp.sub_u(p1.2, p2.2, &mut ms),
                                fp,
                                &mut ms,
                            );
                            let v2 = eval_quartic_fq(
                                &coeffs_fq,
                                fp.add_u(p1.0, fp.mul_u(2, p2.0, &mut ms), &mut ms),
                                fp.add_u(p1.1, fp.mul_u(2, p2.1, &mut ms), &mut ms),
                                fp.add_u(p1.2, fp.mul_u(2, p2.2, &mut ms), &mut ms),
                                fp,
                                &mut ms,
                            );
                            let c2_q = fp.mul_u(fp.add_u(v1, vm1, &mut ms), inv2, &mut ms);
                            let s13 = fp.mul_u(fp.sub_u(v1, vm1, &mut ms), inv2, &mut ms);
                            let c3_q = fp.mul_u(
                                fp.sub_u(
                                    fp.sub_u(v2, fp.mul_u(4 % q, c2_q, &mut ms), &mut ms),
                                    fp.mul_u(2, s13, &mut ms),
                                    &mut ms,
                                ),
                                inv6,
                                &mut ms,
                            );
                            let c1_q = fp.sub_u(s13, c3_q, &mut ms);
                            if c3_q != 0 {
                                let disc = fp.sub_u(
                                    fp.sqr_u(c2_q, &mut ms),
                                    fp.mul_u(4 % q, fp.mul_u(c3_q, c1_q, &mut ms), &mut ms),
                                    &mut ms,
                                );
                                if disc == 0 || fp.legendre(disc, &mut ms) == 1 {
                                    let sq = fp.sqrt_u(disc, &mut ms).unwrap();
                                    let inv_2c3 = fp.inv_u(fp.add_u(c3_q, c3_q, &mut ms), &mut ms).unwrap();
                                    let nc2 = fp.neg_u(c2_q, &mut ms);
                                    let ta = fp.mul_u(fp.add_u(nc2, sq, &mut ms), inv_2c3, &mut ms);
                                    let tb = fp.mul_u(fp.sub_u(nc2, sq, &mut ms), inv_2c3, &mut ms);
                                    let pa = if ta == 0 {
                                        p1
                                    } else {
                                        canon_proj(
                                            fp.add_u(p1.0, fp.mul_u(ta, p2.0, &mut ms), &mut ms),
                                            fp.add_u(p1.1, fp.mul_u(ta, p2.1, &mut ms), &mut ms),
                                            fp.add_u(p1.2, fp.mul_u(ta, p2.2, &mut ms), &mut ms),
                                            fp,
                                            &mut ms,
                                        )
                                    };
                                    let pb = if tb == 0 {
                                        p1
                                    } else {
                                        canon_proj(
                                            fp.add_u(p1.0, fp.mul_u(tb, p2.0, &mut ms), &mut ms),
                                            fp.add_u(p1.1, fp.mul_u(tb, p2.1, &mut ms), &mut ms),
                                            fp.add_u(p1.2, fp.mul_u(tb, p2.2, &mut ms), &mut ms),
                                            fp,
                                            &mut ms,
                                        )
                                    };
                                    if let (Some(&k1), Some(&k2)) = (pt_idx.get(&pa), pt_idx.get(&pb))
                                    {
                                        active[i] = true;
                                        active[j] = true;
                                        active[k1] = true;
                                        active[k2] = true;
                                    }
                                }
                            }
                        }
                    }
                    if active.iter().filter(|&&v| v).count() < 7 {
                        continue;
                    }

                    // Look for a Vélu neighbor E_0 of E_Ciani that fails direct Ciani full-2-torsion
                    // (cyclic Z/4Z 2-Sylow: only 1 rational 2-torsion root!) or odd ell in {3, 5} neighbor
                    let nbrs = enumerate_velu_neighbors(&e_ciani, &[2, 3, 5], &mut ms);
                    let mut chosen_origin = None;
                    for iso in &nbrs {
                        if iso.degree == 2
                            && count_rational_2torsion_fq3(&iso.target, &mut ms) == 1
                        {
                            chosen_origin = Some((iso.target.clone(), 2u64));
                            break;
                        }
                    }
                    if chosen_origin.is_none() {
                        for iso in &nbrs {
                            if (iso.degree == 3 || iso.degree == 5) && iso.target.j != e_ciani.j {
                                chosen_origin = Some((iso.target.clone(), iso.degree));
                                break;
                            }
                        }
                    }
                    if let Some((e_origin, deg_route)) = chosen_origin {
                        let model = CertifiedCianiModel {
                            alpha1,
                            beta2,
                            beta3,
                            coeffs_fq,
                            big_a1,
                            gamma,
                            c2,
                            curve: e_ciani,
                            pts_c,
                        };
                        return (e_origin, model, deg_route);
                    }
                }
            }
        }
    }
    panic!("No Vélu-routed Ciani pair found over F_{{q^3}} at q={q}");
}

/// Cold Vélu-routed Ciani `(2,2,2)` smooth plane-quartic genus-3 Weil descent over `F_q`:
/// Starting from `(origin, target_q0)`, scans rational Vélu neighbors of `origin` cold (charging
/// all division-polynomial and Vélu evaluations), locates the Ciani target `model.curve` (`j`-match
/// and Weierstrass isomorphism `(u^2, u^3)`), maps `(G_0, Q_0)` onto `E_Ciani`, and executes Diem
/// secant-line and root-free degree-6 Galois-trace cubic Pure-IC over `F_q`.
fn solve_velu_routed_ciani_222(
    origin: &SwCurve<Fq3>,
    target_q0: (Fq3Elem, Fq3Elem),
    model: &CertifiedCianiModel,
) -> ArmMetrics {
    let t0 = Instant::now();
    let mut ops = OpMetrics::default();
    let f3 = &origin.ctx;
    let fp = &f3.fp;
    let q = fp.p;
    let n_e = origin.n;

    // 1. Cold division-polynomial Vélu neighbor scan on origin
    let nbrs = enumerate_velu_neighbors(origin, &[2, 3, 5], &mut ops);
    let route = nbrs
        .iter()
        .find(|iso| iso.target.j == model.curve.j)
        .expect("cold Vélu scan must reach Ciani j-invariant");

    let g_velu = eval_velu_isogeny_pt(f3, &route.terms, origin.gen, &mut ops).unwrap();
    let q_velu = eval_velu_isogeny_pt(f3, &route.terms, target_q0, &mut ops).unwrap();

    // Short-Weierstrass isomorphism from route.target (y^2 = x^3 + a_v x + b_v) to
    // model.curve (y^2 = x^3 + a_m x + b_m): a_m = u^4 a_v, b_m = u^6 b_v => u^2 = (b_m * a_v) / (b_v * a_m)
    let u_sq = f3.mul(
        f3.mul(model.curve.b, route.target.a, &mut ops),
        f3.inv(f3.mul(route.target.b, model.curve.a, &mut ops), &mut ops)
            .unwrap(),
        &mut ops,
    );
    let u_iso = f3
        .sqrt(u_sq, &mut ops)
        .expect("j-matched same-order curves over F_{q^3} are isomorphic");
    let u_cu = f3.mul(u_sq, u_iso, &mut ops);
    let gen_g = (
        f3.mul(u_sq, g_velu.0, &mut ops),
        f3.mul(u_cu, g_velu.1, &mut ops),
    );
    let target_q = (
        f3.mul(u_sq, q_velu.0, &mut ops),
        f3.mul(u_cu, q_velu.1, &mut ops),
    );
    assert!(model.curve.is_on_curve(Some(gen_g)));
    assert!(model.curve.is_on_curve(Some(target_q)));

    // 2. Ciani smooth plane-quartic genus-3 Pure-IC over F_q
    let b_cap = model.pts_c.len().min((0.43 * (n_e as f64).sqrt()) as usize);
    assert!(b_cap >= 7 && (b_cap as f64) < 0.45 * (n_e as f64).sqrt());
    let b_pts = &model.pts_c[..b_cap];
    let mut pt_to_idx: HashMap<(u64, u64, u64), usize> = HashMap::with_capacity(b_cap);
    for (idx, &pt) in b_pts.iter().enumerate() {
        pt_to_idx.insert(pt, idx);
    }

    let inv2 = fp.inv_u(2, &mut ops).unwrap();
    let inv3 = fp.inv_u(3 % q, &mut ops).unwrap();
    let inv6 = fp.inv_u(6 % q, &mut ops).unwrap();
    let m_vand = [
        [Fq3::ONE, Fq3::THETA, f3.sqr(Fq3::THETA, &mut ops)],
        [Fq3::ONE, f3.theta_q, f3.sqr(f3.theta_q, &mut ops)],
        [Fq3::ONE, f3.theta_q2, f3.sqr(f3.theta_q2, &mut ops)],
    ];
    let m_inv = mat3_inv_fq3(m_vand, f3, &mut ops);
    let inv_2alpha1 = f3.inv(f3.scale(2 % q, model.alpha1, &mut ops), &mut ops).unwrap();
    let inv_2gamma = f3.inv(f3.scale(2 % q, model.gamma, &mut ops), &mut ops).unwrap();

    let ncols = b_cap + 4;
    let col_h = b_cap;
    let col_cinf = b_cap + 1;
    let col_g = b_cap + 2;
    let col_q = b_cap + 3;
    let mut rows_ciani: Vec<Vec<u64>> = Vec::new();
    let mut line_trials = 0u64;

    for (i, &p1) in b_pts.iter().enumerate().take(b_cap) {
        for (j, &p2) in b_pts.iter().enumerate().take(b_cap).skip(i + 1) {
            line_trials += 1;
            let v1 = eval_quartic_fq(
                &model.coeffs_fq,
                fp.add_u(p1.0, p2.0, &mut ops),
                fp.add_u(p1.1, p2.1, &mut ops),
                fp.add_u(p1.2, p2.2, &mut ops),
                fp,
                &mut ops,
            );
            let vm1 = eval_quartic_fq(
                &model.coeffs_fq,
                fp.sub_u(p1.0, p2.0, &mut ops),
                fp.sub_u(p1.1, p2.1, &mut ops),
                fp.sub_u(p1.2, p2.2, &mut ops),
                fp,
                &mut ops,
            );
            let v2 = eval_quartic_fq(
                &model.coeffs_fq,
                fp.add_u(p1.0, fp.mul_u(2, p2.0, &mut ops), &mut ops),
                fp.add_u(p1.1, fp.mul_u(2, p2.1, &mut ops), &mut ops),
                fp.add_u(p1.2, fp.mul_u(2, p2.2, &mut ops), &mut ops),
                fp,
                &mut ops,
            );
            let c2_q = fp.mul_u(fp.add_u(v1, vm1, &mut ops), inv2, &mut ops);
            let s13 = fp.mul_u(fp.sub_u(v1, vm1, &mut ops), inv2, &mut ops);
            let c3_q = fp.mul_u(
                fp.sub_u(
                    fp.sub_u(v2, fp.mul_u(4 % q, c2_q, &mut ops), &mut ops),
                    fp.mul_u(2, s13, &mut ops),
                    &mut ops,
                ),
                inv6,
                &mut ops,
            );
            let c1_q = fp.sub_u(s13, c3_q, &mut ops);

            let (pa, pb) = if c3_q == 0 {
                if c2_q == 0 {
                    if c1_q == 0 {
                        continue;
                    }
                    (p2, p2)
                } else {
                    let ta = fp.mul_u(
                        fp.neg_u(c1_q, &mut ops),
                        fp.inv_u(c2_q, &mut ops).unwrap(),
                        &mut ops,
                    );
                    let pt_a = if ta == 0 {
                        p1
                    } else {
                        canon_proj(
                            fp.add_u(p1.0, fp.mul_u(ta, p2.0, &mut ops), &mut ops),
                            fp.add_u(p1.1, fp.mul_u(ta, p2.1, &mut ops), &mut ops),
                            fp.add_u(p1.2, fp.mul_u(ta, p2.2, &mut ops), &mut ops),
                            fp,
                            &mut ops,
                        )
                    };
                    (pt_a, p2)
                }
            } else {
                let disc = fp.sub_u(
                    fp.sqr_u(c2_q, &mut ops),
                    fp.mul_u(4 % q, fp.mul_u(c3_q, c1_q, &mut ops), &mut ops),
                    &mut ops,
                );
                if disc != 0 && fp.legendre(disc, &mut ops) != 1 {
                    continue;
                }
                let sq = fp.sqrt_u(disc, &mut ops).unwrap();
                let inv_2c3 = fp.inv_u(fp.add_u(c3_q, c3_q, &mut ops), &mut ops).unwrap();
                let nc2 = fp.neg_u(c2_q, &mut ops);
                let ta = fp.mul_u(fp.add_u(nc2, sq, &mut ops), inv_2c3, &mut ops);
                let tb = fp.mul_u(fp.sub_u(nc2, sq, &mut ops), inv_2c3, &mut ops);
                let pt_a = if ta == 0 {
                    p1
                } else {
                    canon_proj(
                        fp.add_u(p1.0, fp.mul_u(ta, p2.0, &mut ops), &mut ops),
                        fp.add_u(p1.1, fp.mul_u(ta, p2.1, &mut ops), &mut ops),
                        fp.add_u(p1.2, fp.mul_u(ta, p2.2, &mut ops), &mut ops),
                        fp,
                        &mut ops,
                    )
                };
                let pt_b = if tb == 0 {
                    p1
                } else {
                    canon_proj(
                        fp.add_u(p1.0, fp.mul_u(tb, p2.0, &mut ops), &mut ops),
                        fp.add_u(p1.1, fp.mul_u(tb, p2.1, &mut ops), &mut ops),
                        fp.add_u(p1.2, fp.mul_u(tb, p2.2, &mut ops), &mut ops),
                        fp,
                        &mut ops,
                    )
                };
                (pt_a, pt_b)
            };

            if let (Some(&k1), Some(&k2)) = (pt_to_idx.get(&pa), pt_to_idx.get(&pb)) {
                let mut row = vec![0u64; ncols];
                for col in [i, j, k1, k2] {
                    row[col] = (row[col] + 1) % n_e;
                }
                row[col_h] = n_e - 1;
                rows_ciani.push(row);
            }
        }
    }

    let mut deg_cnt = vec![0usize; b_cap];
    for rw in &rows_ciani {
        for (idx, &v) in rw.iter().enumerate().take(b_cap) {
            if v != 0 {
                deg_cnt[idx] += 1;
            }
        }
    }
    let mut active_hubs: Vec<usize> = (0..b_cap).filter(|&i| deg_cnt[i] > 0).collect();
    active_hubs.sort_by(|&a, &b| deg_cnt[b].cmp(&deg_cnt[a]));

    let mut mon3_at_b: Vec<Vec<u64>> = Vec::with_capacity(b_cap);
    for &(u, v, w) in b_pts {
        let mut vals = Vec::with_capacity(10);
        for &(mi, mj, mk) in &MON3 {
            let pu = fp.pow_u(u, mi as u64, &mut ops);
            let pv = fp.pow_u(v, mj as u64, &mut ops);
            let pw = fp.pow_u(w, mk as u64, &mut ops);
            vals.push(fp.mul_u(fp.mul_u(pu, pv, &mut ops), pw, &mut ops));
        }
        mon3_at_b.push(vals);
    }

    let mut anchor_triples = Vec::new();
    let ah_len = active_hubs.len();
    for i0 in 0..ah_len.min(4) {
        for i1 in (i0 + 1)..ah_len.min(8) {
            for i2 in (i1 + 1)..ah_len {
                anchor_triples.push((active_hubs[i0], active_hubs[i1], active_hubs[i2]));
            }
        }
    }

    let fn_ctx = Fp::new(n_e);
    let mut cubic_trials = 0u64;
    let mut target_hits = 0usize;
    let mut ua = 1u64;
    let mut va = 0u64;
    let mut pa = Some(gen_g);
    let mut ub = 0u64;
    let mut vb = 1u64;
    let mut pb = Some(target_q);
    let mut step = 0u64;

    let x_rec = loop {
        step += 1;
        if step.is_multiple_of((n_e / 2).max(128)) {
            pa = model.curve.ec_add(pa, Some(target_q), &mut ops);
            va = (va + 1) % n_e;
        }
        let (us, vs, r_cur) = if (step & 1) == 1 {
            pa = model.curve.ec_add(pa, Some(gen_g), &mut ops);
            ua = (ua + 1) % n_e;
            (ua, va, pa)
        } else {
            pb = model.curve.ec_add(pb, pa, &mut ops);
            ub = (ub + ua) % n_e;
            vb = (vb + va) % n_e;
            (ub, vb, pb)
        };
        let Some((xv, yv)) = r_cur else {
            continue;
        };
        let s_val = f3.sub(xv, f3.scale(inv3, model.c2, &mut ops), &mut ops);
        if s_val == Fq3::ZERO || yv == Fq3::ZERO {
            continue;
        }
        let uq = f3.mul(s_val, inv_2gamma, &mut ops);
        let den_v = f3.sub(f3.sqr(uq, &mut ops), model.big_a1, &mut ops);
        let Some(inv_den_v) = f3.inv(den_v, &mut ops) else {
            continue;
        };
        let v_val = f3.mul(yv, f3.mul(inv_2gamma, inv_den_v, &mut ops), &mut ops);
        let v_sq = f3.sqr(v_val, &mut ops);
        let w_val = f3.sub(f3.mul(uq, v_sq, &mut ops), model.gamma, &mut ops);
        let u_val = f3.mul(
            f3.sub(
                f3.sub(w_val, f3.mul(model.beta3, v_sq, &mut ops), &mut ops),
                model.beta2,
                &mut ops,
            ),
            inv_2alpha1,
            &mut ops,
        );
        if u_val == Fq3::ZERO {
            continue;
        }

        let a_vec = [
            f3.add(f3.mul(m_inv[0][1], v_val, &mut ops), m_inv[0][2], &mut ops),
            f3.add(f3.mul(m_inv[1][1], v_val, &mut ops), m_inv[1][2], &mut ops),
            f3.add(f3.mul(m_inv[2][1], v_val, &mut ops), m_inv[2][2], &mut ops),
        ];
        let b_vec = [m_inv[0][0], m_inv[1][0], m_inv[2][0]];
        let mut base_eqs = vec![vec![0u64; 10]; 6];
        for (m_idx, &(mi, mj, mk)) in MON3.iter().enumerate() {
            let mut even = Fq3::ONE;
            let mut odd = Fq3::ZERO;
            for (c_idx, mult) in [(0usize, mi), (1, mj), (2, mk)] {
                let ac = a_vec[c_idx];
                let bc = b_vec[c_idx];
                for _ in 0..mult {
                    let n_even = f3.add(
                        f3.mul(even, ac, &mut ops),
                        f3.mul(u_val, f3.mul(odd, bc, &mut ops), &mut ops),
                        &mut ops,
                    );
                    let n_odd = f3.add(
                        f3.mul(even, bc, &mut ops),
                        f3.mul(odd, ac, &mut ops),
                        &mut ops,
                    );
                    even = n_even;
                    odd = n_odd;
                }
            }
            for c_i in 0..3 {
                base_eqs[c_i][m_idx] = even[c_i];
                base_eqs[3 + c_i][m_idx] = odd[c_i];
            }
        }
        let (rk6, pivs6, rmat6) = rref_full_mod(&base_eqs, 10, q, &mut ops);
        if rk6 < 6 {
            continue;
        }

        let mut solved_scalar = None;
        for &(a0_i, a1_i, a2_i) in &anchor_triples {
            cubic_trials += 1;
            let mut tail3 = vec![
                mon3_at_b[a0_i].clone(),
                mon3_at_b[a1_i].clone(),
                mon3_at_b[a2_i].clone(),
            ];
            for row3 in &mut tail3 {
                for (r6_i, &pc) in pivs6.iter().enumerate() {
                    let fac = row3[pc];
                    if fac != 0 {
                        for (j_c, &rm_v) in rmat6[r6_i].iter().enumerate().skip(pc) {
                            let prod = fp.mul_u(fac, rm_v, &mut ops);
                            row3[j_c] = fp.sub_u(row3[j_c], prod, &mut ops);
                        }
                    }
                }
            }
            let (rk3, pivs3, rmat3) = rref_full_mod(&tail3, 10, q, &mut ops);
            if rk3 != 3 {
                continue;
            }
            let mut rmat = rmat6.clone();
            for (r3_i, &pc3) in pivs3.iter().enumerate() {
                for row6 in &mut rmat {
                    let fac = row6[pc3];
                    if fac != 0 {
                        for (j_c, &rm3_v) in rmat3[r3_i].iter().enumerate().skip(pc3) {
                            let prod = fp.mul_u(fac, rm3_v, &mut ops);
                            row6[j_c] = fp.sub_u(row6[j_c], prod, &mut ops);
                        }
                    }
                }
            }
            let mut pivs = pivs6.clone();
            pivs.extend_from_slice(&pivs3);
            rmat.extend(rmat3);
            let free_c = (0..10).find(|c| !pivs.contains(c)).unwrap();
            let mut k_cub = [0u64; 10];
            k_cub[free_c] = 1;
            for (r_i, &pc) in pivs.iter().enumerate() {
                k_cub[pc] = fp.neg_u(rmat[r_i][free_c], &mut ops);
            }

            let mut zeros_in_b = Vec::with_capacity(6);
            for &b_idx in &active_hubs {
                let mv = &mon3_at_b[b_idx];
                let mut val = 0u64;
                for m_i in 0..10 {
                    if k_cub[m_i] != 0 {
                        val = fp.add_u(val, fp.mul_u(k_cub[m_i], mv[m_i], &mut ops), &mut ops);
                    }
                }
                if val == 0 {
                    zeros_in_b.push(b_idx);
                }
            }
            if zeros_in_b.len() == 6 {
                let mut disjoint = true;
                let t1_sq = f3.sqr(Fq3::THETA, &mut ops);
                for &b_idx in &zeros_in_b {
                    let (u_pt, v_pt, w_pt) = b_pts[b_idx];
                    let z = f3.add(
                        f3.add([u_pt, 0, 0], f3.scale(v_pt, Fq3::THETA, &mut ops), &mut ops),
                        f3.scale(w_pt, t1_sq, &mut ops),
                        &mut ops,
                    );
                    let zq = f3.frob(z, &mut ops);
                    let zq2 = f3.frob(zq, &mut ops);
                    if let Some(iz3) = f3.inv(zq2, &mut ops) {
                        if f3.mul(zq, iz3, &mut ops) == v_val
                            && f3.sqr(f3.mul(z, iz3, &mut ops), &mut ops) == u_val
                        {
                            disjoint = false;
                            break;
                        }
                    }
                }
                if !disjoint {
                    continue;
                }
                target_hits += 1;
                let mut row = vec![0u64; ncols];
                for &b_idx in &zeros_in_b {
                    row[b_idx] = (row[b_idx] + 1) % n_e;
                }
                row[col_cinf] = 1;
                row[col_g] = us % n_e;
                row[col_q] = vs % n_e;
                rows_ciani.push(row);

                if target_hits >= 2 {
                    let (_, pivs_all, mat_all) = rref_full_mod(&rows_ciani, ncols, n_e, &mut ops);
                    assert!(!pivs_all.contains(&col_q));
                    if let Some(r_g) = pivs_all.iter().position(|&c| c == col_g) {
                        let cq = mat_all[r_g][col_q] % n_e;
                        if cq != 0 {
                            let inv_cq = fn_ctx.inv_u(cq, &mut ops).unwrap();
                            solved_scalar = Some(fn_ctx.neg_u(inv_cq, &mut ops));
                            break;
                        }
                    }
                }
                break;
            }
        }
        if let Some(ans) = solved_scalar {
            break ans;
        }
    };

    let mut mv = OpMetrics::default();
    let ok = origin.ec_mul(x_rec, Some(origin.gen), &mut mv) == Some(target_q0);
    assert!(ok, "Vélu-routed Ciani (2,2,2) verification on origin E_0 failed!");

    ArmMetrics {
        arm_name: "velu_routed_ciani_222_fq_g3",
        fb_size: b_cap,
        residual_degree: 2,
        extra_unknowns: 0,
        trials: line_trials + cubic_trials,
        rows_collected: rows_ciani.len(),
        recovered_scalar: x_rec,
        verified: ok,
        ops,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

/// Finds first certified ordinary curve `E/F_{q^3}` (`j not in F_q`) in the strict `4 not | #E`
/// non-square `C_1` complement (`#E == 2 mod 4`, `3 | t_E`, odd prime subgroup `n > 80`).
pub fn find_first_fq3_nonsquare_c1_trace3(q: u64) -> SwCurve<Fq3> {
    let f3 = Fq3::new(q);
    let mut m = OpMetrics::default();
    let inv3 = f3.inv(f3.from_u64(3), &mut m).unwrap();
    let inv27 = f3.inv(f3.from_u64(27), &mut m).unwrap();

    for idx_c in 1..f3.q3 {
        let c1 = f3.index_to_elem(idx_c);
        if f3.in_base_field(c1) || f3.is_square_non_zero(c1, &mut m) {
            continue;
        }
        for idx_b in 1..f3.q3 {
            let b1 = f3.index_to_elem(idx_b);
            let disc1 = f3.sub(
                f3.sqr(b1, &mut m),
                f3.mul(f3.from_u64(4), c1, &mut m),
                &mut m,
            );
            if disc1 == Fq3::ZERO || f3.is_square_non_zero(disc1, &mut m) {
                continue;
            }
            let b1_sq = f3.sqr(b1, &mut m);
            let b1_cu = f3.mul(b1_sq, b1, &mut m);
            let a_sw = f3.sub(c1, f3.mul(b1_sq, inv3, &mut m), &mut m);
            let b_sw = f3.sub(
                f3.mul(f3.mul(f3.from_u64(2), b1_cu, &mut m), inv27, &mut m),
                f3.mul(f3.mul(b1, c1, &mut m), inv3, &mut m),
                &mut m,
            );
            let ord = count_points_exact(&f3, a_sw, b_sw, &mut m);
            if ord % 4 != 2 {
                continue;
            }
            let tr = (f3.q3 as i64) + 1 - (ord as i64);
            if tr.rem_euclid(3) != 0 {
                continue;
            }
            // Note: when q == 2 mod 3, 3 | t_E implies 3 | ord, so ord = 6 * n; when q == 1 mod 3, ord = 2 * n
            let cof = if ord.is_multiple_of(6) { 6 } else { 2 };
            let n = ord / cof;
            if n <= 80 || (n & 1) == 0 || !is_prime_u64(n) {
                continue;
            }
            let mut gen = None;
            for idx_x in 0..f3.q3 {
                let xv = f3.index_to_elem(idx_x);
                let rhs = f3.add(
                    f3.add(f3.mul(f3.sqr(xv, &mut m), xv, &mut m), f3.mul(a_sw, xv, &mut m), &mut m),
                    b_sw,
                    &mut m,
                );
                if f3.is_square_non_zero(rhs, &mut m) {
                    let yv = f3.sqrt(rhs, &mut m).unwrap();
                    let tmp = SwCurve {
                        ctx: f3.clone(),
                        a: a_sw,
                        b: b_sw,
                        full_order: ord,
                        cofactor: cof,
                        n,
                        j: [1, 1, 0],
                        trace: tr,
                        gen: (xv, yv),
                    };
                    if let Some(gc) = tmp.ec_mul(cof, Some((xv, yv)), &mut m) {
                        if gc.1 != Fq3::ZERO && tmp.ec_mul(n, Some(gc), &mut m).is_none() {
                            gen = Some(gc);
                            break;
                        }
                    }
                }
            }
            if let Some(g) = gen {
                if let Ok(cert) = SwCurve::new_certified(f3.clone(), a_sw, b_sw, ord, n, g, false) {
                    return cert;
                }
            }
        }
    }
    panic!("No non-square-C1 trace-div-by-3 curve found over F_{{q^3}} at q={q}");
}

#[derive(Clone, Debug)]
pub struct Stratum3Panel3AResult {
    pub q: u64,
    pub fq3_card: u64,
    pub full_order: u64,
    pub n: u64,
    pub trace: i64,
    pub velu_neighbors_checked: usize,
    pub ciani_escapes_found: usize,
    pub rep: u64,
    pub secret_scalar: u64,
    pub kuhn_deg3_fq3: ArmMetrics,
    pub native_s3_fq3: ArmMetrics,
    pub pollard_rho_fq3: ArmMetrics,
}

#[derive(Clone, Debug)]
pub struct Stratum3Panel3BResult {
    pub q: u64,
    pub fq3_card: u64,
    pub full_order: u64,
    pub n: u64,
    pub origin_rational_2torsion_roots: usize,
    pub velu_route_degree: u64,
    pub rep: u64,
    pub secret_scalar: u64,
    pub kuhn_deg3_fq3: ArmMetrics,
    pub velu_routed_ciani_222: ArmMetrics,
    pub native_s3_fq3: ArmMetrics,
    pub pollard_rho_fq3: ArmMetrics,
}

pub fn run_stratum3_fq3_cells(
    q: u64,
    replicates: &[u64],
    root_seed: u64,
) -> (Vec<Stratum3Panel3AResult>, Vec<Stratum3Panel3BResult>) {
    // Panel 3A: 4 not | #E(F_{q^3}), 3 | t_E
    let curve_3a = find_first_fq3_nonsquare_c1_trace3(q);
    let mut m_chk = OpMetrics::default();
    let nbrs_3a = enumerate_velu_neighbors(&curve_3a, &[2, 3, 5], &mut m_chk);
    let escapes_3a = nbrs_3a
        .iter()
        .filter(|iso| iso.target.full_order.is_multiple_of(4))
        .count();
    assert_eq!(escapes_3a, 0);

    let mut out_3a = Vec::with_capacity(replicates.len());
    for &rep in replicates {
        let secret = derive_secret_scalar(root_seed, 31, q, rep, curve_3a.n);
        let target_q = curve_3a.ec_mul(secret, Some(curve_3a.gen), &mut m_chk).unwrap();
        let native_s3 = solve_native_s3_ic(&curve_3a, target_q, None, "native_s3_fq3_g1");
        let kuhn_deg3 = solve_kuhn_deg3_coset_ic(
            &curve_3a,
            target_q,
            Some(native_s3.fb_size),
            "kuhn_deg3_fq3_coset_g2",
        );
        let rho = solve_pollard_rho(
            &curve_3a,
            target_q,
            root_seed ^ (0x31000 | (q << 8) | rep),
            "pollard_rho_fq3",
        );
        assert_eq!(kuhn_deg3.recovered_scalar, secret);
        assert_eq!(native_s3.recovered_scalar, secret);
        assert_eq!(rho.recovered_scalar, secret);
        out_3a.push(Stratum3Panel3AResult {
            q,
            fq3_card: curve_3a.ctx.q3,
            full_order: curve_3a.full_order,
            n: curve_3a.n,
            trace: curve_3a.trace,
            velu_neighbors_checked: nbrs_3a.len(),
            ciani_escapes_found: escapes_3a,
            rep,
            secret_scalar: secret,
            kuhn_deg3_fq3: kuhn_deg3,
            native_s3_fq3: native_s3,
            pollard_rho_fq3: rho,
        });
    }

    // Panel 3B: Vélu-routed Ciani (2,2,2) from non-direct-Ciani origin E_0
    let (origin_3b, ciani_model, route_deg) = find_velu_routed_ciani_pair_fq3(q);
    let origin_2tors = count_rational_2torsion_fq3(&origin_3b, &mut m_chk);
    let mut out_3b = Vec::with_capacity(replicates.len());
    for &rep in replicates {
        let secret = derive_secret_scalar(root_seed, 32, q, rep, origin_3b.n);
        let target_q0 = origin_3b.ec_mul(secret, Some(origin_3b.gen), &mut m_chk).unwrap();
        let velu_ciani = solve_velu_routed_ciani_222(&origin_3b, target_q0, &ciani_model);
        let native_s3 = solve_native_s3_ic(
            &origin_3b,
            target_q0,
            Some(velu_ciani.fb_size),
            "native_s3_fq3_g1",
        );
        let kuhn_deg3 = solve_kuhn_deg3_coset_ic(
            &origin_3b,
            target_q0,
            Some(velu_ciani.fb_size),
            "kuhn_deg3_fq3_coset_g2",
        );
        let rho = solve_pollard_rho(
            &origin_3b,
            target_q0,
            root_seed ^ (0x32000 | (q << 8) | rep),
            "pollard_rho_fq3",
        );
        assert_eq!(velu_ciani.recovered_scalar, secret);
        assert_eq!(kuhn_deg3.recovered_scalar, secret);
        assert_eq!(native_s3.recovered_scalar, secret);
        assert_eq!(rho.recovered_scalar, secret);
        out_3b.push(Stratum3Panel3BResult {
            q,
            fq3_card: origin_3b.ctx.q3,
            full_order: origin_3b.full_order,
            n: origin_3b.n,
            origin_rational_2torsion_roots: origin_2tors,
            velu_route_degree: route_deg,
            rep,
            secret_scalar: secret,
            kuhn_deg3_fq3: kuhn_deg3,
            velu_routed_ciani_222: velu_ciani,
            native_s3_fq3: native_s3,
            pollard_rho_fq3: rho,
        });
    }

    (out_3a, out_3b)
}
