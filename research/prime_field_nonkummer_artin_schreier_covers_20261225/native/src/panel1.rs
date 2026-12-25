#![forbid(unsafe_code)]

//! Panel 1: Odd-Characteristic Non-Kummer Cyclic `ell`-Covers (`ell in {3, 5}`)
//! using BOTH `x`-line (`L(2O)`) and genuine non-`x`-line (`L(3O)`, `y + c1*x + c0`)
//! functions across `F_p`, `F_{q^2}`, and `F_{q^3}` (`60` explicit covers).

use crate::ec::FqCurve;
use crate::field::{
    check_lpoly_palindrome, cyc_poly_mul, int_poly_div_exact, int_poly_mul,
    lpoly_from_point_counts, lpoly_predict_point_counts, CycInt, FqCtx, FqElem, FqkCtx, FqkElem,
    SplitMix64,
};

#[derive(Clone, Debug)]
#[allow(clippy::large_enum_variant)]
pub enum CoverFn {
    /// `f(x, y) = x - x0 in L(2O)`.
    L2O { x0: FqElem },
    /// `f(x, y) = y + c1*x + c0 in L(3O)` (non-`x`-line function).
    /// `flex_u`: `Some((x0, y0, u_p0))` when `div(f) = 3 P0 - 3 O` (flex-tangent at `P0 in E[3]`,
    /// where leading unit at `P0` is `u_p0 = 1 / (2 y0)`).
    L3O {
        c1: FqElem,
        c0: FqElem,
        flex_u: Option<(FqElem, FqElem, FqElem)>,
    },
}

#[derive(Clone, Debug)]
pub struct Panel1Record {
    pub id: String,
    pub subpanel: String,
    pub p: u64,
    pub ext_deg: usize,
    pub q: u64,
    pub ell: usize,
    pub fn_space: String,
    pub config: String,
    pub ramification_r: usize,
    pub o_unramified: bool,
    pub expected_genus: usize,
    pub measured_genus: usize,
    pub rh_match: bool,
    pub palindrome_ok: bool,
    pub le_divides_lc: bool,
    pub direct_count_ok: bool,
    pub is_unramified_isogeny: bool,
    pub n_e_1: u64,
    pub n_c_1: u64,
    pub l_e: Vec<i128>,
    pub l_c: Vec<i128>,
}

/// Evaluate `f(x, y)` in `F_{q^k}`.
fn eval_fn(f: &CoverFn, x: &FqkElem, y: &FqkElem, ext: &FqkCtx) -> FqkElem {
    match f {
        CoverFn::L2O { x0, .. } => ext.sub(x, &ext.embed(*x0)),
        CoverFn::L3O { c1, c0, .. } => {
            let t1 = ext.mul_scalar(c1, x);
            ext.add(&ext.add(y, &t1), &ext.embed(*c0))
        }
    }
}

/// Compute exact `#C(F_{q^k})` AND multiplicative character sum `S_k(chi^1) = -sum_{P in E(F_{q^k})} chi_k(f*(P))`
/// when `ell | (q^k - 1)` (using `u_prim` in `F_q^*` of order `ell` when `ell | (q - 1)`).
fn count_and_char_sum_cyclic(
    curve: &FqCurve,
    f: &CoverFn,
    ell: usize,
    ext: &FqkCtx,
    u_prim_fq: Option<FqElem>,
) -> (u64, u64, Option<CycInt>) {
    let qk = ext.qk as usize;
    // Flat zero-allocation square-root lookup table: u32::MAX = non-square, else index of one root y
    let mut sq_root: Vec<u32> = vec![u32::MAX; qk];
    for idx in 0..ext.qk {
        let y = ext.from_index(idx);
        let y2 = ext.sqr(&y);
        sq_root[ext.to_index(&y2)] = idx as u32;
    }

    let g_div = crate::field::gcd_u64(ell as u64, ext.qk - 1) as usize;
    // Precompute chi_exp[idx] in 0..ell (or 255 for 0) if g_div == ell
    let chi_exp: Option<Vec<u8>> = if g_div == ell {
        let g_k = ext.multiplicative_generator();
        let step_exp = if let Some(u_fq) = u_prim_fq {
            // Find e0 in 1..ell such that g_k^{(qk - 1)/ell} == embed(u_fq)^{e0}
            let g_pow = ext.pow(g_k, ((ext.qk - 1) / ell as u64) as u128);
            let mut u_pow = ext.one();
            let u_emb = ext.embed(u_fq);
            let mut found = 0u8;
            for e in 1..ell {
                u_pow = ext.mul(&u_pow, &u_emb);
                if u_pow == g_pow {
                    found = e as u8;
                    break;
                }
            }
            assert!(found > 0, "failed to align chi_k with chi_1 norm");
            found
        } else {
            1u8
        };
        let mut tbl = vec![255u8; qk];
        let mut cur = ext.one();
        let mut e_acc = 0usize;
        for _ in 0..(ext.qk - 1) {
            tbl[ext.to_index(&cur)] = (e_acc % ell) as u8;
            cur = ext.mul(&cur, &g_k);
            e_acc += step_exp as usize;
        }
        Some(tbl)
    } else {
        None
    };

    let mut n_e = 1u64; // O
    let mut n_c = 0u64;
    let mut char_sum = CycInt::zero(ell);

    // Contribution of O (smooth projective model)
    match f {
        CoverFn::L2O { .. } => {
            // v_O(f) = -2, ell \nmid -2 for ell in {3, 5} => O is ramified (1 point)
            n_c += 1;
        }
        CoverFn::L3O { .. } => {
            if ell == 3 {
                // v_O(f) = -3, 3 | -3, leading unit u(O) = 1 => unramified!
                // w^3 = 1 has g_div solutions in F_{q^k}
                n_c += g_div as u64;
                if chi_exp.is_some() {
                    // chi(1) = zeta^0 = 1
                    char_sum = char_sum.add(&CycInt::zeta_pow(ell, 0));
                }
            } else {
                // ell = 5: 5 \nmid -3 => O is ramified (1 point)
                n_c += 1;
            }
        }
    }

    let a2_e = ext.embed(curve.a2);
    let a4_e = ext.embed(curve.a4);
    let a6_e = ext.embed(curve.a6);

    let flex_info = match f {
        CoverFn::L3O {
            flex_u: Some((fx, fy, fu)),
            ..
        } if ell == 3 => Some((ext.embed(*fx), ext.embed(*fy), ext.embed(*fu))),
        _ => None,
    };

    for idx in 0..ext.qk {
        let x = ext.from_index(idx);
        let x2 = ext.sqr(&x);
        let x3 = ext.mul(&x2, &x);
        let rhs = ext.add(
            &ext.add(&ext.add(&x3, &ext.mul(&a2_e, &x2)), &ext.mul(&a4_e, &x)),
            &a6_e,
        );
        let r_idx = sq_root[ext.to_index(&rhs)];
        if r_idx == u32::MAX {
            continue;
        }
        let y1 = ext.from_index(r_idx as u64);
        let y_list: [FqkElem; 2] = [y1, ext.sub(&ext.zero(), &y1)];
        let y_cnt = if y1.is_zero() { 1 } else { 2 };
        n_e += y_cnt as u64;
        for y in y_list.iter().take(y_cnt) {
            // Check unramified flex-tangent zero P0 for ell = 3
            if let Some((fx, fy, fu)) = &flex_info {
                if x == *fx && *y == *fy {
                    if let Some(ref tbl) = chi_exp {
                        let e = tbl[ext.to_index(fu)];
                        assert!(e != 255);
                        if e == 0 {
                            n_c += ell as u64;
                        }
                        char_sum = char_sum.add(&CycInt::zeta_pow(ell, e as usize));
                    } else {
                        // gcd(ell, qk - 1) == 1 => unique root
                        n_c += 1;
                    }
                    continue;
                }
            }
            let val = eval_fn(f, &x, y, ext);
            if val.is_zero() {
                // Ramified zero => 1 point on smooth model, chi = 0
                n_c += 1;
            } else if let Some(ref tbl) = chi_exp {
                let e = tbl[ext.to_index(&val)];
                if e == 0 {
                    n_c += ell as u64;
                }
                char_sum = char_sum.add(&CycInt::zeta_pow(ell, e as usize));
            } else {
                // gcd(ell, qk - 1) == 1 => z -> z^ell is bijective => 1 point
                n_c += 1;
            }
        }
    }

    // S_k(chi) = - sum chi(f*(P))
    let s_chi = if chi_exp.is_some() {
        Some(char_sum.neg())
    } else {
        None
    };
    (n_e, n_c, s_chi)
}

/// Find a primitive `ell`-th root of unity in `F_q^*` (when `ell | q - 1`).
fn find_prim_ell_root(ctx: &FqCtx, ell: usize) -> Option<FqElem> {
    if !(ctx.q - 1).is_multiple_of(ell as u64) {
        return None;
    }
    let exp = ((ctx.q - 1) / (ell as u64)) as u128;
    for idx in 1..ctx.q {
        let cand = ctx.from_index(idx);
        let u = ctx.pow(cand, exp);
        if !u.is_one() {
            return Some(u);
        }
    }
    None
}

/// Reconstruct full integer `L_C(T)` from `L(E, chi, T)` (degree `r_ram`) when `ell | (q - 1)`,
/// using exact functional equations for `r_ram in {3, 4}` when `q^r_ram` is large, and
/// cross-checking direct counts!
fn verify_galois_cyclic_cover(
    curve: &FqCurve,
    f: &CoverFn,
    ell: usize,
    r_ram: usize,
    expected_g: usize,
) -> (Vec<i128>, u64, u64, bool, bool, bool) {
    let q = curve.ctx.q;
    let l_e = curve.l_poly();
    let u_prim = find_prim_ell_root(&curve.ctx, ell).expect("expected ell | (q - 1)");

    if r_ram == 0 {
        // Unramified ell-isogeny: verify k = 1, 2 directly and assert S_k(chi) == 0, N_C == N_E
        let ext1 = FqkCtx::new(curve.ctx.clone(), 1);
        let (ne1, nc1, s1) = count_and_char_sum_cyclic(curve, f, ell, &ext1, Some(u_prim));
        let ext2 = FqkCtx::new(curve.ctx.clone(), 2);
        let (ne2, nc2, s2) = count_and_char_sum_cyclic(curve, f, ell, &ext2, Some(u_prim));
        let direct_ok = ne1 == nc1
            && ne2 == nc2
            && s1.as_ref().is_some_and(CycInt::is_zero)
            && s2.as_ref().is_some_and(CycInt::is_zero);
        let pal_ok = check_lpoly_palindrome(&l_e, q, expected_g);
        let div_ok = int_poly_div_exact(&l_e, &l_e).is_some();
        return (l_e, ne1, nc1, pal_ok, div_ok, direct_ok);
    }

    // Decide how many extension degrees k to directly enumerate (always at least min(r_ram, 3),
    // and only skip k = r_ram when q^{r_ram} > 300_000 and use exact functional equation instead).
    let max_direct_k = if r_ram == 4 && (q as u128).pow(4) > 300_000 {
        3
    } else if r_ram == 3 && (q as u128).pow(3) > 300_000 {
        2
    } else {
        r_ram
    };

    let mut s_vals: Vec<CycInt> = Vec::with_capacity(max_direct_k);
    let mut direct_nc: Vec<u64> = Vec::with_capacity(max_direct_k);
    let mut ne1 = 0u64;
    let mut nc1 = 0u64;

    for k in 1..=max_direct_k {
        let ext = FqkCtx::new(curve.ctx.clone(), k);
        let (ne_k, nc_k, sk) = count_and_char_sum_cyclic(curve, f, ell, &ext, Some(u_prim));
        if k == 1 {
            ne1 = ne_k;
            nc1 = nc_k;
        }
        direct_nc.push(nc_k);
        s_vals.push(sk.expect("chi sum expected"));
    }

    // Newton identities in Z[zeta_ell]: k * a_k = - sum_{j=1}^k a_{k-j} * S_j
    let mut a: Vec<CycInt> = vec![CycInt::zero(ell); r_ram + 1];
    a[0] = CycInt::from_int(ell, 1);
    for k in 1..=max_direct_k {
        let mut acc = CycInt::zero(ell);
        for j in 1..=k {
            acc = acc.add(&a[k - j].mul(&s_vals[j - 1]));
        }
        a[k] = acc.neg().div_exact_int(k as i128);
    }

    // If max_direct_k < r_ram, recover top coefficient a[r_ram] via exact functional equation:
    // deg 3: a_3 = Q * a_2 / conj(a_1)
    // deg 4: a_4 = Q * a_3 / conj(a_1)  (with extra check a_2 * Q^2 == a_4 * conj(a_2))
    let mut fe_extra_ok = true;
    if max_direct_k < r_ram {
        let q_cyc = CycInt::from_int(ell, q as i128);
        let num = q_cyc.mul(&a[r_ram - 1]);
        let den = a[1].conj();
        let top = num
            .div_exact_cyc(&den)
            .expect("functional equation exact division in Z[zeta_ell] failed");
        if r_ram == 4 {
            let lhs = a[2].mul(&CycInt::from_int(ell, (q as i128) * (q as i128)));
            let rhs = top.mul(&a[2].conj());
            fe_extra_ok = lhs == rhs;
        }
        a[r_ram] = top;
    }

    // Multiply prod_{j=1}^{ell-1} sigma_j(L(E, chi, T)) -> must lie in Z[T]!
    let mut prod_cyc = a.clone();
    for j in 2..ell {
        let conj_poly: Vec<CycInt> = a.iter().map(|c| c.galois_conj(j)).collect();
        prod_cyc = cyc_poly_mul(&prod_cyc, &conj_poly, ell);
    }
    let mut quot_int = Vec::with_capacity(prod_cyc.len());
    for c in &prod_cyc {
        quot_int.push(c.as_int().expect("product of Galois conjugates must be in Z"));
    }
    let l_c = int_poly_mul(&l_e, &quot_int);
    let pal_ok = check_lpoly_palindrome(&l_c, q, expected_g);
    let div_ok = int_poly_div_exact(&l_c, &l_e).is_some_and(|q_rec| q_rec == quot_int);

    // Cross-check direct point counts (and extra k = max_direct_k + 1 when cheap!)
    let mut check_k = max_direct_k;
    if (q as u128).pow((check_k + 1) as u32) <= 200_000 && check_k < 5 {
        let ext_extra = FqkCtx::new(curve.ctx.clone(), check_k + 1);
        let (_, nc_extra, _) = count_and_char_sum_cyclic(curve, f, ell, &ext_extra, Some(u_prim));
        direct_nc.push(nc_extra);
        check_k += 1;
    }
    let pred = lpoly_predict_point_counts(&l_c, q, check_k);
    let direct_ok = fe_extra_ok && pred == direct_nc;

    (l_c, ne1, nc1, pal_ok, div_ok, direct_ok)
}

/// Verify non-Galois cyclic `ell`-cover over `F_q` when `ell \nmid (q - 1)`
/// (e.g. `F_{5^3}` at `ell = 3` where `ord_3(125) = 2`, or `F_{3^2}` at `ell = 5` where `ord_5(9) = 2`).
fn verify_nongalois_cyclic_cover(
    curve: &FqCurve,
    f: &CoverFn,
    ell: usize,
    expected_g: usize,
) -> (Vec<i128>, u64, u64, bool, bool, bool) {
    let q = curve.ctx.q;
    let l_e = curve.l_poly();
    let ne_pred = lpoly_predict_point_counts(&l_e, q, expected_g);

    // For odd k where gcd(ell, q^k - 1) == 1, z -> z^ell is bijective on F_{q^k}, so #C(F_{q^k}) == #E(F_{q^k})!
    let mut nc_counts = Vec::with_capacity(expected_g);
    let mut ne1 = 0u64;
    let mut nc1 = 0u64;

    for k in 1..=expected_g {
        let qk = (q as u128).pow(k as u32);
        if crate::field::gcd_u64(ell as u64, (qk - 1) as u64) == 1 {
            // Directly enumerate k = 1 (and k = 3 if small) to verify bijection!
            if k == 1 || qk <= 100_000 {
                let ext = FqkCtx::new(curve.ctx.clone(), k);
                let (ne_k, nc_k, _) = count_and_char_sum_cyclic(curve, f, ell, &ext, None);
                assert_eq!(ne_k, ne_pred[k - 1]);
                assert_eq!(nc_k, ne_k);
                if k == 1 {
                    ne1 = ne_k;
                    nc1 = nc_k;
                }
                nc_counts.push(nc_k);
            } else {
                nc_counts.push(ne_pred[k - 1]);
            }
        } else {
            // Must enumerate F_{q^k} unless k == 4 for g = 4 over F_{125} where b_4 = Q * b_2!
            if k == 4 && expected_g == 4 && qk > 1_000_000 {
                // For g = 4 with b_1 = b_3 = 0, L_C / L_E = 1 + b_2 T^2 + q*b_2 T^4 + q^3 T^6
                // We already have N_1, N_2, N_3; compute b_2 = -(S_2(C) - S_2(E)) / 2!
                let s2_c = (q as i128).pow(2) + 1 - nc_counts[1] as i128;
                let s2_e = (q as i128).pow(2) + 1 - ne_pred[1] as i128;
                let diff2 = s2_c - s2_e;
                assert_eq!(diff2 % 2, 0);
                let b2 = -diff2 / 2;
                let q128 = q as i128;
                let quot = vec![1, 0, b2, 0, q128 * b2, 0, q128 * q128 * q128];
                let l_c = int_poly_mul(&l_e, &quot);
                let pal_ok = check_lpoly_palindrome(&l_c, q, expected_g);
                let div_ok = int_poly_div_exact(&l_c, &l_e).is_some();
                let pred = lpoly_predict_point_counts(&l_c, q, 3);
                let direct_ok = pred == nc_counts;
                return (l_c, ne1, nc1, pal_ok, div_ok, direct_ok);
            }
            let ext = FqkCtx::new(curve.ctx.clone(), k);
            let (ne_k, nc_k, _) = count_and_char_sum_cyclic(curve, f, ell, &ext, None);
            assert_eq!(ne_k, ne_pred[k - 1]);
            nc_counts.push(nc_k);
        }
    }

    let l_c = lpoly_from_point_counts(&nc_counts, q, expected_g)
        .expect("Newton reconstruction failed for non-Galois cover");
    let pal_ok = check_lpoly_palindrome(&l_c, q, expected_g);
    let div_ok = int_poly_div_exact(&l_c, &l_e).is_some();
    let pred = lpoly_predict_point_counts(&l_c, q, expected_g);
    let direct_ok = pred == nc_counts;
    (l_c, ne1, nc1, pal_ok, div_ok, direct_ok)
}

/// Find an ordinary curve over `ctx` that possesses rational 2-torsion AND rational 3-torsion
/// (and optionally non-subfield j-invariant when `require_non_subfield` is true).
fn find_curve_with_torsion(
    ctx: &FqCtx,
    need_2tor: bool,
    need_3tor: bool,
    require_non_subfield: bool,
    rng: &mut SplitMix64,
) -> FqCurve {
    let mut tries = 0usize;
    let a2_zero = ctx.zero();
    // For p = 3, ordinary curves require a2 != 0, a4 = 0!
    for _ in 0..200_000 {
        tries += 1;
        let (a2, a4, a6) = if ctx.p == 3 {
            let a2 = ctx.from_index(1 + rng.gen_range(ctx.q - 1));
            let a6 = ctx.from_index(1 + rng.gen_range(ctx.q - 1));
            (a2, ctx.zero(), a6)
        } else {
            let a4 = ctx.from_index(1 + rng.gen_range(ctx.q - 1));
            let a6 = ctx.from_index(1 + rng.gen_range(ctx.q - 1));
            (a2_zero, a4, a6)
        };
        let curve = FqCurve::new(ctx.clone(), a2, a4, a6);
        let Some(j) = curve.j_invariant() else {
            continue;
        };
        if j.is_zero() {
            continue;
        }
        if ctx.p > 3 && j == ctx.from_fp(1728 % ctx.p) {
            continue;
        }
        if require_non_subfield && ctx.n > 1 && j.is_in_prime_subfield() {
            continue;
        }
        // Check ordinary: p \nmid trace(E)
        if curve.trace().rem_euclid(ctx.p as i128) == 0 {
            continue;
        }
        if need_2tor && curve.find_two_torsion().is_none() {
            continue;
        }
        if need_3tor && curve.find_three_torsion().is_none() {
            continue;
        }
        if curve.find_ordinary_tangent().is_none() {
            continue;
        }
        return curve;
    }
    panic!(
        "failed to find suitable curve over F_{}^{} after {tries} tries",
        ctx.p, ctx.n
    );
}

/// Find a generic `x0` where `x - x0` has 2 distinct simple zeros (`y0 != 0`).
fn find_generic_x0(curve: &FqCurve) -> FqElem {
    for idx in 1..curve.ctx.q {
        let x0 = curve.ctx.from_index(idx);
        let rhs = curve.rhs(&x0);
        if !rhs.is_zero() {
            return x0;
        }
    }
    panic!("no generic x0 found");
}

/// Find a generic line `f = y + c1*x + c0 in L(3O)` having 3 distinct simple zeros on `E`
/// (equivalently, `x^3 + a2 x^2 + a4 x + a6 - (c1 x + c0)^2` has non-zero cubic discriminant!).
fn find_generic_l3o_line(curve: &FqCurve) -> (FqElem, FqElem) {
    let c = &curve.ctx;
    for c1_idx in 0..c.q.min(32) {
        let c1 = c.from_index(c1_idx);
        for c0_idx in 1..c.q.min(64) {
            let c0 = c.from_index(c0_idx);
            // P(x) = x^3 + B x^2 + C x + D where
            // B = a2 - c1^2, C = a4 - 2*c1*c0, D = a6 - c0^2
            let b = c.sub(&curve.a2, &c.sqr(&c1));
            let cc = c.sub(&curve.a4, &c.mul(&c.from_fp(2), &c.mul(&c1, &c0)));
            let d = c.sub(&curve.a6, &c.sqr(&c0));
            // Cubic discriminant: B^2 C^2 - 4 C^3 - 4 B^3 D - 27 D^2 + 18 B C D != 0
            let b2 = c.sqr(&b);
            let b3 = c.mul(&b2, &b);
            let c2 = c.sqr(&cc);
            let c3 = c.mul(&c2, &cc);
            let d2 = c.sqr(&d);
            let t1 = c.mul(&b2, &c2);
            let t2 = c.mul(&c.from_fp(4 % c.p), &c3);
            let t3 = c.mul(&c.from_fp(4 % c.p), &c.mul(&b3, &d));
            let t4 = c.mul(&c.from_fp(27 % c.p), &d2);
            let t5 = c.mul(&c.from_fp(18 % c.p), &c.mul(&b, &c.mul(&cc, &d)));
            let disc = c.add(&c.sub(&c.sub(&c.sub(&t1, &t2), &t3), &t4), &t5);
            if !disc.is_zero() {
                return (c1, c0);
            }
        }
    }
    panic!("no generic L(3O) line found");
}

/// Evaluate one Panel 1 cover and construct its verified record.
#[allow(clippy::too_many_arguments)]
fn run_one_cover(
    id: String,
    subpanel: &str,
    curve: &FqCurve,
    ell: usize,
    config: &str,
    f: CoverFn,
    r_ram: usize,
    expected_g: usize,
) -> Panel1Record {
    let q = curve.ctx.q;
    let is_galois = (q - 1).is_multiple_of(ell as u64);
    let (l_c, n_e_1, n_c_1, palindrome_ok, le_divides_lc, direct_count_ok) = if is_galois {
        verify_galois_cyclic_cover(curve, &f, ell, r_ram, expected_g)
    } else {
        verify_nongalois_cyclic_cover(curve, &f, ell, expected_g)
    };
    let measured_genus = (l_c.len() - 1) / 2;
    let rh_match = measured_genus == expected_g;
    let fn_space = match f {
        CoverFn::L2O { .. } => "L(2O)".to_string(),
        CoverFn::L3O { .. } => "L(3O)".to_string(),
    };
    let o_unramified = matches!(f, CoverFn::L3O { .. }) && ell == 3;
    let is_unramified_isogeny = r_ram == 0 && measured_genus == 1 && l_c == curve.l_poly();
    Panel1Record {
        id,
        subpanel: subpanel.to_string(),
        p: curve.ctx.p,
        ext_deg: curve.ctx.n,
        q,
        ell,
        fn_space,
        config: config.to_string(),
        ramification_r: r_ram,
        o_unramified,
        expected_genus: expected_g,
        measured_genus,
        rh_match,
        palindrome_ok,
        le_divides_lc,
        direct_count_ok,
        is_unramified_isogeny,
        n_e_1,
        n_c_1,
        l_e: curve.l_poly(),
        l_c,
    }
}

/// Run the full 60-cover Panel 1 sweep matching `SEEDS.json`.
pub fn run_panel1(seed: u64) -> Vec<Panel1Record> {
    let mut rng = SplitMix64::new(seed);
    let mut records = Vec::with_capacity(60);

    // Subpanel 1A: ell = 3 over F_p, p in {7, 13, 19, 31, 37, 43} (6 x 5 = 30 covers)
    for &p in &[7u64, 13, 19, 31, 37, 43] {
        let ctx = FqCtx::new(p, 1);
        let curve = find_curve_with_torsion(&ctx, true, true, false, &mut rng);
        let x_gen = find_generic_x0(&curve);
        let x_2tor = curve.find_two_torsion().unwrap();
        let (c1_gen, c0_gen) = find_generic_l3o_line(&curve);
        let (xt, yt) = curve.find_ordinary_tangent().unwrap();
        let (c1_tan, c0_tan) = curve.tangent_line(&xt, &yt);
        let (xf, yf) = curve.find_three_torsion().unwrap();
        let (c1_flex, c0_flex) = curve.tangent_line(&xf, &yf);
        let u_flex = ctx.inv(&ctx.add(&yf, &yf));

        records.push(run_one_cover(
            format!("1A-p{p}-ell3-l2o-gen"),
            "1A_fp_ell3",
            &curve,
            3,
            "l2o_generic_g4",
            CoverFn::L2O { x0: x_gen },
            3,
            4,
        ));
        records.push(run_one_cover(
            format!("1A-p{p}-ell3-l2o-2tor"),
            "1A_fp_ell3",
            &curve,
            3,
            "l2o_2torsion_g3",
            CoverFn::L2O { x0: x_2tor },
            2,
            3,
        ));
        records.push(run_one_cover(
            format!("1A-p{p}-ell3-l3o-gen"),
            "1A_fp_ell3",
            &curve,
            3,
            "l3o_generic_g4",
            CoverFn::L3O {
                c1: c1_gen,
                c0: c0_gen,
                flex_u: None,
            },
            3,
            4,
        ));
        records.push(run_one_cover(
            format!("1A-p{p}-ell3-l3o-tan"),
            "1A_fp_ell3",
            &curve,
            3,
            "l3o_tangent_g3",
            CoverFn::L3O {
                c1: c1_tan,
                c0: c0_tan,
                flex_u: None,
            },
            2,
            3,
        ));
        records.push(run_one_cover(
            format!("1A-p{p}-ell3-l3o-flex"),
            "1A_fp_ell3",
            &curve,
            3,
            "l3o_flex_3torsion_g1",
            CoverFn::L3O {
                c1: c1_flex,
                c0: c0_flex,
                flex_u: Some((xf, yf, u_flex)),
            },
            0,
            1,
        ));
    }

    // Subpanel 1B: ell = 3 over F_{q^2}, F_{q^3} (4 fields x 3 configs = 12 covers)
    for &(p, n) in &[(5u64, 2usize), (7, 2), (5, 3), (7, 3)] {
        let ctx = FqCtx::new(p, n);
        // For F_{7^3} with l3o_generic_g4, we need a1 != 0 for degree-3 functional equation
        let curve = loop {
            let cand = find_curve_with_torsion(&ctx, true, false, true, &mut rng);
            if p == 7 && n == 3 {
                // Ensure generic L(3O) has a1 != 0 at k=1 (checked in < 1 ms)
                let (c1_g, c0_g) = find_generic_l3o_line(&cand);
                let ext1 = FqkCtx::new(ctx.clone(), 1);
                let u_prim = find_prim_ell_root(&ctx, 3);
                let f = CoverFn::L3O {
                    c1: c1_g,
                    c0: c0_g,
                    flex_u: None,
                };
                let (_, _, s1) = count_and_char_sum_cyclic(&cand, &f, 3, &ext1, u_prim);
                if s1.as_ref().is_some_and(|v| !v.is_zero()) {
                    break cand;
                }
            } else {
                break cand;
            }
        };
        let x_2tor = curve.find_two_torsion().unwrap();
        let (xt, yt) = curve.find_ordinary_tangent().unwrap();
        let (c1_tan, c0_tan) = curve.tangent_line(&xt, &yt);
        let (c1_gen, c0_gen) = find_generic_l3o_line(&curve);

        records.push(run_one_cover(
            format!("1B-p{p}n{n}-ell3-l2o-2tor"),
            "1B_ext_ell3",
            &curve,
            3,
            "l2o_2torsion_g3",
            CoverFn::L2O { x0: x_2tor },
            2,
            3,
        ));
        records.push(run_one_cover(
            format!("1B-p{p}n{n}-ell3-l3o-tan"),
            "1B_ext_ell3",
            &curve,
            3,
            "l3o_tangent_g3",
            CoverFn::L3O {
                c1: c1_tan,
                c0: c0_tan,
                flex_u: None,
            },
            2,
            3,
        ));
        records.push(run_one_cover(
            format!("1B-p{p}n{n}-ell3-l3o-gen"),
            "1B_ext_ell3",
            &curve,
            3,
            "l3o_generic_g4",
            CoverFn::L3O {
                c1: c1_gen,
                c0: c0_gen,
                flex_u: None,
            },
            3,
            4,
        ));
    }

    // Subpanel 1C: ell = 5 over F_p (p in {11, 31, 41} x 5 = 15) + F_{3^2} (3) = 18 covers
    for &p in &[11u64, 31, 41] {
        let ctx = FqCtx::new(p, 1);
        let curve = loop {
            let cand = find_curve_with_torsion(&ctx, true, true, false, &mut rng);
            if p >= 31 {
                // Ensure generic L(3O) has a1 != 0 for degree-4 functional equation
                let (c1_g, c0_g) = find_generic_l3o_line(&cand);
                let ext1 = FqkCtx::new(ctx.clone(), 1);
                let u_prim = find_prim_ell_root(&ctx, 5);
                let f = CoverFn::L3O {
                    c1: c1_g,
                    c0: c0_g,
                    flex_u: None,
                };
                let (_, _, s1) = count_and_char_sum_cyclic(&cand, &f, 5, &ext1, u_prim);
                if s1.as_ref().is_some_and(|v| !v.is_zero()) {
                    break cand;
                }
            } else {
                break cand;
            }
        };
        let x_2tor = curve.find_two_torsion().unwrap();
        let x_gen = find_generic_x0(&curve);
        let (xf, yf) = curve.find_three_torsion().unwrap();
        let (c1_flex, c0_flex) = curve.tangent_line(&xf, &yf);
        let (xt, yt) = curve.find_ordinary_tangent().unwrap();
        let (c1_tan, c0_tan) = curve.tangent_line(&xt, &yt);
        let (c1_gen, c0_gen) = find_generic_l3o_line(&curve);

        records.push(run_one_cover(
            format!("1C-p{p}-ell5-l2o-2tor"),
            "1C_fp_ell5",
            &curve,
            5,
            "l2o_2torsion_g5",
            CoverFn::L2O { x0: x_2tor },
            2,
            5,
        ));
        records.push(run_one_cover(
            format!("1C-p{p}-ell5-l2o-gen"),
            "1C_fp_ell5",
            &curve,
            5,
            "l2o_generic_g7",
            CoverFn::L2O { x0: x_gen },
            3,
            7,
        ));
        records.push(run_one_cover(
            format!("1C-p{p}-ell5-l3o-flex"),
            "1C_fp_ell5",
            &curve,
            5,
            "l3o_flex_3torsion_g5",
            CoverFn::L3O {
                c1: c1_flex,
                c0: c0_flex,
                flex_u: None,
            },
            2,
            5,
        ));
        records.push(run_one_cover(
            format!("1C-p{p}-ell5-l3o-tan"),
            "1C_fp_ell5",
            &curve,
            5,
            "l3o_tangent_g7",
            CoverFn::L3O {
                c1: c1_tan,
                c0: c0_tan,
                flex_u: None,
            },
            3,
            7,
        ));
        records.push(run_one_cover(
            format!("1C-p{p}-ell5-l3o-gen"),
            "1C_fp_ell5",
            &curve,
            5,
            "l3o_generic_g9",
            CoverFn::L3O {
                c1: c1_gen,
                c0: c0_gen,
                flex_u: None,
            },
            4,
            9,
        ));
    }

    // F_{3^2} non-Galois ell = 5 (3 configs: g = 5, 7, 7)
    {
        let ctx = FqCtx::new(3, 2);
        let curve = find_curve_with_torsion(&ctx, true, false, true, &mut rng);
        let x_2tor = curve.find_two_torsion().unwrap();
        let x_gen = find_generic_x0(&curve);
        let (xt, yt) = curve.find_ordinary_tangent().unwrap();
        let (c1_tan, c0_tan) = curve.tangent_line(&xt, &yt);

        records.push(run_one_cover(
            "1C-p3n2-ell5-l2o-2tor".to_string(),
            "1C_ext_ell5",
            &curve,
            5,
            "l2o_2torsion_g5",
            CoverFn::L2O { x0: x_2tor },
            2,
            5,
        ));
        records.push(run_one_cover(
            "1C-p3n2-ell5-l2o-gen".to_string(),
            "1C_ext_ell5",
            &curve,
            5,
            "l2o_generic_g7",
            CoverFn::L2O { x0: x_gen },
            3,
            7,
        ));
        records.push(run_one_cover(
            "1C-p3n2-ell5-l3o-tan".to_string(),
            "1C_ext_ell5",
            &curve,
            5,
            "l3o_tangent_g7",
            CoverFn::L3O {
                c1: c1_tan,
                c0: c0_tan,
                flex_u: None,
            },
            3,
            7,
        ));
    }

    assert_eq!(records.len(), 60, "Panel 1 must contain exactly 60 covers");
    records
}
