#![forbid(unsafe_code)]

//! Panel 2: Wild Odd-Characteristic Artin-Schreier Covers `z^p - z = f(x, y)`
//! (`p in {3, 5, 7}`, `F_{p^n}`, `n in {1, 2, 3, 4}`) and Weil-Descent Galois-Closed
//! `(Z/pZ)^{m_AS}` Artin-Schreier Covers `C_W / F_p` (`48` explicit wild covers).

use crate::ec::FqCurve;
use crate::field::{
    big_poly_div_exact_small_lead, big_poly_mul, check_lpoly_palindrome,
    check_lpoly_palindrome_big, cyc_poly_mul, int_poly_div_exact, int_poly_mul, lpoly_p_rank,
    lpoly_p_rank_big, lpoly_predict_point_counts, lpoly_predict_point_counts_big, BigInt, CycInt,
    FqCtx, FqElem, FqkCtx, FqkElem, SplitMix64,
};

#[derive(Clone, Debug)]
pub struct Panel2Record {
    pub id: String,
    pub subpanel: String,
    pub p: u64,
    pub ext_deg: usize,
    pub q: u64,
    pub m_as: usize,
    pub is_ordinary: bool,
    pub family: String,
    pub reduced_jump_m: usize,
    pub expected_genus: usize,
    pub measured_genus: usize,
    pub expected_prank: usize,
    pub measured_prank: usize,
    pub hasse_arf_match: bool,
    pub deuring_shafarevich_match: bool,
    pub palindrome_ok: bool,
    pub le_divides_lc: bool,
    pub direct_count_ok: bool,
    pub n_e_1: u64,
    pub n_c_1: u64,
    pub l_e_deg: usize,
    pub l_c_deg: usize,
}

/// Evaluate `f(x, y) = c_y * y + c_x * x` in `F_{q^k}` and compute direct `#C_AS(F_{q^k})`
/// and additive character sum `S_k(psi_1) = - sum_{P in E(F_{q^k})} zeta_p^{Tr(f(P))}`.
fn count_and_add_char_sum_as(
    curve: &FqCurve,
    c_y: &FqElem,
    c_x: &FqElem,
    unramified_o: bool,
    ext: &FqkCtx,
) -> (u64, u64, CycInt) {
    let p = curve.ctx.p as usize;
    let qk = ext.qk as usize;
    let mut sq_root: Vec<u32> = vec![u32::MAX; qk];
    for idx in 0..ext.qk {
        let y = ext.from_index(idx);
        let y2 = ext.sqr(&y);
        sq_root[ext.to_index(&y2)] = idx as u32;
    }

    // Precompute Tr_{F_{q^k} / F_p}(v) for all v in F_{q^k} using linearity!
    // Every element is sum_{j=0}^{k-1} sum_{i=0}^{n-1} coeff_{j,i} * basis_{j,i}
    let n = curve.ctx.n;
    let k = ext.k;
    let mut basis_tr = vec![vec![0u64; n]; k];
    for (j, row) in basis_tr.iter_mut().enumerate().take(k) {
        for (i, cell) in row.iter_mut().enumerate().take(n) {
            let mut b = ext.zero();
            b.c[j].c[i] = 1;
            *cell = ext.trace_to_fp(&b);
        }
    }
    let trace_fast = |v: &FqkElem| -> usize {
        let mut s = 0u64;
        for (j, row) in basis_tr.iter().enumerate() {
            for (i, &tji) in row.iter().enumerate() {
                if v.c[j].c[i] != 0 && tji != 0 {
                    s += v.c[j].c[i] * tji;
                }
            }
        }
        (s % (p as u64)) as usize
    };

    let mut n_e = 1u64; // O
    let mut n_c = if unramified_o { p as u64 } else { 1u64 };
    let mut char_sum = if unramified_o {
        CycInt::zeta_pow(p, 0)
    } else {
        CycInt::zero(p)
    };

    let a2_e = ext.embed(curve.a2);
    let a4_e = ext.embed(curve.a4);
    let a6_e = ext.embed(curve.a6);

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
        let cx_x = ext.mul_scalar(c_x, &x);
        let tr_x = trace_fast(&cx_x);
        if y1.is_zero() {
            n_e += 1;
            if tr_x == 0 {
                n_c += p as u64;
            }
            char_sum = char_sum.add(&CycInt::zeta_pow(p, tr_x));
        } else {
            n_e += 2;
            let tr_y = if c_y.is_zero() {
                0
            } else {
                trace_fast(&ext.mul_scalar(c_y, &y1))
            };
            let tr1 = (tr_x + tr_y) % p;
            let tr2 = (tr_x + p - tr_y) % p;
            if tr1 == 0 {
                n_c += p as u64;
            }
            if tr2 == 0 {
                n_c += p as u64;
            }
            char_sum = char_sum.add(&CycInt::zeta_pow(p, tr1));
            char_sum = char_sum.add(&CycInt::zeta_pow(p, tr2));
        }
    }
    (n_e, n_c, char_sum.neg())
}

/// Compute `L(E, psi_1, T) in Z[zeta_p][T]` of degree `d_char = if m_jump == 0 { 0 } else { m_jump + 1 }`
/// and return `(prod_{a=1}^{p-1} L(E, psi_a, T) in Z[T], direct_nc_1, ne_1, direct_ok)`.
fn compute_single_as_factor(
    curve: &FqCurve,
    c_y: &FqElem,
    c_x: &FqElem,
    m_jump: usize,
) -> (Vec<i128>, u64, u64, bool) {
    let p = curve.ctx.p as usize;
    let q = curve.ctx.q;
    let l_e = curve.l_poly();
    let unramified_o = m_jump == 0;

    if m_jump == 0 {
        let ext1 = FqkCtx::new(curve.ctx.clone(), 1);
        let (ne1, nc1, s1) = count_and_add_char_sum_as(curve, c_y, c_x, true, &ext1);
        let ext2 = FqkCtx::new(curve.ctx.clone(), 2);
        let (ne2, nc2, s2) = count_and_add_char_sum_as(curve, c_y, c_x, true, &ext2);
        let ok = ne1 == nc1 && ne2 == nc2 && s1.is_zero() && s2.is_zero();
        return (vec![1], ne1, nc1, ok);
    }

    let deg_char = m_jump + 1;
    // Direct enumeration up to deg_char unless q^{deg_char} > 600_000 (then use degree-4 FE)
    let max_direct_k = if deg_char == 4 && (q as u128).pow(4) > 600_000 {
        3
    } else {
        deg_char
    };

    let mut s_vals = Vec::with_capacity(max_direct_k);
    let mut direct_nc = Vec::with_capacity(max_direct_k);
    let mut ne1 = 0u64;
    let mut nc1 = 0u64;

    for k in 1..=max_direct_k {
        let ext = FqkCtx::new(curve.ctx.clone(), k);
        let (ne_k, nc_k, sk) = count_and_add_char_sum_as(curve, c_y, c_x, unramified_o, &ext);
        if k == 1 {
            ne1 = ne_k;
            nc1 = nc_k;
        }
        direct_nc.push(nc_k);
        s_vals.push(sk);
    }

    // Newton identities in Z[zeta_p]
    let mut a = vec![CycInt::zero(p); deg_char + 1];
    a[0] = CycInt::from_int(p, 1);
    for k in 1..=max_direct_k {
        let mut acc = CycInt::zero(p);
        for j in 1..=k {
            acc = acc.add(&a[k - j].mul(&s_vals[j - 1]));
        }
        a[k] = acc.neg().div_exact_int(k as i128);
    }

    let mut fe_ok = true;
    if max_direct_k < deg_char {
        // deg_char == 4: a_4 = Q * a_3 / conj(a_1), extra check: a_2 * Q^2 == a_4 * conj(a_2)
        let num = CycInt::from_int(p, q as i128).mul(&a[3]);
        let den = a[1].conj();
        let top = num
            .div_exact_cyc(&den)
            .expect("Artin-Schreier degree-4 functional equation division failed");
        let lhs = a[2].mul(&CycInt::from_int(p, (q as i128) * (q as i128)));
        let rhs = top.mul(&a[2].conj());
        fe_ok = lhs == rhs;
        a[4] = top;
    }

    // Multiply Galois conjugates a = 1..p-1
    let mut prod_cyc = a.clone();
    for g in 2..p {
        let conj_poly: Vec<CycInt> = a.iter().map(|c| c.galois_conj(g)).collect();
        prod_cyc = cyc_poly_mul(&prod_cyc, &conj_poly, p);
    }
    let quot_int: Vec<i128> = prod_cyc
        .iter()
        .map(|c| c.as_int().expect("AS Galois product must be in Z"))
        .collect();
    let l_c = int_poly_mul(&l_e, &quot_int);

    // Verify direct counts + one extra extension degree when cheap!
    let mut check_k = max_direct_k;
    if (q as u128).pow((check_k + 1) as u32) <= 200_000 && check_k < 4 {
        let ext_extra = FqkCtx::new(curve.ctx.clone(), check_k + 1);
        let (_, nc_extra, _) = count_and_add_char_sum_as(curve, c_y, c_x, unramified_o, &ext_extra);
        direct_nc.push(nc_extra);
        check_k += 1;
    }
    let pred = lpoly_predict_point_counts(&l_c, q, check_k);
    let direct_ok = fe_ok && pred == direct_nc;
    (quot_int, ne1, nc1, direct_ok)
}

/// Evaluate a single Artin-Schreier cover record.
#[allow(clippy::too_many_arguments)]
fn eval_single_as_cover(
    id: String,
    subpanel: &str,
    curve: &FqCurve,
    c_y: FqElem,
    c_x: FqElem,
    m_jump: usize,
    is_ordinary: bool,
    family: &str,
) -> Panel2Record {
    let p = curve.ctx.p;
    let q = curve.ctx.q;
    let l_e = curve.l_poly();
    let expected_genus = if m_jump == 0 {
        1
    } else {
        1 + ((p as usize - 1) * (m_jump + 1)) / 2
    };
    let expected_prank = if !is_ordinary {
        0
    } else if m_jump == 0 {
        1
    } else {
        p as usize
    };

    let (quot, n_e_1, n_c_1, direct_count_ok) =
        compute_single_as_factor(curve, &c_y, &c_x, m_jump);
    let l_c = int_poly_mul(&l_e, &quot);
    let measured_genus = (l_c.len() - 1) / 2;
    let measured_prank = lpoly_p_rank(&l_c, p);
    let hasse_arf_match = measured_genus == expected_genus;
    let deuring_shafarevich_match = measured_prank == expected_prank;
    let palindrome_ok = check_lpoly_palindrome(&l_c, q, expected_genus);
    let le_divides_lc = int_poly_div_exact(&l_c, &l_e).is_some_and(|q_rec| q_rec == quot);

    Panel2Record {
        id,
        subpanel: subpanel.to_string(),
        p,
        ext_deg: curve.ctx.n,
        q,
        m_as: 1,
        is_ordinary,
        family: family.to_string(),
        reduced_jump_m: m_jump,
        expected_genus,
        measured_genus,
        expected_prank,
        measured_prank,
        hasse_arf_match,
        deuring_shafarevich_match,
        palindrome_ok,
        le_divides_lc,
        direct_count_ok,
        n_e_1,
        n_c_1,
        l_e_deg: l_e.len() - 1,
        l_c_deg: l_c.len() - 1,
    }
}

/// Direct point count `#C_W(F_{q^k})` for an elementary abelian `(Z/pZ)^{m_as}` Artin-Schreier
/// fiber product `z_i^p - z_i = coeffs[i] * (use_y ? y : x)` (`i = 0..m_as`).
fn direct_count_weil_as(
    curve: &FqCurve,
    coeffs: &[FqElem],
    use_y: bool,
    has_etale_line: bool,
    ext: &FqkCtx,
) -> (u64, u64) {
    let p = curve.ctx.p;
    let m_as = coeffs.len();
    let deg_fiber = p.pow(m_as as u32);
    let qk = ext.qk as usize;
    let mut sq_root: Vec<u32> = vec![u32::MAX; qk];
    for idx in 0..ext.qk {
        let y = ext.from_index(idx);
        let y2 = ext.sqr(&y);
        sq_root[ext.to_index(&y2)] = idx as u32;
    }

    let n = curve.ctx.n;
    let k = ext.k;
    let mut basis_tr = vec![vec![0u64; n]; k];
    for (j, row) in basis_tr.iter_mut().enumerate().take(k) {
        for (i, cell) in row.iter_mut().enumerate().take(n) {
            let mut b = ext.zero();
            b.c[j].c[i] = 1;
            *cell = ext.trace_to_fp(&b);
        }
    }
    let trace_fast = |v: &FqkElem| -> u64 {
        let mut s = 0u64;
        for (j, row) in basis_tr.iter().enumerate() {
            for (i, &tji) in row.iter().enumerate() {
                if v.c[j].c[i] != 0 && tji != 0 {
                    s += v.c[j].c[i] * tji;
                }
            }
        }
        s % p
    };

    let mut n_e = 1u64;
    // Fiber over O: if p == 3 and étale line lies in span(coeffs), inertia has index 3 => 3 points over O!
    let mut n_c = if has_etale_line { p } else { 1 };

    let a2_e = ext.embed(curve.a2);
    let a4_e = ext.embed(curve.a4);
    let a6_e = ext.embed(curve.a6);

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
        let y_list = [y1, ext.sub(&ext.zero(), &y1)];
        let y_cnt = if y1.is_zero() { 1 } else { 2 };
        n_e += y_cnt as u64;
        for y in y_list.iter().take(y_cnt) {
            let base_val = if use_y { y } else { &x };
            let mut all_zero = true;
            for c_i in coeffs {
                let prod = ext.mul_scalar(c_i, base_val);
                if trace_fast(&prod) != 0 {
                    all_zero = false;
                    break;
                }
            }
            if all_zero {
                n_c += deg_fiber;
            }
        }
    }
    (n_e, n_c)
}

/// Evaluate a Weil-descent Galois-closed `(Z/pZ)^{m_as}` Artin-Schreier cover `C_W`.
#[allow(clippy::too_many_arguments)]
fn eval_weil_galois_as(
    id: String,
    curve: &FqCurve,
    coeffs: &[FqElem],
    use_y: bool,
    etale_coeff: Option<FqElem>,
    family: &str,
) -> Panel2Record {
    let p = curve.ctx.p;
    let q = curve.ctx.q;
    let m_as = coeffs.len();
    let l_e = curve.l_poly();

    // Enumerate all projective lines (F_p^m \ {0}) / F_p^* (canonical first nonzero entry == 1).
    let mut lines: Vec<Vec<u64>> = Vec::new();
    let total_vecs = (p as usize).pow(m_as as u32);
    for code in 1..total_vecs {
        let mut v = vec![0u64; m_as];
        let mut tmp = code;
        for vi in &mut v {
            *vi = (tmp as u64) % p;
            tmp /= p as usize;
        }
        if let Some(&first) = v.iter().find(|&&x| x != 0) {
            if first == 1 {
                lines.push(v);
            }
        }
    }

    let mut l_c: Vec<BigInt> = l_e.iter().map(|&v| BigInt::from_i128(v)).collect();
    let mut u_etale = 0usize;
    for line in &lines {
        let mut c_comb = curve.ctx.zero();
        for (i, &w) in line.iter().enumerate() {
            if w != 0 {
                let term = curve.ctx.mul(&curve.ctx.from_fp(w), &coeffs[i]);
                c_comb = curve.ctx.add(&c_comb, &term);
            }
        }
        assert!(!c_comb.is_zero(), "coeffs must be F_p-linearly independent");
        let is_etale = if use_y && p == 3 {
            if let Some(ec) = etale_coeff {
                c_comb == ec || c_comb == curve.ctx.neg(&ec)
            } else {
                false
            }
        } else {
            false
        };
        if is_etale {
            u_etale += 1;
        }
        let m_jump = if is_etale {
            0
        } else if use_y && p == 3 {
            1
        } else {
            2
        };
        let (c_y, c_x) = if use_y {
            (c_comb, curve.ctx.zero())
        } else {
            (curve.ctx.zero(), c_comb)
        };
        let (quot, _, _, sub_ok) = compute_single_as_factor(curve, &c_y, &c_x, m_jump);
        assert!(sub_ok, "sub-character factor failed in Weil-descent AS cover");
        let quot_big: Vec<BigInt> = quot.iter().map(|&v| BigInt::from_i128(v)).collect();
        l_c = big_poly_mul(&l_c, &quot_big);
    }

    let p_pow = (p as usize).pow(m_as as u32);
    let expected_genus = if use_y && p == 3 {
        p_pow - 2 * u_etale
    } else {
        1 + (3 * (p_pow - 1)) / 2
    };
    let expected_prank = if u_etale > 0 { p_pow - 2 } else { p_pow };
    let measured_genus = (l_c.len() - 1) / 2;
    let measured_prank = lpoly_p_rank_big(&l_c, p);
    let palindrome_ok = check_lpoly_palindrome_big(&l_c, q, expected_genus);
    let le_divides_lc = big_poly_div_exact_small_lead(&l_c, &l_e).is_some();

    // Direct point-count cross-check on F_{q^k} for k = 1..max_k
    let max_check_k = if q <= 9 {
        3
    } else if q <= 27 {
        2
    } else {
        1
    };
    let pred = lpoly_predict_point_counts_big(&l_c, q, max_check_k);
    let mut direct_ok = true;
    let mut n_e_1 = 0u64;
    let mut n_c_1 = 0u64;
    for k in 1..=max_check_k {
        let ext = FqkCtx::new(curve.ctx.clone(), k);
        let (ne_k, nc_k) = direct_count_weil_as(curve, coeffs, use_y, u_etale > 0, &ext);
        if k == 1 {
            n_e_1 = ne_k;
            n_c_1 = nc_k;
        }
        if nc_k != pred[k - 1] {
            direct_ok = false;
        }
    }

    Panel2Record {
        id,
        subpanel: "2B_weil_galois_as".to_string(),
        p,
        ext_deg: curve.ctx.n,
        q,
        m_as,
        is_ordinary: true,
        family: family.to_string(),
        reduced_jump_m: if use_y && p == 3 { 1 } else { 2 },
        expected_genus,
        measured_genus,
        expected_prank,
        measured_prank,
        hasse_arf_match: measured_genus == expected_genus,
        deuring_shafarevich_match: measured_prank == expected_prank,
        palindrome_ok,
        le_divides_lc,
        direct_count_ok: direct_ok,
        n_e_1,
        n_c_1,
        l_e_deg: l_e.len() - 1,
        l_c_deg: l_c.len() - 1,
    }
}

/// Find ordinary char-3 curve `y^2 = x^3 + a2*x^2 + a6` where `a2` is a square in `F_{3^n}`
/// (so both étale `c = a2^{-3/2}` and reduced `m = 1` covers exist on the SAME curve!).
fn find_p3_ordinary_curve(
    ctx: &FqCtx,
    require_non_subfield: bool,
    rng: &mut SplitMix64,
    used_a6: &[FqElem],
) -> (FqCurve, FqElem) {
    for _ in 0..50_000 {
        let s = ctx.from_index(1 + rng.gen_range(ctx.q - 1));
        let a2 = ctx.sqr(&s); // guaranteed square: a2 = s^2!
        let a6 = ctx.from_index(1 + rng.gen_range(ctx.q - 1));
        if used_a6.contains(&a6) {
            continue;
        }
        let curve = FqCurve::new(ctx.clone(), a2, ctx.zero(), a6);
        let Some(j) = curve.j_invariant() else {
            continue;
        };
        if j.is_zero() {
            continue;
        }
        if require_non_subfield && ctx.n > 1 && j.is_in_prime_subfield() {
            continue;
        }
        if curve.trace().rem_euclid(3) == 0 {
            continue;
        }
        // d = s^{-1} satisfies d^2 = a2^{-1}, so c_etale = d^3 satisfies c^{1/3} = d = c * a2!
        let d = ctx.inv(&s);
        let c_etale = ctx.frob(&d); // d^3
        return (curve, c_etale);
    }
    panic!("failed to find ordinary char-3 curve over F_3^{}", ctx.n);
}

/// Find ordinary char-p (`p in {5, 7}`) Short Weierstrass curve with non-zero `a1` at `k = 1`
/// for `m = 3` (`L(3O)`) functional equation when `q` is large.
fn find_char_p_ordinary_curve(
    ctx: &FqCtx,
    require_non_subfield: bool,
    need_nonzero_s1_y: bool,
    rng: &mut SplitMix64,
) -> FqCurve {
    for _ in 0..50_000 {
        let a4 = ctx.from_index(1 + rng.gen_range(ctx.q - 1));
        let a6 = ctx.from_index(1 + rng.gen_range(ctx.q - 1));
        let curve = FqCurve::new(ctx.clone(), ctx.zero(), a4, a6);
        let Some(j) = curve.j_invariant() else {
            continue;
        };
        if j.is_zero() || j == ctx.from_fp(1728 % ctx.p) {
            continue;
        }
        if require_non_subfield && ctx.n > 1 && j.is_in_prime_subfield() {
            continue;
        }
        if curve.trace().rem_euclid(ctx.p as i128) == 0 {
            continue;
        }
        if need_nonzero_s1_y {
            let ext1 = FqkCtx::new(ctx.clone(), 1);
            let (_, _, s1) = count_and_add_char_sum_as(
                &curve,
                &ctx.one(),
                &ctx.one(),
                false,
                &ext1,
            );
            if s1.is_zero() {
                continue;
            }
        }
        return curve;
    }
    panic!("failed to find ordinary char-{} curve over F_{}^{}", ctx.p, ctx.p, ctx.n);
}

/// Run the full 48-cover Panel 2 sweep matching `SEEDS.json`.
pub fn run_panel2(seed: u64) -> Vec<Panel2Record> {
    let mut rng = SplitMix64::new(seed);
    let mut records = Vec::with_capacity(48);

    // Subpanel 2A.1: p = 3 over F_{3^n}, n in {2, 3, 4} (3 * 2 * 4 = 24 ordinary covers)
    for &n in &[2usize, 3, 4] {
        let ctx = FqCtx::new(3, n);
        let mut used_a6 = Vec::new();
        for c_idx in 0..2 {
            let (curve, c_etale) = find_p3_ordinary_curve(&ctx, true, &mut rng, &used_a6);
            used_a6.push(curve.a6);
            // Pick c_non_etale != +- c_etale
            let mut c_non = ctx.one();
            for idx in 1..ctx.q {
                let cand = ctx.from_index(idx);
                if cand != c_etale && cand != ctx.neg(&c_etale) {
                    c_non = cand;
                    break;
                }
            }
            records.push(eval_single_as_cover(
                format!("2A-p3n{n}-c{c_idx}-xline"),
                "2A_single_as_p3",
                &curve,
                ctx.zero(),
                ctx.one(),
                2,
                true,
                "xline_m2_g4",
            ));
            records.push(eval_single_as_cover(
                format!("2A-p3n{n}-c{c_idx}-yx"),
                "2A_single_as_p3",
                &curve,
                c_non,
                ctx.one(),
                2,
                true,
                "nonx_yx_m2_g4",
            ));
            records.push(eval_single_as_cover(
                format!("2A-p3n{n}-c{c_idx}-yred"),
                "2A_single_as_p3",
                &curve,
                c_non,
                ctx.zero(),
                1,
                true,
                "nonx_y_reduced_m1_g3",
            ));
            records.push(eval_single_as_cover(
                format!("2A-p3n{n}-c{c_idx}-etale"),
                "2A_single_as_p3",
                &curve,
                c_etale,
                ctx.zero(),
                0,
                true,
                "nonx_y_etale_m0_g1",
            ));
        }
    }

    // Subpanel 2A.2: 2 supersingular controls in char 3 (a2 = 0 => p-rank = 0!)
    {
        let ctx = FqCtx::new(3, 2);
        let ss_curve = FqCurve::new(ctx.clone(), ctx.zero(), ctx.from_fp(1), ctx.from_fp(1));
        assert!(ss_curve.is_smooth());
        assert_eq!(ss_curve.trace().rem_euclid(3), 0);
        records.push(eval_single_as_cover(
            "2A-p3n2-ss-xline".to_string(),
            "2A_supersingular_ctrl",
            &ss_curve,
            ctx.zero(),
            ctx.one(),
            2,
            false,
            "ss_xline_m2_g4",
        ));
        records.push(eval_single_as_cover(
            "2A-p3n2-ss-yred".to_string(),
            "2A_supersingular_ctrl",
            &ss_curve,
            ctx.one(),
            ctx.zero(),
            1,
            false,
            "ss_nonx_y_m1_g3",
        ));
    }

    // Subpanel 2A.3: p = 5 over F_{5^2} (2 curves x 2 types = 4) and F_{5^3} (1 curve x 2 types = 2) -> 6 covers
    for &(n, count) in &[(2usize, 2usize), (3, 1)] {
        let ctx = FqCtx::new(5, n);
        for c_idx in 0..count {
            let curve = find_char_p_ordinary_curve(&ctx, true, n >= 3, &mut rng);
            records.push(eval_single_as_cover(
                format!("2A-p5n{n}-c{c_idx}-xline"),
                "2A_single_as_p5",
                &curve,
                ctx.zero(),
                ctx.one(),
                2,
                true,
                "xline_m2_g7",
            ));
            records.push(eval_single_as_cover(
                format!("2A-p5n{n}-c{c_idx}-l3o"),
                "2A_single_as_p5",
                &curve,
                ctx.one(),
                ctx.one(),
                3,
                true,
                "nonx_y_m3_g9",
            ));
        }
    }

    // Subpanel 2A.4: p = 7 over F_7 and F_{7^2} (2 x 2 = 4 covers)
    for &n in &[1usize, 2] {
        let ctx = FqCtx::new(7, n);
        let curve = find_char_p_ordinary_curve(&ctx, n > 1, n >= 2, &mut rng);
        records.push(eval_single_as_cover(
            format!("2A-p7n{n}-xline"),
            "2A_single_as_p7",
            &curve,
            ctx.zero(),
            ctx.one(),
            2,
            true,
            "xline_m2_g10",
        ));
        records.push(eval_single_as_cover(
            format!("2A-p7n{n}-l3o"),
            "2A_single_as_p7",
            &curve,
            ctx.one(),
            ctx.one(),
            3,
            true,
            "nonx_y_m3_g13",
        ));
    }

    // Subpanel 2B: 12 Weil-descent Galois-closed Artin-Schreier covers
    // 5 trace-norm m_AS = 1 covers over F_p (for E_0 / F_p base-changed from F_{p^n})
    for &(p, n) in &[(3u64, 2usize), (3, 3), (3, 4), (5, 2), (5, 3)] {
        let ctx_ext = FqCtx::new(p, n);
        // Find alpha in F_{p^n} with Tr_{F_{p^n}/F_p}(alpha) != 0
        let mut tr_val = 0u64;
        for idx in 1..ctx_ext.q {
            let a = ctx_ext.from_index(idx);
            let tr = ctx_ext.trace_to_fp(&a);
            if tr != 0 {
                tr_val = tr;
                break;
            }
        }
        assert!(tr_val != 0);
        let ctx_fp = FqCtx::new(p, 1);
        let curve_fp = if p == 3 {
            FqCurve::new(ctx_fp.clone(), ctx_fp.from_fp(1), ctx_fp.zero(), ctx_fp.from_fp(1))
        } else {
            FqCurve::new(ctx_fp.clone(), ctx_fp.zero(), ctx_fp.from_fp(1), ctx_fp.from_fp(1))
        };
        assert!(curve_fp.is_smooth());
        records.push(eval_single_as_cover(
            format!("2B-p{p}n{n}-trace-m1"),
            "2B_weil_galois_as",
            &curve_fp,
            ctx_fp.zero(),
            ctx_fp.from_fp(tr_val),
            2,
            true,
            "xline_trace_m1",
        ));
    }

    // 7 full Galois-closed elementary abelian (Z/pZ)^{m_AS} covers (m_AS in {2, 3})
    // p = 3, n = 2, m_AS = 2: xline (g=13), y_u0 (g=9), y_u1 (g=7)
    {
        let ctx = FqCtx::new(3, 2);
        let t = ctx.gen();
        let one = ctx.one();
        // Curve with a2 = 1 (square => étale line is F_3 * 1)
        let curve_u1 = FqCurve::new(ctx.clone(), one, ctx.zero(), ctx.from_fp(1));
        records.push(eval_weil_galois_as(
            "2B-p3n2-m2-xline".to_string(),
            &curve_u1,
            &[one, t],
            false,
            None,
            "xline_galois_m2_g13",
        ));
        records.push(eval_weil_galois_as(
            "2B-p3n2-m2-y-u1".to_string(),
            &curve_u1,
            &[one, t],
            true,
            Some(one),
            "y_galois_m2_u1_g7",
        ));
        // Curve with a2 = t (non-square in F_9! Wait: check if t is non-square in F_9!)
        let mut non_sq = t;
        for idx in 1..ctx.q {
            let cand = ctx.from_index(idx);
            if ctx.sqrt(&cand).is_none() {
                non_sq = cand;
                break;
            }
        }
        let curve_u0 = FqCurve::new(ctx.clone(), non_sq, ctx.zero(), ctx.from_fp(1));
        assert!(curve_u0.is_smooth() && curve_u0.trace().rem_euclid(3) != 0);
        records.push(eval_weil_galois_as(
            "2B-p3n2-m2-y-u0".to_string(),
            &curve_u0,
            &[one, t],
            true,
            None,
            "y_galois_m2_u0_g9",
        ));
    }

    // p = 3, n = 3, m_AS = 3: xline (g=40), y_u0 (g=27), y_u1 (g=25)
    {
        let ctx = FqCtx::new(3, 3);
        let one = ctx.one();
        let t = ctx.gen();
        let t2 = ctx.sqr(&t);
        let curve_u1 = FqCurve::new(ctx.clone(), one, ctx.zero(), ctx.from_fp(1));
        records.push(eval_weil_galois_as(
            "2B-p3n3-m3-xline".to_string(),
            &curve_u1,
            &[one, t, t2],
            false,
            None,
            "xline_galois_m3_g40",
        ));
        records.push(eval_weil_galois_as(
            "2B-p3n3-m3-y-u1".to_string(),
            &curve_u1,
            &[one, t, t2],
            true,
            Some(one),
            "y_galois_m3_u1_g25",
        ));
        // Curve with a2 = 2 (non-square in F_27 since 3^3 = 27 == 3 mod 4!)
        let curve_u0 = FqCurve::new(ctx.clone(), ctx.from_fp(2), ctx.zero(), ctx.from_fp(1));
        assert!(ctx.sqrt(&ctx.from_fp(2)).is_none());
        records.push(eval_weil_galois_as(
            "2B-p3n3-m3-y-u0".to_string(),
            &curve_u0,
            &[one, t, t2],
            true,
            None,
            "y_galois_m3_u0_g27",
        ));
    }

    // p = 5, n = 2, m_AS = 2: xline (g = 37)
    {
        let ctx = FqCtx::new(5, 2);
        let one = ctx.one();
        let t = ctx.gen();
        let curve = FqCurve::new(ctx.clone(), ctx.zero(), one, one);
        assert!(curve.is_smooth() && curve.trace().rem_euclid(5) != 0);
        records.push(eval_weil_galois_as(
            "2B-p5n2-m2-xline".to_string(),
            &curve,
            &[one, t],
            false,
            None,
            "xline_galois_m2_g37",
        ));
    }

    assert_eq!(records.len(), 48, "Panel 2 must contain exactly 48 wild covers");
    records
}
