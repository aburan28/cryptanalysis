//! Live bivariate Howgrave-Graham / Coppersmith LLL solvers for `S_3^sym(e_1, e_2, x_Q)`
//! and `S_3^raw(x_1, x_2, x_Q)`, live trivariate `S_4^sym(e_1, e_2, e_3, x_Q)` construction
//! and LLL audit, and exact symbolic rational higher-arity `S_{m+1}^sym` Coppersmith bounds.

use std::collections::HashMap;
use std::time::Instant;

use crate::bigint::{isqrt_u128, BigInt};
use crate::ec::{mod_add, mod_inv, mod_mul, mod_pow, mod_sub, Curve, Point};
use crate::lll::{lll_reduce, row_log2_norm};
use crate::poly_fq::{
    bivariate_resultant_y_fq, find_roots_fq, fq_add, fq_mul, BivarPolyFq, PolyFq, SplitMix64,
    Q_MOD,
};

/// Exact evaluation of `S_3^raw(x1, x2, xQ) mod p`.
pub fn eval_s3_raw_mod_p(p: u64, a: u64, b: u64, x1: u64, x2: u64, xq: u64) -> u64 {
    let diff = mod_sub(x1, x2, p);
    let diff2 = mod_mul(diff, diff, p);
    let xq2 = mod_mul(xq, xq, p);
    let t1 = mod_mul(xq2, diff2, p);

    let e1 = mod_add(x1, x2, p);
    let e2 = mod_mul(x1, x2, p);
    let inner = mod_add(mod_mul(e1, mod_add(e2, a, p), p), mod_mul(2, b, p), p);
    let t2 = mod_mul(mod_mul(2, xq, p), inner, p);

    let e2_ma = mod_sub(e2, a, p);
    let t3 = mod_mul(e2_ma, e2_ma, p);
    let t4 = mod_mul(mod_mul(4, b, p), e1, p);

    mod_sub(mod_add(mod_sub(t1, t2, p), t3, p), t4, p)
}

/// Exact evaluation of `S_3^sym(e1, e2, xQ) mod p`.
pub fn eval_s3_sym_mod_p(p: u64, a: u64, b: u64, e1: u64, e2: u64, xq: u64) -> u64 {
    let xq2 = mod_mul(xq, xq, p);
    let e1_2 = mod_mul(e1, e1, p);
    let e2_2 = mod_mul(e2, e2, p);
    let e1e2 = mod_mul(e1, e2, p);

    let c02 = 1u64;
    let c11 = mod_sub(0, mod_mul(2, xq, p), p);
    let c20 = xq2;
    let c01 = mod_sub(0, mod_add(mod_mul(4, xq2, p), mod_mul(2, a, p), p), p);
    let c10 = mod_sub(
        0,
        mod_add(mod_mul(mod_mul(2, a, p), xq, p), mod_mul(4, b, p), p),
        p,
    );
    let c00 = mod_sub(mod_mul(a, a, p), mod_mul(mod_mul(4, b, p), xq, p), p);

    let mut acc = mod_mul(c02, e2_2, p);
    acc = mod_add(acc, mod_mul(c11, e1e2, p), p);
    acc = mod_add(acc, mod_mul(c20, e1_2, p), p);
    acc = mod_add(acc, mod_mul(c01, e2, p), p);
    acc = mod_add(acc, mod_mul(c10, e1, p), p);
    mod_add(acc, c00, p)
}

/// Exact bivariate integer polynomial map `(i, j) -> BigInt`.
type BivarBig = HashMap<(usize, usize), BigInt>;

fn bivar_mul(a: &BivarBig, b: &BivarBig) -> BivarBig {
    let mut out: BivarBig = HashMap::new();
    for (&(i1, j1), c1) in a {
        for (&(i2, j2), c2) in b {
            let key = (i1 + i2, j1 + j2);
            let prod = c1.mul(c2);
            out.entry(key)
                .and_modify(|e| *e = e.add(&prod))
                .or_insert(prod);
        }
    }
    out.retain(|_, v| !v.is_zero());
    out
}

fn eval_bivar_big(poly: &[(usize, usize, BigInt)], u: u64, v: u64) -> BigInt {
    let max_u = poly.iter().map(|&(i, _, _)| i).max().unwrap_or(0);
    let max_v = poly.iter().map(|&(_, j, _)| j).max().unwrap_or(0);
    let bu = BigInt::from_u64(u);
    let bv = BigInt::from_u64(v);
    let mut up = vec![BigInt::one(); max_u + 1];
    let mut vp = vec![BigInt::one(); max_v + 1];
    for i in 1..=max_u {
        up[i] = up[i - 1].mul(&bu);
    }
    for j in 1..=max_v {
        vp[j] = vp[j - 1].mul(&bv);
    }
    let mut acc = BigInt::zero();
    for (i, j, c) in poly {
        let term = c.mul(&up[*i]).mul(&vp[*j]);
        acc = acc.add(&term);
    }
    acc
}

fn unscale_row(row: &[BigInt], mons: &[(usize, usize)], scales: &[BigInt]) -> Vec<(usize, usize, BigInt)> {
    let mut poly = Vec::new();
    for (idx, &(i, j)) in mons.iter().enumerate() {
        if row[idx].is_zero() {
            continue;
        }
        let (q, r) = row[idx].div_rem_pos(&scales[idx]);
        debug_assert!(r.is_zero(), "unscaling remainder must be zero");
        if !q.is_zero() {
            poly.push((i, j, q));
        }
    }
    poly
}

fn to_bivar_fq(poly: &[(usize, usize, BigInt)]) -> BivarPolyFq {
    let mut out = Vec::with_capacity(poly.len());
    for (i, j, c) in poly {
        let m = c.rem_euclid_u64(Q_MOD);
        if m != 0 {
            out.push((*i, *j, m));
        }
    }
    out
}

fn eval_bivar_fq_at_u(poly: &BivarPolyFq, u: u64) -> PolyFq {
    let max_u = poly.iter().map(|&(i, _, _)| i).max().unwrap_or(0);
    let max_v = poly.iter().map(|&(_, j, _)| j).max().unwrap_or(0);
    let mut up = vec![1u64; max_u + 1];
    for i in 1..=max_u {
        up[i] = fq_mul(up[i - 1], u);
    }
    let mut v_coeffs = vec![0u64; max_v + 1];
    for &(i, j, c) in poly {
        v_coeffs[j] = fq_add(v_coeffs[j], fq_mul(c, up[i]));
    }
    PolyFq::from_coeffs(v_coeffs)
}

fn verify_pair_on_curve(curve: &Curve, x1: u64, x2: u64, xq: u64) -> bool {
    let Some(p1) = curve.lift_x(x1) else {
        return false;
    };
    let Some(p2) = curve.lift_x(x2) else {
        return false;
    };
    let sum1 = curve.add(p1, p2);
    let sum2 = curve.add(p1, curve.neg(p2));
    matches!(sum1, Point::Affine(x, _) if x == xq)
        || matches!(sum2, Point::Affine(x, _) if x == xq)
}

#[derive(Clone, Debug)]
pub struct CoppersmithSolveResult {
    pub dim: usize,
    pub t: usize,
    pub delta_hg_theory: f64,
    pub lll_swaps: usize,
    pub lll_ops: u64,
    pub hit_swap_cap: bool,
    pub norm_ratio_log2: f64,
    pub zero_polys_top4: usize,
    pub recovered: bool,
    pub recovered_x1: Option<u64>,
    pub recovered_x2: Option<u64>,
    pub verified_on_curve: bool,
    pub wall_us: u64,
}

/// Live bivariate Howgrave-Graham / Coppersmith LLL solver for `S_3^sym(e1, e2, xQ) == 0 (mod p)`
/// with modular Sylvester resultant + Cantor-Zassenhaus root extraction (zero brute force).
pub fn solve_s3_sym_coppersmith(
    curve: &Curve,
    xq: u64,
    x_bound: u64,
    t: usize,
    planted_pair: Option<(u64, u64)>,
    max_swaps: usize,
    rng: &mut SplitMix64,
) -> CoppersmithSolveResult {
    let t0 = Instant::now();
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;

    let xq2 = mod_mul(xq, xq, p);
    let mut f: BivarBig = HashMap::new();
    f.insert((0, 2), BigInt::one());
    f.insert((1, 1), BigInt::from_u64(mod_sub(0, mod_mul(2, xq, p), p)));
    f.insert((2, 0), BigInt::from_u64(xq2));
    f.insert(
        (0, 1),
        BigInt::from_u64(mod_sub(0, mod_add(mod_mul(4, xq2, p), mod_mul(2, a, p), p), p)),
    );
    f.insert(
        (1, 0),
        BigInt::from_u64(mod_sub(
            0,
            mod_add(mod_mul(mod_mul(2, a, p), xq, p), mod_mul(4, b, p), p),
            p,
        )),
    );
    f.insert(
        (0, 0),
        BigInt::from_u64(mod_sub(mod_mul(a, a, p), mod_mul(mod_mul(4, b, p), xq, p), p)),
    );
    f.retain(|_, v| !v.is_zero());

    let e1_bound = 2u64.saturating_mul(x_bound).max(4);
    let e2_bound = (x_bound as u128) * (x_bound as u128);
    let be1 = BigInt::from_u64(e1_bound);
    let be2 = BigInt::from_u128(e2_bound.max(4));
    let bp = BigInt::from_u64(p);

    // Full total-degree <= 2t simplex: dim = (t + 1) * (2t + 1)
    let mut mons: Vec<(usize, usize)> = Vec::new();
    for j in 0..=(2 * t) {
        for i in 0..=(2 * t - j) {
            mons.push((i, j));
        }
    }
    let dim = mons.len();
    let mut mon_idx: HashMap<(usize, usize), usize> = HashMap::with_capacity(dim * 2);
    for (idx, &m) in mons.iter().enumerate() {
        mon_idx.insert(m, idx);
    }

    // Precompute powers of E1, E2, p, and f^k
    let mut e1_pows = vec![BigInt::one(); 2 * t + 1];
    let mut e2_pows = vec![BigInt::one(); 2 * t + 1];
    for k in 1..=(2 * t) {
        e1_pows[k] = e1_pows[k - 1].mul(&be1);
        e2_pows[k] = e2_pows[k - 1].mul(&be2);
    }
    let mut p_pows = vec![BigInt::one(); t + 1];
    for k in 1..=t {
        p_pows[k] = p_pows[k - 1].mul(&bp);
    }
    let scales: Vec<BigInt> = mons
        .iter()
        .map(|&(i, j)| e1_pows[i].mul(&e2_pows[j]))
        .collect();

    let mut f_pows: Vec<BivarBig> = Vec::with_capacity(t + 1);
    let mut f0 = HashMap::new();
    f0.insert((0, 0), BigInt::one());
    f_pows.push(f0);
    for k in 1..=t {
        f_pows.push(bivar_mul(&f_pows[k - 1], &f));
    }

    // Build shift lattice rows: g_{i,j} = e1^i * e2^(j%2) * f^(j/2) * p^(t - j/2)
    let mut basis: Vec<Vec<BigInt>> = Vec::with_capacity(dim);
    for &(i, j) in &mons {
        let k = j / 2;
        let j0 = j % 2;
        let pm = &p_pows[t - k];
        let mut row = vec![BigInt::zero(); dim];
        for (&(fa, fb), coeff) in &f_pows[k] {
            let ma = fa + i;
            let mb = fb + j0;
            let idx = mon_idx[&(ma, mb)];
            let term = coeff.mul(pm).mul(&scales[idx]);
            row[idx] = row[idx].add(&term);
        }
        basis.push(row);
    }

    let lll_stats = lll_reduce(&mut basis, max_swaps);
    let hg_threshold_log2 = (t as f64) * (p as f64).log2() - 0.5 * (dim as f64).log2();
    let norm_ratio_log2 = row_log2_norm(&basis[0]) - hg_threshold_log2;

    // Unscale top 5 reduced polynomials
    let top_n = 5.min(dim);
    let mut polys: Vec<Vec<(usize, usize, BigInt)>> = Vec::with_capacity(top_n);
    for row in basis.iter().take(top_n) {
        polys.push(unscale_row(row, &mons, &scales));
    }

    let mut zero_polys_top4 = 0usize;
    if let Some((px1, px2)) = planted_pair {
        let pe1 = px1 + px2;
        let pe2 = px1 * px2;
        for poly in polys.iter().take(4.min(top_n)) {
            if eval_bivar_big(poly, pe1, pe2).is_zero() {
                zero_polys_top4 += 1;
            }
        }
    }

    // Polynomial-time root extraction via modular Sylvester resultant + Cantor-Zassenhaus
    let polys_fq: Vec<BivarPolyFq> = polys.iter().map(|p_big| to_bivar_fq(p_big)).collect();
    let mut recovered_pair: Option<(u64, u64)> = None;
    let mut verified_on_curve = false;

    'outer: for a_idx in 0..top_n {
        for b_idx in (a_idx + 1)..top_n {
            let res_e1 = bivariate_resultant_y_fq(&polys_fq[a_idx], &polys_fq[b_idx]);
            if res_e1.is_zero() || res_e1.deg().unwrap_or(0) == 0 {
                continue;
            }
            let e1_roots = find_roots_fq(&res_e1, rng);
            for e1_cand in e1_roots {
                if e1_cand == 0 || e1_cand > e1_bound {
                    continue;
                }
                let mut h_e2 = eval_bivar_fq_at_u(&polys_fq[a_idx], e1_cand);
                if h_e2.is_zero() || h_e2.deg().unwrap_or(0) == 0 {
                    h_e2 = eval_bivar_fq_at_u(&polys_fq[b_idx], e1_cand);
                }
                if h_e2.is_zero() || h_e2.deg().unwrap_or(0) == 0 {
                    continue;
                }
                let e2_roots = find_roots_fq(&h_e2, rng);
                for e2_cand in e2_roots {
                    if e2_cand == 0 || (e2_cand as u128) > e2_bound {
                        continue;
                    }
                    // Exact Z verification in BOTH reduced polynomials
                    if !eval_bivar_big(&polys[a_idx], e1_cand, e2_cand).is_zero() {
                        continue;
                    }
                    if !eval_bivar_big(&polys[b_idx], e1_cand, e2_cand).is_zero() {
                        continue;
                    }
                    // Solve T^2 - e1*T + e2 = 0 over Z
                    let e1_128 = e1_cand as u128;
                    let e2_128 = e2_cand as u128;
                    if e1_128 * e1_128 < 4 * e2_128 {
                        continue;
                    }
                    let disc = e1_128 * e1_128 - 4 * e2_128;
                    let d = isqrt_u128(disc);
                    if d * d != disc || !(e1_128 + d).is_multiple_of(2) {
                        continue;
                    }
                    let rx1 = ((e1_128 - d) / 2) as u64;
                    let rx2 = ((e1_128 + d) / 2) as u64;
                    if rx1 == 0 || rx2 == 0 || rx2 > x_bound {
                        continue;
                    }
                    if eval_s3_raw_mod_p(p, a, b, rx1, rx2, xq) == 0
                        && verify_pair_on_curve(curve, rx1, rx2, xq)
                    {
                        recovered_pair = Some((rx1, rx2));
                        verified_on_curve = true;
                        break 'outer;
                    }
                }
            }
        }
    }

    let delta_hg_theory = ((4 * t - 1) as f64) / ((24 * t + 12) as f64);
    CoppersmithSolveResult {
        dim,
        t,
        delta_hg_theory,
        lll_swaps: lll_stats.swaps,
        lll_ops: lll_stats.ops,
        hit_swap_cap: lll_stats.hit_swap_cap,
        norm_ratio_log2,
        zero_polys_top4,
        recovered: recovered_pair.is_some(),
        recovered_x1: recovered_pair.map(|x| x.0),
        recovered_x2: recovered_pair.map(|x| x.1),
        verified_on_curve,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

/// Live bivariate Howgrave-Graham / Coppersmith LLL solver for raw `S_3^raw(x1, x2, xQ) == 0 (mod p)`.
pub fn solve_s3_raw_coppersmith(
    curve: &Curve,
    xq: u64,
    x_bound: u64,
    t: usize,
    planted_pair: Option<(u64, u64)>,
    max_swaps: usize,
    rng: &mut SplitMix64,
) -> CoppersmithSolveResult {
    let t0 = Instant::now();
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;

    // Expand S_3^raw(x1, x2, xQ) =
    //   x1^2 x2^2
    //   - 2 xQ (x1^2 x2 + x1 x2^2)
    //   + xQ^2 (x1^2 + x2^2) - (2 xQ^2 + 2 A) x1 x2
    //   - (2 A xQ + 4 B) (x1 + x2)
    //   + (A^2 - 4 B xQ)
    let xq2 = mod_mul(xq, xq, p);
    let m2xq = mod_sub(0, mod_mul(2, xq, p), p);
    let c11 = mod_sub(0, mod_add(mod_mul(2, xq2, p), mod_mul(2, a, p), p), p);
    let c10 = mod_sub(
        0,
        mod_add(mod_mul(mod_mul(2, a, p), xq, p), mod_mul(4, b, p), p),
        p,
    );
    let c00 = mod_sub(mod_mul(a, a, p), mod_mul(mod_mul(4, b, p), xq, p), p);

    let mut f: BivarBig = HashMap::new();
    f.insert((2, 2), BigInt::one());
    f.insert((2, 1), BigInt::from_u64(m2xq));
    f.insert((1, 2), BigInt::from_u64(m2xq));
    f.insert((2, 0), BigInt::from_u64(xq2));
    f.insert((0, 2), BigInt::from_u64(xq2));
    f.insert((1, 1), BigInt::from_u64(c11));
    f.insert((1, 0), BigInt::from_u64(c10));
    f.insert((0, 1), BigInt::from_u64(c10));
    f.insert((0, 0), BigInt::from_u64(c00));
    f.retain(|_, v| !v.is_zero());

    let xb = x_bound.max(4);
    let bx = BigInt::from_u64(xb);
    let bp = BigInt::from_u64(p);

    // Bidegree (2t, 2t) box: dim = (2t + 1)^2
    let mut mons: Vec<(usize, usize)> = Vec::new();
    for j in 0..=(2 * t) {
        for i in 0..=(2 * t) {
            mons.push((i, j));
        }
    }
    let dim = mons.len();
    let mut mon_idx: HashMap<(usize, usize), usize> = HashMap::with_capacity(dim * 2);
    for (idx, &m) in mons.iter().enumerate() {
        mon_idx.insert(m, idx);
    }

    let mut x_pows = vec![BigInt::one(); 4 * t + 1];
    for k in 1..=(4 * t) {
        x_pows[k] = x_pows[k - 1].mul(&bx);
    }
    let mut p_pows = vec![BigInt::one(); t + 1];
    for k in 1..=t {
        p_pows[k] = p_pows[k - 1].mul(&bp);
    }
    let scales: Vec<BigInt> = mons.iter().map(|&(i, j)| x_pows[i + j].clone()).collect();

    let mut f_pows: Vec<BivarBig> = Vec::with_capacity(t + 1);
    let mut f0 = HashMap::new();
    f0.insert((0, 0), BigInt::one());
    f_pows.push(f0);
    for k in 1..=t {
        f_pows.push(bivar_mul(&f_pows[k - 1], &f));
    }

    let mut basis: Vec<Vec<BigInt>> = Vec::with_capacity(dim);
    for &(i, j) in &mons {
        let k = (i / 2).min(j / 2);
        let i0 = i - 2 * k;
        let j0 = j - 2 * k;
        let pm = &p_pows[t - k];
        let mut row = vec![BigInt::zero(); dim];
        for (&(fa, fb), coeff) in &f_pows[k] {
            let ma = fa + i0;
            let mb = fb + j0;
            let idx = mon_idx[&(ma, mb)];
            let term = coeff.mul(pm).mul(&scales[idx]);
            row[idx] = row[idx].add(&term);
        }
        basis.push(row);
    }

    let lll_stats = lll_reduce(&mut basis, max_swaps);
    let hg_threshold_log2 = (t as f64) * (p as f64).log2() - 0.5 * (dim as f64).log2();
    let norm_ratio_log2 = row_log2_norm(&basis[0]) - hg_threshold_log2;

    let top_n = 5.min(dim);
    let mut polys: Vec<Vec<(usize, usize, BigInt)>> = Vec::with_capacity(top_n);
    for row in basis.iter().take(top_n) {
        polys.push(unscale_row(row, &mons, &scales));
    }

    let mut zero_polys_top4 = 0usize;
    if let Some((px1, px2)) = planted_pair {
        for poly in polys.iter().take(4.min(top_n)) {
            if eval_bivar_big(poly, px1, px2).is_zero() {
                zero_polys_top4 += 1;
            }
        }
    }

    let polys_fq: Vec<BivarPolyFq> = polys.iter().map(|p_big| to_bivar_fq(p_big)).collect();
    let mut recovered_pair: Option<(u64, u64)> = None;
    let mut verified_on_curve = false;

    'outer: for a_idx in 0..top_n {
        for b_idx in (a_idx + 1)..top_n {
            let res_x1 = bivariate_resultant_y_fq(&polys_fq[a_idx], &polys_fq[b_idx]);
            if res_x1.is_zero() || res_x1.deg().unwrap_or(0) == 0 {
                continue;
            }
            let x1_roots = find_roots_fq(&res_x1, rng);
            for x1_cand in x1_roots {
                if x1_cand == 0 || x1_cand > xb {
                    continue;
                }
                let mut h_x2 = eval_bivar_fq_at_u(&polys_fq[a_idx], x1_cand);
                if h_x2.is_zero() || h_x2.deg().unwrap_or(0) == 0 {
                    h_x2 = eval_bivar_fq_at_u(&polys_fq[b_idx], x1_cand);
                }
                if h_x2.is_zero() || h_x2.deg().unwrap_or(0) == 0 {
                    continue;
                }
                let x2_roots = find_roots_fq(&h_x2, rng);
                for x2_cand in x2_roots {
                    if x2_cand == 0 || x2_cand > xb {
                        continue;
                    }
                    if !eval_bivar_big(&polys[a_idx], x1_cand, x2_cand).is_zero() {
                        continue;
                    }
                    if !eval_bivar_big(&polys[b_idx], x1_cand, x2_cand).is_zero() {
                        continue;
                    }
                    if eval_s3_raw_mod_p(p, a, b, x1_cand, x2_cand, xq) == 0
                        && verify_pair_on_curve(curve, x1_cand, x2_cand, xq)
                    {
                        let pair = if x1_cand <= x2_cand {
                            (x1_cand, x2_cand)
                        } else {
                            (x2_cand, x1_cand)
                        };
                        recovered_pair = Some(pair);
                        verified_on_curve = true;
                        break 'outer;
                    }
                }
            }
        }
    }

    let delta_hg_theory = ((4 * t - 2) as f64) / ((24 * t + 12) as f64);
    CoppersmithSolveResult {
        dim,
        t,
        delta_hg_theory,
        lll_swaps: lll_stats.swaps,
        lll_ops: lll_stats.ops,
        hit_swap_cap: lll_stats.hit_swap_cap,
        norm_ratio_log2,
        zero_polys_top4,
        recovered: recovered_pair.is_some(),
        recovered_x1: recovered_pair.map(|x| x.0),
        recovered_x2: recovered_pair.map(|x| x.1),
        verified_on_curve,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

/// Evaluate `S_4(x1, x2, x3, xQ) = Res_z(S_3(x1, x2, z), S_3(x3, xQ, z)) mod p`.
pub fn eval_s4_raw_mod_p(p: u64, a: u64, b: u64, x1: u64, x2: u64, x3: u64, xq: u64) -> u64 {
    let s3_z = |u: u64, v: u64| -> (u64, u64, u64) {
        let diff = mod_sub(u, v, p);
        let c2 = mod_mul(diff, diff, p);
        let e1 = mod_add(u, v, p);
        let e2 = mod_mul(u, v, p);
        let inner = mod_add(mod_mul(e1, mod_add(e2, a, p), p), mod_mul(2, b, p), p);
        let c1 = mod_sub(0, mod_mul(2, inner, p), p);
        let e2_ma = mod_sub(e2, a, p);
        let c0 = mod_sub(mod_mul(e2_ma, e2_ma, p), mod_mul(mod_mul(4, b, p), e1, p), p);
        (c2, c1, c0)
    };
    let (a2, a1, a0) = s3_z(x1, x2);
    let (b2, b1, b0) = s3_z(x3, xq);
    let r1 = mod_sub(mod_mul(a2, b0, p), mod_mul(a0, b2, p), p);
    let r2 = mod_sub(mod_mul(a2, b1, p), mod_mul(a1, b2, p), p);
    let r3 = mod_sub(mod_mul(a1, b0, p), mod_mul(a0, b1, p), p);
    mod_sub(mod_mul(r1, r1, p), mod_mul(r2, r3, p), p)
}

#[derive(Clone, Debug)]
pub struct S4SymPoly {
    pub mons: Vec<(usize, usize, usize)>,
    pub coeffs: Vec<u64>,
    pub nonzero_count: usize,
    pub coeff_e3_pow4: u64,
    pub heldout_residuals_zero: bool,
}

/// Construct exact 35-monomial trivariate `S_4^sym(e1, e2, e3, xQ) mod p` via Gaussian elimination
/// on exact `S_4` evaluations, verifying 5 held-out points have 0 residual.
pub fn build_s4_sym_poly(curve: &Curve, xq: u64, rng: &mut SplitMix64) -> S4SymPoly {
    let p = curve.p;
    let mut mons = Vec::with_capacity(35);
    for i in 0..=4 {
        for j in 0..=(4 - i) {
            for k in 0..=(4 - i - j) {
                mons.push((i, j, k));
            }
        }
    }
    let n = mons.len();
    assert_eq!(n, 35);
    let total_rows = n + 5;
    let mut mat: Vec<Vec<u64>> = Vec::with_capacity(total_rows);
    for _ in 0..total_rows {
        let x1 = 1 + rng.next_range(p - 1);
        let x2 = 1 + rng.next_range(p - 1);
        let x3 = 1 + rng.next_range(p - 1);
        let e1 = mod_add(mod_add(x1, x2, p), x3, p);
        let e2 = mod_add(
            mod_add(mod_mul(x1, x2, p), mod_mul(x1, x3, p), p),
            mod_mul(x2, x3, p),
            p,
        );
        let e3 = mod_mul(mod_mul(x1, x2, p), x3, p);
        let mut row = Vec::with_capacity(n + 1);
        for &(i, j, k) in &mons {
            let v = mod_mul(
                mod_mul(mod_pow(e1, i as u64, p), mod_pow(e2, j as u64, p), p),
                mod_pow(e3, k as u64, p),
                p,
            );
            row.push(v);
        }
        row.push(eval_s4_raw_mod_p(p, curve.a, curve.b, x1, x2, x3, xq));
        mat.push(row);
    }

    // Gauss-Jordan mod p
    for col in 0..n {
        let piv = col;
        let mut sel = None;
        for (r, row) in mat.iter().enumerate().skip(piv) {
            if row[col] != 0 {
                sel = Some(r);
                break;
            }
        }
        let s = sel.expect("S_4^sym Vandermonde interpolation matrix must have full rank");
        mat.swap(piv, s);
        let inv = mod_inv(mat[piv][col], p).unwrap();
        for cell in &mut mat[piv][col..=n] {
            *cell = mod_mul(*cell, inv, p);
        }
        let piv_slice = mat[piv][col..=n].to_vec();
        for (r, row) in mat.iter_mut().enumerate().take(total_rows) {
            if r != piv && row[col] != 0 {
                let factor = row[col];
                for (cell, &pv) in row[col..=n].iter_mut().zip(&piv_slice) {
                    let sub_v = mod_mul(factor, pv, p);
                    *cell = mod_sub(*cell, sub_v, p);
                }
            }
        }
    }

    let heldout_residuals_zero = mat[n..total_rows].iter().all(|row| row[n] == 0);
    let coeffs: Vec<u64> = (0..n).map(|c| mat[c][n]).collect();
    let nonzero_count = coeffs.iter().filter(|&&c| c != 0).count();
    let idx_004 = mons.iter().position(|&m| m == (0, 0, 4)).unwrap();
    let coeff_e3_pow4 = coeffs[idx_004];

    S4SymPoly {
        mons,
        coeffs,
        nonzero_count,
        coeff_e3_pow4,
        heldout_residuals_zero,
    }
}

#[derive(Clone, Debug)]
pub struct S4LiveLllResult {
    pub bits: u32,
    pub delta: f64,
    pub dim: usize,
    pub nonzero_monomials: usize,
    pub coeff_e3_pow4: u64,
    pub heldout_residuals_zero: bool,
    pub planted_s4_zero_mod_p: bool,
    pub norm_ratio_log2: f64,
    pub zero_polys_top5: usize,
    pub lll_swaps: usize,
    pub wall_us: u64,
}

/// Live `t = 1` (`dim = 35`) exact `BigInt` LLL audit on trivariate `S_4^sym(e1, e2, e3, xQ)`.
pub fn test_s4_sym_lll_t1(
    curve: &Curve,
    x_triple: (u64, u64, u64),
    xq: u64,
    x_bound: u64,
    delta: f64,
    max_swaps: usize,
    rng: &mut SplitMix64,
) -> S4LiveLllResult {
    let t0 = Instant::now();
    let poly = build_s4_sym_poly(curve, xq, rng);
    let p = curve.p;
    let (x1, x2, x3) = x_triple;
    let planted_s4_zero_mod_p = eval_s4_raw_mod_p(p, curve.a, curve.b, x1, x2, x3, xq) == 0;

    let dim = poly.mons.len(); // 35
    let e1_b = BigInt::from_u128(3u128 * (x_bound as u128));
    let e2_b = BigInt::from_u128(3u128 * (x_bound as u128) * (x_bound as u128));
    let e3_b = BigInt::from_u128((x_bound as u128) * (x_bound as u128) * (x_bound as u128));
    let bp = BigInt::from_u64(p);

    let mut scales = Vec::with_capacity(dim);
    for &(i, j, k) in &poly.mons {
        let sc = e1_b
            .pow_u32(i as u32)
            .mul(&e2_b.pow_u32(j as u32))
            .mul(&e3_b.pow_u32(k as u32));
        scales.push(sc);
    }

    // t = 1 shift lattice: 34 diagonal rows `p * e1^i e2^j e3^k` + 1 row `S_4^sym` (at LM (0,0,4))
    let idx_004 = poly.mons.iter().position(|&m| m == (0, 0, 4)).unwrap();
    let mut basis: Vec<Vec<BigInt>> = Vec::with_capacity(dim);
    for col in 0..dim {
        let mut row = vec![BigInt::zero(); dim];
        if col == idx_004 {
            for c in 0..dim {
                if poly.coeffs[c] != 0 {
                    row[c] = BigInt::from_u64(poly.coeffs[c]).mul(&scales[c]);
                }
            }
        } else {
            row[col] = bp.mul(&scales[col]);
        }
        basis.push(row);
    }

    let stats = lll_reduce(&mut basis, max_swaps);
    let hg_threshold_log2 = (p as f64).log2() - 0.5 * (dim as f64).log2();
    let norm_ratio_log2 = row_log2_norm(&basis[0]) - hg_threshold_log2;

    // Evaluate top 5 unscaled polynomials at true integer (e1, e2, e3)
    let e1_true = BigInt::from_u128(x1 as u128 + x2 as u128 + x3 as u128);
    let e2_true = BigInt::from_u128(
        (x1 as u128) * (x2 as u128) + (x1 as u128) * (x3 as u128) + (x2 as u128) * (x3 as u128),
    );
    let e3_true = BigInt::from_u128((x1 as u128) * (x2 as u128) * (x3 as u128));
    let mut mon_vals = Vec::with_capacity(dim);
    for &(i, j, k) in &poly.mons {
        mon_vals.push(
            e1_true
                .pow_u32(i as u32)
                .mul(&e2_true.pow_u32(j as u32))
                .mul(&e3_true.pow_u32(k as u32)),
        );
    }

    let mut zero_polys_top5 = 0usize;
    for row in basis.iter().take(5.min(dim)) {
        let mut acc = BigInt::zero();
        for c in 0..dim {
            if !row[c].is_zero() {
                let (q, rem) = row[c].div_rem_pos(&scales[c]);
                debug_assert!(rem.is_zero());
                acc = acc.add(&q.mul(&mon_vals[c]));
            }
        }
        if acc.is_zero() {
            zero_polys_top5 += 1;
        }
    }

    S4LiveLllResult {
        bits: curve.bits,
        delta,
        dim,
        nonzero_monomials: poly.nonzero_count,
        coeff_e3_pow4: poly.coeff_e3_pow4,
        heldout_residuals_zero: poly.heldout_residuals_zero,
        planted_s4_zero_mod_p,
        norm_ratio_log2,
        zero_polys_top5,
        lll_swaps: stats.swaps,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

#[derive(Clone, Debug)]
pub struct HigherArityRow {
    pub m: u64,
    pub d_semaev: u64,
    pub t: u64,
    pub dim_str: String,
    pub delta_hg_num: String,
    pub delta_hg_den: String,
    pub delta_hg_val: f64,
    pub delta_hg_asymp: f64,
    pub delta_uniq: f64,
    pub delta_subrho: f64,
    pub gap_ratio_subrho_over_hg: f64,
    pub best_ic_exponent: f64,
}

/// Exact symbolic rational computation of Howgrave-Graham bounds for `S_{m+1}^sym`
/// over the full `m`-simplex of total degree `D_m = 2^(m-1)` with weights `(1, 2, ..., m)`.
pub fn exact_higher_arity_audit(m_values: &[u64], t_values: &[u64]) -> Vec<HigherArityRow> {
    let mut rows = Vec::new();
    for &m in m_values {
        let d_semaev = 1u64 << (m - 1);
        let weight_sum = m * (m + 1) / 2;
        let delta_uniq = 1.0 / (weight_sum as f64);
        let delta_hg_asymp = 1.0 / ((weight_sum * d_semaev) as f64);
        let delta_subrho = 1.0 / (2.0 * ((m - 1) as f64));
        let gap_ratio = delta_subrho / delta_hg_asymp;
        let best_ic_exponent = 1.0 - ((m - 1) as f64) * delta_hg_asymp;
        let other_weight_sum = (m - 1) * m / 2;

        for &t in t_values {
            let mut dim = BigInt::zero();
            let mut s_k = BigInt::zero();
            let mut s_w = BigInt::zero();
            let max_am = d_semaev * t;
            for am in 0..=max_am {
                let rem = max_am - am;
                let cnt = BigInt::binomial(rem + m - 1, m - 1);
                let sum_one_other = BigInt::binomial(rem + m - 1, m);
                dim = dim.add(&cnt);
                s_k = s_k.add(&cnt.mul_u64(am / d_semaev));
                let w_term = cnt
                    .mul_u64(am * m)
                    .add(&sum_one_other.mul_u64(other_weight_sum));
                s_w = s_w.add(&w_term);
            }
            let g = BigInt::gcd(&s_k, &s_w);
            let (num, _) = s_k.div_rem_pos(&g);
            let (den, _) = s_w.div_rem_pos(&g);
            let shift = (den.bit_len() as i32 - 53).max(0);
            let val = num.to_f64_shifted(shift) / den.to_f64_shifted(shift);
            rows.push(HigherArityRow {
                m,
                d_semaev,
                t,
                dim_str: dim.to_decimal_string(),
                delta_hg_num: num.to_decimal_string(),
                delta_hg_den: den.to_decimal_string(),
                delta_hg_val: val,
                delta_hg_asymp,
                delta_uniq,
                delta_subrho,
                gap_ratio_subrho_over_hg: gap_ratio,
                best_ic_exponent,
            });
        }
    }
    rows
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::generate_prime_order_curve;

    #[test]
    fn s3_sym_equals_s3_raw_and_recovers_positive_control() {
        let mut rng = SplitMix64::new(777);
        let curve = generate_prime_order_curve(32, false, &mut rng);
        // Find two small points with x <= 12
        let mut pts = Vec::new();
        for x in 2..40u64 {
            if let Some(Point::Affine(px, py)) = curve.lift_x(x) {
                pts.push((px, py));
                if pts.len() == 2 {
                    break;
                }
            }
        }
        let p1 = Point::Affine(pts[0].0, pts[0].1);
        let p2 = Point::Affine(pts[1].0, pts[1].1);
        let Point::Affine(xq, _) = curve.add(p1, p2) else {
            panic!("sum is infinity");
        };
        assert_eq!(eval_s3_raw_mod_p(curve.p, curve.a, curve.b, pts[0].0, pts[1].0, xq), 0);
        assert_eq!(
            eval_s3_sym_mod_p(curve.p, curve.a, curve.b, pts[0].0 + pts[1].0, pts[0].0 * pts[1].0, xq),
            0
        );

        let xb = pts[1].0 + 1;
        let res = solve_s3_sym_coppersmith(
            &curve,
            xq,
            xb,
            2,
            Some((pts[0].0, pts[1].0)),
            50_000,
            &mut rng,
        );
        assert!(res.recovered, "Positive control must recover planted root");
        assert!(res.verified_on_curve);
        assert_eq!(res.recovered_x1, Some(pts[0].0));
        assert_eq!(res.recovered_x2, Some(pts[1].0));
    }

    #[test]
    fn higher_arity_exact_rationals_match_closed_form() {
        let rows = exact_higher_arity_audit(&[2, 3], &[1, 2, 3]);
        assert_eq!(rows[0].delta_hg_num, "1");
        assert_eq!(rows[0].delta_hg_den, "12");
        assert_eq!(rows[1].delta_hg_num, "7");
        assert_eq!(rows[1].delta_hg_den, "60");
        assert_eq!(rows[2].delta_hg_num, "11");
        assert_eq!(rows[2].delta_hg_den, "84");
        // m=3, t=1 -> 1/210, t=2 -> 1/55
        assert_eq!(rows[3].delta_hg_num, "1");
        assert_eq!(rows[3].delta_hg_den, "210");
        assert_eq!(rows[4].delta_hg_num, "1");
        assert_eq!(rows[4].delta_hg_den, "55");
    }
}
