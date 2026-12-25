//! Authentic Sudan / Guruswami-Sudan `(1, d)`-weighted bivariate Hasse-derivative
//! interpolation + Roth-Ruckenstein `F_p[X][Y]` root-finding list-decoder.

use crate::fp::FpTables;

#[derive(Clone, Debug)]
pub struct GsDecodeResult {
    pub degree_d: usize,
    pub multiplicity_s: usize,
    pub weighted_deg_cap: usize,
    pub y_deg_ell: usize,
    /// Certified distinct-`x` agreement threshold `floor(D / s) + 1`: EVERY polynomial
    /// `f in F_p[X]` of degree `<= d` agreeing on `>= certified_threshold` distinct-`x`
    /// points is guaranteed to appear in `decoded_polys`.
    pub certified_threshold: usize,
    /// Decoded polynomials `(coeffs_le, full_graph_agreement)` meeting the GS threshold.
    pub decoded_polys: Vec<(Vec<u16>, usize)>,
}

/// Choose `(s, D, ell)` minimizing the certified agreement threshold `floor(D / s) + 1`
/// while keeping the interpolation matrix column count `C <= max_cols`.
/// For `m_points <= 300` (`p <= 257`), searches `s in 1..=3` so planted `alpha = 0.65` is
/// certified across `d in {1, 2, 3}`; for `m_points > 300` (`p >= 509`), `s = 1` Sudan
/// already certifies well below `ceil(n^0.65)` across all `d in {1, 2, 3, 4}` with `27x` smaller RREF!
pub fn select_gs_params(m_points: usize, d: usize, max_cols: usize) -> (usize, usize, usize, usize) {
    let max_s = if m_points <= 300 { 3 } else { 1 };
    let mut best: Option<(usize, usize, usize, usize)> = None; // (threshold, s, D, ell)
    for s in 1..=max_s {
        let eqs_per_pt = s * (s + 1) / 2;
        let num_eqs = m_points * eqs_per_pt;
        // Find minimal D >= d such that C(D, d) > num_eqs
        for big_d in d..=(4 * m_points + 20) {
            let ell = big_d / d;
            let cols = (ell + 1) * (big_d + 1) - d * ell * (ell + 1) / 2;
            if cols > max_cols {
                break;
            }
            if cols > num_eqs {
                let thresh = (big_d / s) + 1;
                if best.is_none_or(|b| thresh < b.0) {
                    best = Some((thresh, s, big_d, ell));
                }
                break;
            }
        }
    }
    if let Some((thresh, s, big_d, ell)) = best {
        return (s, big_d, ell, thresh);
    }
    // Fallback s = 1 without max_cols cap
    let s = 1usize;
    let mut big_d = d;
    loop {
        let ell = big_d / d;
        let cols = (ell + 1) * (big_d + 1) - d * ell * (ell + 1) / 2;
        if cols > m_points {
            return (s, big_d, ell, big_d + 1);
        }
        big_d += 1;
    }
}

#[inline]
const fn binom_small(n: usize, r: usize) -> u64 {
    if r == 0 || r == n {
        1
    } else if r > n {
        0
    } else if r == 1 {
        n as u64
    } else if r == 2 {
        (n * (n - 1) / 2) as u64
    } else {
        // r <= 3 in s <= 3
        let mut num = 1u64;
        let mut den = 1u64;
        let mut i = 0;
        while i < r {
            num *= (n - i) as u64;
            den *= (i + 1) as u64;
            i += 1;
        }
        num / den
    }
}

/// Find one nontrivial right-nullspace vector of an `nrows x ncols` (`ncols > nrows`) matrix
/// over `F_p` (`p <= 2053`) using `u32` lazy-modulo row elimination (`16` lanes per AVX-512
/// vector, `2x` smaller L3 footprint than `u64`, reducing mod `p` once every `900` pivots
/// since `900 * 2052 * 2052 = 3.79e9 < u32::MAX`).
fn find_nullspace_vector_lazy_u32(
    fp: &FpTables,
    mut mat: Vec<u32>,
    nrows: usize,
    ncols: usize,
) -> Vec<u16> {
    let p_u32 = fp.p_u32;
    let mut piv_cols = Vec::with_capacity(nrows);
    let mut free_col = None;
    let mut r_piv = 0usize;

    for col in 0..ncols {
        let mut found = None;
        for r in r_piv..nrows {
            let v = mat[r * ncols + col] % p_u32;
            mat[r * ncols + col] = v;
            if v != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(sel) = found else {
            if free_col.is_none() {
                free_col = Some(col);
            }
            continue;
        };

        if sel != r_piv {
            for c in col..ncols {
                mat.swap(r_piv * ncols + c, sel * ncols + c);
            }
        }
        let piv_val = (mat[r_piv * ncols + col] % p_u32) as u16;
        let inv_piv = fp.inv[piv_val as usize] as u32;
        for c in col..ncols {
            mat[r_piv * ncols + c] = ((mat[r_piv * ncols + c] % p_u32) * inv_piv) % p_u32;
        }

        let (top_half, bot_half) = mat.split_at_mut((r_piv + 1) * ncols);
        let piv_slice = &top_half[r_piv * ncols + col..(r_piv + 1) * ncols];
        let need_periodic_reduce = (r_piv + 1).is_multiple_of(900);

        for r_off in 0..(nrows - 1 - r_piv) {
            let row_slice = &mut bot_half[r_off * ncols + col..(r_off + 1) * ncols];
            let entry = row_slice[0] % p_u32;
            row_slice[0] = 0;
            if entry != 0 {
                let factor = p_u32 - entry;
                for (dst, &src) in row_slice[1..].iter_mut().zip(&piv_slice[1..]) {
                    *dst += factor * src;
                }
            }
            if need_periodic_reduce {
                for dst in &mut row_slice[1..] {
                    *dst %= p_u32;
                }
            }
        }

        piv_cols.push((r_piv, col));
        r_piv += 1;
        if r_piv == nrows {
            for rem_col in (col + 1)..ncols {
                if free_col.is_none() {
                    free_col = Some(rem_col);
                    break;
                }
            }
            break;
        }
    }

    let fcol = free_col.expect("ncols > nrows guarantees at least one free column");
    let mut sol = vec![0u16; ncols];
    sol[fcol] = 1;

    for &(r, pcol) in piv_cols.iter().rev() {
        let mut acc = 0u64;
        for c in (pcol + 1)..=fcol {
            if sol[c] != 0 {
                acc += ((mat[r * ncols + c] % p_u32) as u64) * (sol[c] as u64);
            }
        }
        let rem = (acc % (p_u32 as u64)) as u16;
        sol[pcol] = fp.neg(rem);
    }
    sol
}

/// Represent bivariate polynomial `Q(X, Y) = sum_{j=0}^{ell} Q_j(X) Y^j` where `Q_j` is a vector
/// of `X`-coefficients in little-endian order.
type BivarPoly = Vec<Vec<u16>>;

fn trim_bivar(q: &mut BivarPoly) {
    for qj in q.iter_mut() {
        while qj.last() == Some(&0) {
            qj.pop();
        }
    }
}

/// Divide `Q(X, Y)` by the highest common power `X^r` dividing every `Q_j(X)`.
fn strip_common_x_power(q: &BivarPoly) -> BivarPoly {
    let mut min_val = usize::MAX;
    for qj in q {
        if let Some(pos) = qj.iter().position(|&c| c != 0) {
            min_val = min_val.min(pos);
        }
    }
    if min_val == 0 || min_val == usize::MAX {
        return q.clone();
    }
    q.iter()
        .map(|qj| {
            if qj.len() > min_val {
                qj[min_val..].to_vec()
            } else {
                Vec::new()
            }
        })
        .collect()
}

/// Transform `Q(X, Y) -> Q(X, X * Y + c0)` in `F_p[X][Y]`.
fn shift_and_scale_y(fp: &FpTables, q: &BivarPoly, c0: u16) -> BivarPoly {
    let ell = q.len().saturating_sub(1);
    let max_x_len = q.iter().map(|v| v.len()).max().unwrap_or(0);
    let mut coeffs: Vec<Vec<u16>> = q
        .iter()
        .map(|v| {
            let mut padded = vec![0u16; max_x_len];
            padded[..v.len()].copy_from_slice(v);
            padded
        })
        .collect();

    // Taylor shift in Y by c0: Q(X, Y + c0)
    if c0 != 0 {
        for i in 0..ell {
            for j in (i..ell).rev() {
                let (lo, hi) = coeffs.split_at_mut(j + 1);
                for (dst, &src) in lo[j].iter_mut().zip(&hi[0][..max_x_len]) {
                    let add_term = fp.mul(c0, src);
                    *dst = fp.add(*dst, add_term);
                }
            }
        }
    }

    // Substitute Y -> X * Y: multiply Y^j coefficient polynomial by X^j
    let mut out = Vec::with_capacity(coeffs.len());
    for (j, mut poly_x) in coeffs.into_iter().enumerate() {
        while poly_x.last() == Some(&0) {
            poly_x.pop();
        }
        if poly_x.is_empty() {
            out.push(Vec::new());
        } else {
            let mut shifted = vec![0u16; j + poly_x.len()];
            shifted[j..].copy_from_slice(&poly_x);
            out.push(shifted);
        }
    }
    out
}

/// Recursive Roth-Ruckenstein `F_p[X][Y]` root-finder extracting all `f(X)` of degree `<= d`
/// such that `Q(X, f(X)) == 0`.
fn roth_ruckenstein_recurse(
    fp: &FpTables,
    q: &BivarPoly,
    k: usize,
    d: usize,
    prefix: &mut Vec<u16>,
    out_polys: &mut Vec<Vec<u16>>,
) {
    let stripped = strip_common_x_power(q);
    // Evaluate univariate polynomial g(Y) = stripped(0, Y)
    let g_y: Vec<u16> = stripped
        .iter()
        .map(|qj| qj.first().copied().unwrap_or(0))
        .collect();
    if g_y.iter().all(|&c| c == 0) {
        return;
    }

    // Find all roots c_k in F_p of g_y(c_k) == 0 via Horner evaluation
    for c_val in 0..fp.p {
        let mut acc = 0u16;
        for &coeff in g_y.iter().rev() {
            acc = fp.add(coeff, fp.mul(c_val, acc));
        }
        if acc == 0 {
            prefix.push(c_val);
            if k == d {
                out_polys.push(prefix.clone());
            } else {
                let next_q = shift_and_scale_y(fp, &stripped, c_val);
                roth_ruckenstein_recurse(fp, &next_q, k + 1, d, prefix, out_polys);
            }
            prefix.pop();
        }
    }
}

/// Check exact polynomial identity `Q(X, f(X)) == 0` in `F_p[X]`.
fn verify_bivar_y_root(fp: &FpTables, q: &BivarPoly, f: &[u16]) -> bool {
    let max_deg = q
        .iter()
        .enumerate()
        .filter(|(_, qj)| !qj.is_empty())
        .map(|(j, qj)| (qj.len() - 1) + j * f.len().saturating_sub(1))
        .max()
        .unwrap_or(0);
    // Since max_deg < p is not always guaranteed at p=101, multiply polynomials exactly in F_p[X]!
    let mut f_pow = vec![1u16]; // f(X)^j
    let mut total = vec![0u16; max_deg + 1];

    for (j, qj) in q.iter().enumerate() {
        if j > 0 {
            let mut next_pow = vec![0u16; f_pow.len() + f.len() - 1];
            for (ia, &ca) in f_pow.iter().enumerate() {
                if ca == 0 {
                    continue;
                }
                for (ib, &cb) in f.iter().enumerate() {
                    next_pow[ia + ib] = fp.add(next_pow[ia + ib], fp.mul(ca, cb));
                }
            }
            f_pow = next_pow;
        }
        for (ia, &ca) in qj.iter().enumerate() {
            if ca == 0 {
                continue;
            }
            for (ib, &cb) in f_pow.iter().enumerate() {
                if ia + ib < total.len() {
                    total[ia + ib] = fp.add(total[ia + ib], fp.mul(ca, cb));
                }
            }
        }
    }
    total.into_iter().all(|c| c == 0)
}

#[inline]
pub fn eval_poly_fp(fp: &FpTables, coeffs: &[u16], x: u16) -> u16 {
    let mut acc = 0u16;
    for &c in coeffs.iter().rev() {
        acc = fp.add(c, fp.mul(x, acc));
    }
    acc
}

/// Run full Guruswami-Sudan `(1, d)`-weighted list-decoding on `(xs, logs)` over `F_p`.
pub fn guruswami_sudan_list_decode(
    fp: &FpTables,
    xs: &[u16],
    logs: &[u32],
    d: usize,
) -> GsDecodeResult {
    let m = xs.len();
    let max_cols = if fp.p <= 257 { 950 } else { 2250 };
    let (s, big_d, ell, certified_threshold) = select_gs_params(m, d, max_cols);

    // Enumerate monomials (a, b) with a + d * b <= big_d
    let mut monomials = Vec::new();
    for b in 0..=ell {
        let max_a = big_d - d * b;
        for a in 0..=max_a {
            monomials.push((a, b));
        }
    }
    let ncols = monomials.len();
    let eqs_per_pt = s * (s + 1) / 2;
    let nrows = m * eqs_per_pt;
    assert!(ncols > nrows);

    let max_a_all = big_d;
    let max_b_all = ell;
    let p_u64 = fp.p as u64;

    // Assemble Hasse-derivative interpolation matrix over F_p
    let mut mat = vec![0u32; nrows * ncols];
    let mut x_pows = vec![1u64; max_a_all + 1];
    let mut y_pows = vec![1u64; max_b_all + 1];

    let mut row_idx = 0usize;
    for i in 0..m {
        let xi = xs[i] as u64;
        let yi = ((logs[i] % fp.p_u32) as u16) as u64;
        for a in 1..=max_a_all {
            x_pows[a] = (x_pows[a - 1] * xi) % p_u64;
        }
        for b in 1..=max_b_all {
            y_pows[b] = (y_pows[b - 1] * yi) % p_u64;
        }

        for u in 0..s {
            for v in 0..(s - u) {
                let row = &mut mat[row_idx * ncols..(row_idx + 1) * ncols];
                if u == 0 && v == 0 {
                    for (col, &(a, b)) in monomials.iter().enumerate() {
                        row[col] = ((x_pows[a] * y_pows[b]) % p_u64) as u32;
                    }
                } else {
                    for (col, &(a, b)) in monomials.iter().enumerate() {
                        if a >= u && b >= v {
                            let c_au = binom_small(a, u) % p_u64;
                            let c_bv = binom_small(b, v) % p_u64;
                            let coeff = (c_au * c_bv) % p_u64;
                            let pow_term = (x_pows[a - u] * y_pows[b - v]) % p_u64;
                            row[col] = ((coeff * pow_term) % p_u64) as u32;
                        }
                    }
                }
                row_idx += 1;
            }
        }
    }
    assert_eq!(row_idx, nrows);

    let q_vec = find_nullspace_vector_lazy_u32(fp, mat, nrows, ncols);
    assert!(q_vec.iter().any(|&c| c != 0), "GS interpolation polynomial Q must be nonzero");

    let mut q_bivar: BivarPoly = (0..=ell)
        .map(|b| vec![0u16; big_d - d * b + 1])
        .collect();
    for (col, &(a, b)) in monomials.iter().enumerate() {
        q_bivar[b][a] = q_vec[col];
    }
    trim_bivar(&mut q_bivar);

    let mut raw_candidates = Vec::new();
    let mut prefix = Vec::with_capacity(d + 1);
    roth_ruckenstein_recurse(fp, &q_bivar, 0, d, &mut prefix, &mut raw_candidates);
    raw_candidates.sort_unstable();
    raw_candidates.dedup();

    let mut decoded_polys = Vec::new();
    for cand in raw_candidates {
        if !verify_bivar_y_root(fp, &q_bivar, &cand) {
            continue;
        }
        let mut agree = 0usize;
        for i in 0..m {
            let ki = (logs[i] % fp.p_u32) as u16;
            if eval_poly_fp(fp, &cand, xs[i]) == ki {
                agree += 1;
            }
        }
        if agree >= certified_threshold {
            decoded_polys.push((cand, agree));
        }
    }
    decoded_polys.sort_by_key(|a| std::cmp::Reverse(a.1));

    GsDecodeResult {
        degree_d: d,
        multiplicity_s: s,
        weighted_deg_cap: big_d,
        y_deg_ell: ell,
        certified_threshold,
        decoded_polys,
    }
}
