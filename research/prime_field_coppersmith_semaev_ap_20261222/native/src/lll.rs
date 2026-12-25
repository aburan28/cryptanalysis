//! Howgrave-Graham shift-polynomial lattice builder, exact BigInt/BigRat LLL,
//! and exact integer small-root extraction for monic degree-2 `f(t) mod p`.

#![forbid(unsafe_code)]

use crate::bigint::BigInt;
use crate::ec::Curve;
use std::cmp::Ordering;

#[derive(Clone, Debug)]
pub struct HgResult {
    pub roots: Vec<i64>,
    pub hg_norm_satisfied: bool,
    #[allow(dead_code)]
    pub shortest_row_norm_sq: BigInt,
    #[allow(dead_code)]
    pub hg_bound_sq: BigInt,
    #[allow(dead_code)]
    pub dim: usize,
    pub lll_ops: u64,
    #[allow(dead_code)]
    pub lll_swaps: u64,
}

fn poly_mul(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![BigInt::zero(); a.len() + b.len() - 1];
    for (i, ai) in a.iter().enumerate() {
        if ai.is_zero() {
            continue;
        }
        for (j, bj) in b.iter().enumerate() {
            if bj.is_zero() {
                continue;
            }
            out[i + j] = out[i + j].add(&ai.mul(bj));
        }
    }
    out
}

fn poly_pow(base: &[BigInt], exp: u32) -> Vec<BigInt> {
    let mut res = vec![BigInt::one()];
    for _ in 0..exp {
        res = poly_mul(&res, base);
    }
    res
}

fn poly_trim(mut p: Vec<BigInt>) -> Vec<BigInt> {
    while let Some(last) = p.last() {
        if last.is_zero() {
            p.pop();
        } else {
            break;
        }
    }
    p
}

pub fn eval_poly_big(cs: &[BigInt], t: i64) -> BigInt {
    let tb = BigInt::from_i64(t);
    let mut acc = BigInt::zero();
    for c in cs.iter().rev() {
        acc = acc.mul(&tb).add(c);
    }
    acc
}

fn eval_poly_f64_norm(cs: &[f64], t: f64) -> f64 {
    let mut acc = 0.0f64;
    for &c in cs.iter().rev() {
        acc = acc * t + c;
    }
    acc
}

fn deriv_f64(cs: &[f64]) -> Vec<f64> {
    if cs.len() <= 1 {
        return Vec::new();
    }
    let mut d = Vec::with_capacity(cs.len() - 1);
    for (i, &c) in cs.iter().enumerate().skip(1) {
        d.push(c * (i as f64));
    }
    d
}

/// Recursive real-root finder on `[-bound, bound]` via Rolle's theorem on the derivative.
fn real_roots_in_interval(cs: &[f64], bound: f64) -> Vec<f64> {
    let n = cs.len();
    if n <= 1 {
        return Vec::new();
    }
    if n == 2 {
        if cs[1].abs() == 0.0 {
            return Vec::new();
        }
        let r = -cs[0] / cs[1];
        if r.abs() <= bound + 1.0 {
            return vec![r];
        }
        return Vec::new();
    }
    let d = deriv_f64(cs);
    let mut crit = real_roots_in_interval(&d, bound + 1.0);
    crit.sort_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));
    let mut pts = Vec::with_capacity(crit.len() + 2);
    pts.push(-bound - 1.0);
    for c in crit {
        if c > -bound - 1.0 && c < bound + 1.0 {
            pts.push(c);
        }
    }
    pts.push(bound + 1.0);

    let mut roots = Vec::new();
    for w in pts.windows(2) {
        let mut lo = w[0];
        let mut hi = w[1];
        let flo = eval_poly_f64_norm(cs, lo);
        let fhi = eval_poly_f64_norm(cs, hi);
        if flo == 0.0 {
            roots.push(lo);
            continue;
        }
        if fhi == 0.0 {
            roots.push(hi);
            continue;
        }
        if flo.is_sign_positive() == fhi.is_sign_positive() {
            continue;
        }
        let mut fl = flo;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let fm = eval_poly_f64_norm(cs, mid);
            if fm == 0.0 || (hi - lo) < 1e-6 {
                lo = mid;
                hi = mid;
                break;
            }
            if fl.is_sign_positive() == fm.is_sign_positive() {
                lo = mid;
                fl = fm;
            } else {
                hi = mid;
            }
        }
        roots.push(0.5 * (lo + hi));
    }
    roots
}

/// Extract all exact integer roots `t` of `h(t)` with `|t| < x_bound`.
pub fn find_exact_int_roots(h_raw: &[BigInt], x_bound: i64) -> Vec<i64> {
    let mut h = poly_trim(h_raw.to_vec());
    if h.is_empty() {
        return Vec::new();
    }
    let mut roots = Vec::new();
    // Factor out powers of t (check root 0).
    let mut zero_deg = 0usize;
    while zero_deg < h.len() && h[zero_deg].is_zero() {
        zero_deg += 1;
    }
    if zero_deg > 0 {
        roots.push(0);
        h = h[zero_deg..].to_vec();
    }
    if h.len() <= 1 {
        return roots;
    }
    if h.len() == 2 {
        // h[0] + h[1] * t = 0
        let num = h[0].negate();
        let (q, r) = num.div_rem(&h[1]);
        if r.is_zero() {
            if let Some(t) = q.to_i64() {
                if t.abs() < x_bound {
                    roots.push(t);
                }
            }
        }
        roots.sort();
        roots.dedup();
        return roots;
    }
    if h.len() == 3 {
        // a*t^2 + b*t + c = 0
        let c = &h[0];
        let b = &h[1];
        let a = &h[2];
        let disc = b.mul(b).sub(&a.mul(c).shl_bits(2));
        if let Some(sd) = disc.isqrt() {
            if sd.mul(&sd) == disc {
                let two_a = a.shl_bits(1);
                for cand_num in [b.negate().add(&sd), b.negate().sub(&sd)] {
                    let (q, r) = cand_num.div_rem(&two_a);
                    if r.is_zero() {
                        if let Some(t) = q.to_i64() {
                            if t.abs() < x_bound {
                                roots.push(t);
                            }
                        }
                    }
                }
            }
        }
        roots.sort();
        roots.dedup();
        return roots;
    }

    // General degree >= 3: scale down by max |h_k| and isolate real roots via Rolle's theorem.
    let mut max_bits = 0usize;
    for c in &h {
        max_bits = max_bits.max(c.bit_len());
    }
    let shift = max_bits.saturating_sub(50);
    let cs_f64: Vec<f64> = h.iter().map(|c| c.shr_bits(shift).to_f64()).collect();
    let approx = real_roots_in_interval(&cs_f64, x_bound as f64);
    for r in approx {
        let center = r.round() as i64;
        for delta in -2..=2 {
            let t = center + delta;
            if t.abs() < x_bound && eval_poly_big(&h, t).is_zero() {
                roots.push(t);
            }
        }
    }
    roots.sort();
    roots.dedup();
    roots
}

fn dot_big(a: &[BigInt], b: &[BigInt], ops: &mut u64) -> BigInt {
    let mut acc = BigInt::zero();
    for (ai, bi) in a.iter().zip(b.iter()) {
        if !ai.is_zero() && !bi.is_zero() {
            *ops += (ai.limbs.len().max(1) * bi.limbs.len().max(1)) as u64;
            acc = acc.add(&ai.mul(bi));
        }
    }
    acc
}

fn compute_gso_f64(basis: &[Vec<BigInt>], ops: &mut u64) -> (Vec<Vec<f64>>, Vec<f64>) {
    let n = basis.len();
    let d = basis[0].len();
    let mut b_f64 = vec![vec![0.0f64; d]; n];
    for i in 0..n {
        for c in 0..d {
            b_f64[i][c] = basis[i][c].to_f64();
        }
    }
    let mut b_star = vec![vec![0.0f64; d]; n];
    let mut mu = vec![vec![0.0f64; n]; n];
    let mut b_norm = vec![0.0f64; n];
    for i in 0..n {
        b_star[i] = b_f64[i].clone();
        for j in 0..i {
            if b_norm[j] <= 1e-300 {
                continue;
            }
            let mut dp = 0.0f64;
            for c in 0..d {
                dp += b_f64[i][c] * b_star[j][c];
                *ops += 1;
            }
            let m = dp / b_norm[j];
            mu[i][j] = m;
            let (head, tail) = b_star.split_at_mut(i);
            for (bi_c, bj_c) in tail[0].iter_mut().zip(head[j].iter()).take(d) {
                *bi_c -= m * *bj_c;
            }
        }
        let mut ns = 0.0f64;
        for &v in b_star[i].iter().take(d) {
            ns += v * v;
        }
        b_norm[i] = ns;
    }
    (mu, b_norm)
}

/// Exact-basis LLL reduction with `delta = 3/4` using floating-point GSO for
/// unimodular size-reduction coefficients `q` and Lovasz swap decisions.
/// All basis updates, the Howgrave-Graham norm check, and root verifications remain exact `BigInt`.
/// Returns `(ops_count, swap_count)`.
pub fn exact_lll(basis: &mut [Vec<BigInt>]) -> (u64, u64) {
    let n = basis.len();
    let d = basis[0].len();
    let mut ops = 0u64;
    let mut swaps = 0u64;
    let delta = 0.75f64;

    let (mut mu, mut b_norm) = compute_gso_f64(basis, &mut ops);
    let mut k = 1usize;
    let max_iters = 500u64;
    let mut iters = 0u64;
    while k < n && iters < max_iters {
        iters += 1;
        let mut reduced_any = false;
        // Size-reduce basis[k] against basis[j] for j = k-1 down to 0.
        for j in (0..k).rev() {
            let mu_kj = mu[k][j];
            if mu_kj.abs() > 0.500001 {
                let q_f64 = mu_kj.round();
                if q_f64.is_finite() && q_f64 != 0.0 && q_f64.abs() < (1i64 << 52) as f64 {
                    let q = BigInt::from_i64(q_f64 as i64);
                    let (head, tail) = basis.split_at_mut(k);
                    for (bk_c, bj_c) in tail[0].iter_mut().zip(head[j].iter()).take(d) {
                        if !bj_c.is_zero() {
                            ops += (q.limbs.len().max(1) * bj_c.limbs.len().max(1)) as u64;
                            let prod = q.mul(bj_c);
                            *bk_c = bk_c.sub(&prod);
                        }
                    }
                    reduced_any = true;
                    mu[k][j] -= q_f64;
                    let (mu_head, mu_tail) = mu.split_at_mut(k);
                    for (mkl, mjl) in mu_tail[0].iter_mut().zip(mu_head[j].iter()).take(j) {
                        *mkl -= q_f64 * *mjl;
                    }
                }
            }
        }
        if reduced_any {
            let (new_mu, new_norm) = compute_gso_f64(basis, &mut ops);
            mu = new_mu;
            b_norm = new_norm;
        }

        // Lovasz condition: b_norm[k] >= (delta - mu[k][k-1]^2) * b_norm[k-1]
        let mu_prev = mu[k][k - 1];
        if b_norm[k] < (delta - mu_prev * mu_prev) * b_norm[k - 1] {
            basis.swap(k, k - 1);
            swaps += 1;
            let (new_mu, new_norm) = compute_gso_f64(basis, &mut ops);
            mu = new_mu;
            b_norm = new_norm;
            k = k.saturating_sub(1).max(1);
        } else {
            k += 1;
        }
    }
    (ops, swaps)
}

/// Build the Howgrave-Graham shift lattice for monic degree-2 `f(t) = t^2 + a1*t + a0 mod p`,
/// reduce it via exact LLL, verify the Howgrave-Graham norm bound, and extract verified small roots
/// `|t_0| < x_bound`.
pub fn howgrave_graham_solve_quad(
    curve: &Curve,
    a1: u64,
    a0: u64,
    x_bound: i64,
    m: u32,
    t_shift: u32,
) -> HgResult {
    let df = 2usize;
    let dim = (m as usize) * df + (t_shift as usize);
    let p_big = BigInt::from_u64(curve.p);
    let x_big = BigInt::from_i64(x_bound);

    // Center coefficients in (-p/2, p/2] to keep initial vectors small.
    let center = |u: u64| -> BigInt {
        if u > curve.p / 2 {
            BigInt::from_i128(u as i128 - curve.p as i128)
        } else {
            BigInt::from_u64(u)
        }
    };
    let f_poly = vec![center(a0), center(a1), BigInt::one()];

    let mut x_pows = Vec::with_capacity(dim);
    let mut cur_x = BigInt::one();
    for _ in 0..dim {
        x_pows.push(cur_x.clone());
        cur_x = cur_x.mul(&x_big);
    }

    let mut basis = Vec::with_capacity(dim);
    for i in 0..m {
        let p_pow = p_big.pow_u32(m - i);
        let f_pow = poly_pow(&f_poly, i);
        for j in 0..df {
            let mut row = vec![BigInt::zero(); dim];
            for (deg, coeff) in f_pow.iter().enumerate() {
                let col = deg + j;
                if col < dim {
                    row[col] = coeff.mul(&p_pow).mul(&x_pows[col]);
                }
            }
            basis.push(row);
        }
    }
    let f_m = poly_pow(&f_poly, m);
    for j in 0..t_shift as usize {
        let mut row = vec![BigInt::zero(); dim];
        for (deg, coeff) in f_m.iter().enumerate() {
            let col = deg + j;
            if col < dim {
                row[col] = coeff.mul(&x_pows[col]);
            }
        }
        basis.push(row);
    }

    let (mut lll_ops, lll_swaps) = exact_lll(&mut basis);

    let pm = p_big.pow_u32(m);
    let hg_bound_sq = pm.mul(&pm);

    // Find shortest nonzero row and collect exact verified roots across reduced rows.
    let mut shortest_sq: Option<BigInt> = None;
    let mut roots = Vec::new();
    let mut hg_ok = false;

    for row in &basis {
        let nsq = dot_big(row, row, &mut lll_ops);
        if nsq.is_zero() {
            continue;
        }
        if shortest_sq
            .as_ref()
            .is_none_or(|best| nsq.cmp_val(best) == Ordering::Less)
        {
            shortest_sq = Some(nsq.clone());
        }
        let scaled_nsq = nsq.mul_u32(dim as u32);
        if scaled_nsq.cmp_val(&hg_bound_sq) == Ordering::Less {
            hg_ok = true;
        }

        // Unscale column k by X^k.
        let mut h_poly = Vec::with_capacity(dim);
        for k in 0..dim {
            if row[k].is_zero() {
                h_poly.push(BigInt::zero());
            } else {
                h_poly.push(row[k].div_exact(&x_pows[k]));
            }
        }
        for t in find_exact_int_roots(&h_poly, x_bound) {
            if curve.eval_monic_quad(a1, a0, t) == 0 {
                roots.push(t);
            }
        }
    }

    roots.sort();
    roots.dedup();

    HgResult {
        roots,
        hg_norm_satisfied: hg_ok,
        shortest_row_norm_sq: shortest_sq.unwrap_or_else(BigInt::zero),
        hg_bound_sq,
        dim,
        lll_ops,
        lll_swaps,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::OpCounter;

    #[test]
    fn test_howgrave_graham_planted_small_root() {
        let c = Curve {
            p: 65521,
            a: 1,
            b: 35,
            order: 65761,
        };
        let g = c.find_generator();
        let mut ops = OpCounter::default();
        let p1 = c.scalar_mul(g, 314, &mut ops);
        let p2 = c.scalar_mul(g, 2718, &mut ops);
        let p3 = c.sub(p2, p1, &mut ops);
        if let (
            Point::Affine { x: x1, .. },
            Point::Affine { x: x2, .. },
            Point::Affine { x: x3, .. },
        ) = (p1, p2, p3)
        {
            let d = 29u64;
            let t0 = -9i64; // |t0| < 65521^0.25 = 15.99
            let x_bound = 16i64;
            let x0 = c.norm(x3 as i128 - (t0 as i128) * (d as i128));
            let (a1, a0) = c.s3_ap_monic(x1, x2, x0, d, &mut ops).unwrap();
            let res = howgrave_graham_solve_quad(&c, a1, a0, x_bound, 2, 1);
            assert!(res.hg_norm_satisfied, "HG norm bound should hold at beta=0.25");
            assert!(res.roots.contains(&t0), "must recover exact planted root {t0}, got {:?}", res.roots);
        } else {
            panic!("unexpected infinity");
        }
    }

    use crate::ec::Point;
}
