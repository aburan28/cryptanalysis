use crate::bigint::BigInt;
use crate::ec::{add_mod, inv_mod, mul_mod, sub_mod};

#[derive(Debug, Clone, Copy)]
pub struct LllStats {
    pub swaps: u64,
    pub reductions: u64,
    pub ops: u64,
}

fn dot_big(a: &[BigInt], b: &[BigInt], ops: &mut u64) -> BigInt {
    let mut acc = BigInt::zero();
    for (x, y) in a.iter().zip(b.iter()) {
        if !x.is_zero() && !y.is_zero() {
            let p = x.mul_ops(y, ops);
            acc = acc.add_ops(&p, ops);
        }
    }
    acc
}

/// Exact arbitrary-precision Cohen Algorithm 2.6.7 (Integral LLL).
/// Zero floating-point operations: maintains exact Gram determinants `d[k]` and
/// exact Gram-Schmidt numerators `lam[i][j]` (`mu_{i,j} = lam[i][j] / d[j+1]`).
pub fn cohen_lll(basis: &mut [Vec<BigInt>], delta_num: u64, delta_den: u64) -> LllStats {
    let n = basis.len();
    if n <= 1 {
        return LllStats {
            swaps: 0,
            reductions: 0,
            ops: 0,
        };
    }
    let m = basis[0].len();
    let mut ops: u64 = 0;
    let mut swaps: u64 = 0;
    let mut reductions: u64 = 0;

    let mut d: Vec<BigInt> = vec![BigInt::zero(); n + 1];
    d[0] = BigInt::one();
    let mut lam: Vec<Vec<BigInt>> = vec![vec![BigInt::zero(); n]; n];

    d[1] = dot_big(&basis[0], &basis[0], &mut ops);
    let mut k_max: usize = 0;
    let mut k: usize = 1;

    while k < n {
        if k > k_max {
            k_max = k;
            for j in 0..=k {
                let mut u = dot_big(&basis[k], &basis[j], &mut ops);
                for i in 0..j {
                    let t1 = d[i + 1].mul_ops(&u, &mut ops);
                    let t2 = lam[k][i].mul_ops(&lam[j][i], &mut ops);
                    let diff = t1.sub_ops(&t2, &mut ops);
                    u = diff.div_exact_ops(&d[i], &mut ops);
                }
                if j < k {
                    lam[k][j] = u;
                } else {
                    d[k + 1] = u;
                }
            }
        }

        // Helper closure-equivalent: REDI(k, l)
        let redi = |k_idx: usize,
                    l_idx: usize,
                    basis: &mut [Vec<BigInt>],
                    lam: &mut [Vec<BigInt>],
                    d: &[BigInt],
                    ops: &mut u64,
                    reductions: &mut u64| {
            if lam[k_idx][l_idx].twice_abs_gt(&d[l_idx + 1]) {
                let q = BigInt::round_div_ops(&lam[k_idx][l_idx], &d[l_idx + 1], ops);
                if !q.is_zero() {
                    let src_basis = basis[l_idx].clone();
                    for (dst, src) in basis[k_idx][..m].iter_mut().zip(&src_basis[..m]) {
                        if !src.is_zero() {
                            let qb = q.mul_ops(src, ops);
                            *dst = dst.sub_ops(&qb, ops);
                        }
                    }
                    let qd = q.mul_ops(&d[l_idx + 1], ops);
                    lam[k_idx][l_idx] = lam[k_idx][l_idx].sub_ops(&qd, ops);
                    let src_lam = lam[l_idx][..l_idx].to_vec();
                    for (dst, src) in lam[k_idx][..l_idx].iter_mut().zip(&src_lam) {
                        if !src.is_zero() {
                            let ql = q.mul_ops(src, ops);
                            *dst = dst.sub_ops(&ql, ops);
                        }
                    }
                    *reductions += 1;
                }
            }
        };

        redi(k, k - 1, basis, &mut lam, &d, &mut ops, &mut reductions);

        // Lovasz condition: delta_den * (d[k+1] * d[k-1] + lam[k][k-1]^2) >= delta_num * d[k]^2
        let dk1_dkm1 = d[k + 1].mul_ops(&d[k - 1], &mut ops);
        let lam_sq = lam[k][k - 1].mul_ops(&lam[k][k - 1], &mut ops);
        let lhs_inner = dk1_dkm1.add_ops(&lam_sq, &mut ops);
        let lhs = lhs_inner.mul_u64_ops(delta_den, &mut ops);
        let dk_sq = d[k].mul_ops(&d[k], &mut ops);
        let rhs = dk_sq.mul_u64_ops(delta_num, &mut ops);

        if lhs < rhs {
            // SWAPI(k)
            basis.swap(k, k - 1);
            let (head, tail) = lam.split_at_mut(k);
            for (a, b) in head[k - 1][..(k - 1)].iter_mut().zip(&mut tail[0][..(k - 1)]) {
                std::mem::swap(a, b);
            }
            let lam_kk = lam[k][k - 1].clone();
            let big_b = lhs_inner.div_exact_ops(&d[k], &mut ops);
            for lam_row in lam.iter_mut().take(k_max + 1).skip(k + 1) {
                let t = lam_row[k].clone();
                let num1 = d[k + 1]
                    .mul_ops(&lam_row[k - 1], &mut ops)
                    .sub_ops(&lam_kk.mul_ops(&t, &mut ops), &mut ops);
                let new_lik = num1.div_exact_ops(&d[k], &mut ops);
                let num2 = big_b
                    .mul_ops(&t, &mut ops)
                    .add_ops(&lam_kk.mul_ops(&new_lik, &mut ops), &mut ops);
                let new_likm1 = num2.div_exact_ops(&d[k + 1], &mut ops);
                lam_row[k] = new_lik;
                lam_row[k - 1] = new_likm1;
            }
            d[k] = big_b;
            swaps += 1;
            if k > 1 {
                k -= 1;
            }
        } else {
            if k >= 2 {
                for l in (0..=(k - 2)).rev() {
                    redi(k, l, basis, &mut lam, &d, &mut ops, &mut reductions);
                }
            }
            k += 1;
        }
    }

    LllStats {
        swaps,
        reductions,
        ops,
    }
}

/// Independent from-scratch verifier that a basis is exact LLL-reduced for `(delta_num, delta_den)`.
pub fn verify_lll_reduced(basis: &[Vec<BigInt>], delta_num: u64, delta_den: u64) -> bool {
    let n = basis.len();
    if n <= 1 {
        return true;
    }
    let mut ops = 0u64;
    let mut d = vec![BigInt::zero(); n + 1];
    d[0] = BigInt::one();
    let mut lam = vec![vec![BigInt::zero(); n]; n];
    for k in 0..n {
        for j in 0..=k {
            let mut u = dot_big(&basis[k], &basis[j], &mut ops);
            for i in 0..j {
                let t1 = d[i + 1].mul_ops(&u, &mut ops);
                let t2 = lam[k][i].mul_ops(&lam[j][i], &mut ops);
                u = t1.sub_ops(&t2, &mut ops).div_exact_ops(&d[i], &mut ops);
            }
            if j < k {
                lam[k][j] = u;
            } else {
                if u <= BigInt::zero() {
                    return false;
                }
                d[k + 1] = u;
            }
        }
    }
    for (i, lam_row) in lam.iter().enumerate().take(n) {
        for (j, entry) in lam_row.iter().enumerate().take(i) {
            if entry.twice_abs_gt(&d[j + 1]) {
                return false;
            }
        }
    }
    for k in 1..n {
        let lhs_inner = d[k + 1]
            .mul_ops(&d[k - 1], &mut ops)
            .add_ops(&lam[k][k - 1].mul_ops(&lam[k][k - 1], &mut ops), &mut ops);
        let lhs = lhs_inner.mul_u64_ops(delta_den, &mut ops);
        let rhs = d[k].mul_ops(&d[k], &mut ops).mul_u64_ops(delta_num, &mut ops);
        if lhs < rhs {
            return false;
        }
    }
    true
}

#[inline]
pub fn center_mod(v: u64, modulus: u64) -> i64 {
    let r = v % modulus;
    if r > modulus / 2 {
        (r as i128 - modulus as i128) as i64
    } else {
        r as i64
    }
}

/// Construct an exact full-rank `m x m` integer lattice basis of
/// `L^perp(rows) = { v in Z^m : rows * v == 0 mod modulus }` of determinant `modulus^r`
/// (requires `rows` to have full row-rank `r` mod prime `modulus`).
pub fn build_mod_orth_basis(rows: &[Vec<u64>], modulus: u64) -> Option<Vec<Vec<BigInt>>> {
    let r = rows.len();
    if r == 0 {
        return None;
    }
    let m = rows[0].len();
    if r >= m {
        return None;
    }
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .map(|row| row.iter().map(|&v| v % modulus).collect())
        .collect();

    let mut pivots: Vec<usize> = Vec::with_capacity(r);
    let mut cur_row = 0usize;
    for col in 0..m {
        if cur_row == r {
            break;
        }
        let mut piv_row = None;
        for (rr, row) in mat.iter().enumerate().skip(cur_row) {
            if row[col] != 0 {
                piv_row = Some(rr);
                break;
            }
        }
        let Some(pr) = piv_row else {
            continue;
        };
        mat.swap(cur_row, pr);
        let inv = inv_mod(mat[cur_row][col], modulus)?;
        for val in &mut mat[cur_row] {
            *val = mul_mod(*val, inv, modulus);
        }
        for rr in 0..r {
            if rr == cur_row {
                continue;
            }
            let factor = mat[rr][col];
            if factor != 0 {
                let piv_row_vals = mat[cur_row].clone();
                for (dst, &src) in mat[rr][..m].iter_mut().zip(&piv_row_vals[..m]) {
                    let sub = mul_mod(factor, src, modulus);
                    *dst = sub_mod(*dst, sub, modulus);
                }
            }
        }
        pivots.push(col);
        cur_row += 1;
    }
    if pivots.len() != r {
        return None;
    }

    let mut is_pivot = vec![false; m];
    for &p in &pivots {
        is_pivot[p] = true;
    }

    let mut basis: Vec<Vec<BigInt>> = Vec::with_capacity(m);
    // Pivot rows: modulus * e_{p_j}
    for &p in &pivots {
        let mut row = vec![BigInt::zero(); m];
        row[p] = BigInt::from_u64(modulus);
        basis.push(row);
    }
    // Free-column rows: e_f + sum_j center(-mat[j][f] mod M) * e_{p_j}
    for f in 0..m {
        if is_pivot[f] {
            continue;
        }
        let mut row = vec![BigInt::zero(); m];
        row[f] = BigInt::one();
        for (j, &p) in pivots.iter().enumerate() {
            let neg_c = if mat[j][f] == 0 {
                0
            } else {
                modulus - mat[j][f]
            };
            row[p] = BigInt::from_i64(center_mod(neg_c, modulus));
        }
        basis.push(row);
    }

    // Verify exact orthogonality on initial basis
    debug_assert!(basis.iter().all(|v| {
        rows.iter().all(|row| {
            let mut acc = 0u64;
            for (vi, &ri) in v.iter().zip(row.iter()) {
                let vr = vi.rem_u64_euclid(modulus);
                acc = add_mod(acc, mul_mod(vr, ri % modulus, modulus), modulus);
            }
            acc == 0
        })
    }));

    Some(basis)
}

/// Check exact F_p orthogonality of a BigInt vector against a set of rows mod `modulus`.
pub fn is_orth_mod(v: &[BigInt], rows: &[Vec<u64>], modulus: u64) -> bool {
    rows.iter().all(|row| {
        let mut acc = 0u64;
        for (vi, &ri) in v.iter().zip(row.iter()) {
            let vr = vi.rem_u64_euclid(modulus);
            acc = add_mod(acc, mul_mod(vr, ri % modulus, modulus), modulus);
        }
        acc == 0
    })
}

/// Euclidean norm of a BigInt vector as f64.
pub fn vec_l2_norm(v: &[BigInt]) -> f64 {
    let mut sum = 0.0_f64;
    for x in v {
        let xf = x.to_f64();
        sum += xf * xf;
    }
    sum.sqrt()
}
