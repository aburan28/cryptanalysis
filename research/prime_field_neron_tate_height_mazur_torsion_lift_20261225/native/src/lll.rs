use crate::bigint::{BigInt, BigRat};

fn dot_rat(a: &[BigRat], b: &[BigRat]) -> BigRat {
    let mut acc = BigRat::zero();
    for (x, y) in a.iter().zip(b.iter()) {
        acc = acc.add(&x.mul(y));
    }
    acc
}

fn dot_int_rat(a: &[BigInt], b: &[BigRat]) -> BigRat {
    let mut acc = BigRat::zero();
    for (x, y) in a.iter().zip(b.iter()) {
        acc = acc.add(&BigRat::from_int(x.clone()).mul(y));
    }
    acc
}

fn gram_schmidt(basis: &[Vec<BigInt>]) -> (Vec<Vec<BigRat>>, Vec<BigRat>) {
    let n = basis.len();
    let m = basis[0].len();
    let mut bstar: Vec<Vec<BigRat>> = Vec::with_capacity(n);
    let mut mu = vec![vec![BigRat::zero(); n]; n];
    let mut norm2 = vec![BigRat::zero(); n];

    for i in 0..n {
        let mut v: Vec<BigRat> = basis[i]
            .iter()
            .map(|x| BigRat::from_int(x.clone()))
            .collect();
        for j in 0..i {
            let num = dot_int_rat(&basis[i], &bstar[j]);
            let mij = num.div(&norm2[j]);
            for t in 0..m {
                v[t] = v[t].sub(&mij.mul(&bstar[j][t]));
            }
            mu[i][j] = mij;
        }
        norm2[i] = dot_rat(&v, &v);
        bstar.push(v);
    }
    (mu, norm2)
}

/// Exact rational-Gram-Schmidt LLL lattice basis reduction (Lovasz delta = 3/4).
pub fn lll_reduce(mut basis: Vec<Vec<BigInt>>) -> Vec<Vec<BigInt>> {
    let n = basis.len();
    if n <= 1 {
        return basis;
    }
    let m = basis[0].len();
    let half = BigRat::new(BigInt::one(), BigInt::from_i64(2));
    let delta = BigRat::new(BigInt::from_i64(3), BigInt::from_i64(4));

    let (mut mu, mut norm2) = gram_schmidt(&basis);
    let mut k = 1usize;
    while k < n {
        for j in (0..k).rev() {
            if mu[k][j].abs() > half {
                let q = mu[k][j].round_nearest();
                if !q.is_zero() {
                    let bj = basis[j].clone();
                    for (bk_t, bj_t) in basis[k].iter_mut().zip(bj.iter()).take(m) {
                        let prod = q.mul(bj_t);
                        *bk_t = bk_t.sub(&prod);
                    }
                    let gs = gram_schmidt(&basis);
                    mu = gs.0;
                    norm2 = gs.1;
                }
            }
        }
        let mu_sq = mu[k][k - 1].mul(&mu[k][k - 1]);
        let lhs = norm2[k].clone();
        let rhs = delta.sub(&mu_sq).mul(&norm2[k - 1]);
        if lhs >= rhs {
            k += 1;
        } else {
            basis.swap(k, k - 1);
            let gs = gram_schmidt(&basis);
            mu = gs.0;
            norm2 = gs.1;
            k = if k > 1 { k - 1 } else { 1 };
        }
    }
    basis
}

/// Exact integer basis of the right nullspace of an integer matrix `rows` (r x c).
/// Returns primitive integer vectors spanning `ker(rows)`.
pub fn integer_nullspace(rows: &[Vec<BigInt>]) -> Vec<Vec<BigInt>> {
    let r = rows.len();
    if r == 0 {
        return Vec::new();
    }
    let c = rows[0].len();
    let mut mat: Vec<Vec<BigRat>> = rows
        .iter()
        .map(|row| row.iter().map(|v| BigRat::from_int(v.clone())).collect())
        .collect();

    let mut pivots = Vec::new();
    let mut rr = 0usize;
    for col in 0..c {
        let piv = (rr..r).find(|&i| !mat[i][col].is_zero());
        let Some(p_idx) = piv else {
            continue;
        };
        mat.swap(rr, p_idx);
        let pv = mat[rr][col].clone();
        for cell in mat[rr].iter_mut().take(c) {
            *cell = cell.div(&pv);
        }
        for i in 0..r {
            if i != rr && !mat[i][col].is_zero() {
                let factor = mat[i][col].clone();
                let piv_row = mat[rr].clone();
                for (cell, piv_cell) in mat[i].iter_mut().zip(piv_row.iter()).take(c) {
                    let sub = factor.mul(piv_cell);
                    *cell = cell.sub(&sub);
                }
            }
        }
        pivots.push(col);
        rr += 1;
        if rr == r {
            break;
        }
    }

    let free_cols: Vec<usize> = (0..c).filter(|col| !pivots.contains(col)).collect();
    let mut ker = Vec::with_capacity(free_cols.len());
    for fc in free_cols {
        let mut v = vec![BigRat::zero(); c];
        v[fc] = BigRat::one();
        for (row_idx, &pc) in pivots.iter().enumerate() {
            v[pc] = mat[row_idx][fc].neg();
        }
        // Clear denominators via LCM
        let mut lcm = BigInt::one();
        for x in &v {
            let g = lcm.gcd(&x.den);
            lcm = lcm.div_exact(&g).mul(&x.den);
        }
        let mut vi: Vec<BigInt> = v
            .iter()
            .map(|x| x.num.mul(&lcm.div_exact(&x.den)))
            .collect();
        // Divide by content GCD
        let mut g = BigInt::zero();
        for x in &vi {
            g = g.gcd(x);
        }
        if !g.is_zero() && !g.is_one() {
            for x in &mut vi {
                *x = x.div_exact(&g);
            }
        }
        ker.push(vi);
    }
    ker
}

pub fn max_vec_bit_len(v: &[BigInt]) -> usize {
    v.iter().map(BigInt::bit_len).max().unwrap_or(0)
}
