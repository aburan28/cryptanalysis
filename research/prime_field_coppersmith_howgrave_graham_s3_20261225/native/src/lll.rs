use crate::bigint::BigInt;

#[derive(Clone, Debug)]
pub struct LllStats {
    pub swaps: usize,
    pub vec_ops: usize,
    pub scalar_ops: usize,
    pub hit_max_swaps: bool,
}

fn compute_gs(basis: &[Vec<BigInt>]) -> (Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<f64>) {
    let n = basis.len();
    let m = basis[0].len();
    // Global bit-shift so f64 never overflows or underflows during Gram-Schmidt.
    let mut max_bits = 0usize;
    for row in basis {
        for x in row {
            let b = x.bit_len();
            if b > max_bits {
                max_bits = b;
            }
        }
    }
    let shift = max_bits.saturating_sub(200);
    let mut bf = vec![vec![0.0f64; m]; n];
    for i in 0..n {
        for j in 0..m {
            bf[i][j] = basis[i][j].to_f64_shifted(shift);
        }
    }
    let mut ortho = vec![vec![0.0f64; m]; n];
    let mut mu = vec![vec![0.0f64; n]; n];
    let mut norm2 = vec![0.0f64; n];

    for i in 0..n {
        let mut v = bf[i].clone();
        for j in 0..i {
            if norm2[j] > 1e-300 {
                let mut dot = 0.0;
                for c in 0..m {
                    dot += bf[i][c] * ortho[j][c];
                }
                let mij = dot / norm2[j];
                mu[i][j] = mij;
                for c in 0..m {
                    v[c] -= mij * ortho[j][c];
                }
            }
        }
        let n2: f64 = v.iter().map(|&x| x * x).sum();
        ortho[i] = v;
        norm2[i] = n2;
    }
    (ortho, mu, norm2)
}

/// Exact BigInt-backed stabilized LLL with exponent-normalized f64 Gram-Schmidt
/// and strict `max_swaps` termination guarantee.
pub fn lll_reduce(basis: &mut [Vec<BigInt>], delta: f64, max_swaps: usize) -> LllStats {
    let n = basis.len();
    if n <= 1 {
        return LllStats {
            swaps: 0,
            vec_ops: 0,
            scalar_ops: 0,
            hit_max_swaps: false,
        };
    }
    let m = basis[0].len();
    let (mut _ortho, mut mu, mut norm2) = compute_gs(basis);
    let mut k = 1usize;
    let mut swaps = 0usize;
    let mut vec_ops = 0usize;
    let mut hit_max_swaps = false;

    while k < n {
        if swaps >= max_swaps {
            hit_max_swaps = true;
            break;
        }
        // Multi-pass size reduction for BigInt precision > 53 bits.
        for j in (0..k).rev() {
            for _pass in 0..8 {
                let mij = mu[k][j];
                if !mij.is_finite() || mij.abs() <= 0.5 {
                    break;
                }
                let q_f = mij.round();
                if q_f == 0.0 {
                    break;
                }
                let q_big = if q_f.abs() < 4.5e15 {
                    BigInt::from_i64(q_f as i64)
                } else {
                    // Convert large f64 integer cleanly to BigInt via scaling
                    let sign = if q_f < 0.0 { -1i8 } else { 1i8 };
                    let a = q_f.abs();
                    let exp = a.log2().floor() as i32;
                    let mant = (a * ((52 - exp) as f64).exp2()).round() as u64;
                    let mut val = BigInt::from_u64(mant);
                    if exp > 52 {
                        let sh = (exp - 52) as u32;
                        val = val.mul(&BigInt::from_u64(2).pow_u32(sh));
                    }
                    if sign < 0 {
                        val.negate()
                    } else {
                        val
                    }
                };
                let bj = basis[j].clone();
                for (bk_c, bj_c) in basis[k].iter_mut().zip(bj.iter()) {
                    let sub_term = q_big.mul(bj_c);
                    *bk_c = bk_c.sub(&sub_term);
                }
                vec_ops += 1;
                let gs = compute_gs(basis);
                _ortho = gs.0;
                mu = gs.1;
                norm2 = gs.2;
            }
        }

        let lhs = norm2[k];
        let rhs = (delta - mu[k][k - 1] * mu[k][k - 1]) * norm2[k - 1];
        if lhs >= rhs || norm2[k - 1] <= 1e-300 {
            k += 1;
        } else {
            basis.swap(k, k - 1);
            swaps += 1;
            let gs = compute_gs(basis);
            _ortho = gs.0;
            mu = gs.1;
            norm2 = gs.2;
            k = k.saturating_sub(1).max(1);
        }
    }

    // Sort reduced basis by exact Euclidean norm ascending so h_1, h_2 are shortest.
    basis.sort_by_key(|a| crate::bigint::vec_norm_sq(a));

    LllStats {
        swaps,
        vec_ops,
        scalar_ops: vec_ops * m,
        hit_max_swaps,
    }
}
