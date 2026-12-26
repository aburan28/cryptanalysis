#![forbid(unsafe_code)]

use std::collections::BTreeMap;

/// Standard I = 10M field-inversion cost in fmul equivalents for uniform cost accounting.
pub const INV_FMUL_COST: u64 = 10;

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn neg_mod(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn mul_mod_c(a: u64, b: u64, p: u64, fmuls: &mut u64) -> u64 {
    *fmuls += 1;
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn pow_mod_c(mut base: u64, mut exp: u64, p: u64, fmuls: &mut u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod_c(res, base, p, fmuls);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod_c(base, base, p, fmuls);
        }
    }
    res
}

/// Exact modular inverse via extended Euclidean algorithm.
pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = a as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

#[inline]
pub fn inv_mod_c(a: u64, m: u64, fmuls: &mut u64) -> Option<u64> {
    *fmuls += INV_FMUL_COST;
    inv_mod(a, m)
}

/// Deterministic Miller-Rabin primality test exact for all u64.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &sp in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    let bases = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    'witness: for &a in &bases {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

/// Legendre symbol (a/p) in {-1, 0, 1} for odd prime p.
pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) >> 1, p);
    if r == 1 { 1 } else { -1 }
}

/// Exact Tonelli-Shanks square root mod odd prime p, charging fmul count.
pub fn sqrt_mod_c(n: u64, p: u64, fmuls: &mut u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    let ls = pow_mod_c(n, (p - 1) >> 1, p, fmuls);
    if ls != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_c(n, (p + 1) >> 2, p, fmuls));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod_c(z, (p - 1) >> 1, p, fmuls) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod_c(z, q, p, fmuls);
    let mut t = pow_mod_c(n, q, p, fmuls);
    let mut r = pow_mod_c(n, (q + 1) >> 1, p, fmuls);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mul_mod_c(t, t, p, fmuls);
        while tmp != 1 {
            tmp = mul_mod_c(tmp, tmp, p, fmuls);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = mul_mod_c(b, b, p, fmuls);
        }
        m = i;
        c = mul_mod_c(b, b, p, fmuls);
        t = mul_mod_c(t, c, p, fmuls);
        r = mul_mod_c(r, b, p, fmuls);
    }
    Some(r)
}

/// Ordinary least squares linear regression: returns (slope, intercept, slope_se, r2).
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> (f64, f64, f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    assert!(xs.len() >= 2);
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let df = (xs.len() as f64 - 2.0).max(1.0);
    let se = if sxx > 0.0 { (sse / df / sxx).sqrt() } else { 0.0 };
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    (slope, intercept, se, r2)
}

/// Tie-aware ROC-AUC for continuous/discrete score vs binary label in {0, 1}.
/// Returns exact 0.5 when all scores are tied.
pub fn roc_auc(scores: &[u64], labels: &[u8]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(u64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by_key(|&(s, _)| s);
    let mut n_pos = 0u64;
    let mut n_neg = 0u64;
    for &(_, y) in &pairs {
        if y != 0 {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        // Average 1-based rank over [i+1 .. j]
        let avg_rank = (i + 1 + j) as f64 / 2.0;
        let mut pos_in_group = 0u64;
        for &(_, y) in &pairs[i..j] {
            if y != 0 {
                pos_in_group += 1;
            }
        }
        rank_sum_pos += avg_rank * pos_in_group as f64;
        i = j;
    }
    let u_stat = rank_sum_pos - (n_pos as f64 * (n_pos as f64 + 1.0)) / 2.0;
    u_stat / (n_pos as f64 * n_neg as f64)
}

/// Exact discrete mutual information (in bits) + Miller-Madow bias-corrected MI_bc.
/// Returns (mi_raw, mi_bc).
pub fn discrete_mi_bits(xs: &[u64], ys: &[u8]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if xs.is_empty() {
        return (0.0, 0.0);
    }
    let mut cx: BTreeMap<u64, u64> = BTreeMap::new();
    let mut cy: BTreeMap<u8, u64> = BTreeMap::new();
    let mut cxy: BTreeMap<(u64, u8), u64> = BTreeMap::new();
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        *cx.entry(x).or_insert(0) += 1;
        *cy.entry(y).or_insert(0) += 1;
        *cxy.entry((x, y)).or_insert(0) += 1;
    }
    let mut mi = 0.0f64;
    for (&(x, y), &nxy) in &cxy {
        let pxy = nxy as f64 / n;
        let px = cx[&x] as f64 / n;
        let py = cy[&y] as f64 / n;
        mi += pxy * (pxy / (px * py)).log2();
    }
    let kx = cx.len();
    let ky = cy.len();
    let mm_bias = if kx > 1 && ky > 1 {
        ((kx - 1) * (ky - 1)) as f64 / (2.0 * n * std::f64::consts::LN_2)
    } else {
        0.0
    };
    let mi_bc = (mi - mm_bias).max(0.0);
    (mi.max(0.0), mi_bc)
}
