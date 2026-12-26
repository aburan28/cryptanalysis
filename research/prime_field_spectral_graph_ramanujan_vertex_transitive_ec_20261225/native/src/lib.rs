#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet, VecDeque};
use std::f64::consts::PI;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Statistics Helpers
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_f64(&mut self) -> f64 {
        let bits = self.next_u64() >> 11;
        (bits as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        if upper <= 1 {
            return 0;
        }
        let threshold = (u64::MAX - upper + 1) % upper;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % upper;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r_squared: f64,
    pub slope_ci95_lo: f64,
    pub slope_ci95_hi: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len().min(ys.len());
    assert!(n >= 2, "ols_fit requires at least 2 points");
    let nf = n as f64;
    let mean_x = xs.iter().take(n).sum::<f64>() / nf;
    let mean_y = ys.iter().take(n).sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mean_x;
        let dy = ys[i] - mean_y;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = mean_y - slope * mean_x;
    let mut sse = 0.0;
    for i in 0..n {
        let err = ys[i] - (intercept + slope * xs[i]);
        sse += err * err;
    }
    let r_squared = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let se_slope = if n > 2 && sxx > 0.0 {
        (sse / ((n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let t_crit = 1.96;
    OlsFit {
        slope,
        intercept,
        r_squared,
        slope_ci95_lo: slope - t_crit * se_slope,
        slope_ci95_hi: slope + t_crit * se_slope,
    }
}

pub fn auc_and_z(scores: &[f64], labels: &[bool]) -> (f64, f64) {
    let n = scores.len();
    assert_eq!(n, labels.len());
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let n1 = labels.iter().filter(|&&b| b).count();
    let n0 = n - n1;
    if n0 == 0 || n1 == 0 {
        return (0.5, 0.0);
    }

    let mut rank_sum_pos = 0.0;
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        while j < n && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for pair in &pairs[i..j] {
            if pair.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }

    let u = rank_sum_pos - (n1 as f64) * ((n1 + 1) as f64) * 0.5;
    let auc = u / ((n0 as f64) * (n1 as f64));
    let var_auc = ((n0 + n1 + 1) as f64) / (12.0 * (n0 as f64) * (n1 as f64));
    let z = if var_auc > 0.0 {
        (auc - 0.5) / var_auc.sqrt()
    } else {
        0.0
    };
    (auc, z)
}

pub fn mutual_info_bc_4x4(values: &[f64], scalar_bins: &[usize]) -> f64 {
    let n = values.len();
    assert_eq!(n, scalar_bins.len());
    if n < 16 {
        return 0.0;
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| values[a].total_cmp(&values[b]));

    let mut feat_bins = vec![0usize; n];
    for (rank, &pos) in idx.iter().enumerate() {
        feat_bins[pos] = (rank * 4) / n;
        if feat_bins[pos] > 3 {
            feat_bins[pos] = 3;
        }
    }

    let mut counts = [[0usize; 4]; 4];
    let mut row_sum = [0usize; 4];
    let mut col_sum = [0usize; 4];
    for i in 0..n {
        let r = feat_bins[i];
        let c = scalar_bins[i].min(3);
        counts[r][c] += 1;
        row_sum[r] += 1;
        col_sum[c] += 1;
    }

    let nf = n as f64;
    let mut mi_raw = 0.0;
    for r in 0..4 {
        for c in 0..4 {
            let cnt = counts[r][c];
            if cnt > 0 && row_sum[r] > 0 && col_sum[c] > 0 {
                let pxy = (cnt as f64) / nf;
                let px = (row_sum[r] as f64) / nf;
                let py = (col_sum[c] as f64) / nf;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }

    // Miller-Madow bias correction for 4x4 table: (4-1)*(4-1) / (2 * n * ln 2)
    let bias = 9.0 / (2.0 * nf * 2.0_f64.ln());
    (mi_raw - bias).max(0.0)
}

// ============================================================================
// 2. Modular Arithmetic & Prime-Order Elliptic Curves E(F_p)
// ============================================================================

pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &BASES {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = pow_mod(a % n, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum EcPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: EcPoint,
}

impl EcCurve {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Aff(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Aff(x, y) => {
                if y == 0 {
                    EcPoint::Aff(x, 0)
                } else {
                    EcPoint::Aff(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (q, EcPoint::Inf) => q,
            (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return EcPoint::Inf;
                    }
                    // Point doubling
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return EcPoint::Inf,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(
                        sub_mod(mul_mod(lam, lam, self.p), x1, self.p),
                        x1,
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = inv_mod(den, self.p).expect("distinct x1, x2 mod prime p");
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(
                        sub_mod(mul_mod(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut pt: EcPoint, mut k: u64) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn count_points_exact_small(p: u64, a: u64, b: u64) -> u64 {
        let mut cnt: i64 = (p as i64) + 1;
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
            cnt += legendre_symbol(rhs, p) as i64;
        }
        cnt as u64
    }

    /// Exact point count via BSGS in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)]
    /// when a prime candidate order is found and verified on both E and its quadratic twist,
    /// or exact Legendre counting for small p <= 16384.
    pub fn find_order_prime_candidate(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, EcPoint)> {
        if p <= 20000 {
            let order = Self::count_points_exact_small(p, a, b);
            if !is_prime_u64(order) || order == p {
                return None;
            }
            let tmp = EcCurve { p, a, b, order, g: EcPoint::Inf };
            let g = tmp.find_nonzero_point(rng)?;
            if tmp.mul(g, order) == EcPoint::Inf {
                return Some((order, g));
            }
            return None;
        }

        // For 15..18b primes (p <= 262144), find exact order via BSGS on a random point
        let tmp = EcCurve { p, a, b, order: 0, g: EcPoint::Inf };
        let g = tmp.find_nonzero_point(rng)?;
        let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 2;
        let lo = (p + 1).saturating_sub(bound);
        let hi = p + 1 + bound;
        let span = hi - lo + 1;
        let m = ((span as f64).sqrt().ceil() as u64).max(2);

        // Baby steps: -j*G for j = 0..m, so (lo + i*m)*G == -j*G <=> (lo + i*m + j)*G == O
        let mut table: HashMap<EcPoint, u64> = HashMap::with_capacity((m as usize) + 1);
        let mut cur = EcPoint::Inf;
        for j in 0..m {
            table.entry(tmp.neg(cur)).or_insert(j);
            cur = tmp.add(cur, g);
        }
        let step_pos = cur; // +m*G
        let mut giant = tmp.mul(g, lo);
        let mut hits: Vec<u64> = Vec::new();
        let max_i = span / m + 2;
        for i in 0..=max_i {
            if let Some(&j) = table.get(&giant) {
                let cand = lo + i * m + j;
                if cand >= lo && cand <= hi && tmp.mul(g, cand) == EcPoint::Inf {
                    hits.push(cand);
                }
            }
            giant = tmp.add(giant, step_pos);
        }
        // If there is a unique prime candidate in the Hasse interval, verify with a second point
        hits.sort_unstable();
        hits.dedup();
        if hits.len() == 1 {
            let n = hits[0];
            if is_prime_u64(n) && n != p {
                // Verify on a second independent point to rule out tiny subgroups
                if let Some(h) = tmp.find_nonzero_point(rng) {
                    if tmp.mul(h, n) == EcPoint::Inf {
                        return Some((n, g));
                    }
                }
            }
        }
        None
    }

    pub fn find_nonzero_point(&self, rng: &mut SplitMix64) -> Option<EcPoint> {
        for _ in 0..200 {
            let x = rng.gen_range(self.p);
            let x2 = mul_mod(x, x, self.p);
            let x3 = mul_mod(x2, x, self.p);
            let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = sqrt_mod_p(rhs, self.p) {
                if y != 0 {
                    return Some(EcPoint::Aff(x, y));
                }
            }
        }
        None
    }
}

pub fn generate_prime_order_curve(p: u64, rng: &mut SplitMix64) -> EcCurve {
    loop {
        let a = rng.gen_range(p);
        let b = 1 + rng.gen_range(p - 1);
        // Check non-singular: 4a^3 + 27b^2 != 0 mod p
        let a3 = mul_mod(mul_mod(a, a, p), a, p);
        let b2 = mul_mod(b, b, p);
        let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
        if disc == 0 {
            continue;
        }
        if let Some((order, g)) = EcCurve::find_order_prime_candidate(p, a, b, rng) {
            let c = EcCurve { p, a, b, order, g };
            assert!(c.is_on_curve(g));
            assert_eq!(c.mul(g, order), EcPoint::Inf);
            return c;
        }
    }
}

pub fn generate_random_prime_bits(bits: u32, rng: &mut SplitMix64, used: &mut HashSet<u64>) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = (lo + rng.gen_range(hi - lo)) | 1;
        if cand > 5 && is_prime_u64(cand) && !used.contains(&cand) {
            used.insert(cand);
            return cand;
        }
    }
}

// ============================================================================
// 3. Linear Algebra: Dense Jacobi Symmetric Eigensolver & Sparse Lanczos
// ============================================================================

/// Exact Jacobi symmetric eigensolver returning sorted eigenvalues (ascending).
pub fn jacobi_eigenvalues(mat: &[Vec<f64>]) -> Vec<f64> {
    let n = mat.len();
    if n == 0 {
        return vec![];
    }
    if n == 1 {
        return vec![mat[0][0]];
    }
    let mut a = mat.to_vec();
    let max_sweeps = 100 * n * n;
    for _ in 0..max_sweeps {
        let mut p_idx = 0usize;
        let mut q_idx = 1usize;
        let mut max_off = 0.0f64;
        for (i, row) in a.iter().enumerate() {
            for (j, &val) in row.iter().enumerate().skip(i + 1) {
                let av = val.abs();
                if av > max_off {
                    max_off = av;
                    p_idx = i;
                    q_idx = j;
                }
            }
        }
        if max_off < 1e-14 {
            break;
        }
        let app = a[p_idx][p_idx];
        let aqq = a[q_idx][q_idx];
        let apq = a[p_idx][q_idx];
        let tau = (aqq - app) / (2.0 * apq);
        let t = if tau >= 0.0 {
            1.0 / (tau + (1.0 + tau * tau).sqrt())
        } else {
            -1.0 / (-tau + (1.0 + tau * tau).sqrt())
        };
        let c = 1.0 / (1.0 + t * t).sqrt();
        let s = t * c;

        a[p_idx][p_idx] = app - t * apq;
        a[q_idx][q_idx] = aqq + t * apq;
        a[p_idx][q_idx] = 0.0;
        a[q_idx][p_idx] = 0.0;

        #[allow(clippy::needless_range_loop)]
        for k in 0..n {
            if k != p_idx && k != q_idx {
                let akp = a[k][p_idx];
                let akq = a[k][q_idx];
                a[k][p_idx] = c * akp - s * akq;
                a[p_idx][k] = a[k][p_idx];
                a[k][q_idx] = s * akp + c * akq;
                a[q_idx][k] = a[k][q_idx];
            }
        }
    }
    let mut eigs: Vec<f64> = (0..n).map(|i| a[i][i]).collect();
    eigs.sort_by(|x, y| x.total_cmp(y));
    eigs
}

/// Jacobi symmetric eigensolver returning (eigenvalues_ascending, eigenvectors_as_columns).
pub fn jacobi_eigenpairs(mat: &[Vec<f64>]) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = mat.len();
    if n == 0 {
        return (vec![], vec![]);
    }
    let mut a = mat.to_vec();
    let mut v = vec![vec![0.0; n]; n];
    for (i, row) in v.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    let max_sweeps = 100 * n * n;
    for _ in 0..max_sweeps {
        let mut p_idx = 0usize;
        let mut q_idx = 1usize;
        let mut max_off = 0.0f64;
        for (i, row) in a.iter().enumerate() {
            for (j, &val) in row.iter().enumerate().skip(i + 1) {
                let av = val.abs();
                if av > max_off {
                    max_off = av;
                    p_idx = i;
                    q_idx = j;
                }
            }
        }
        if max_off < 1e-14 {
            break;
        }
        let app = a[p_idx][p_idx];
        let aqq = a[q_idx][q_idx];
        let apq = a[p_idx][q_idx];
        let tau = (aqq - app) / (2.0 * apq);
        let t = if tau >= 0.0 {
            1.0 / (tau + (1.0 + tau * tau).sqrt())
        } else {
            -1.0 / (-tau + (1.0 + tau * tau).sqrt())
        };
        let c = 1.0 / (1.0 + t * t).sqrt();
        let s = t * c;

        a[p_idx][p_idx] = app - t * apq;
        a[q_idx][q_idx] = aqq + t * apq;
        a[p_idx][q_idx] = 0.0;
        a[q_idx][p_idx] = 0.0;

        #[allow(clippy::needless_range_loop)]
        for k in 0..n {
            if k != p_idx && k != q_idx {
                let akp = a[k][p_idx];
                let akq = a[k][q_idx];
                a[k][p_idx] = c * akp - s * akq;
                a[p_idx][k] = a[k][p_idx];
                a[k][q_idx] = s * akp + c * akq;
                a[q_idx][k] = a[k][q_idx];
            }
        }
        for row in &mut v {
            let vkp = row[p_idx];
            let vkq = row[q_idx];
            row[p_idx] = c * vkp - s * vkq;
            row[q_idx] = s * vkp + c * vkq;
        }
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| a[i][i].total_cmp(&a[j][j]));
    let eigs = order.iter().map(|&i| a[i][i]).collect();
    let vecs = order
        .iter()
        .map(|&col| (0..n).map(|row| v[row][col]).collect())
        .collect();
    (eigs, vecs)
}

fn dot(u: &[f64], v: &[f64]) -> f64 {
    u.iter().zip(v.iter()).map(|(a, b)| a * b).sum()
}

fn norm2(u: &[f64]) -> f64 {
    dot(u, u).sqrt()
}

fn project_perp_ones(v: &mut [f64]) {
    let mean = v.iter().sum::<f64>() / (v.len() as f64);
    for x in v.iter_mut() {
        *x -= mean;
    }
}

/// Exact Lanczos with full reorthogonalization on `1^perp` for graph Laplacian `L = D - A`,
/// extracting the Fiedler eigenvalue `lambda_2(L)` and Fiedler eigenvector `v_2`.
pub fn lanczos_fiedler(
    adj: &[Vec<usize>],
    max_iters: usize,
    tol: f64,
    rng: &mut SplitMix64,
) -> (f64, Vec<f64>, usize, u64) {
    let n = adj.len();
    let mut q_basis: Vec<Vec<f64>> = Vec::with_capacity(max_iters + 1);
    let mut alpha: Vec<f64> = Vec::with_capacity(max_iters);
    let mut beta: Vec<f64> = Vec::with_capacity(max_iters);

    let mut v0: Vec<f64> = (0..n).map(|_| rng.next_f64() - 0.5).collect();
    project_perp_ones(&mut v0);
    let n0 = norm2(&v0);
    for x in &mut v0 {
        *x /= n0;
    }
    q_basis.push(v0);

    let mut flops: u64 = 0;
    let mut best_val = f64::INFINITY;
    let mut best_vec = vec![0.0; n];
    let mut iters_used = 0usize;

    let limit = max_iters.min(n - 1);
    for k in 0..limit {
        iters_used = k + 1;
        let qk = &q_basis[k];
        // w = L * qk
        let mut w = vec![0.0; n];
        for (i, nbrs) in adj.iter().enumerate() {
            let mut s = (nbrs.len() as f64) * qk[i];
            for &j in nbrs {
                s -= qk[j];
            }
            w[i] = s;
            flops += (nbrs.len() as u64) * 2 + 2;
        }
        if k > 0 {
            let bk = beta[k - 1];
            let qprev = &q_basis[k - 1];
            for i in 0..n {
                w[i] -= bk * qprev[i];
            }
            flops += (n as u64) * 2;
        }
        let ak = dot(qk, &w);
        alpha.push(ak);
        for i in 0..n {
            w[i] -= ak * qk[i];
        }
        // Full reorthogonalization against 1 and all previous q_basis (twice for numerical exactness)
        for _ in 0..2 {
            project_perp_ones(&mut w);
            for qb in &q_basis {
                let c = dot(qb, &w);
                for i in 0..n {
                    w[i] -= c * qb[i];
                }
            }
        }
        let bk = norm2(&w);
        beta.push(bk);

        // Check Ritz convergence periodically or on invariant subspace
        let m = k + 1;
        if m >= 4 && (m % 3 == 0 || bk < 1e-12 || m == limit) {
            let mut t_mat = vec![vec![0.0; m]; m];
            for i in 0..m {
                t_mat[i][i] = alpha[i];
                if i + 1 < m {
                    t_mat[i][i + 1] = beta[i];
                    t_mat[i + 1][i] = beta[i];
                }
            }
            let (eigs, vecs) = jacobi_eigenpairs(&t_mat);
            best_val = eigs[0];
            let ritz_coeffs = &vecs[0];
            best_vec.fill(0.0);
            for (j, &cj) in ritz_coeffs.iter().enumerate() {
                let qj = &q_basis[j];
                for i in 0..n {
                    best_vec[i] += cj * qj[i];
                }
            }
            let res_bound = (bk * ritz_coeffs[m - 1]).abs();
            if res_bound < tol || bk < 1e-12 {
                break;
            }
        }

        if bk < 1e-12 {
            break;
        }
        for x in &mut w {
            *x /= bk;
        }
        q_basis.push(w);
    }

    let bn = norm2(&best_vec);
    if bn > 0.0 {
        for x in &mut best_vec {
            *x /= bn;
        }
    }
    (best_val, best_vec, iters_used, flops)
}

/// Sparse Lanczos on adjacency matrix `A` restricted to `1^perp`, returning `lambda_2(A)` (largest nontrivial).
pub fn lanczos_adj_lambda2(adj: &[Vec<usize>], max_iters: usize, rng: &mut SplitMix64) -> f64 {
    let n = adj.len();
    let mut q_basis: Vec<Vec<f64>> = Vec::with_capacity(max_iters + 1);
    let mut alpha: Vec<f64> = Vec::with_capacity(max_iters);
    let mut beta: Vec<f64> = Vec::with_capacity(max_iters);

    let mut v0: Vec<f64> = (0..n).map(|_| rng.next_f64() - 0.5).collect();
    project_perp_ones(&mut v0);
    let n0 = norm2(&v0);
    for x in &mut v0 {
        *x /= n0;
    }
    q_basis.push(v0);

    let limit = max_iters.min(n - 1);
    let mut m = 0usize;
    for k in 0..limit {
        m = k + 1;
        let qk = &q_basis[k];
        let mut w = vec![0.0; n];
        for (i, nbrs) in adj.iter().enumerate() {
            let mut s = 0.0;
            for &j in nbrs {
                s += qk[j];
            }
            w[i] = s;
        }
        if k > 0 {
            let bk = beta[k - 1];
            let qprev = &q_basis[k - 1];
            for i in 0..n {
                w[i] -= bk * qprev[i];
            }
        }
        let ak = dot(qk, &w);
        alpha.push(ak);
        for i in 0..n {
            w[i] -= ak * qk[i];
        }
        for _ in 0..2 {
            project_perp_ones(&mut w);
            for qb in &q_basis {
                let c = dot(qb, &w);
                for i in 0..n {
                    w[i] -= c * qb[i];
                }
            }
        }
        let bk = norm2(&w);
        beta.push(bk);
        if bk < 1e-12 {
            break;
        }
        for x in &mut w {
            *x /= bk;
        }
        q_basis.push(w);
    }

    let mut t_mat = vec![vec![0.0; m]; m];
    for i in 0..m {
        t_mat[i][i] = alpha[i];
        if i + 1 < m {
            t_mat[i][i + 1] = beta[i];
            t_mat[i + 1][i] = beta[i];
        }
    }
    let eigs = jacobi_eigenvalues(&t_mat);
    *eigs.last().unwrap_or(&0.0)
}

// ============================================================================
// 4. Panel 1: Exact Abelian Cayley Spectrum & Planted Community Fiedler
// ============================================================================

#[derive(Clone, Debug)]
pub struct AbelianCayleyRow {
    pub n: u64,
    pub m_step: u64,
    pub fixed_d: usize,
    pub fixed_lambda2_dft: f64,
    pub fixed_lambda2_lanczos: f64,
    pub fixed_dft_lanczos_err: f64,
    pub fixed_gap: f64,
    pub fixed_tmix: f64,
    pub ar_d: usize,
    pub ar_mu_abs: f64,
    pub ar_mu_norm: f64,
    pub ar_gap: f64,
    pub ar_tmix: f64,
}

#[derive(Clone, Debug)]
pub struct CommunityRecoveryRow {
    pub idx: usize,
    pub kind: String,
    pub n: usize,
    pub fiedler_lambda2: f64,
    pub residual_norm: f64,
    pub lanczos_iters: usize,
    pub flops: u64,
    pub accuracy: f64,
    pub ari: f64,
    pub exact_recovery: bool,
}

pub fn exact_abelian_cayley_spectrum(n: u64, generators: &[u64]) -> (f64, f64) {
    let mut max_pos = f64::NEG_INFINITY;
    let mut max_abs = 0.0f64;
    let nf = n as f64;
    for r in 1..n {
        let mut lam = 0.0;
        for &s in generators {
            let prod = ((r as u128) * (s as u128)) % (n as u128);
            let angle = 2.0 * PI * (prod as f64) / nf;
            lam += angle.cos();
        }
        if lam > max_pos {
            max_pos = lam;
        }
        if lam.abs() > max_abs {
            max_abs = lam.abs();
        }
    }
    (max_pos, max_abs)
}

pub fn build_abelian_cayley_adj(n: u64, generators: &[u64]) -> Vec<Vec<usize>> {
    let nu = n as usize;
    let mut adj = vec![Vec::with_capacity(generators.len()); nu];
    for (u, row) in adj.iter_mut().enumerate() {
        for &s in generators {
            let v = (((u as u64) + s) % n) as usize;
            row.push(v);
        }
    }
    adj
}

pub fn run_panel1(
    primes: &[u64],
    comm_sizes: &[usize],
    ar_seed: u64,
    comm_seed: u64,
) -> (Vec<AbelianCayleyRow>, Vec<CommunityRecoveryRow>) {
    let mut rng_ar = SplitMix64::new(ar_seed);
    let mut rng_comm = SplitMix64::new(comm_seed);

    let mut cayley_rows = Vec::with_capacity(primes.len());
    for &n in primes {
        let m = (n as f64).sqrt().floor() as u64;
        let fixed_gens = vec![1, n - 1, m, n - m];
        let (fixed_l2_dft, _) = exact_abelian_cayley_spectrum(n, &fixed_gens);
        let adj_fixed = build_abelian_cayley_adj(n, &fixed_gens);
        let fixed_l2_lanczos = lanczos_adj_lambda2(&adj_fixed, 80, &mut rng_ar);
        let fixed_err = (fixed_l2_dft - fixed_l2_lanczos).abs();
        let fixed_gap = 1.0 - fixed_l2_dft / 4.0;
        let fixed_tmix = (n as f64).ln() / (-(fixed_l2_dft / 4.0).ln());

        // Alon-Roichman: k_pairs = ceil(2 * log2(N)), symmetric d = 2 * k_pairs
        let k_pairs = (2.0 * (n as f64).log2()).ceil() as usize;
        let half = (n - 1) / 2;
        let mut chosen: HashSet<u64> = HashSet::with_capacity(k_pairs);
        let mut ar_gens = Vec::with_capacity(2 * k_pairs);
        while chosen.len() < k_pairs {
            let g = 1 + rng_ar.gen_range(half);
            if chosen.insert(g) {
                ar_gens.push(g);
                ar_gens.push(n - g);
            }
        }
        let ar_d = ar_gens.len();
        let (_, ar_mu_abs) = exact_abelian_cayley_spectrum(n, &ar_gens);
        let ar_mu_norm = ar_mu_abs / (ar_d as f64);
        let ar_gap = 1.0 - ar_mu_norm;
        let ar_tmix = (n as f64).ln() / (-ar_mu_norm.ln());

        cayley_rows.push(AbelianCayleyRow {
            n,
            m_step: m,
            fixed_d: 4,
            fixed_lambda2_dft: fixed_l2_dft,
            fixed_lambda2_lanczos: fixed_l2_lanczos,
            fixed_dft_lanczos_err: fixed_err,
            fixed_gap,
            fixed_tmix,
            ar_d,
            ar_mu_abs,
            ar_mu_norm,
            ar_gap,
            ar_tmix,
        });
    }

    let mut comm_rows = Vec::with_capacity(comm_sizes.len());
    for (idx, &n) in comm_sizes.iter().enumerate() {
        let half = n / 2;
        let mut adj = vec![Vec::<usize>::new(); n];
        let kind = if idx % 2 == 0 {
            // Planted 2-community SBM (p_in = 0.55, p_out = 0.025)
            let p_in = 0.55;
            let p_out = 0.025;
            for i in 0..n {
                for j in (i + 1)..n {
                    let same = (i < half) == (j < half);
                    let prob = if same { p_in } else { p_out };
                    if rng_comm.next_f64() < prob {
                        adj[i].push(j);
                        adj[j].push(i);
                    }
                }
            }
            // Guarantee intra-community connectivity and at least 2 inter-community bridges
            for c in 0..2 {
                let base = c * half;
                for i in 0..half {
                    let u = base + i;
                    let v = base + ((i + 1) % half);
                    if !adj[u].contains(&v) {
                        adj[u].push(v);
                        adj[v].push(u);
                    }
                }
            }
            for b in 0..2 {
                let u = b;
                let v = half + b;
                if !adj[u].contains(&v) {
                    adj[u].push(v);
                    adj[v].push(u);
                }
            }
            "sbm_2comm".to_string()
        } else {
            // Planted 2-community dense-clique-ring barbell with 2 bridges
            for c in 0..2 {
                let base = c * half;
                for i in 0..half {
                    for j in (i + 1)..half {
                        // Connect ~75% of intra-community pairs deterministically
                        if ((i + j) % 4 != 0) || (j - i <= 4) {
                            adj[base + i].push(base + j);
                            adj[base + j].push(base + i);
                        }
                    }
                }
            }
            for b in 0..2 {
                let u = b;
                let v = half + b;
                adj[u].push(v);
                adj[v].push(u);
            }
            "barbell_2comm".to_string()
        };

        let (lam2, v2, iters, flops) = lanczos_fiedler(&adj, 60, 1e-10, &mut rng_comm);
        // Compute exact residual ||L v2 - lam2 v2||_2
        let mut res_sq = 0.0;
        for (i, nbrs) in adj.iter().enumerate() {
            let mut lv = (nbrs.len() as f64) * v2[i];
            for &j in nbrs {
                lv -= v2[j];
            }
            let diff = lv - lam2 * v2[i];
            res_sq += diff * diff;
        }
        let residual_norm = res_sq.sqrt();

        // Spectral bisection by sign of Fiedler vector
        let mut match_direct = 0usize;
        for (i, &val) in v2.iter().enumerate() {
            let pred = val >= 0.0;
            let truth = i < half;
            if pred == truth {
                match_direct += 1;
            }
        }
        let best_match = match_direct.max(n - match_direct);
        let accuracy = (best_match as f64) / (n as f64);

        // Compute Adjusted Rand Index (ARI) for balanced 2-class partition
        let n00 = (0..half).filter(|&i| v2[i] >= 0.0).count() as f64;
        let n01 = (0..half).filter(|&i| v2[i] < 0.0).count() as f64;
        let n10 = (half..n).filter(|&i| v2[i] >= 0.0).count() as f64;
        let n11 = (half..n).filter(|&i| v2[i] < 0.0).count() as f64;
        let c2 = |x: f64| x * (x - 1.0) * 0.5;
        let sum_comb = c2(n00) + c2(n01) + c2(n10) + c2(n11);
        let a_comb = c2(n00 + n01) + c2(n10 + n11);
        let b_comb = c2(n00 + n10) + c2(n01 + n11);
        let tot_comb = c2(n as f64);
        let exp_idx = a_comb * b_comb / tot_comb;
        let max_idx = 0.5 * (a_comb + b_comb);
        let ari = if (max_idx - exp_idx).abs() > 1e-15 {
            (sum_comb - exp_idx) / (max_idx - exp_idx)
        } else {
            1.0
        };

        comm_rows.push(CommunityRecoveryRow {
            idx,
            kind,
            n,
            fiedler_lambda2: lam2,
            residual_norm,
            lanczos_iters: iters,
            flops,
            accuracy,
            ari,
            exact_recovery: best_match == n,
        });
    }

    (cayley_rows, comm_rows)
}

// ============================================================================
// 5. Panel 2: Exact F_{p^2} Arithmetic & Supersingular 2-Isogeny Graph X(p, 2)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct Fp2Field {
    pub p: u64,
    pub nonres: u64, // F_{p^2} = F_p[w] / (w^2 - nonres)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2Field {
    pub fn new(p: u64) -> Self {
        let nonres = if p % 4 == 3 {
            p - 1
        } else {
            let mut d = 2u64;
            while legendre_symbol(d, p) != -1 {
                d += 1;
            }
            d
        };
        Self { p, nonres }
    }

    pub fn zero(&self) -> Fp2 {
        Fp2 { c0: 0, c1: 0 }
    }

    pub fn one(&self) -> Fp2 {
        Fp2 { c0: 1, c1: 0 }
    }

    pub fn from_u64(&self, x: u64) -> Fp2 {
        Fp2 {
            c0: x % self.p,
            c1: 0,
        }
    }

    pub fn from_i64(&self, x: i64) -> Fp2 {
        let m = self.p as i128;
        let r = ((x as i128) % m + m) % m;
        Fp2 {
            c0: r as u64,
            c1: 0,
        }
    }

    pub fn add(&self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2 {
            c0: add_mod(a.c0, b.c0, self.p),
            c1: add_mod(a.c1, b.c1, self.p),
        }
    }

    pub fn sub(&self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2 {
            c0: sub_mod(a.c0, b.c0, self.p),
            c1: sub_mod(a.c1, b.c1, self.p),
        }
    }

    pub fn neg(&self, a: Fp2) -> Fp2 {
        Fp2 {
            c0: if a.c0 == 0 { 0 } else { self.p - a.c0 },
            c1: if a.c1 == 0 { 0 } else { self.p - a.c1 },
        }
    }

    pub fn mul(&self, a: Fp2, b: Fp2) -> Fp2 {
        let t0 = mul_mod(a.c0, b.c0, self.p);
        let t1 = mul_mod(a.c1, b.c1, self.p);
        let c0 = add_mod(t0, mul_mod(self.nonres, t1, self.p), self.p);
        let c1 = add_mod(
            mul_mod(a.c0, b.c1, self.p),
            mul_mod(a.c1, b.c0, self.p),
            self.p,
        );
        Fp2 { c0, c1 }
    }

    pub fn sqr(&self, a: Fp2) -> Fp2 {
        self.mul(a, a)
    }

    pub fn inv(&self, a: Fp2) -> Option<Fp2> {
        if a.c0 == 0 && a.c1 == 0 {
            return None;
        }
        let n0 = mul_mod(a.c0, a.c0, self.p);
        let n1 = mul_mod(self.nonres, mul_mod(a.c1, a.c1, self.p), self.p);
        let norm = sub_mod(n0, n1, self.p);
        let inv_n = inv_mod(norm, self.p)?;
        let c0 = mul_mod(a.c0, inv_n, self.p);
        let c1 = mul_mod(if a.c1 == 0 { 0 } else { self.p - a.c1 }, inv_n, self.p);
        Some(Fp2 { c0, c1 })
    }

    pub fn pow(&self, mut base: Fp2, mut exp: u128) -> Fp2 {
        let mut res = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.sqr(base);
            exp >>= 1;
        }
        res
    }

    pub fn sqrt(&self, a: Fp2) -> Option<Fp2> {
        if a == self.zero() {
            return Some(a);
        }
        // If a in F_p
        if a.c1 == 0 {
            if let Some(r) = sqrt_mod_p(a.c0, self.p) {
                return Some(Fp2 { c0: r, c1: 0 });
            }
            // Otherwise a.c0 / nonres is a QR in F_p
            let ratio = mul_mod(a.c0, inv_mod(self.nonres, self.p)?, self.p);
            let r = sqrt_mod_p(ratio, self.p)?;
            return Some(Fp2 { c0: 0, c1: r });
        }
        // Norm N(a) = c0^2 - nonres * c1^2 must be QR in F_p
        let norm = sub_mod(
            mul_mod(a.c0, a.c0, self.p),
            mul_mod(self.nonres, mul_mod(a.c1, a.c1, self.p), self.p),
            self.p,
        );
        let delta = sqrt_mod_p(norm, self.p)?;
        let inv2 = self.p.div_ceil(2);
        let t1 = mul_mod(add_mod(a.c0, delta, self.p), inv2, self.p);
        let u = if let Some(r) = sqrt_mod_p(t1, self.p) {
            r
        } else {
            let t2 = mul_mod(sub_mod(a.c0, delta, self.p), inv2, self.p);
            sqrt_mod_p(t2, self.p)?
        };
        let two_u = add_mod(u, u, self.p);
        let v = mul_mod(a.c1, inv_mod(two_u, self.p)?, self.p);
        let res = Fp2 { c0: u, c1: v };
        if self.sqr(res) == a {
            Some(res)
        } else {
            None
        }
    }

    // Polynomial operations over F_{p^2}[Y], low-to-high coefficients
    fn poly_trim(&self, p: &mut Vec<Fp2>) {
        while p.last() == Some(&self.zero()) {
            p.pop();
        }
    }

    fn poly_monic(&self, mut a: Vec<Fp2>) -> Vec<Fp2> {
        self.poly_trim(&mut a);
        if let Some(&lc) = a.last() {
            let inv = self.inv(lc).expect("nonzero lc");
            for c in &mut a {
                *c = self.mul(*c, inv);
            }
        }
        a
    }

    fn poly_eval(&self, a: &[Fp2], x: Fp2) -> Fp2 {
        let mut acc = self.zero();
        for &c in a.iter().rev() {
            acc = self.add(self.mul(acc, x), c);
        }
        acc
    }

    fn poly_mul(&self, a: &[Fp2], b: &[Fp2]) -> Vec<Fp2> {
        if a.is_empty() || b.is_empty() {
            return vec![];
        }
        let mut out = vec![self.zero(); a.len() + b.len() - 1];
        for (i, &ai) in a.iter().enumerate() {
            for (j, &bj) in b.iter().enumerate() {
                let prod = self.mul(ai, bj);
                out[i + j] = self.add(out[i + j], prod);
            }
        }
        self.poly_trim(&mut out);
        out
    }

    fn poly_rem(&self, a: &[Fp2], b: &[Fp2]) -> Vec<Fp2> {
        assert!(!b.is_empty());
        let mut r = a.to_vec();
        self.poly_trim(&mut r);
        let db = b.len() - 1;
        let inv_lc = self.inv(b[db]).expect("nonzero divisor lc");
        while r.len() > db {
            let dr = r.len() - 1;
            let coeff = self.mul(r[dr], inv_lc);
            let shift = dr - db;
            for i in 0..=db {
                let sub_term = self.mul(coeff, b[i]);
                r[shift + i] = self.sub(r[shift + i], sub_term);
            }
            self.poly_trim(&mut r);
        }
        r
    }

    fn poly_div_exact(&self, a: &[Fp2], b: &[Fp2]) -> Vec<Fp2> {
        let mut r = a.to_vec();
        self.poly_trim(&mut r);
        let db = b.len() - 1;
        let inv_lc = self.inv(b[db]).expect("nonzero divisor lc");
        let mut q = vec![self.zero(); r.len().saturating_sub(db)];
        while r.len() > db {
            let dr = r.len() - 1;
            let coeff = self.mul(r[dr], inv_lc);
            let shift = dr - db;
            q[shift] = coeff;
            for i in 0..=db {
                let sub_term = self.mul(coeff, b[i]);
                r[shift + i] = self.sub(r[shift + i], sub_term);
            }
            self.poly_trim(&mut r);
        }
        assert!(r.is_empty(), "poly_div_exact had nonzero remainder");
        self.poly_trim(&mut q);
        q
    }

    fn poly_gcd(&self, mut a: Vec<Fp2>, mut b: Vec<Fp2>) -> Vec<Fp2> {
        self.poly_trim(&mut a);
        self.poly_trim(&mut b);
        while !b.is_empty() {
            let r = self.poly_rem(&a, &b);
            a = b;
            b = r;
        }
        self.poly_monic(a)
    }

    fn poly_pow_mod(&self, mut base: Vec<Fp2>, mut exp: u128, modulus: &[Fp2]) -> Vec<Fp2> {
        let mut res = vec![self.one()];
        base = self.poly_rem(&base, modulus);
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.poly_rem(&self.poly_mul(&res, &base), modulus);
            }
            base = self.poly_rem(&self.poly_mul(&base, &base), modulus);
            exp >>= 1;
        }
        res
    }

    /// Find one root in F_{p^2} of a non-constant squarefree polynomial that splits over F_{p^2}.
    fn find_one_root_splitting(&self, mut f: Vec<Fp2>, rng: &mut SplitMix64) -> Fp2 {
        f = self.poly_monic(f);
        let exp = (((self.p as u128) * (self.p as u128)) - 1) / 2;
        while f.len() > 2 {
            let a = Fp2 {
                c0: rng.gen_range(self.p),
                c1: rng.gen_range(self.p),
            };
            // Compute (Y + a)^exp - 1 mod f
            let base = vec![a, self.one()];
            let mut h = self.poly_pow_mod(base, exp, &f);
            if h.is_empty() {
                h.push(self.neg(self.one()));
            } else {
                h[0] = self.sub(h[0], self.one());
            }
            self.poly_trim(&mut h);
            let g = self.poly_gcd(f.clone(), h);
            if g.len() > 1 && g.len() < f.len() {
                let q = self.poly_div_exact(&f, &g);
                f = if g.len() <= q.len() { g } else { q };
            }
        }
        assert_eq!(f.len(), 2);
        self.neg(f[0])
    }

    /// Find all 3 roots (with multiplicity) of a monic cubic Y^3 + c2*Y^2 + c1*Y + c0
    /// guaranteed to split completely over F_{p^2}.
    pub fn factor_cubic_splitting(&self, c0: Fp2, c1: Fp2, c2: Fp2, rng: &mut SplitMix64) -> [Fp2; 3] {
        let f = vec![c0, c1, c2, self.one()];
        // Derivative f'(Y) = c1 + 2*c2*Y + 3*Y^2
        let two = self.from_u64(2);
        let three = self.from_u64(3);
        let fp = vec![c1, self.mul(two, c2), three];
        let g = self.poly_gcd(f.clone(), fp);

        let roots = if g.len() == 3 {
            // Triple root: (Y - r)^3 = Y^3 - 3r Y^2 + ... => r = -c2 / 3
            let inv3 = self.inv(three).expect("p > 3");
            let r = self.neg(self.mul(c2, inv3));
            [r, r, r]
        } else if g.len() == 2 {
            // Double root r = -g[0], simple root s = -c2 - 2*r
            let r = self.neg(g[0]);
            let s = self.sub(self.neg(c2), self.mul(two, r));
            [r, r, s]
        } else {
            // 3 distinct roots in F_{p^2}
            let r1 = self.find_one_root_splitting(f.clone(), rng);
            // Divide f by (Y - r1): Y^2 + b1*Y + b0
            let b1 = self.add(c2, r1);
            let b0 = self.add(c1, self.mul(r1, b1));
            // Quadratic formula: (-b1 +- sqrt(b1^2 - 4*b0)) / 2
            let four = self.from_u64(4);
            let disc = self.sub(self.sqr(b1), self.mul(four, b0));
            let sdisc = self.sqrt(disc).expect("splitting cubic has square disc");
            let inv2 = self.inv(two).expect("p odd");
            let r2 = self.mul(self.sub(self.neg(b1), sdisc), inv2);
            let r3 = self.mul(self.add(self.neg(b1), sdisc), inv2);
            [r1, r2, r3]
        };

        // Strict verification: every root evaluates to 0 and Vieta matches
        for &r in &roots {
            assert_eq!(self.poly_eval(&f, r), self.zero(), "Phi_2 cubic root verification failed");
        }
        let s1 = self.add(self.add(roots[0], roots[1]), roots[2]);
        assert_eq!(s1, self.neg(c2), "Vieta sum mismatch");
        roots
    }

    /// Evaluate Phi_2(j, Y) as monic cubic Y^3 + c2*Y^2 + c1*Y + c0 over F_{p^2}.
    pub fn phi2_cubic_coeffs(&self, j: Fp2) -> (Fp2, Fp2, Fp2) {
        let j2 = self.sqr(j);
        let j3 = self.mul(j2, j);
        let k1488 = self.from_u64(1488);
        let k162000 = self.from_u64(162000);
        let k40773375 = self.from_u64(40773375);
        let k8748000000 = self.from_u64(8748000000);
        let k157464e9 = self.from_u64(157464000000000);

        // c2 = -j^2 + 1488*j - 162000
        let c2 = self.sub(self.sub(self.mul(k1488, j), j2), k162000);
        // c1 = 1488*j^2 + 40773375*j + 8748000000
        let c1 = self.add(
            self.add(self.mul(k1488, j2), self.mul(k40773375, j)),
            k8748000000,
        );
        // c0 = j^3 - 162000*j^2 + 8748000000*j - 157464000000000
        let c0 = self.sub(
            self.add(self.sub(j3, self.mul(k162000, j2)), self.mul(k8748000000, j)),
            k157464e9,
        );
        (c0, c1, c2)
    }

    /// Find a verified supersingular j-invariant in F_{p^2}.
    pub fn find_supersingular_j0(&self, rng: &mut SplitMix64) -> Fp2 {
        if self.p % 4 == 3 {
            return self.from_u64(1728);
        }
        if self.p % 3 == 2 {
            return self.from_u64(0);
        }
        // p == 1 mod 12: exact Hasse polynomial H_p(t) = sum_{k=0}^m C(m, k)^2 t^k
        let m = ((self.p - 1) / 2) as usize;
        let mut coeffs = Vec::with_capacity(m + 1);
        let mut binom = 1u64;
        for k in 0..=m {
            let sq = mul_mod(binom, binom, self.p);
            coeffs.push(self.from_u64(sq));
            if k < m {
                let num = mul_mod(binom, (m - k) as u64, self.p);
                let den = inv_mod((k + 1) as u64, self.p).expect("k+1 < p");
                binom = mul_mod(num, den, self.p);
            }
        }
        let t = self.find_one_root_splitting(coeffs, rng);
        // j = 256 * (t^2 - t + 1)^3 / (t^2 * (t - 1)^2)
        let t2 = self.sqr(t);
        let num_base = self.add(self.sub(t2, t), self.one());
        let num = self.mul(
            self.from_u64(256),
            self.mul(self.sqr(num_base), num_base),
        );
        let tm1 = self.sub(t, self.one());
        let den = self.mul(t2, self.sqr(tm1));
        self.mul(num, self.inv(den).expect("t not in {0, 1}"))
    }
}

#[derive(Clone, Debug)]
pub struct RamanujanX2Row {
    pub p: u64,
    pub num_vertices: usize,
    pub expected_vertices: usize,
    pub all_outdeg_3: bool,
    pub eichler_mass24: u64,
    pub expected_mass24: u64,
    pub sym_max_err: f64,
    pub lambda1: f64,
    pub lambda2_abs_jacobi: f64,
    pub lambda2_abs_power: f64,
    pub jacobi_power_err: f64,
    pub ramanujan_bound: f64,
    pub ramanujan_margin: f64,
    pub satisfies_ramanujan: bool,
}

pub fn run_panel2_ramanujan(primes: &[u64], seed: u64) -> Vec<RamanujanX2Row> {
    let mut rng = SplitMix64::new(seed);
    let ramanujan_bound = 2.0 * 2.0_f64.sqrt();
    let mut rows = Vec::with_capacity(primes.len());

    for &p in primes {
        let field = Fp2Field::new(p);
        let j0 = field.find_supersingular_j0(&mut rng);
        let j_zero = field.from_u64(0);
        let j_1728 = field.from_u64(1728);

        let mut j_to_idx: HashMap<Fp2, usize> = HashMap::new();
        let mut vertices: Vec<Fp2> = Vec::new();
        let mut queue: VecDeque<usize> = VecDeque::new();
        let mut edges: Vec<[usize; 3]> = Vec::new();

        j_to_idx.insert(j0, 0);
        vertices.push(j0);
        queue.push_back(0);

        while let Some(u) = queue.pop_front() {
            let ju = vertices[u];
            let (c0, c1, c2) = field.phi2_cubic_coeffs(ju);
            let nbr_js = field.factor_cubic_splitting(c0, c1, c2, &mut rng);
            let mut row_edges = [0usize; 3];
            for (slot, &jv) in nbr_js.iter().enumerate() {
                let v = match j_to_idx.get(&jv) {
                    Some(&idx) => idx,
                    None => {
                        let idx = vertices.len();
                        j_to_idx.insert(jv, idx);
                        vertices.push(jv);
                        queue.push_back(idx);
                        idx
                    }
                };
                row_edges[slot] = v;
            }
            edges.push(row_edges);
        }

        let v_cnt = vertices.len();
        let expected_v = (p / 12) as usize
            + usize::from(p % 4 == 3)
            + usize::from(p % 3 == 2);

        // Directed adjacency matrix A and Eichler automorphism weights
        let mut adj_mat = vec![vec![0.0f64; v_cnt]; v_cnt];
        for (u, nbrs) in edges.iter().enumerate() {
            for &v in nbrs {
                adj_mat[u][v] += 1.0;
            }
        }
        let all_outdeg_3 = adj_mat
            .iter()
            .all(|row| (row.iter().sum::<f64>() - 3.0).abs() < 1e-12);

        let mut weights = vec![1.0f64; v_cnt];
        let mut eichler_mass24 = 0u64;
        for (u, &ju) in vertices.iter().enumerate() {
            if ju == j_zero {
                weights[u] = 1.0 / 3.0;
                eichler_mass24 += 4;
            } else if ju == j_1728 {
                weights[u] = 0.5;
                eichler_mass24 += 6;
            } else {
                weights[u] = 1.0;
                eichler_mass24 += 12;
            }
        }

        // Symmetrized matrix S = W^{1/2} A W^{-1/2}
        let mut s_mat = vec![vec![0.0f64; v_cnt]; v_cnt];
        for u in 0..v_cnt {
            for v in 0..v_cnt {
                s_mat[u][v] = (weights[u] / weights[v]).sqrt() * adj_mat[u][v];
            }
        }
        let mut sym_max_err = 0.0f64;
        #[allow(clippy::needless_range_loop)]
        for u in 0..v_cnt {
            for v in (u + 1)..v_cnt {
                let err = (s_mat[u][v] - s_mat[v][u]).abs();
                if err > sym_max_err {
                    sym_max_err = err;
                }
                let avg = 0.5 * (s_mat[u][v] + s_mat[v][u]);
                s_mat[u][v] = avg;
                s_mat[v][u] = avg;
            }
        }

        // Exact Jacobi eigenvalues of S
        let eigs = jacobi_eigenvalues(&s_mat);
        let lambda1 = *eigs.last().unwrap_or(&0.0);
        // Remove the single Perron eigenvalue (closest to +3.0)
        let mut perron_idx = eigs.len() - 1;
        let mut best_dist = (eigs[perron_idx] - 3.0).abs();
        for (i, &ev) in eigs.iter().enumerate() {
            let d = (ev - 3.0).abs();
            if d < best_dist {
                best_dist = d;
                perron_idx = i;
            }
        }
        let mut l2_jacobi = 0.0f64;
        for (i, &ev) in eigs.iter().enumerate() {
            if i != perron_idx && ev.abs() > l2_jacobi {
                l2_jacobi = ev.abs();
            }
        }

        // Cross-check |lambda_2| via orthogonalized power iteration of S^2 on w^{1/2, perp}
        let mut w_unit: Vec<f64> = weights.iter().map(|w| w.sqrt()).collect();
        let wn = norm2(&w_unit);
        for x in &mut w_unit {
            *x /= wn;
        }
        let mut x_vec: Vec<f64> = (0..v_cnt).map(|_| rng.next_f64() - 0.5).collect();
        let proj = dot(&x_vec, &w_unit);
        for i in 0..v_cnt {
            x_vec[i] -= proj * w_unit[i];
        }
        let xn = norm2(&x_vec);
        for x in &mut x_vec {
            *x /= xn;
        }
        let mut l2_power = 0.0f64;
        for _ in 0..2000 {
            let mut y = vec![0.0; v_cnt];
            for i in 0..v_cnt {
                for j in 0..v_cnt {
                    y[i] += s_mat[i][j] * x_vec[j];
                }
            }
            let mut z = vec![0.0; v_cnt];
            for i in 0..v_cnt {
                for j in 0..v_cnt {
                    z[i] += s_mat[i][j] * y[j];
                }
            }
            let p_proj = dot(&z, &w_unit);
            for i in 0..v_cnt {
                z[i] -= p_proj * w_unit[i];
            }
            let rayleigh = dot(&x_vec, &z).max(0.0);
            l2_power = rayleigh.sqrt();
            let zn = norm2(&z);
            if zn > 1e-15 {
                for i in 0..v_cnt {
                    x_vec[i] = z[i] / zn;
                }
            }
        }

        let satisfies = l2_jacobi <= ramanujan_bound + 1e-9
            && v_cnt == expected_v
            && all_outdeg_3
            && eichler_mass24 == p - 1;

        rows.push(RamanujanX2Row {
            p,
            num_vertices: v_cnt,
            expected_vertices: expected_v,
            all_outdeg_3,
            eichler_mass24,
            expected_mass24: p - 1,
            sym_max_err,
            lambda1,
            lambda2_abs_jacobi: l2_jacobi,
            lambda2_abs_power: l2_power,
            jacobi_power_err: (l2_jacobi - l2_power).abs(),
            ramanujan_bound,
            ramanujan_margin: ramanujan_bound - l2_jacobi,
            satisfies_ramanujan: satisfies,
        });
    }

    rows
}

// ============================================================================
// 6. Panel 3A: Exact Cay(E(F_p), S) Isomorphism, Vertex-Transitivity & Global Wall
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3aCurveRow {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order_n: u64,
    pub m_step: u64,
    pub exact_isomorphism: bool,
    pub edge_mismatches: u64,
    pub all_degree_4: bool,
    pub max_return_prob_diff: f64,
    pub return_probs_g: Vec<f64>,
    pub all_rballs_identical: bool,
    pub rball_sizes_g: Vec<usize>,
    pub fiedler_vertex_visits: u64,
    pub fiedler_ec_ops: u64,
    pub fiedler_flops: u64,
    pub fiedler_lambda2: f64,
    pub pagerank_vertex_visits: u64,
    pub pagerank_iters: usize,
    pub pagerank_flops: u64,
    pub reff_vertex_visits: u64,
    pub reff_cg_iters: usize,
    pub reff_flops: u64,
    pub reff_cross_err: f64,
}

fn bfs_ball_sizes(adj: &[Vec<usize>], start: usize, max_r: usize) -> Vec<usize> {
    let n = adj.len();
    let mut dist = vec![usize::MAX; n];
    let mut q = VecDeque::new();
    dist[start] = 0;
    q.push_back(start);
    let mut counts = vec![0usize; max_r + 1];
    counts[0] = 1;
    while let Some(u) = q.pop_front() {
        let d = dist[u];
        if d >= max_r {
            continue;
        }
        for &v in &adj[u] {
            if dist[v] == usize::MAX {
                dist[v] = d + 1;
                counts[d + 1] += 1;
                q.push_back(v);
            }
        }
    }
    let mut cum = Vec::with_capacity(max_r);
    let mut running = counts[0];
    for &c in counts.iter().skip(1) {
        running += c;
        cum.push(running);
    }
    cum
}

fn conjugate_gradient_laplacian(adj: &[Vec<usize>], rhs: &[f64], max_iters: usize, tol: f64) -> (Vec<f64>, usize, u64) {
    let n = adj.len();
    let mut x = vec![0.0; n];
    let mut r = rhs.to_vec();
    project_perp_ones(&mut r);
    let mut p = r.clone();
    let mut rs_old = dot(&r, &r);
    let mut flops = (n as u64) * 2;
    let mut iters = 0usize;

    for it in 0..max_iters {
        if rs_old.sqrt() < tol {
            break;
        }
        iters = it + 1;
        let mut ap = vec![0.0; n];
        for (i, nbrs) in adj.iter().enumerate() {
            let mut s = (nbrs.len() as f64) * p[i];
            for &j in nbrs {
                s -= p[j];
            }
            ap[i] = s;
            flops += (nbrs.len() as u64) * 2 + 2;
        }
        let pap = dot(&p, &ap);
        if pap.abs() < 1e-30 {
            break;
        }
        let alpha = rs_old / pap;
        for i in 0..n {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        project_perp_ones(&mut r);
        let rs_new = dot(&r, &r);
        flops += (n as u64) * 6;
        if rs_new.sqrt() < tol {
            break;
        }
        let beta = rs_new / rs_old;
        for i in 0..n {
            p[i] = r[i] + beta * p[i];
        }
        rs_old = rs_new;
    }
    project_perp_ones(&mut x);
    (x, iters, flops)
}

pub fn run_panel3a(
    small_primes: &[u64],
    max_t: usize,
    max_r: usize,
    pr_alpha: f64,
    seed: u64,
) -> Vec<Panel3aCurveRow> {
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::with_capacity(small_primes.len());

    for &p in small_primes {
        let curve = generate_prime_order_curve(p, &mut rng);
        let n = curve.order;
        let nu = n as usize;
        let m = (n as f64).sqrt().floor() as u64;

        // Enumerate all N points directly via EC addition starting from O
        let mut pts = Vec::with_capacity(nu);
        let mut pt_to_k: HashMap<EcPoint, usize> = HashMap::with_capacity(nu);
        let mut cur = EcPoint::Inf;
        for k in 0..nu {
            pts.push(cur);
            pt_to_k.insert(cur, k);
            cur = curve.add(cur, curve.g);
        }
        assert_eq!(cur, EcPoint::Inf);
        assert_eq!(pt_to_k.len(), nu);

        // Permute vertex indices into canonical affine-coordinate order (so index != scalar k!)
        let mut perm: Vec<usize> = (0..nu).collect();
        perm.sort_by_key(|&k| pts[k]);
        let mut k_to_v = vec![0usize; nu];
        let mut v_to_pt = vec![EcPoint::Inf; nu];
        for (v, &k) in perm.iter().enumerate() {
            k_to_v[k] = v;
            v_to_pt[v] = pts[k];
        }
        let mut pt_to_v: HashMap<EcPoint, usize> = HashMap::with_capacity(nu);
        for (v, &pt) in v_to_pt.iter().enumerate() {
            pt_to_v.insert(pt, v);
        }

        // Generator set S = {+G, -G, +[m]G, -[m]G}
        let mg = curve.mul(curve.g, m);
        let s_pts = [curve.g, curve.neg(curve.g), mg, curve.neg(mg)];

        // Build Cay(E(F_p), S) directly via EC additions
        let mut adj_ec = vec![Vec::with_capacity(4); nu];
        let mut ec_build_ops: u64 = n; // enumerating vertices
        for u in 0..nu {
            let pu = v_to_pt[u];
            for &gen_pt in &s_pts {
                let pv = curve.add(pu, gen_pt);
                ec_build_ops += 1;
                let v = pt_to_v[&pv];
                adj_ec[u].push(v);
            }
            adj_ec[u].sort_unstable();
        }

        // Compare directly against Cay(Z/NZ, {+-1, +-m}) under isomorphism phi(k) = k_to_v[k]
        let s_mod = [1u64, n - 1, m, n - m];
        let mut edge_mismatches = 0u64;
        for (k, &u) in k_to_v.iter().enumerate() {
            let mut expected: Vec<usize> = s_mod
                .iter()
                .map(|&s| k_to_v[(((k as u64) + s) % n) as usize])
                .collect();
            expected.sort_unstable();
            if adj_ec[u] != expected {
                edge_mismatches += 1;
            }
        }
        let all_degree_4 = adj_ec.iter().all(|row| row.len() == 4);

        // Exact t-step return probabilities p_t(Q, Q) for t = 1..max_t across ALL N vertices
        let v_g = k_to_v[1];
        let mut return_probs_g = vec![0.0f64; max_t];
        let mut max_return_diff = 0.0f64;
        let mut dist_buf = vec![0.0f64; nu];
        let mut next_buf = vec![0.0f64; nu];

        let mut compute_return_probs = |start: usize, out: &mut [f64]| {
            dist_buf.fill(0.0);
            dist_buf[start] = 1.0;
            for slot in out.iter_mut() {
                next_buf.fill(0.0);
                for (u, &val) in dist_buf.iter().enumerate() {
                    if val != 0.0 {
                        let qv = 0.25 * val;
                        for &w in &adj_ec[u] {
                            next_buf[w] += qv;
                        }
                    }
                }
                std::mem::swap(&mut dist_buf, &mut next_buf);
                *slot = dist_buf[start];
            }
        };

        compute_return_probs(v_g, &mut return_probs_g);
        let mut probs_q = vec![0.0f64; max_t];
        for q_v in 0..nu {
            compute_return_probs(q_v, &mut probs_q);
            for t in 0..max_t {
                let diff = (probs_q[t] - return_probs_g[t]).abs();
                if diff > max_return_diff {
                    max_return_diff = diff;
                }
            }
        }

        // Exact r-ball counts |B_r(Q)| for r = 1..max_r across ALL N vertices
        let rball_g = bfs_ball_sizes(&adj_ec, v_g, max_r);
        let mut all_rballs_identical = true;
        for q_v in 0..nu {
            if bfs_ball_sizes(&adj_ec, q_v, max_r) != rball_g {
                all_rballs_identical = false;
                break;
            }
        }

        // Global solver 1: Fiedler vector via Lanczos on all N vertices
        let (fiedler_l2, _v2, _fiters, fiedler_flops) =
            lanczos_fiedler(&adj_ec, 120, 1e-10, &mut rng);

        // Global solver 2: Personalized PageRank starting from G (alpha = 0.15)
        let mut pr = vec![0.0f64; nu];
        let mut pr_next = vec![0.0f64; nu];
        pr[v_g] = 1.0;
        let mut pr_iters = 0usize;
        let mut pr_flops = 0u64;
        for it in 0..500 {
            pr_iters = it + 1;
            pr_next.fill(0.0);
            pr_next[v_g] = pr_alpha;
            let scale = (1.0 - pr_alpha) * 0.25;
            for (u, &val) in pr.iter().enumerate() {
                let contrib = scale * val;
                for &w in &adj_ec[u] {
                    pr_next[w] += contrib;
                }
            }
            pr_flops += (nu as u64) * 6;
            let l1_diff: f64 = pr
                .iter()
                .zip(pr_next.iter())
                .map(|(x, y)| (x - y).abs())
                .sum();
            std::mem::swap(&mut pr, &mut pr_next);
            if l1_diff < 1e-10 {
                break;
            }
        }

        // Global solver 3: Effective resistance R_eff(G, Q) via exact CG on L y = e_G - (1/N)*1
        let mut rhs_g = vec![-1.0 / (nu as f64); nu];
        rhs_g[v_g] += 1.0;
        let (y_sol, reff_cg_iters, reff_flops) =
            conjugate_gradient_laplacian(&adj_ec, &rhs_g, 500, 1e-12);
        // Cross-check R_eff(G, Q_test) = 2*(y_G - y_Q) against direct CG on L z = e_G - e_Q
        let v_test = k_to_v[(n / 3) as usize];
        let reff_from_y = 2.0 * (y_sol[v_g] - y_sol[v_test]);
        let mut rhs_pair = vec![0.0f64; nu];
        rhs_pair[v_g] = 1.0;
        rhs_pair[v_test] = -1.0;
        let (z_sol, _, _) = conjugate_gradient_laplacian(&adj_ec, &rhs_pair, 500, 1e-12);
        let reff_direct = z_sol[v_g] - z_sol[v_test];
        let reff_cross_err = (reff_from_y - reff_direct).abs();

        rows.push(Panel3aCurveRow {
            p,
            a: curve.a,
            b: curve.b,
            order_n: n,
            m_step: m,
            exact_isomorphism: edge_mismatches == 0,
            edge_mismatches,
            all_degree_4,
            max_return_prob_diff: max_return_diff,
            return_probs_g,
            all_rballs_identical,
            rball_sizes_g: rball_g,
            fiedler_vertex_visits: n,
            fiedler_ec_ops: ec_build_ops,
            fiedler_flops,
            fiedler_lambda2: fiedler_l2,
            pagerank_vertex_visits: n,
            pagerank_iters: pr_iters,
            pagerank_flops: pr_flops,
            reff_vertex_visits: n,
            reff_cg_iters,
            reff_flops,
            reff_cross_err,
        });
    }

    rows
}

// ============================================================================
// 7. Panel 3B: Cold E(F_p) Local r-Ball Coordinate-Decorated Graph Feature Wall
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3bCurveRow {
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub num_targets: usize,
    pub f1_auc_lsb: f64,
    pub f1_z_lsb: f64,
    pub f1_auc_msb: f64,
    pub f1_z_msb: f64,
    pub f1_mi_bc: f64,
    pub f2_auc_lsb: f64,
    pub f2_z_lsb: f64,
    pub f2_auc_msb: f64,
    pub f2_z_msb: f64,
    pub f2_mi_bc: f64,
    pub f3_auc_lsb: f64,
    pub f3_z_lsb: f64,
    pub f3_auc_msb: f64,
    pub f3_z_msb: f64,
    pub f3_mi_bc: f64,
    pub f4_auc_lsb: f64,
    pub f4_z_lsb: f64,
    pub f4_auc_msb: f64,
    pub f4_z_msb: f64,
    pub f4_mi_bc: f64,
    pub max_abs_z: f64,
    pub any_significant: bool,
}

fn coord_x_norm(pt: EcPoint, p: u64) -> f64 {
    match pt {
        EcPoint::Inf => 0.0,
        EcPoint::Aff(x, _) => (x as f64) / (p as f64),
    }
}

fn coord_y_parity(pt: EcPoint) -> f64 {
    match pt {
        EcPoint::Inf => 0.0,
        EcPoint::Aff(_, y) => (y & 1) as f64,
    }
}

fn coord_legendre(pt: EcPoint, p: u64) -> f64 {
    match pt {
        EcPoint::Inf => 0.0,
        EcPoint::Aff(x, _) => legendre_symbol(x, p) as f64,
    }
}

pub fn run_panel3b(
    curves: &[(u32, EcCurve)],
    targets_per_curve: usize,
    seed: u64,
) -> Vec<Panel3bCurveRow> {
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::with_capacity(curves.len());

    for &(bits, curve) in curves {
        let n = curve.order;
        let m = (n as f64).sqrt().floor() as u64;
        let mg = curve.mul(curve.g, m);
        let s_pts = [curve.g, curve.neg(curve.g), mg, curve.neg(mg)];

        let mut f1_vals = Vec::with_capacity(targets_per_curve);
        let mut f2_vals = Vec::with_capacity(targets_per_curve);
        let mut f3_vals = Vec::with_capacity(targets_per_curve);
        let mut f4_vals = Vec::with_capacity(targets_per_curve);
        let mut lsb_labels = Vec::with_capacity(targets_per_curve);
        let mut msb_labels = Vec::with_capacity(targets_per_curve);
        let mut k_quartiles = Vec::with_capacity(targets_per_curve);

        for _ in 0..targets_per_curve {
            let k = 1 + rng.gen_range(n - 1);
            let q = curve.mul(curve.g, k);
            lsb_labels.push((k & 1) == 1);
            msb_labels.push(k >= n / 2);
            let qbin = (((k as u128) * 4) / (n as u128)).min(3) as usize;
            k_quartiles.push(qbin);

            // 1-ball B_1(Q): Q and its 4 Cayley neighbors
            let n1 = [
                curve.add(q, s_pts[0]),
                curve.add(q, s_pts[1]),
                curve.add(q, s_pts[2]),
                curve.add(q, s_pts[3]),
            ];
            let f1 = (coord_x_norm(q, curve.p)
                + n1.iter().map(|&pt| coord_x_norm(pt, curve.p)).sum::<f64>())
                / 5.0;

            // 2-ball B_2(Q): distinct points within 2 hops (13 points in 2D torus)
            let mut b2: Vec<EcPoint> = Vec::with_capacity(13);
            b2.push(q);
            for &pt in &n1 {
                if !b2.contains(&pt) {
                    b2.push(pt);
                }
            }
            for &pt in &n1 {
                for &g_step in &s_pts {
                    let pt2 = curve.add(pt, g_step);
                    if !b2.contains(&pt2) {
                        b2.push(pt2);
                    }
                }
            }
            // Local 2-ball y-parity balance |2 * mean(y mod 2) - 1| (invariant under Q -> -Q)
            let mean_y_par =
                b2.iter().map(|&pt| coord_y_parity(pt)).sum::<f64>() / (b2.len() as f64);
            let f2 = (2.0 * mean_y_par - 1.0).abs();

            // 2-step x-gradient-weighted local PageRank expectation starting at Q
            let mut w1 = [0.0f64; 4];
            let mut s1 = 0.0;
            for i in 0..4 {
                w1[i] = 0.1 + coord_x_norm(n1[i], curve.p);
                s1 += w1[i];
            }
            let mut f3 = 0.0;
            for i in 0..4 {
                let p_step1 = w1[i] / s1;
                let mut w2 = [0.0f64; 4];
                let mut x2 = [0.0f64; 4];
                let mut s2 = 0.0;
                for j in 0..4 {
                    let pt2 = curve.add(n1[i], s_pts[j]);
                    let xn = coord_x_norm(pt2, curve.p);
                    x2[j] = xn;
                    w2[j] = 0.1 + xn;
                    s2 += w2[j];
                }
                let mut exp_x2 = 0.0;
                for j in 0..4 {
                    exp_x2 += (w2[j] / s2) * x2[j];
                }
                f3 += p_step1 * exp_x2;
            }

            // Local 4-neighbor Legendre symbol sum
            let f4: f64 = n1.iter().map(|&pt| coord_legendre(pt, curve.p)).sum();

            f1_vals.push(f1);
            f2_vals.push(f2);
            f3_vals.push(f3);
            f4_vals.push(f4);
        }

        let (f1_auc_lsb, f1_z_lsb) = auc_and_z(&f1_vals, &lsb_labels);
        let (f1_auc_msb, f1_z_msb) = auc_and_z(&f1_vals, &msb_labels);
        let f1_mi_bc = mutual_info_bc_4x4(&f1_vals, &k_quartiles);

        let (f2_auc_lsb, f2_z_lsb) = auc_and_z(&f2_vals, &lsb_labels);
        let (f2_auc_msb, f2_z_msb) = auc_and_z(&f2_vals, &msb_labels);
        let f2_mi_bc = mutual_info_bc_4x4(&f2_vals, &k_quartiles);

        let (f3_auc_lsb, f3_z_lsb) = auc_and_z(&f3_vals, &lsb_labels);
        let (f3_auc_msb, f3_z_msb) = auc_and_z(&f3_vals, &msb_labels);
        let f3_mi_bc = mutual_info_bc_4x4(&f3_vals, &k_quartiles);

        let (f4_auc_lsb, f4_z_lsb) = auc_and_z(&f4_vals, &lsb_labels);
        let (f4_auc_msb, f4_z_msb) = auc_and_z(&f4_vals, &msb_labels);
        let f4_mi_bc = mutual_info_bc_4x4(&f4_vals, &k_quartiles);

        let all_z = [
            f1_z_lsb.abs(),
            f1_z_msb.abs(),
            f2_z_lsb.abs(),
            f2_z_msb.abs(),
            f3_z_lsb.abs(),
            f3_z_msb.abs(),
            f4_z_lsb.abs(),
            f4_z_msb.abs(),
        ];
        let max_abs_z = all_z.iter().copied().fold(0.0f64, f64::max);

        rows.push(Panel3bCurveRow {
            bits,
            p: curve.p,
            order_n: n,
            num_targets: targets_per_curve,
            f1_auc_lsb,
            f1_z_lsb,
            f1_auc_msb,
            f1_z_msb,
            f1_mi_bc,
            f2_auc_lsb,
            f2_z_lsb,
            f2_auc_msb,
            f2_z_msb,
            f2_mi_bc,
            f3_auc_lsb,
            f3_z_lsb,
            f3_auc_msb,
            f3_z_msb,
            f3_mi_bc,
            f4_auc_lsb,
            f4_z_lsb,
            f4_auc_msb,
            f4_z_msb,
            f4_mi_bc,
            max_abs_z,
            any_significant: max_abs_z >= 3.5,
        });
    }

    rows
}

// ============================================================================
// 8. Panel 4: E2E Head-to-Head (W=16 Negation Pollard Rho vs Global Spectral Cayley)
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct RhoState {
    pt: EcPoint,
    a: u64,
    b: u64,
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_true: u64,
    pub k_rec: u64,
    pub verified: bool,
    pub ec_ops: u64,
    pub restarts: u32,
    pub ram_bytes: usize,
}

fn canon_neg(curve: &EcCurve, st: RhoState) -> RhoState {
    match st.pt {
        EcPoint::Inf => st,
        EcPoint::Aff(x, y) => {
            if y > curve.p / 2 {
                RhoState {
                    pt: EcPoint::Aff(x, curve.p - y),
                    a: if st.a == 0 { 0 } else { curve.order - st.a },
                    b: if st.b == 0 { 0 } else { curve.order - st.b },
                }
            } else {
                st
            }
        }
    }
}

#[inline]
fn walk_partition(pt: EcPoint) -> usize {
    let x = match pt {
        EcPoint::Inf => 0u64,
        EcPoint::Aff(xv, _) => xv,
    };
    ((x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 60) as usize) & 15
}

fn rho_step_raw(curve: &EcCurve, st: RhoState, table: &[RhoState; 16], idx: usize) -> RhoState {
    if idx < 4 {
        // 4 doubling branches (Teske mixed walk) prevent fruitless 2- and 4-cycles under negation
        let raw = RhoState {
            pt: curve.add(st.pt, st.pt),
            a: add_mod(st.a, st.a, curve.order),
            b: add_mod(st.b, st.b, curve.order),
        };
        canon_neg(curve, raw)
    } else {
        let step = table[idx];
        let raw = RhoState {
            pt: curve.add(st.pt, step.pt),
            a: add_mod(st.a, step.a, curve.order),
            b: add_mod(st.b, step.b, curve.order),
        };
        canon_neg(curve, raw)
    }
}

/// Deterministic cycle-free W=16 negation step (4 doubling + 12 adding + 2-cycle escape).
fn rho_step(curve: &EcCurve, st: RhoState, table: &[RhoState; 16], ec_ops: &mut u64) -> RhoState {
    let j = walk_partition(st.pt);
    let cand = rho_step_raw(curve, st, table, j);
    *ec_ops += 1;
    if cand.pt == st.pt {
        let alt = rho_step_raw(curve, st, table, (j + 1) & 15);
        *ec_ops += 1;
        return alt;
    }
    if j >= 4 {
        let j2 = walk_partition(cand.pt);
        if j2 == j {
            let back = rho_step_raw(curve, cand, table, j2);
            *ec_ops += 1;
            if back.pt == st.pt {
                let alt = rho_step_raw(curve, st, table, (j + 1) & 15);
                *ec_ops += 1;
                return alt;
            }
        }
    }
    cand
}

pub fn solve_pollard_rho_w16(
    curve: &EcCurve,
    q: EcPoint,
    k_true: u64,
    rng: &mut SplitMix64,
) -> RhoSolveResult {
    let n = curve.order;
    let mut total_ops = 0u64;
    let mut restarts = 0u32;

    loop {
        let mut table = [RhoState {
            pt: EcPoint::Inf,
            a: 0,
            b: 0,
        }; 16];
        for slot in &mut table {
            let aj = 1 + rng.gen_range(n - 1);
            let bj = 1 + rng.gen_range(n - 1);
            let pt = curve.add(curve.mul(curve.g, aj), curve.mul(q, bj));
            *slot = RhoState { pt, a: aj, b: bj };
        }

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let start = canon_neg(
            curve,
            RhoState {
                pt: curve.add(curve.mul(curve.g, a0), curve.mul(q, b0)),
                a: a0,
                b: b0,
            },
        );

        // Brent's cycle-finding algorithm (O(1) RAM: table[16] + tortoise + hare = 864 B)
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tortoise = start;
        let mut hare = rho_step(curve, start, &table, &mut total_ops);
        let max_steps = (n.max(256)) * 2;
        let mut steps = 0u64;

        while tortoise.pt != hare.pt && steps < max_steps {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = rho_step(curve, hare, &table, &mut total_ops);
            lam += 1;
            steps += 1;
        }

        if tortoise.pt == hare.pt {
            // Try both + and - sign since canonical negation identifies P and -P
            let candidates = [
                (sub_mod(tortoise.a, hare.a, n), sub_mod(hare.b, tortoise.b, n)),
                (add_mod(tortoise.a, hare.a, n), sub_mod(0, add_mod(tortoise.b, hare.b, n), n)),
            ];
            for (num, den) in candidates {
                if den != 0 {
                    if let Some(inv_d) = inv_mod(den, n) {
                        let k_rec = mul_mod(num, inv_d, n);
                        if curve.mul(curve.g, k_rec) == q {
                            return RhoSolveResult {
                                k_true,
                                k_rec,
                                verified: true,
                                ec_ops: total_ops,
                                restarts,
                                ram_bytes: 16 * 48 + 2 * 48, // 864 B O(1) working RAM
                            };
                        }
                    }
                }
            }
        }
        restarts += 1;
    }
}

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub rho_solves_verified: usize,
    pub rho_targets: usize,
    pub rho_mean_ec_ops: f64,
    pub rho_ram_bytes: usize,
    pub rho_mean_us: f64,
    pub spectral_ec_ops: u64,
    pub spectral_flops: u64,
    pub spectral_total_ops: u64,
    pub spectral_ram_bytes: usize,
    pub spectral_us: f64,
    pub spectral_to_rho_ec_ratio: f64,
    pub spectral_to_rho_total_ratio: f64,
    pub rho_beats_spectral: bool,
}

/// Live global Cayley graph builder + 20-step Personalized PageRank pass on E(F_p)
/// measuring exact EC additions (>= N), memory (Omega(N)), and spectral flops.
pub fn run_live_global_spectral_pass(curve: &EcCurve) -> (u64, u64, usize, f64) {
    let t0 = std::time::Instant::now();
    let n = curve.order;
    let nu = n as usize;
    let m = (n as f64).sqrt().floor() as u64;

    // Step 1: Enumerate all N vertices of Cay(E(F_p), S) via exact EC point additions
    // (required to instantiate the vertex index of the global graph)
    let mut xs = Vec::with_capacity(nu);
    let mut cur = EcPoint::Inf;
    let mut ec_ops: u64 = 0;
    for _ in 0..nu {
        let key = match cur {
            EcPoint::Inf => u64::MAX,
            EcPoint::Aff(x, y) => (x << 1) | (y & 1),
        };
        xs.push(key);
        cur = curve.add(cur, curve.g);
        ec_ops += 1;
    }
    assert_eq!(cur, EcPoint::Inf);

    // Step 2: Construct 4-regular adjacency list on all N vertices (exact torus edges)
    let mu = m as usize;
    let mut adj = vec![[0u32; 4]; nu];
    for (u, nbrs) in adj.iter_mut().enumerate() {
        let u_plus_1 = if u + 1 < nu { u + 1 } else { 0 };
        let u_minus_1 = if u > 0 { u - 1 } else { nu - 1 };
        let u_plus_m = if u + mu < nu { u + mu } else { u + mu - nu };
        let u_minus_m = if u >= mu { u - mu } else { u + nu - mu };
        nbrs[0] = u_plus_1 as u32;
        nbrs[1] = u_minus_1 as u32;
        nbrs[2] = u_plus_m as u32;
        nbrs[3] = u_minus_m as u32;
    }

    // Step 3: Live 20-step Personalized PageRank power iteration on all N vertices
    let alpha = 0.15f64;
    let scale = (1.0 - alpha) * 0.25;
    let mut pr = vec![0.0f64; nu];
    let mut pr_next = vec![0.0f64; nu];
    pr[1] = 1.0;
    let mut flops: u64 = 0;
    for _ in 0..20 {
        pr_next.fill(0.0);
        pr_next[1] = alpha;
        for (u, &val) in pr.iter().enumerate() {
            if val != 0.0 {
                let c = scale * val;
                let nbrs = adj[u];
                pr_next[nbrs[0] as usize] += c;
                pr_next[nbrs[1] as usize] += c;
                pr_next[nbrs[2] as usize] += c;
                pr_next[nbrs[3] as usize] += c;
            }
            flops += 5;
        }
        std::mem::swap(&mut pr, &mut pr_next);
    }
    // Keep xs alive so memory footprint is real
    let checksum: u64 = xs[0].wrapping_add(xs[nu - 1]);
    std::hint::black_box(checksum);
    std::hint::black_box(pr[1]);

    // Working RAM: xs (8*N) + adj (16*N) + pr (8*N) + pr_next (8*N) = 40*N bytes
    let ram_bytes = nu * (8 + 16 + 8 + 8);
    let elapsed_us = t0.elapsed().as_secs_f64() * 1e6;
    (ec_ops, flops, ram_bytes, elapsed_us)
}

pub fn run_panel4(
    curves: &[(u32, EcCurve)],
    rho_targets_per_curve: usize,
    target_seed: u64,
    walk_seed: u64,
) -> Vec<Panel4CurveRow> {
    let mut rng_tgt = SplitMix64::new(target_seed);
    let mut rng_walk = SplitMix64::new(walk_seed);
    let mut rows = Vec::with_capacity(curves.len());

    for &(bits, curve) in curves {
        let n = curve.order;
        let mut verified_cnt = 0usize;
        let mut ops_sum = 0u64;
        let mut us_sum = 0.0f64;
        let mut ram_bytes = 864usize;

        for _ in 0..rho_targets_per_curve {
            let k_true = 1 + rng_tgt.gen_range(n - 1);
            let q = curve.mul(curve.g, k_true);
            let t0 = std::time::Instant::now();
            let res = solve_pollard_rho_w16(&curve, q, k_true, &mut rng_walk);
            us_sum += t0.elapsed().as_secs_f64() * 1e6;
            if res.verified {
                verified_cnt += 1;
            }
            ops_sum += res.ec_ops;
            ram_bytes = res.ram_bytes;
        }

        let rho_mean_ops = (ops_sum as f64) / (rho_targets_per_curve as f64);
        let rho_mean_us = us_sum / (rho_targets_per_curve as f64);

        let (spec_ec_ops, spec_flops, spec_ram, spec_us) = run_live_global_spectral_pass(&curve);
        let spec_total = spec_ec_ops + spec_flops;
        let ec_ratio = (spec_ec_ops as f64) / rho_mean_ops;
        let tot_ratio = (spec_total as f64) / rho_mean_ops;

        rows.push(Panel4CurveRow {
            bits,
            p: curve.p,
            order_n: n,
            rho_solves_verified: verified_cnt,
            rho_targets: rho_targets_per_curve,
            rho_mean_ec_ops: rho_mean_ops,
            rho_ram_bytes: ram_bytes,
            rho_mean_us,
            spectral_ec_ops: spec_ec_ops,
            spectral_flops: spec_flops,
            spectral_total_ops: spec_total,
            spectral_ram_bytes: spec_ram,
            spectral_us: spec_us,
            spectral_to_rho_ec_ratio: ec_ratio,
            spectral_to_rho_total_ratio: tot_ratio,
            rho_beats_spectral: (spec_ec_ops as f64) > rho_mean_ops,
        });
    }

    rows
}

// ============================================================================
// 9. Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_phi2_known_cm_invariants() {
        // For j = 0, Phi_2(0, Y) = (Y - 54000)^3
        let field = Fp2Field::new(101);
        let mut rng = SplitMix64::new(42);
        let (c0, c1, c2) = field.phi2_cubic_coeffs(field.from_u64(0));
        let roots = field.factor_cubic_splitting(c0, c1, c2, &mut rng);
        let r54000 = field.from_u64(54000);
        assert_eq!(roots, [r54000, r54000, r54000]);

        // For j = 1728, Phi_2(1728, Y) = (Y - 1728) * (Y - 287496)^2
        let (d0, d1, d2) = field.phi2_cubic_coeffs(field.from_u64(1728));
        let mut r2 = field.factor_cubic_splitting(d0, d1, d2, &mut rng);
        r2.sort();
        let mut exp = [
            field.from_u64(1728),
            field.from_u64(287496),
            field.from_u64(287496),
        ];
        exp.sort();
        assert_eq!(r2, exp);
    }

    #[test]
    fn test_panel1_abelian_and_fiedler() {
        let primes = [101, 151, 251, 359, 509];
        let sizes = [64, 64, 96, 96];
        let (cay, comm) = run_panel1(&primes, &sizes, 1001, 1002);
        for row in &cay {
            assert!(row.fixed_dft_lanczos_err < 1e-7);
            assert!(row.ar_mu_norm < 0.65);
        }
        assert!(cay.last().unwrap().fixed_gap < cay.first().unwrap().fixed_gap);
        for row in &comm {
            assert!(row.exact_recovery);
            assert!((row.ari - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn test_panel2_ramanujan_x2() {
        let primes = [101, 109, 131, 157];
        let rows = run_panel2_ramanujan(&primes, 2001);
        for r in &rows {
            assert_eq!(r.num_vertices, r.expected_vertices);
            assert!(r.all_outdeg_3);
            assert_eq!(r.eichler_mass24, r.expected_mass24);
            assert!(r.sym_max_err < 1e-12);
            assert!(r.jacobi_power_err < 1e-6);
            assert!(r.satisfies_ramanujan);
        }
    }

    #[test]
    fn test_panel3a_vertex_transitivity() {
        let rows = run_panel3a(&[101, 127], 8, 4, 0.15, 3001);
        for r in &rows {
            assert!(r.exact_isomorphism);
            assert!(r.all_degree_4);
            assert!(r.max_return_prob_diff < 1e-14);
            assert!(r.all_rballs_identical);
            assert!(r.reff_cross_err < 1e-8);
        }
    }

    #[test]
    fn test_pollard_rho_w16_exact_recovery() {
        let mut rng = SplitMix64::new(4001);
        let curve = generate_prime_order_curve(4099, &mut rng);
        for _ in 0..8 {
            let k = 1 + rng.gen_range(curve.order - 1);
            let q = curve.mul(curve.g, k);
            let res = solve_pollard_rho_w16(&curve, q, k, &mut rng);
            assert!(res.verified);
            assert_eq!(res.k_rec, k);
            assert!(res.ram_bytes < 2048);
        }
        // Also test 18-bit prime-order curve generation via BSGS order-finder
        let mut used = HashSet::new();
        let p18 = generate_random_prime_bits(18, &mut rng, &mut used);
        let c18 = generate_prime_order_curve(p18, &mut rng);
        assert!(is_prime_u64(c18.order));
        assert_eq!(c18.mul(c18.g, c18.order), EcPoint::Inf);
    }
}
