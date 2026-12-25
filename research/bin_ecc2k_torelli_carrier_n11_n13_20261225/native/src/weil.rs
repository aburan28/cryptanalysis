#![forbid(unsafe_code)]

//! Exact integer Weil L-polynomials over F_2, Newton-Girard identities,
//! Koblitz trace-zero target L-polynomials L_{A,a,n}(T), and Clopper-Pearson bounds.

/// Lucas trace sequence L_k = tau^k + bar{tau}^k for tau^2 - t*tau + 2 = 0.
pub fn lucas_trace(t: i128, n: usize) -> i128 {
    if n == 0 {
        return 2;
    }
    if n == 1 {
        return t;
    }
    let mut l0 = 2i128;
    let mut l1 = t;
    for _ in 2..=n {
        let next = t * l1 - 2 * l0;
        l0 = l1;
        l1 = next;
    }
    l1
}

/// Koblitz elliptic curve L-polynomial L_{E_a}(T) = 1 - t_a T + 2 T^2 (ascending).
/// a = 0 -> t_0 = -1 (#E_0(F_2) = 4); a = 1 -> t_1 = +1 (#E_1(F_2) = 2).
pub fn koblitz_elliptic_lpoly(a: u8) -> Vec<i128> {
    let t = if a == 0 { -1i128 } else { 1i128 };
    vec![1, -t, 2]
}

/// Weil restriction L-polynomial L_{W,a,n}(T) = 1 - L_n T^n + 2^n T^{2n} (ascending).
pub fn weil_restriction_lpoly(a: u8, n: usize) -> Vec<i128> {
    let t = if a == 0 { -1i128 } else { 1i128 };
    let ln = lucas_trace(t, n);
    let mut p = vec![0i128; 2 * n + 1];
    p[0] = 1;
    p[n] = -ln;
    p[2 * n] = 1i128 << n;
    p
}

/// Exact polynomial multiplication in Z[T] (ascending order).
#[cfg(test)]
pub fn poly_mul(a: &[i128], b: &[i128]) -> Vec<i128> {
    let mut r = vec![0i128; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            r[i + j] += x * y;
        }
    }
    r
}

/// Exact polynomial division p / d in Z[T] (ascending, assuming d[0] == 1).
/// Returns Some(q) iff d divides p exactly in Z[T].
pub fn poly_div_exact(p: &[i128], d: &[i128]) -> Option<Vec<i128>> {
    assert!(!d.is_empty() && d[0] == 1, "divisor must have constant term 1");
    if d.len() > p.len() {
        return None;
    }
    let mut rem = p.to_vec();
    let q_len = p.len() - d.len() + 1;
    let mut q = vec![0i128; q_len];
    for i in 0..q_len {
        let c = rem[i];
        q[i] = c;
        if c != 0 {
            for (j, &dj) in d.iter().enumerate() {
                rem[i + j] -= c * dj;
            }
        }
    }
    if rem[q_len..].iter().all(|&x| x == 0) {
        Some(q)
    } else {
        None
    }
}

/// Exact Z[T] divisibility test d | p (ascending, d[0] == 1).
#[inline]
pub fn poly_divides(d: &[i128], p: &[i128]) -> bool {
    if d.len() > p.len() {
        return false;
    }
    let mut rem = [0i128; 32];
    let plen = p.len();
    rem[..plen].copy_from_slice(p);
    let q_len = plen - d.len() + 1;
    for i in 0..q_len {
        let c = rem[i];
        if c != 0 {
            for (j, &dj) in d.iter().enumerate() {
                rem[i + j] -= c * dj;
            }
        }
    }
    rem[q_len..plen].iter().all(|&x| x == 0)
}

/// Trace-zero abelian variety L-polynomial L_{A,a,n}(T) = L_{W,a,n}(T) / L_{E_a}(T).
pub fn trace_zero_lpoly(a: u8, n: usize) -> Vec<i128> {
    let w = weil_restriction_lpoly(a, n);
    let e = koblitz_elliptic_lpoly(a);
    poly_div_exact(&w, &e).expect("L_{E_a} must divide L_{W,a,n} exactly")
}

/// Build ascending L-polynomial L_C(T) = 1 + c_1 T + ... + 2^g T^{2g} from point counts
/// counts[k-1] = #C(F_{2^k}) for k = 1..=g using exact Newton-Girard identities.
/// Returns None if any division by k is non-exact (invalid / singular curve check).
pub fn lpoly_from_counts(counts: &[i64]) -> Option<Vec<i128>> {
    let g = counts.len();
    let mut s = [0i128; 16];
    for k in 1..=g {
        s[k - 1] = (1i128 << k) + 1 - counts[k - 1] as i128;
    }
    let mut c = vec![0i128; 2 * g + 1];
    c[0] = 1;
    for k in 1..=g {
        let mut acc = s[k - 1];
        for i in 1..k {
            acc += c[i] * s[k - 1 - i];
        }
        if acc % (k as i128) != 0 {
            return None;
        }
        c[k] = -acc / (k as i128);
    }
    for j in 0..g {
        c[2 * g - j] = (1i128 << (g - j)) * c[j];
    }
    Some(c)
}

/// Inverse Newton-Girard: recover point counts #C(F_{2^k}) for k = 1..=kmax
/// from an ascending L-polynomial L(T) = 1 + c_1 T + ... + c_{2g} T^{2g}.
pub fn counts_from_lpoly(lpoly: &[i128], kmax: usize) -> Vec<i64> {
    let deg = lpoly.len() - 1;
    let mut s = Vec::with_capacity(kmax);
    let mut out = Vec::with_capacity(kmax);
    for k in 1..=kmax {
        let mut acc = if k <= deg {
            -(k as i128) * lpoly[k]
        } else {
            0
        };
        let lim = k.min(deg + 1);
        for i in 1..lim {
            if k > i {
                acc -= lpoly[i] * s[k - 1 - i];
            }
        }
        s.push(acc);
        let nk = (1i128 << k) + 1 - acc;
        out.push(nk as i64);
    }
    out
}

/// Mobius function mu(n) for small positive integers n <= 32.
#[cfg(test)]
fn mobius(mut n: usize) -> i64 {
    let mut mu = 1i64;
    let mut p = 2usize;
    while p * p <= n {
        if n.is_multiple_of(p) {
            n /= p;
            if n.is_multiple_of(p) {
                return 0;
            }
            mu = -mu;
        }
        p += 1;
    }
    if n > 1 {
        mu = -mu;
    }
    mu
}

/// Necessary Weil validity check: place counts I_C(k) for k = 1..=2g are non-negative integers.
#[cfg(test)]
pub fn has_valid_place_counts(lpoly: &[i128]) -> bool {
    let g = (lpoly.len() - 1) / 2;
    let n_vec = counts_from_lpoly(lpoly, 2 * g);
    for k in 1..=(2 * g) {
        let mut s = 0i64;
        for d in 1..=k {
            if k.is_multiple_of(d) {
                s += mobius(k / d) * n_vec[d - 1];
            }
        }
        if s < 0 || s % (k as i64) != 0 {
            return false;
        }
    }
    true
}

/// Exact Clopper-Pearson 95% one-sided upper confidence bound for k hits in n trials.
/// For k == 0, exact closed form: 1 - 0.05^(1/n).
pub fn clopper_pearson_upper_95(hits: u64, n: u64) -> f64 {
    if n == 0 {
        return 1.0;
    }
    if hits >= n {
        return 1.0;
    }
    if hits == 0 {
        return 1.0 - 0.05_f64.powf(1.0 / (n as f64));
    }
    // Solve P(Bin(n, p) <= hits) = 0.05 via 80-step bisection in log-space.
    let mut lo = (hits as f64) / (n as f64);
    let mut hi = 1.0f64;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        let cdf = binomial_cdf_leq(n, hits, mid);
        if cdf > 0.05 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    hi
}

fn binomial_cdf_leq(n: u64, k: u64, p: f64) -> f64 {
    if p <= 0.0 {
        return 1.0;
    }
    if p >= 1.0 {
        return 0.0;
    }
    let nf = n as f64;
    let mut sum = 0.0f64;
    let mut log_binom = 0.0f64;
    let lp = p.ln();
    let lq = (1.0 - p).ln();
    for i in 0..=k {
        if i > 0 {
            log_binom += (nf - (i as f64) + 1.0).ln() - (i as f64).ln();
        }
        let log_term = log_binom + (i as f64) * lp + (nf - (i as f64)) * lq;
        sum += log_term.exp();
    }
    sum
}

/// Torelli moduli dimension gap: dim A_g - dim M_g = (g - 2)(g - 3) / 2.
pub fn torelli_gap(g: usize) -> usize {
    assert!(g >= 2);
    (g - 2) * (g - 3) / 2
}

/// Hyperelliptic moduli dimension gap: dim A_g - dim H_g = (g - 1)(g - 2) / 2.
pub fn hyperelliptic_gap(g: usize) -> usize {
    assert!(g >= 2);
    (g - 1) * (g - 2) / 2
}
