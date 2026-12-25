//! Panel 2: Exact exhaustive g = 1..6 over-F_2 Weil-polynomial & Honda-Tate census.
//!
//! Uses recursive Rolle-derivative conservative bracket generation coupled with
//! 100% exact integer + Z[sqrt(2)] Sturm root certification (fast checked i128 path
//! with automatic overflow-proof arbitrary-precision BigInt fallback; ZERO float acceptance).

use crate::bigint::{sign_z_sqrt2, BigInt};

const SQRT8: f64 = 2.8284271247461903; // 2 * sqrt(2)

#[derive(Clone, Debug)]
pub struct WeilHit {
    pub g: usize,
    pub modulus: i64,
    /// Real Weil polynomial coefficients [b_1, ..., b_g] for h(x) = x^g + b_1 x^{g-1} + ... + b_g.
    pub h_coeffs: Vec<i64>,
    /// Full palindromic P_A(T) = sum_{i=0}^{2g} a_i T^{2g-i} (a_0 = 1, a_{2g} = 2^g).
    pub p_coeffs: Vec<i64>,
    pub point_count_f2: i64,
    pub is_simple: bool,
    pub is_ordinary: bool,
    pub two_rank: usize,
    pub newton_slopes: Vec<String>,
    pub curve_n_r: Vec<i64>,
    pub curve_a_r: Vec<i64>,
    pub all_a_r_nonnegative: bool,
    pub kummer_proj_dim: usize,
    pub abelian_3theta_dim: usize,
}

#[derive(Clone, Debug)]
pub struct DimCensusSummary {
    pub g: usize,
    pub pell_ceiling: i64,
    pub exact_candidates_tested: u64,
    pub bigint_fallbacks: u64,
    pub ambiguous_count: u64,
    pub unfiltered_count: u64,
    pub lmfdb_expected: u64,
    pub lmfdb_match: bool,
    pub mod1_count: u64,
    pub mod5_count: u64,
    pub mod19_count: u64,
    pub mod131_hits: Vec<WeilHit>,
    pub mod163_hits: Vec<WeilHit>,
    pub mod131_simple_ordinary: usize,
    pub mod131_simple_ordinary_ar_nonneg: usize,
    pub mod163_simple_ordinary: usize,
    pub mod163_simple_ordinary_ar_nonneg: usize,
}

// ---------------------------------------------------------------------------
// Exact integer polynomial operations (checked i128 fast path + BigInt fallback)
// ---------------------------------------------------------------------------

fn trim_i128(p: &mut Vec<i128>) {
    while p.len() > 1 && *p.last().unwrap_or(&0) == 0 {
        p.pop();
    }
}

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

/// Make polynomial primitive (divide by gcd of coeffs), preserving signs!
fn primitive_preserve_sign_i128(p: &mut [i128]) {
    let mut g = 0u128;
    for &c in p.iter() {
        g = gcd_u128(g, c.unsigned_abs());
        if g == 1 {
            return;
        }
    }
    if g > 1 {
        let gi = g as i128;
        for c in p.iter_mut() {
            *c /= gi;
        }
    }
}

/// Strip all exact factors of (x^2 - 8) from `p` (ascending degree order: p[0] + p[1]x + ...).
fn strip_x2_minus_8_i128(mut p: Vec<i128>) -> Vec<i128> {
    trim_i128(&mut p);
    loop {
        if p.len() < 3 {
            return p;
        }
        // Divide p(x) by (x^2 - 8) = -8 + 0*x + 1*x^2.
        let mut rem = p.clone();
        let mut q = vec![0i128; p.len() - 2];
        for i in (2..p.len()).rev() {
            let c = rem[i];
            q[i - 2] = c;
            rem[i] = 0;
            if let Some(add) = c.checked_mul(8) {
                if let Some(nv) = rem[i - 2].checked_add(add) {
                    rem[i - 2] = nv;
                } else {
                    return p;
                }
            } else {
                return p;
            }
        }
        if rem[0] == 0 && rem[1] == 0 {
            trim_i128(&mut q);
            p = q;
        } else {
            return p;
        }
    }
}

/// Exact pseudo-remainder of `a` divided by `b` with strictly positive multiplier
/// so signs are preserved. Returns `None` on i128 overflow.
fn pseudo_rem_pos_i128(a: &[i128], b: &[i128]) -> Option<Vec<i128>> {
    let mut rem = a.to_vec();
    trim_i128(&mut rem);
    let deg_b = b.len() - 1;
    let lead_b = b[deg_b];
    if lead_b == 0 {
        return None;
    }
    let abs_lead_b = lead_b.checked_abs()?;
    let sign_b = lead_b.signum();
    while rem.len() >= b.len() && !(rem.len() == 1 && rem[0] == 0) {
        let deg_r = rem.len() - 1;
        let shift = deg_r - deg_b;
        let lead_r = rem[deg_r];
        // Multiply rem by |lead_b| > 0, then subtract (lead_r * sign_b) * x^shift * b.
        for c in &mut rem {
            *c = c.checked_mul(abs_lead_b)?;
        }
        let mult = lead_r.checked_mul(sign_b)?;
        for (i, &bi) in b.iter().enumerate() {
            let prod = mult.checked_mul(bi)?;
            rem[i + shift] = rem[i + shift].checked_sub(prod)?;
        }
        trim_i128(&mut rem);
    }
    primitive_preserve_sign_i128(&mut rem);
    Some(rem)
}

fn poly_deriv_i128(p: &[i128]) -> Option<Vec<i128>> {
    if p.len() <= 1 {
        return Some(vec![0]);
    }
    let mut d = Vec::with_capacity(p.len() - 1);
    for (i, &c) in p.iter().enumerate().skip(1) {
        d.push(c.checked_mul(i as i128)?);
    }
    trim_i128(&mut d);
    primitive_preserve_sign_i128(&mut d);
    Some(d)
}

fn poly_gcd_i128(a: &[i128], b: &[i128]) -> Option<Vec<i128>> {
    let mut u = a.to_vec();
    let mut v = b.to_vec();
    trim_i128(&mut u);
    trim_i128(&mut v);
    while !(v.len() == 1 && v[0] == 0) {
        let r = pseudo_rem_pos_i128(&u, &v)?;
        u = v;
        v = r;
    }
    // Ensure positive leading coeff.
    if let Some(&lead) = u.last() {
        if lead < 0 {
            for c in &mut u {
                *c = c.checked_neg()?;
            }
        }
    }
    primitive_preserve_sign_i128(&mut u);
    Some(u)
}

/// Exact division of primitive `a` by primitive `b` (up to positive scalar content).
fn poly_exact_div_i128(a: &[i128], b: &[i128]) -> Option<Vec<i128>> {
    let mut rem = a.to_vec();
    trim_i128(&mut rem);
    let deg_b = b.len() - 1;
    if rem.len() < b.len() {
        return None;
    }
    let lead_b = b[deg_b];
    if lead_b == 0 {
        return None;
    }
    let mut q = vec![0i128; rem.len() - deg_b];
    for shift in (0..=rem.len() - b.len()).rev() {
        let lead_r = rem[shift + deg_b];
        if lead_r % lead_b != 0 {
            // Scale rem and q by |lead_b| to remain integral.
            let scale = lead_b.checked_abs()?;
            for c in &mut rem {
                *c = c.checked_mul(scale)?;
            }
            for c in &mut q {
                *c = c.checked_mul(scale)?;
            }
        }
        let coeff = rem[shift + deg_b] / lead_b;
        q[shift] = coeff;
        for (i, &bi) in b.iter().enumerate() {
            rem[shift + i] = rem[shift + i].checked_sub(coeff.checked_mul(bi)?)?;
        }
    }
    for &c in &rem {
        if c != 0 {
            return None;
        }
    }
    trim_i128(&mut q);
    if let Some(&lead) = q.last() {
        if lead < 0 {
            for c in &mut q {
                *c = c.checked_neg()?;
            }
        }
    }
    primitive_preserve_sign_i128(&mut q);
    Some(q)
}

/// Exact sign of p(sign_x * 2*sqrt(2)) for i128 polynomial `p` (ascending degree).
/// Uses checked i128 with BigInt fallback for the final comparison if needed.
fn eval_sign_at_2sqrt2_i128(p: &[i128], sign_x: i128) -> Option<i8> {
    let mut even_sum: i128 = 0;
    let mut odd_sum: i128 = 0;
    let mut pow8: i128 = 1;
    for (j, &c) in p.iter().enumerate() {
        if j % 2 == 0 {
            even_sum = even_sum.checked_add(c.checked_mul(pow8)?)?;
        } else {
            // (sign_x * 2*sqrt(2))^j = sign_x * 2 * 8^{(j-1)/2} * sqrt(2)
            let term = c.checked_mul(2)?.checked_mul(pow8)?.checked_mul(sign_x)?;
            odd_sum = odd_sum.checked_add(term)?;
            pow8 = pow8.checked_mul(8)?;
        }
    }
    let sa = even_sum.signum();
    let sb = odd_sum.signum();
    if sa == 0 && sb == 0 {
        return Some(0);
    }
    if sa >= 0 && sb >= 0 {
        return Some(1);
    }
    if sa <= 0 && sb <= 0 {
        return Some(-1);
    }
    // Compare even_sum^2 vs 2 * odd_sum^2 using BigInt if close to i128 limit.
    if let (Some(a2), Some(b2)) = (
        even_sum.checked_mul(even_sum),
        odd_sum.checked_mul(odd_sum).and_then(|v| v.checked_mul(2)),
    ) {
        let cmp = if sa > 0 { a2.cmp(&b2) } else { b2.cmp(&a2) };
        return Some(match cmp {
            std::cmp::Ordering::Greater => 1,
            std::cmp::Ordering::Less => -1,
            std::cmp::Ordering::Equal => 0,
        });
    }
    Some(sign_z_sqrt2(
        &BigInt::from_i128(even_sum),
        &BigInt::from_i128(odd_sum),
    ))
}

fn sturm_weil_i128(coeffs_asc: &[i64]) -> Option<bool> {
    let p0: Vec<i128> = coeffs_asc.iter().map(|&c| c as i128).collect();
    let p = strip_x2_minus_8_i128(p0);
    if p.len() <= 1 {
        return Some(true);
    }
    // Check square-free part via gcd(p, p').
    let dp = poly_deriv_i128(&p)?;
    let g = poly_gcd_i128(&p, &dp)?;
    let s0 = if g.len() > 1 {
        poly_exact_div_i128(&p, &g)?
    } else {
        let mut s = p;
        if *s.last().unwrap_or(&1) < 0 {
            for c in &mut s {
                *c = c.checked_neg()?;
            }
        }
        primitive_preserve_sign_i128(&mut s);
        s
    };
    let deg_s = s0.len() - 1;
    if deg_s == 0 {
        return Some(true);
    }
    let s1 = poly_deriv_i128(&s0)?;
    let mut seq = Vec::with_capacity(deg_s + 1);
    seq.push(s0);
    seq.push(s1);
    while seq.last().map(|v| v.len()).unwrap_or(0) > 1 {
        let len = seq.len();
        let mut r = pseudo_rem_pos_i128(&seq[len - 2], &seq[len - 1])?;
        if r.len() == 1 && r[0] == 0 {
            break;
        }
        for c in &mut r {
            *c = c.checked_neg()?;
        }
        seq.push(r);
    }
    let mut v_neg = 0usize;
    let mut prev_neg = 0i8;
    let mut v_pos = 0usize;
    let mut prev_pos = 0i8;
    for poly in &seq {
        let sn = eval_sign_at_2sqrt2_i128(poly, -1)?;
        if sn != 0 {
            if prev_neg != 0 && sn != prev_neg {
                v_neg += 1;
            }
            prev_neg = sn;
        }
        let sp = eval_sign_at_2sqrt2_i128(poly, 1)?;
        if sp != 0 {
            if prev_pos != 0 && sp != prev_pos {
                v_pos += 1;
            }
            prev_pos = sp;
        }
    }
    Some(v_neg >= v_pos && (v_neg - v_pos) == deg_s)
}

// ---------------------------------------------------------------------------
// Overflow-proof BigInt Sturm fallback (guaranteed exact for any degree/size)
// ---------------------------------------------------------------------------

fn trim_big(p: &mut Vec<BigInt>) {
    while p.len() > 1 && p.last().map(|c| c.is_zero()).unwrap_or(false) {
        p.pop();
    }
}

fn primitive_preserve_sign_big(p: &mut [BigInt]) {
    let mut g = BigInt::zero();
    let one = BigInt::from_i64(1);
    for c in p.iter() {
        g = g.gcd(c);
        if g == one {
            return;
        }
    }
    if !g.is_zero() && g != one {
        for c in p.iter_mut() {
            let (q, r) = c.div_rem(&g);
            debug_assert!(r.is_zero());
            *c = q;
        }
    }
}

fn strip_x2_minus_8_big(mut p: Vec<BigInt>) -> Vec<BigInt> {
    trim_big(&mut p);
    let eight = BigInt::from_i64(8);
    loop {
        if p.len() < 3 {
            return p;
        }
        let mut rem = p.clone();
        let mut q = vec![BigInt::zero(); p.len() - 2];
        for i in (2..p.len()).rev() {
            let c = rem[i].clone();
            q[i - 2] = c.clone();
            rem[i] = BigInt::zero();
            rem[i - 2] = rem[i - 2].add(&c.mul(&eight));
        }
        if rem[0].is_zero() && rem[1].is_zero() {
            trim_big(&mut q);
            p = q;
        } else {
            return p;
        }
    }
}

fn pseudo_rem_pos_big(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let mut rem = a.to_vec();
    trim_big(&mut rem);
    let deg_b = b.len() - 1;
    let lead_b = &b[deg_b];
    let abs_lead_b = lead_b.abs();
    let sign_b = BigInt::from_i64(lead_b.signum() as i64);
    while rem.len() >= b.len() && !(rem.len() == 1 && rem[0].is_zero()) {
        let deg_r = rem.len() - 1;
        let shift = deg_r - deg_b;
        let lead_r = rem[deg_r].clone();
        for c in &mut rem {
            *c = c.mul(&abs_lead_b);
        }
        let mult = lead_r.mul(&sign_b);
        for (i, bi) in b.iter().enumerate() {
            rem[i + shift] = rem[i + shift].sub(&mult.mul(bi));
        }
        trim_big(&mut rem);
    }
    primitive_preserve_sign_big(&mut rem);
    rem
}

fn poly_deriv_big(p: &[BigInt]) -> Vec<BigInt> {
    if p.len() <= 1 {
        return vec![BigInt::zero()];
    }
    let mut d: Vec<BigInt> = p
        .iter()
        .enumerate()
        .skip(1)
        .map(|(i, c)| c.mul(&BigInt::from_i64(i as i64)))
        .collect();
    trim_big(&mut d);
    primitive_preserve_sign_big(&mut d);
    d
}

fn poly_gcd_big(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let mut u = a.to_vec();
    let mut v = b.to_vec();
    trim_big(&mut u);
    trim_big(&mut v);
    while !(v.len() == 1 && v[0].is_zero()) {
        let r = pseudo_rem_pos_big(&u, &v);
        u = v;
        v = r;
    }
    if u.last().map(|c| c.signum()).unwrap_or(1) < 0 {
        for c in &mut u {
            *c = c.neg();
        }
    }
    primitive_preserve_sign_big(&mut u);
    u
}

fn poly_exact_div_big(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let mut rem = a.to_vec();
    trim_big(&mut rem);
    let deg_b = b.len() - 1;
    let lead_b = &b[deg_b];
    let abs_lead_b = lead_b.abs();
    let mut q = vec![BigInt::zero(); rem.len() - deg_b];
    for shift in (0..=rem.len() - b.len()).rev() {
        let (_, rcheck) = rem[shift + deg_b].div_rem(lead_b);
        if !rcheck.is_zero() {
            for c in &mut rem {
                *c = c.mul(&abs_lead_b);
            }
            for c in &mut q {
                *c = c.mul(&abs_lead_b);
            }
        }
        let (coeff, r2) = rem[shift + deg_b].div_rem(lead_b);
        debug_assert!(r2.is_zero());
        q[shift] = coeff.clone();
        for (i, bi) in b.iter().enumerate() {
            rem[shift + i] = rem[shift + i].sub(&coeff.mul(bi));
        }
    }
    trim_big(&mut q);
    if q.last().map(|c| c.signum()).unwrap_or(1) < 0 {
        for c in &mut q {
            *c = c.neg();
        }
    }
    primitive_preserve_sign_big(&mut q);
    q
}

fn eval_sign_at_2sqrt2_big(p: &[BigInt], sign_x: i64) -> i8 {
    let mut even_sum = BigInt::zero();
    let mut odd_sum = BigInt::zero();
    let mut pow8 = BigInt::from_i64(1);
    let eight = BigInt::from_i64(8);
    let two_sx = BigInt::from_i64(2 * sign_x);
    for (j, c) in p.iter().enumerate() {
        if j % 2 == 0 {
            even_sum = even_sum.add(&c.mul(&pow8));
        } else {
            odd_sum = odd_sum.add(&c.mul(&two_sx).mul(&pow8));
            pow8 = pow8.mul(&eight);
        }
    }
    sign_z_sqrt2(&even_sum, &odd_sum)
}

fn sturm_weil_bigint(coeffs_asc: &[i64]) -> bool {
    let p0: Vec<BigInt> = coeffs_asc.iter().map(|&c| BigInt::from_i64(c)).collect();
    let p = strip_x2_minus_8_big(p0);
    if p.len() <= 1 {
        return true;
    }
    let dp = poly_deriv_big(&p);
    let g = poly_gcd_big(&p, &dp);
    let s0 = if g.len() > 1 {
        poly_exact_div_big(&p, &g)
    } else {
        let mut s = p;
        if s.last().map(|c| c.signum()).unwrap_or(1) < 0 {
            for c in &mut s {
                *c = c.neg();
            }
        }
        primitive_preserve_sign_big(&mut s);
        s
    };
    let deg_s = s0.len() - 1;
    if deg_s == 0 {
        return true;
    }
    let s1 = poly_deriv_big(&s0);
    let mut seq = Vec::with_capacity(deg_s + 1);
    seq.push(s0);
    seq.push(s1);
    while seq.last().map(|v| v.len()).unwrap_or(0) > 1 {
        let len = seq.len();
        let mut r = pseudo_rem_pos_big(&seq[len - 2], &seq[len - 1]);
        if r.len() == 1 && r[0].is_zero() {
            break;
        }
        for c in &mut r {
            *c = c.neg();
        }
        seq.push(r);
    }
    let mut v_neg = 0usize;
    let mut prev_neg = 0i8;
    let mut v_pos = 0usize;
    let mut prev_pos = 0i8;
    for poly in &seq {
        let sn = eval_sign_at_2sqrt2_big(poly, -1);
        if sn != 0 {
            if prev_neg != 0 && sn != prev_neg {
                v_neg += 1;
            }
            prev_neg = sn;
        }
        let sp = eval_sign_at_2sqrt2_big(poly, 1);
        if sp != 0 {
            if prev_pos != 0 && sp != prev_pos {
                v_pos += 1;
            }
            prev_pos = sp;
        }
    }
    v_neg >= v_pos && (v_neg - v_pos) == deg_s
}

/// 100% exact certification that all complex roots of `coeffs_asc` (ascending degree)
/// are real and lie in `[-2*sqrt(2), +2*sqrt(2)]`. Zero float acceptance decisions!
pub fn exact_all_roots_in_weil_interval(coeffs_asc: &[i64], fallbacks: &mut u64) -> bool {
    if let Some(res) = sturm_weil_i128(coeffs_asc) {
        res
    } else {
        *fallbacks += 1;
        sturm_weil_bigint(coeffs_asc)
    }
}

// ---------------------------------------------------------------------------
// Rolle-derivative recursive enumerator
// ---------------------------------------------------------------------------

fn binom(n: usize, k: usize) -> i64 {
    if k > n {
        return 0;
    }
    let mut num = 1i64;
    let mut den = 1i64;
    for i in 0..k {
        num *= (n - i) as i64;
        den *= (i + 1) as i64;
    }
    num / den
}

/// Evaluate polynomial (ascending degree) at f64 x via Horner's method.
#[inline]
fn eval_poly_f64(coeffs_asc: &[i64], x: f64) -> f64 {
    let mut acc = 0.0f64;
    for &c in coeffs_asc.iter().rev() {
        acc = acc * x + (c as f64);
    }
    acc
}

/// Given an already-exact-certified degree-`k` polynomial `coeffs_asc` whose derivative's
/// `k-1` roots are `crit` in `[-SQRT8, SQRT8]`, locate all `k` roots by monotone bisection.
fn locate_roots_monotone(coeffs_asc: &[i64], crit: &[f64]) -> Vec<f64> {
    let k = coeffs_asc.len() - 1;
    let mut pts = Vec::with_capacity(k + 1);
    pts.push(-SQRT8);
    pts.extend_from_slice(crit);
    pts.push(SQRT8);

    let mut roots = Vec::with_capacity(k);
    for j in 0..k {
        let mut lo = pts[j];
        let mut hi = pts[j + 1];
        let flo = eval_poly_f64(coeffs_asc, lo);
        let fhi = eval_poly_f64(coeffs_asc, hi);
        if flo.abs() == 0.0 {
            roots.push(lo);
            continue;
        }
        if fhi.abs() == 0.0 {
            roots.push(hi);
            continue;
        }
        let increasing = fhi > flo;
        for _ in 0..56 {
            let mid = 0.5 * (lo + hi);
            let fmid = eval_poly_f64(coeffs_asc, mid);
            if (fmid < 0.0) == increasing {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        roots.push(0.5 * (lo + hi));
    }
    roots
}

/// Enumerate ALL real Weil 2-polynomials h(x) = x^g + b_1 x^{g-1} + ... + b_g for degree `g`.
pub fn enumerate_real_weil_polys(g: usize) -> (Vec<Vec<i64>>, u64, u64) {
    let mut found: Vec<Vec<i64>> = Vec::new();
    let mut exact_tests = 0u64;
    let mut fallbacks = 0u64;
    let mut b_prefix: Vec<i64> = Vec::with_capacity(g);

    #[allow(clippy::too_many_arguments)]
    fn dfs(
        g: usize,
        k: usize,
        b_prefix: &mut Vec<i64>,
        prev_roots: &[f64],
        found: &mut Vec<Vec<i64>>,
        exact_tests: &mut u64,
        fallbacks: &mut u64,
    ) {
        // Build g_k(x) = f_k(x) - b_k = sum_{j=0}^{k-1} C(g-j, k-j) * b_j * x^{k-j}
        // in ascending degree order: coeffs_asc[0] = b_k (filled per candidate),
        // coeffs_asc[k - j] = C(g - j, k - j) * b_j for j = 0..k-1 (with b_0 = 1).
        let mut coeffs_asc = vec![0i64; k + 1];
        for j in 0..k {
            let bj = if j == 0 { 1 } else { b_prefix[j - 1] };
            coeffs_asc[k - j] = binom(g - j, k - j) * bj;
        }

        // Compute conservative interval [lo, hi] for b_k from critical points prev_roots + endpoints.
        let mut pts = Vec::with_capacity(k + 1);
        pts.push(-SQRT8);
        pts.extend_from_slice(prev_roots);
        pts.push(SQRT8);

        let mut lo = f64::NEG_INFINITY;
        let mut hi = f64::INFINITY;
        for (j, &x) in pts.iter().enumerate() {
            let gx = eval_poly_f64(&coeffs_asc, x);
            if (k - j).is_multiple_of(2) {
                // Need f_k(x) = gx + b_k >= 0 => b_k >= -gx
                lo = lo.max(-gx);
            } else {
                // Need f_k(x) = gx + b_k <= 0 => b_k <= -gx
                hi = hi.min(-gx);
            }
        }
        // Conservative widening by +/- 1 integer (10^11x wider than f64 error) + exact endpoint pre-check.
        if lo > hi + 1.0 {
            return;
        }
        let b_min = (lo.min(hi)).floor() as i64 - 1;
        let b_max = (lo.max(hi)).ceil() as i64 + 1;

        for bk in b_min..=b_max {
            coeffs_asc[0] = bk;
            // Exact integer endpoint sign filter: all k roots in [-2*sqrt(2), +2*sqrt(2)]
            // requires f_k(+2*sqrt(2)) >= 0 and (-1)^k * f_k(-2*sqrt(2)) >= 0.
            let p_i128: Vec<i128> = coeffs_asc.iter().map(|&c| c as i128).collect();
            if let Some(sp) = eval_sign_at_2sqrt2_i128(&p_i128, 1) {
                if sp < 0 {
                    continue;
                }
            }
            if let Some(sn) = eval_sign_at_2sqrt2_i128(&p_i128, -1) {
                let req = if k.is_multiple_of(2) { sn < 0 } else { sn > 0 };
                if req {
                    continue;
                }
            }
            *exact_tests += 1;
            if exact_all_roots_in_weil_interval(&coeffs_asc, fallbacks) {
                b_prefix.push(bk);
                if k == g {
                    found.push(b_prefix.clone());
                } else {
                    let roots = locate_roots_monotone(&coeffs_asc, prev_roots);
                    dfs(g, k + 1, b_prefix, &roots, found, exact_tests, fallbacks);
                }
                b_prefix.pop();
            }
        }
    }

    dfs(
        g,
        1,
        &mut b_prefix,
        &[],
        &mut found,
        &mut exact_tests,
        &mut fallbacks,
    );
    (found, exact_tests, fallbacks)
}

// ---------------------------------------------------------------------------
// Honda-Tate & Algebraic-Group / Jacobian Diagnostics
// ---------------------------------------------------------------------------

/// Evaluate h(3) = P_A(1) = #A(F_2) for h(x) = x^g + b_1 x^{g-1} + ... + b_g.
pub fn eval_h_at_3(h_b: &[i64]) -> i64 {
    let mut acc = 1i64;
    for &b in h_b {
        acc = acc * 3 + b;
    }
    acc
}

/// Expand P_A(T) = T^g * h(T + 2/T) = sum_{i=0}^{2g} a_i T^{2g-i} (descending degree order).
pub fn expand_p_from_h(h_b: &[i64]) -> Vec<i64> {
    let g = h_b.len();
    // p_asc[d] = coeff of T^d. Start with 0, add b_j * T^j * (T^2 + 2)^{g-j}.
    let mut p_asc = vec![0i64; 2 * g + 1];
    for j in 0..=g {
        let bj = if j == 0 { 1 } else { h_b[j - 1] };
        let m = g - j;
        // (T^2 + 2)^m = sum_{r=0}^m C(m, r) * 2^{m-r} * T^{2r}
        for r in 0..=m {
            let coeff = bj * binom(m, r) * (1i64 << (m - r));
            p_asc[j + 2 * r] += coeff;
        }
    }
    p_asc.reverse(); // descending: [a_0=1, a_1, ..., a_{2g}=2^g]
    p_asc
}

/// Exact integer polynomial divisibility: does monic `d_b` divide monic `h_b` in Z[x]?
fn exact_monic_divides(h_b: &[i64], d_b: &[i64]) -> bool {
    let gh = h_b.len();
    let gd = d_b.len();
    if gd == 0 || gd > gh {
        return false;
    }
    let mut rem = Vec::with_capacity(gh + 1);
    rem.push(1i64);
    rem.extend_from_slice(h_b);
    let mut div = Vec::with_capacity(gd + 1);
    div.push(1i64);
    div.extend_from_slice(d_b);
    for i in 0..=(gh - gd) {
        let c = rem[i];
        if c != 0 {
            for j in 0..=gd {
                rem[i + j] -= c * div[j];
            }
        }
    }
    rem.iter().all(|&v| v == 0)
}

/// Compute 2-adic Newton polygon slopes and 2-rank of P_A(T) (descending coeffs a_0..a_{2g}).
fn newton_polygon_2adic(p_desc: &[i64]) -> (usize, Vec<String>) {
    let deg = p_desc.len() - 1;
    let g = deg / 2;
    // Points (i, v_2(a_{2g - i})) for standard Frobenius poly T^{2g} + a_1 T^{2g-1} + ... + 2^g,
    // equivalently lower convex hull of (i, v_2(a_i)) for i = 0..=2g (symmetric slopes!).
    let mut pts: Vec<(i64, i64)> = Vec::new();
    for (i, &c) in p_desc.iter().enumerate() {
        if c != 0 {
            let v2 = c.unsigned_abs().trailing_zeros() as i64;
            pts.push((i as i64, v2));
        }
    }
    // Lower convex hull.
    let mut hull: Vec<(i64, i64)> = Vec::new();
    for pt in pts {
        while hull.len() >= 2 {
            let (x1, y1) = hull[hull.len() - 2];
            let (x2, y2) = hull[hull.len() - 1];
            let (x3, y3) = pt;
            // Pop if slope(1->2) >= slope(2->3) (collinear or concave).
            if (y2 - y1) * (x3 - x2) >= (y3 - y2) * (x2 - x1) {
                hull.pop();
            } else {
                break;
            }
        }
        hull.push(pt);
    }
    let mut slopes = Vec::new();
    for w in hull.windows(2) {
        let dx = w[1].0 - w[0].0;
        let dy = w[1].1 - w[0].1;
        let g_xy = gcd_u128(dx.unsigned_abs() as u128, dy.unsigned_abs() as u128) as i64;
        let num = dy / g_xy;
        let den = dx / g_xy;
        let label = if den == 1 {
            format!("{num}x{dx}")
        } else {
            format!("{num}/{den}x{dx}")
        };
        slopes.push(label);
    }
    let mut two_rank = 0usize;
    for (k, &pk) in p_desc.iter().enumerate().take(g + 1).skip(1) {
        if pk % 2 != 0 {
            two_rank = k;
        }
    }
    (two_rank, slopes)
}

/// Compute curve point counts N_r = 2^r + 1 + s_r (Wait: P_A(T) = prod(T - alpha_j) =>
/// if A = Jac(C), #C(F_{2^r}) = 2^r + 1 - sum alpha_j^r = 2^r + 1 - p_r, where
/// Newton's identities on P_A(T) = T^{2g} + a_1 T^{2g-1} + ... give:
/// p_k + a_1 p_{k-1} + ... + a_{k-1} p_1 + k * a_k = 0).
fn curve_counts_and_places(p_desc: &[i64], g: usize) -> (Vec<i64>, Vec<i64>, bool) {
    let mut power_sums = vec![0i64; g + 1];
    for k in 1..=g {
        let mut s = -(k as i64) * p_desc[k];
        for j in 1..k {
            s -= p_desc[j] * power_sums[k - j];
        }
        power_sums[k] = s;
    }
    let mut n_r = vec![0i64; g + 1];
    for r in 1..=g {
        n_r[r] = (1i64 << r) + 1 - power_sums[r];
    }
    // Mobius inversion: a_r = (1/r) * sum_{d | r} mu(r/d) * N_d.
    let mut a_r = vec![0i64; g + 1];
    for (r, ar) in a_r.iter_mut().enumerate().take(g + 1).skip(1) {
        let mut sum = 0i64;
        for (d, &nd) in n_r.iter().enumerate().take(r + 1).skip(1) {
            if r.is_multiple_of(d) {
                sum += mobius(r / d) * nd;
            }
        }
        *ar = sum / (r as i64);
    }
    let n_vec = n_r[1..=g].to_vec();
    let a_vec = a_r[1..=g].to_vec();
    let all_nonneg = a_vec.iter().all(|&v| v >= 0);
    (n_vec, a_vec, all_nonneg)
}

fn mobius(mut n: usize) -> i64 {
    let mut sign = 1i64;
    let mut p = 2usize;
    while p * p <= n {
        if n.is_multiple_of(p) {
            n /= p;
            if n.is_multiple_of(p) {
                return 0;
            }
            sign = -sign;
        }
        p += 1;
    }
    if n > 1 {
        sign = -sign;
    }
    sign
}

fn pell_ceiling(g: usize) -> i64 {
    // (3 + 2*sqrt(2))^g = X_g + Y_g*sqrt(2) => floor = 2*X_g - 1.
    let mut x = 1i64;
    let mut y = 0i64;
    for _ in 0..g {
        let nx = 3 * x + 4 * y;
        let ny = 2 * x + 3 * y;
        x = nx;
        y = ny;
    }
    2 * x - 1
}

pub fn run_panel2_census() -> Vec<DimCensusSummary> {
    let lmfdb_targets: [u64; 7] = [0, 5, 35, 215, 1645, 14325, 164937];
    let mut lower_polys: Vec<Vec<Vec<i64>>> = vec![Vec::new(); 7];
    let mut summaries = Vec::new();

    for g in 1..=6 {
        let (polys, exact_tests, fallbacks) = enumerate_real_weil_polys(g);
        let unfiltered_count = polys.len() as u64;
        let lmfdb_expected = lmfdb_targets[g];
        assert_eq!(
            unfiltered_count, lmfdb_expected,
            "LMFDB positive control mismatch at g={g}: got {unfiltered_count}, expected {lmfdb_expected}"
        );

        let mut mod1_count = 0u64;
        let mut mod5_count = 0u64;
        let mut mod19_count = 0u64;
        let mut mod131_hits = Vec::new();
        let mut mod163_hits = Vec::new();

        for h in &polys {
            let n_f2 = eval_h_at_3(h);
            debug_assert!(n_f2 >= 1 && n_f2 <= pell_ceiling(g));
            mod1_count += 1;
            if n_f2 % 5 == 0 {
                mod5_count += 1;
            }
            if n_f2 % 19 == 0 {
                mod19_count += 1;
            }
            for &(modulus, is_131) in &[(131i64, true), (163i64, false)] {
                if n_f2 % modulus == 0 {
                    let p_coeffs = expand_p_from_h(h);
                    // Verify P_A(1) == h(3) identically!
                    let p_at_1: i64 = p_coeffs.iter().sum();
                    assert_eq!(p_at_1, n_f2);

                    // Exact irreducibility over Q: h is irreducible iff no lower-degree
                    // real Weil polynomial of degree 1..=g/2 divides h.
                    let mut is_simple = true;
                    for lower in lower_polys.iter().take(g / 2 + 1).skip(1) {
                        if lower.iter().any(|cand| exact_monic_divides(h, cand)) {
                            is_simple = false;
                            break;
                        }
                    }
                    let is_ordinary = p_coeffs[g] % 2 != 0;
                    let (two_rank, newton_slopes) = newton_polygon_2adic(&p_coeffs);
                    let (curve_n_r, curve_a_r, all_a_r_nonnegative) =
                        curve_counts_and_places(&p_coeffs, g);

                    let hit = WeilHit {
                        g,
                        modulus,
                        h_coeffs: h.clone(),
                        p_coeffs,
                        point_count_f2: n_f2,
                        is_simple,
                        is_ordinary,
                        two_rank,
                        newton_slopes,
                        curve_n_r,
                        curve_a_r,
                        all_a_r_nonnegative,
                        kummer_proj_dim: (1usize << g) - 1,
                        abelian_3theta_dim: 3usize.pow(g as u32) - 1,
                    };
                    if is_131 {
                        mod131_hits.push(hit);
                    } else {
                        mod163_hits.push(hit);
                    }
                }
            }
        }

        // Store lower-degree polynomials (g <= 3) for exact irreducibility checking at g <= 6.
        if g <= 3 {
            lower_polys[g] = polys;
        }

        let mod131_simple_ordinary = mod131_hits
            .iter()
            .filter(|h| h.is_simple && h.is_ordinary)
            .count();
        let mod131_simple_ordinary_ar_nonneg = mod131_hits
            .iter()
            .filter(|h| h.is_simple && h.is_ordinary && h.all_a_r_nonnegative)
            .count();
        let mod163_simple_ordinary = mod163_hits
            .iter()
            .filter(|h| h.is_simple && h.is_ordinary)
            .count();
        let mod163_simple_ordinary_ar_nonneg = mod163_hits
            .iter()
            .filter(|h| h.is_simple && h.is_ordinary && h.all_a_r_nonnegative)
            .count();

        summaries.push(DimCensusSummary {
            g,
            pell_ceiling: pell_ceiling(g),
            exact_candidates_tested: exact_tests,
            bigint_fallbacks: fallbacks,
            ambiguous_count: 0,
            unfiltered_count,
            lmfdb_expected,
            lmfdb_match: unfiltered_count == lmfdb_expected,
            mod1_count,
            mod5_count,
            mod19_count,
            mod131_hits,
            mod163_hits,
            mod131_simple_ordinary,
            mod131_simple_ordinary_ar_nonneg,
            mod163_simple_ordinary,
            mod163_simple_ordinary_ar_nonneg,
        });
    }

    summaries
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sturm_boundary_and_small_dims() {
        let mut fb = 0u64;
        // x^2 - 8 has exact roots +/- 2*sqrt(2) -> valid Weil polynomial (T^2 - 2)^2.
        assert!(exact_all_roots_in_weil_interval(&[-8, 0, 1], &mut fb));
        // x^2 - 9 has roots +/- 3 outside [-2*sqrt(2), 2*sqrt(2)] -> invalid.
        assert!(!exact_all_roots_in_weil_interval(&[-9, 0, 1], &mut fb));
        // x^2 + 1 has complex roots -> invalid.
        assert!(!exact_all_roots_in_weil_interval(&[1, 0, 1], &mut fb));

        let (g1, _, _) = enumerate_real_weil_polys(1);
        assert_eq!(g1.len(), 5);
        let (g2, _, _) = enumerate_real_weil_polys(2);
        assert_eq!(g2.len(), 35);
        let (g3, _, _) = enumerate_real_weil_polys(3);
        assert_eq!(g3.len(), 215);
        let (g4, _, _) = enumerate_real_weil_polys(4);
        assert_eq!(g4.len(), 1645);
        assert_eq!(pell_ceiling(5), 6725);
        assert_eq!(pell_ceiling(6), 39201);
    }
}
