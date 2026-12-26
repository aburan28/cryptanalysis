#![forbid(unsafe_code)]
#![allow(clippy::too_many_arguments)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

// ============================================================================
// Deterministic SplitMix64 PRNG & Core Number Theory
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
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, lo: u64, hi: u64) -> u64 {
        debug_assert!(lo < hi);
        lo + (self.next_u64() % (hi - lo))
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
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

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, a as i128);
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

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

pub fn primes_up_to(bound: u64) -> Vec<u64> {
    if bound < 2 {
        return Vec::new();
    }
    let n = bound as usize;
    let mut is_p = vec![true; n + 1];
    is_p[0] = false;
    is_p[1] = false;
    let mut i = 2usize;
    while i * i <= n {
        if is_p[i] {
            let mut j = i * i;
            while j <= n {
                is_p[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (2..=n).filter(|&k| is_p[k]).map(|k| k as u64).collect()
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

pub fn icbrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).cbrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

pub fn legendre_i128(a: i128, p: u64) -> i32 {
    let am = a.rem_euclid(p as i128) as u64;
    if am == 0 {
        return 0;
    }
    let r = pow_mod(am, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod_p(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if pow_mod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mul_mod(t, t, p);
        while tmp != 1 {
            tmp = mul_mod(tmp, tmp, p);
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

pub fn is_squarefree_u64(mut n: u64) -> bool {
    if n == 0 {
        return false;
    }
    if n.is_multiple_of(4) {
        return false;
    }
    if n.is_multiple_of(2) {
        n /= 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            n /= d;
            if n.is_multiple_of(d) {
                return false;
            }
        }
        d += 2;
    }
    true
}

pub fn is_fundamental_real_disc(disc: i128, c1: i64) -> bool {
    if disc <= 0 {
        return false;
    }
    let du = disc as u64;
    let sr = isqrt_u64(du);
    if sr * sr == du {
        return false;
    }
    if c1 % 2 != 0 {
        du % 4 == 1 && is_squarefree_u64(du)
    } else {
        if !du.is_multiple_of(4) {
            return false;
        }
        let d = du / 4;
        (d % 4 == 2 || d % 4 == 3) && is_squarefree_u64(d)
    }
}

// ============================================================================
// Base-m Polynomials (d = 2, d = 3) & Quadratic Ring Z[alpha]
// ============================================================================

type ExpVec = Vec<(usize, u32)>;
type RawNfsRel = (ExpVec, ExpVec, u64);
type SmoothPair = (i64, i64, ExpVec);

#[derive(Clone, Debug)]
pub struct QuadPoly {
    pub p: u64,
    pub m: u64,
    pub c2: i64,
    pub c1: i64,
    pub c0: i64,
    pub disc: i128,
}

impl QuadPoly {
    /// Monic base-m quadratic polynomial f(x) = x^2 + c1*x + c0 with f(m) = p,
    /// |c_i| <= m, fundamental real discriminant Delta > 0 (Z[alpha] = O_K maximal),
    /// and Murphy root-property selection maximizing small split primes.
    pub fn select_maximal_real(p: u64, q_avoid: u64) -> Self {
        let small_primes = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29];
        let k0 = isqrt_u64(4 * p) + 1;
        let mut best: Option<(i64, Self)> = None;
        for t in 0..80u64 {
            let k = (k0 + t) as i128;
            let disc = k * k - 4 * (p as i128);
            if disc <= 0 {
                continue;
            }
            if q_avoid > 0 && (disc as u64).is_multiple_of(q_avoid) {
                continue;
            }
            // Choose c1 with same parity as k, c1^2 < disc, maximizing cancellation |c0| = (disc - c1^2)/4
            let mut c1 = isqrt_u64(disc as u64) as i128;
            if c1 * c1 == disc {
                continue;
            }
            if (c1 - k).rem_euclid(2) != 0 {
                c1 -= 1;
            }
            if c1 < 0 {
                c1 += 2;
            }
            if c1 * c1 >= disc {
                c1 -= 2;
            }
            let c1_i64 = c1 as i64;
            if !is_fundamental_real_disc(disc, c1_i64) {
                continue;
            }
            let m = (k - c1) / 2;
            let c0 = (c1 * c1 - disc) / 4;
            if m <= 2 || c0 >= 0 || c1.abs() > m || c0.abs() > m {
                continue;
            }
            let poly = Self {
                p,
                m: m as u64,
                c2: 1,
                c1: c1_i64,
                c0: c0 as i64,
                disc,
            };
            debug_assert_eq!(poly.eval_m(), p as i128);
            // Murphy-style score: reward small split primes while keeping |c1|, |c0| compact
            let mut score: i64 = -14 * (t as i64);
            for &rp in &small_primes {
                let nr = poly.roots_mod_prime(rp).len() as i64;
                score += nr * (32 - rp as i64);
            }
            if best.as_ref().is_none_or(|(bs, _)| score > *bs) {
                best = Some((score, poly));
            }
        }
        best.map(|(_, poly)| poly)
            .unwrap_or_else(|| Self::select_base_m(p))
    }

    /// Standard base-m monic degree-2 polynomial with m = floor(sqrt(p)), f(m) = p, |c_i| <= m.
    pub fn select_base_m(p: u64) -> Self {
        let m = isqrt_u64(p);
        let rem = (p as i128) - (m as i128) * (m as i128);
        let c1 = (rem / (m as i128)) as i64;
        let c0 = (rem % (m as i128)) as i64;
        let disc = (c1 as i128) * (c1 as i128) - 4 * (c0 as i128);
        let poly = Self {
            p,
            m,
            c2: 1,
            c1,
            c0,
            disc,
        };
        debug_assert_eq!(poly.eval_m(), p as i128);
        poly
    }

    #[inline]
    pub fn eval_m(&self) -> i128 {
        let m = self.m as i128;
        (self.c2 as i128) * m * m + (self.c1 as i128) * m + (self.c0 as i128)
    }

    #[inline]
    pub fn eval_mod(&self, x: u64, q: u64) -> u64 {
        let xm = (x % q) as i128;
        let v = (self.c2 as i128) * xm * xm + (self.c1 as i128) * xm + (self.c0 as i128);
        v.rem_euclid(q as i128) as u64
    }

    #[inline]
    pub fn homog(&self, a: i64, b: i64) -> i128 {
        let a = a as i128;
        let b = b as i128;
        (self.c2 as i128) * a * a + (self.c1 as i128) * a * b + (self.c0 as i128) * b * b
    }

    pub fn roots_mod_prime(&self, q: u64) -> Vec<u64> {
        let mut roots = Vec::new();
        if q == 2 {
            for r in 0..2u64 {
                if self.eval_mod(r, 2) == 0 {
                    roots.push(r);
                }
            }
            return roots;
        }
        let d_mod = self.disc.rem_euclid(q as i128) as u64;
        if d_mod == 0 {
            let inv2 = q.div_ceil(2);
            let neg_c1 = (-self.c1 as i128).rem_euclid(q as i128) as u64;
            roots.push(mul_mod(neg_c1, inv2, q));
            return roots;
        }
        if let Some(s) = sqrt_mod_p(d_mod, q) {
            let inv2 = q.div_ceil(2);
            let neg_c1 = (-self.c1 as i128).rem_euclid(q as i128) as u64;
            let r1 = mul_mod(add_mod(neg_c1, s, q), inv2, q);
            let r2 = mul_mod(sub_mod(neg_c1, s, q), inv2, q);
            roots.push(r1);
            if r2 != r1 {
                roots.push(r2);
            }
        }
        roots.sort_unstable();
        roots
    }
}

#[derive(Clone, Debug)]
pub struct CubicPoly {
    pub p: u64,
    pub m: u64,
    pub c3: i64,
    pub c2: i64,
    pub c1: i64,
    pub c0: i64,
}

impl CubicPoly {
    /// Monic base-m degree-3 polynomial f(x) = x^3 + c2*x^2 + c1*x + c0 with f(m) = p, |c_i| <= m.
    pub fn select_base_m(p: u64) -> Self {
        let m = icbrt_u64(p);
        let m128 = m as i128;
        let rem1 = (p as i128) - m128 * m128 * m128;
        let m2 = m128 * m128;
        let c2 = (rem1 / m2) as i64;
        let rem2 = rem1 - (c2 as i128) * m2;
        let c1 = (rem2 / m128) as i64;
        let c0 = (rem2 - (c1 as i128) * m128) as i64;
        let poly = Self {
            p,
            m,
            c3: 1,
            c2,
            c1,
            c0,
        };
        debug_assert_eq!(poly.eval_m(), p as i128);
        poly
    }

    #[inline]
    pub fn eval_m(&self) -> i128 {
        let m = self.m as i128;
        (self.c3 as i128) * m * m * m
            + (self.c2 as i128) * m * m
            + (self.c1 as i128) * m
            + (self.c0 as i128)
    }

    #[inline]
    pub fn eval_mod(&self, x: u64, q: u64) -> u64 {
        let xm = (x % q) as i128;
        let v = (self.c3 as i128) * xm * xm * xm
            + (self.c2 as i128) * xm * xm
            + (self.c1 as i128) * xm
            + (self.c0 as i128);
        v.rem_euclid(q as i128) as u64
    }

    #[inline]
    pub fn homog(&self, a: i64, b: i64) -> i128 {
        let a = a as i128;
        let b = b as i128;
        (self.c3 as i128) * a * a * a
            + (self.c2 as i128) * a * a * b
            + (self.c1 as i128) * a * b * b
            + (self.c0 as i128) * b * b * b
    }

    pub fn roots_mod_prime(&self, q: u64) -> Vec<u64> {
        (0..q).filter(|&r| self.eval_mod(r, q) == 0).collect()
    }
}

// ============================================================================
// Exact Schirokauer Map in (Z / q^2 Z)[alpha] / (alpha^2 + c1*alpha + c0)
// ============================================================================

#[inline]
fn quad_mul_mod(u: (u64, u64), v: (u64, u64), c1_m: u64, c0_m: u64, m: u64) -> (u64, u64) {
    // alpha^2 = -c1*alpha - c0 (mod m)
    let m128 = m as u128;
    let u0 = u.0 as u128;
    let u1 = u.1 as u128;
    let v0 = v.0 as u128;
    let v1 = v.1 as u128;
    let u1v1 = (u1 * v1) % m128;
    let t0 = (u0 * v0) % m128;
    let neg_c0_u1v1 = (u1v1 * (c0_m as u128)) % m128;
    let r0 = (t0 + m128 - neg_c0_u1v1) % m128;
    let cross = (u0 * v1 + u1 * v0) % m128;
    let neg_c1_u1v1 = (u1v1 * (c1_m as u128)) % m128;
    let r1 = (cross + m128 - neg_c1_u1v1) % m128;
    (r0 as u64, r1 as u64)
}

fn quad_pow_mod(mut base: (u64, u64), mut exp: u64, c1_m: u64, c0_m: u64, m: u64) -> (u64, u64) {
    let mut res = (1u64, 0u64);
    while exp > 0 {
        if exp & 1 == 1 {
            res = quad_mul_mod(res, base, c1_m, c0_m, m);
        }
        base = quad_mul_mod(base, base, c1_m, c0_m, m);
        exp >>= 1;
    }
    res
}

pub fn schirokauer_eps(poly: &QuadPoly, ell: u64) -> u64 {
    if legendre_i128(poly.disc, ell) == 1 {
        ell - 1
    } else {
        ell * ell - 1
    }
}

/// Exact Schirokauer map lambda_ell(u0 + u1*alpha) = (s0, s1) in (Z / ell Z)^2.
pub fn schirokauer_map(poly: &QuadPoly, u0: i64, u1: i64, ell: u64, eps: u64) -> (u64, u64) {
    let ell2 = ell * ell;
    let c1_m = (poly.c1 as i128).rem_euclid(ell2 as i128) as u64;
    let c0_m = (poly.c0 as i128).rem_euclid(ell2 as i128) as u64;
    let a0 = (u0 as i128).rem_euclid(ell2 as i128) as u64;
    let a1 = (u1 as i128).rem_euclid(ell2 as i128) as u64;
    let (r0, r1) = quad_pow_mod((a0, a1), eps, c1_m, c0_m, ell2);
    debug_assert_eq!(r0 % ell, 1, "u^eps mod ell != 1 (r0={r0}, r1={r1})");
    debug_assert_eq!(r1 % ell, 0, "u^eps mod ell != 1 (r0={r0}, r1={r1})");
    (((r0 - 1) / ell) % ell, (r1 / ell) % ell)
}

// ============================================================================
// Panel 1: Live Two-Sided NFS & Matched F_p^* Pollard Rho (18 Primes 14..26b)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SparseRow {
    /// Sorted (col_idx, coeff mod q) with coeff != 0.
    entries: Vec<(usize, u64)>,
    rhs: u64,
}

/// Exact sparse Markowitz Gaussian elimination mod prime `q`.
/// Returns `(solution_vector, field_ops)`.
fn solve_sparse_mod_q(
    rows_in: Vec<SparseRow>,
    num_vars: usize,
    q: u64,
) -> Option<(Vec<u64>, u64)> {
    let mut rows: Vec<HashMap<usize, u64>> = Vec::with_capacity(rows_in.len());
    let mut rhs: Vec<u64> = Vec::with_capacity(rows_in.len());
    for r in rows_in {
        let mut hm = HashMap::with_capacity(r.entries.len());
        for (c, v) in r.entries {
            let vm = v % q;
            if vm != 0 {
                hm.insert(c, vm);
            }
        }
        rows.push(hm);
        rhs.push(r.rhs % q);
    }

    let n_rows = rows.len();
    let mut row_used = vec![false; n_rows];
    let mut col_used = vec![false; num_vars];
    let mut pivot_order: Vec<(usize, usize)> = Vec::with_capacity(num_vars);
    let mut ops = 0u64;

    // Maintain column-to-row index sets for fast Markowitz selection
    let mut col_rows: Vec<HashSet<usize>> = vec![HashSet::new(); num_vars];
    for (ri, row) in rows.iter().enumerate() {
        for &c in row.keys() {
            col_rows[c].insert(ri);
        }
    }

    for _step in 0..num_vars {
        // Choose unused column with minimum active degree >= 1, then shortest row in that column
        let mut best_col: Option<usize> = None;
        let mut best_col_deg = usize::MAX;
        for c in 0..num_vars {
            if col_used[c] {
                continue;
            }
            let deg = col_rows[c].len();
            if deg > 0 && deg < best_col_deg {
                best_col_deg = deg;
                best_col = Some(c);
                if deg == 1 {
                    break;
                }
            }
        }
        let piv_col = best_col?;

        let mut best_row: Option<usize> = None;
        let mut best_row_len = usize::MAX;
        for &ri in &col_rows[piv_col] {
            if !row_used[ri] {
                let len = rows[ri].len();
                if len < best_row_len {
                    best_row_len = len;
                    best_row = Some(ri);
                }
            }
        }
        let piv_row = best_row?;

        row_used[piv_row] = true;
        col_used[piv_col] = true;
        pivot_order.push((piv_row, piv_col));

        let piv_val = rows[piv_row][&piv_col];
        let inv_piv = mod_inv(piv_val, q)?;
        ops += 1;

        // Collect all other active rows containing piv_col
        let targets: Vec<usize> = col_rows[piv_col]
            .iter()
            .copied()
            .filter(|&ri| !row_used[ri])
            .collect();

        // Snapshot pivot row entries
        let piv_entries: Vec<(usize, u64)> = rows[piv_row].iter().map(|(&c, &v)| (c, v)).collect();
        let piv_rhs = rhs[piv_row];

        // Remove piv_row from all column sets
        for &(c, _) in &piv_entries {
            col_rows[c].remove(&piv_row);
        }

        for ti in targets {
            let factor = mul_mod(rows[ti][&piv_col], inv_piv, q);
            ops += 1;
            let neg_rhs_delta = mul_mod(factor, piv_rhs, q);
            rhs[ti] = sub_mod(rhs[ti], neg_rhs_delta, q);
            ops += 1;

            for &(c, pv) in &piv_entries {
                let delta = mul_mod(factor, pv, q);
                ops += 1;
                let cur = rows[ti].get(&c).copied().unwrap_or(0);
                let nv = sub_mod(cur, delta, q);
                if nv == 0 {
                    if cur != 0 {
                        rows[ti].remove(&c);
                        col_rows[c].remove(&ti);
                    }
                } else {
                    if cur == 0 {
                        col_rows[c].insert(ti);
                    }
                    rows[ti].insert(c, nv);
                }
            }
        }
    }

    // Back-substitution in reverse pivot order
    let mut sol = vec![0u64; num_vars];
    for &(ri, ci) in pivot_order.iter().rev() {
        let mut sum = rhs[ri];
        let mut piv_v = 0u64;
        for (&c, &v) in &rows[ri] {
            if c == ci {
                piv_v = v;
            } else {
                let prod = mul_mod(v, sol[c], q);
                sum = sub_mod(sum, prod, q);
                ops += 1;
            }
        }
        let inv = mod_inv(piv_v, q)?;
        sol[ci] = mul_mod(sum, inv, q);
        ops += 1;
    }

    Some((sol, ops))
}

#[inline]
fn smooth_bound_nfs(bits: u32) -> u64 {
    let ln_p = (bits as f64) * std::f64::consts::LN_2;
    let ln_ln_p = ln_p.ln().max(1.2);
    let l_val = (0.64 * ln_p.cbrt() * ln_ln_p.powf(2.0 / 3.0)).exp();
    let target = (4.2 * l_val).round() as u64;
    target.clamp(37, 157)
}

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub bits: u32,
    pub p: u64,
    pub q: u64,
    pub cofactor: u64,
    pub g: u64,
    pub h: u64,
    pub x_true: u64,
    pub m: u64,
    pub c1: i64,
    pub c0: i64,
    pub disc: i128,
    pub b_bound: u64,
    pub fb_rat_size: usize,
    pub fb_alg_size: usize,
    pub relations_used: usize,
    pub schirokauer_pairs: usize,
    pub schirokauer_additive_ok: usize,
    pub schirokauer_norm_trace_ok: usize,
    pub nfs_sieve_ops: u64,
    pub nfs_la_ops: u64,
    pub nfs_descent_ops: u64,
    pub nfs_total_ops: u64,
    pub nfs_wall_ms: f64,
    pub nfs_verified: bool,
    pub rho_ops: u64,
    pub rho_wall_ms: f64,
    pub rho_verified: bool,
}

fn trial_factor_over_primes(mut n: u128, primes: &[u64]) -> Option<(Vec<(usize, u32)>, u64)> {
    let mut ops = 0u64;
    if n == 0 {
        return None;
    }
    let mut exps = Vec::new();
    for (idx, &pr) in primes.iter().enumerate() {
        let p128 = pr as u128;
        ops += 1;
        if n.is_multiple_of(p128) {
            let mut e = 0u32;
            while n.is_multiple_of(p128) {
                n /= p128;
                e += 1;
                ops += 1;
            }
            exps.push((idx, e));
            if n == 1 {
                return Some((exps, ops));
            }
        }
        if p128 * p128 > n {
            break;
        }
    }
    if n == 1 {
        return Some((exps, ops));
    }
    if n <= (*primes.last().unwrap_or(&0) as u128) {
        if let Ok(idx) = primes.binary_search(&(n as u64)) {
            exps.push((idx, 1));
            return Some((exps, ops + 1));
        }
    }
    None
}

fn generate_fp_subgroup_prime(
    bits: u32,
    rng: &mut SplitMix64,
    used: &mut HashSet<u64>,
    max_cof: u64,
) -> (u64, u64, u64, u64) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = (rng.gen_range(lo, hi) | 1) | (1u64 << (bits - 1));
        if used.contains(&cand) || !is_prime(cand) {
            continue;
        }
        let pm1 = cand - 1;
        // Look for p - 1 = 2 * c * q with small c <= max_cof and q prime
        let mut found_q = None;
        for c in 1..=max_cof {
            let d = 2 * c;
            if pm1.is_multiple_of(d) {
                let q = pm1 / d;
                if q > 64 && is_prime(q) {
                    found_q = Some((q, c));
                    break;
                }
            }
        }
        if let Some((q, c)) = found_q {
            // Find generator g of order q
            for base in 2..cand {
                let g = pow_mod(base, 2 * c, cand);
                if g > 1 && pow_mod(g, q, cand) == 1 {
                    used.insert(cand);
                    return (cand, q, c, g);
                }
            }
        }
    }
}

fn solve_fp_star_pollard_rho_w16(
    p: u64,
    q: u64,
    g: u64,
    h: u64,
    rng: &mut SplitMix64,
) -> (u64, u64, f64, bool) {
    let t0 = Instant::now();
    let mut ops = 0u64;
    for _attempt in 0..32 {
        let mut r_vals = [0u64; 16];
        let mut r_a = [0u64; 16];
        let mut r_b = [0u64; 16];
        for i in 0..16 {
            let a = rng.gen_range(1, q);
            let b = rng.gen_range(1, q);
            r_a[i] = a;
            r_b[i] = b;
            r_vals[i] = mul_mod(pow_mod(g, a, p), pow_mod(h, b, p), p);
        }
        let step = |x: u64, a: u64, b: u64, ops: &mut u64| -> (u64, u64, u64) {
            let idx = (x & 15) as usize;
            *ops += 1;
            (
                mul_mod(x, r_vals[idx], p),
                add_mod(a, r_a[idx], q),
                add_mod(b, r_b[idx], q),
            )
        };

        let a0 = rng.gen_range(1, q);
        let b0 = rng.gen_range(1, q);
        let x0 = mul_mod(pow_mod(g, a0, p), pow_mod(h, b0, p), p);
        let (mut tx, mut ta, mut tb) = (x0, a0, b0);
        let (mut hx, mut ha, mut hb) = step(x0, a0, b0, &mut ops);
        let mut power = 1u64;
        let mut lam = 1u64;
        while tx != hx {
            if power == lam {
                tx = hx;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            (hx, ha, hb) = step(hx, ha, hb, &mut ops);
            lam += 1;
        }
        let db = sub_mod(hb, tb, q);
        if db == 0 {
            continue;
        }
        let da = sub_mod(ta, ha, q);
        if let Some(inv_db) = mod_inv(db, q) {
            let x_rec = mul_mod(da, inv_db, q);
            if pow_mod(g, x_rec, p) == h {
                return (x_rec, ops, t0.elapsed().as_secs_f64() * 1000.0, true);
            }
        }
    }
    (0, ops, t0.elapsed().as_secs_f64() * 1000.0, false)
}

fn solve_fp_star_nfs_single(
    bits: u32,
    p: u64,
    q: u64,
    cof: u64,
    g: u64,
    h: u64,
    x_true: u64,
    schir_pairs: usize,
    rng_schir: &mut SplitMix64,
    rng_desc: &mut SplitMix64,
) -> Panel1Row {
    let poly = QuadPoly::select_maximal_real(p, q);
    let eps = schirokauer_eps(&poly, q);

    // 1. Verify Schirokauer map additivity & norm-trace identity on `schir_pairs` coprime pairs
    let mut schir_checked = 0usize;
    let mut schir_add_ok = 0usize;
    let mut schir_nt_ok = 0usize;
    let q2 = q * q;
    let c1_q2 = (poly.c1 as i128).rem_euclid(q2 as i128) as u64;
    let c0_q2 = (poly.c0 as i128).rem_euclid(q2 as i128) as u64;
    while schir_checked < schir_pairs {
        let u0 = (rng_schir.gen_range(1, 500) as i64) - 250;
        let u1 = (rng_schir.gen_range(1, 500) as i64) - 250;
        let v0 = (rng_schir.gen_range(1, 500) as i64) - 250;
        let v1 = (rng_schir.gen_range(1, 500) as i64) - 250;
        let nu = poly.homog(u0, -u1);
        let nv = poly.homog(v0, -v1);
        if nu.rem_euclid(q as i128) == 0 || nv.rem_euclid(q as i128) == 0 {
            continue;
        }
        schir_checked += 1;
        let lu = schirokauer_map(&poly, u0, u1, q, eps);
        let lv = schirokauer_map(&poly, v0, v1, q, eps);
        let u_mod = (
            (u0 as i128).rem_euclid(q2 as i128) as u64,
            (u1 as i128).rem_euclid(q2 as i128) as u64,
        );
        let v_mod = (
            (v0 as i128).rem_euclid(q2 as i128) as u64,
            (v1 as i128).rem_euclid(q2 as i128) as u64,
        );
        let uv_mod = quad_mul_mod(u_mod, v_mod, c1_q2, c0_q2, q2);
        let (r0, r1) = quad_pow_mod(uv_mod, eps, c1_q2, c0_q2, q2);
        let luv = (((r0 - 1) / q) % q, (r1 / q) % q);
        if luv.0 == add_mod(lu.0, lv.0, q) && luv.1 == add_mod(lu.1, lv.1, q) {
            schir_add_ok += 1;
        }
        // Norm-trace identity: (2*s0 - c1*s1) mod q == ((N(u)^eps - 1)/q) mod q
        let nu_q2 = nu.rem_euclid(q2 as i128) as u64;
        let nu_pow = pow_mod(nu_q2, eps, q2);
        let rhs_nt = ((nu_pow - 1) / q) % q;
        let lhs_nt = ((2 * (lu.0 as i128) - (poly.c1 as i128) * (lu.1 as i128))
            .rem_euclid(q as i128)) as u64;
        if lhs_nt == rhs_nt {
            schir_nt_ok += 1;
        }
    }

    // 2. Live Two-Sided NFS Sieve + Sparse LA + Descent
    let t0 = Instant::now();
    let b_bound = smooth_bound_nfs(bits);
    let fb_rat = primes_up_to(b_bound);
    let mut fb_alg: Vec<(u64, u64)> = Vec::new();
    let mut alg_index: HashMap<(u64, u64), usize> = HashMap::new();
    for &rp in &fb_rat {
        for r in poly.roots_mod_prime(rp) {
            let idx = fb_alg.len();
            fb_alg.push((rp, r));
            alg_index.insert((rp, r), idx);
        }
    }
    let alg_primes: Vec<u64> = fb_rat
        .iter()
        .copied()
        .filter(|&rp| !poly.roots_mod_prime(rp).is_empty())
        .collect();

    let n_rat = fb_rat.len();
    let n_alg = fb_alg.len();
    let total_cols = n_rat + n_alg + 1; // +1 for independent Schirokauer unit coordinate s1

    let rat_logs: Vec<u16> = fb_rat
        .iter()
        .map(|&pr| ((pr as f64).log2() * 64.0).round() as u16)
        .collect();
    let alg_logs: Vec<u16> = fb_alg
        .iter()
        .map(|&(rp, _)| ((rp as f64).log2() * 64.0).round() as u16)
        .collect();

    let mut sieve_ops = 0u64;
    let mut raw_rels: Vec<RawNfsRel> = Vec::new();
    let mut seen_pairs: HashSet<(i64, i64)> = HashSet::new();

    let a_half: i64 = ((isqrt_u64(poly.m) as i64) * 3).clamp(180, 900);
    let line_len = (2 * a_half + 1) as usize;
    let mut rat_acc = vec![0u16; line_len];
    let mut alg_acc = vec![0u16; line_len];

    let mut b_cur: i64 = 1;
    let mut target_rels = total_cols + 18;
    let mut x_rec = 0u64;
    let mut la_ops_total = 0u64;
    let mut desc_ops_total = 0u64;
    let mut verified = false;

    for _round in 0..4 {
        while raw_rels.len() < target_rels && b_cur < 2000 {
            rat_acc.fill(0);
            alg_acc.fill(0);

            // Rational q-stride sieve (including prime powers p^k <= 2*a_half): a == b*m (mod p^k)
            for (i, &pr) in fb_rat.iter().enumerate() {
                let lg = rat_logs[i];
                let mut pk = pr;
                while pk <= (line_len as u64) {
                    let pk_i = pk as i64;
                    let rem = ((b_cur as i128) * (poly.m as i128)).rem_euclid(pk as i128) as i64;
                    let first = (rem - (-a_half)).rem_euclid(pk_i) as usize;
                    let mut pos = first;
                    while pos < line_len {
                        rat_acc[pos] = rat_acc[pos].saturating_add(lg);
                        pos += pk as usize;
                        sieve_ops += 1;
                    }
                    if pr > 17 {
                        break;
                    }
                    pk = pk.saturating_mul(pr);
                }
            }

            // Algebraic ideal (rp, r)-stride sieve: a == b*r (mod rp)
            for (i, &(rp, r)) in fb_alg.iter().enumerate() {
                let rp_i = rp as i64;
                let rem = ((b_cur as i128) * (r as i128)).rem_euclid(rp as i128) as i64;
                let first = (rem - (-a_half)).rem_euclid(rp_i) as usize;
                let lg = alg_logs[i];
                let mut pos = first;
                while pos < line_len {
                    alg_acc[pos] = alg_acc[pos].saturating_add(lg);
                    pos += rp as usize;
                    sieve_ops += 1;
                }
            }

            // Exact local bit-length sieve filter (allows prime-power slack on algebraic side)
            for pos in 0..line_len {
                let a = (pos as i64) - a_half;
                if a == 0 {
                    continue;
                }
                let r_val = (a as i128) - (b_cur as i128) * (poly.m as i128);
                let a_val = poly.homog(a, b_cur);
                if r_val == 0 || a_val == 0 {
                    continue;
                }
                let r_abs = r_val.unsigned_abs();
                let a_abs = a_val.unsigned_abs();
                let r_bits = (128 - r_abs.leading_zeros()) as u16;
                let a_bits = (128 - a_abs.leading_zeros()) as u16;
                let rat_thr = r_bits.saturating_sub(3) * 64;
                let alg_thr = a_bits.saturating_sub(5) * 64;
                if rat_acc[pos] < rat_thr || alg_acc[pos] < alg_thr {
                    continue;
                }
                if gcd_u64(a.unsigned_abs(), b_cur as u64) != 1 || seen_pairs.contains(&(a, b_cur))
                {
                    continue;
                }
                if let Some((r_fac, op1)) = trial_factor_over_primes(r_abs, &fb_rat) {
                    sieve_ops += op1;
                    if let Some((a_fac_raw, op2)) = trial_factor_over_primes(a_abs, &alg_primes) {
                        sieve_ops += op2;
                        let mut a_fac = Vec::with_capacity(a_fac_raw.len());
                        let mut ok_alg = true;
                        for (ap_idx, e) in a_fac_raw {
                            let rp = alg_primes[ap_idx];
                            if (b_cur as u64).is_multiple_of(rp) {
                                ok_alg = false;
                                break;
                            }
                            let inv_b = mod_inv((b_cur as u64) % rp, rp).unwrap();
                            let a_m = (a as i128).rem_euclid(rp as i128) as u64;
                            let root = mul_mod(a_m, inv_b, rp);
                            if let Some(&col) = alg_index.get(&(rp, root)) {
                                a_fac.push((col, e));
                            } else {
                                ok_alg = false;
                                break;
                            }
                        }
                        if ok_alg {
                            let (_, s1) = schirokauer_map(&poly, a, -b_cur, q, eps);
                            seen_pairs.insert((a, b_cur));
                            raw_rels.push((r_fac, a_fac, s1));
                            if raw_rels.len() >= target_rels {
                                break;
                            }
                        }
                    }
                }
            }
            b_cur += 1;
        }

        // Filter active columns (iteratively prune singleton columns that only appear in 1 row)
        let mut active_rows = vec![true; raw_rels.len()];
        let mut col_deg = vec![0usize; total_cols];
        loop {
            col_deg.fill(0);
            for (ri, rel) in raw_rels.iter().enumerate() {
                if !active_rows[ri] {
                    continue;
                }
                for &(c, _) in &rel.0 {
                    col_deg[c] += 1;
                }
                for &(c, _) in &rel.1 {
                    col_deg[n_rat + c] += 1;
                }
                if rel.2 != 0 {
                    col_deg[n_rat + n_alg] += 1;
                }
            }
            let mut removed = false;
            for (ri, rel) in raw_rels.iter().enumerate() {
                if !active_rows[ri] {
                    continue;
                }
                let has_singleton = rel.0.iter().any(|&(c, _)| col_deg[c] == 1)
                    || rel.1.iter().any(|&(c, _)| col_deg[n_rat + c] == 1);
                if has_singleton {
                    active_rows[ri] = false;
                    removed = true;
                }
            }
            if !removed {
                break;
            }
        }

        // Choose normalization rational prime p0 with active degree >= 2 and log_g(p0) != 0 mod q
        let mut norm_col = None;
        for (idx, &pr) in fb_rat.iter().enumerate() {
            if col_deg[idx] >= 2 && pow_mod(pr, (p - 1) / q, p) != 1 {
                norm_col = Some(idx);
                break;
            }
        }
        let Some(p0_col) = norm_col else {
            target_rels += 20;
            continue;
        };

        // Remap active columns (excluding p0_col which is pinned to 1)
        let mut col_map = vec![usize::MAX; total_cols];
        let mut num_vars = 0usize;
        for c in 0..total_cols {
            if c != p0_col && col_deg[c] > 0 {
                col_map[c] = num_vars;
                num_vars += 1;
            }
        }
        if num_vars == 0 {
            target_rels += 20;
            continue;
        }

        let mut sparse_rows = Vec::new();
        for (ri, rel) in raw_rels.iter().enumerate() {
            if !active_rows[ri] {
                continue;
            }
            let mut entries = Vec::new();
            let mut rhs = 0u64;
            for &(c, e) in &rel.0 {
                let em = (e as u64) % q;
                if c == p0_col {
                    rhs = sub_mod(rhs, em, q);
                } else if col_map[c] != usize::MAX {
                    entries.push((col_map[c], em));
                }
            }
            for &(c, e) in &rel.1 {
                let gc = n_rat + c;
                let em = (q - ((e as u64) % q)) % q;
                if col_map[gc] != usize::MAX && em != 0 {
                    entries.push((col_map[gc], em));
                }
            }
            let sc = n_rat + n_alg;
            if col_map[sc] != usize::MAX && rel.2 != 0 {
                let neg_s1 = (q - (rel.2 % q)) % q;
                entries.push((col_map[sc], neg_s1));
            }
            sparse_rows.push(SparseRow { entries, rhs });
        }

        if let Some((sol, la_ops)) = solve_sparse_mod_q(sparse_rows, num_vars, q) {
            la_ops_total += la_ops;
            // Reconstruct virtual logs for active rational primes
            let mut active_rat_primes = Vec::new();
            let mut active_rat_vlogs = Vec::new();
            for (idx, &pr) in fb_rat.iter().enumerate() {
                if idx == p0_col {
                    active_rat_primes.push(pr);
                    active_rat_vlogs.push(1u64);
                } else if col_map[idx] != usize::MAX {
                    active_rat_primes.push(pr);
                    active_rat_vlogs.push(sol[col_map[idx]]);
                }
            }

            // Individual-log descent: first calibrate c via g^{s1} mod p smooth
            let mut c_inv_opt = None;
            for _ in 0..8000 {
                let s1 = rng_desc.gen_range(1, q);
                let val = pow_mod(g, s1, p);
                desc_ops_total += 1;
                if let Some((fac, op)) = trial_factor_over_primes(val as u128, &active_rat_primes) {
                    desc_ops_total += op;
                    let mut vsum = 0u64;
                    for (fi, e) in fac {
                        vsum = add_mod(vsum, mul_mod(e as u64, active_rat_vlogs[fi], q), q);
                    }
                    if vsum != 0 {
                        if let Some(inv_v) = mod_inv(vsum, q) {
                            c_inv_opt = Some(mul_mod(s1, inv_v, q));
                            break;
                        }
                    }
                }
            }
            if let Some(c_inv) = c_inv_opt {
                for _ in 0..8000 {
                    let sh = rng_desc.gen_range(1, q);
                    let val = mul_mod(h, pow_mod(g, sh, p), p);
                    desc_ops_total += 1;
                    if let Some((fac, op)) =
                        trial_factor_over_primes(val as u128, &active_rat_primes)
                    {
                        desc_ops_total += op;
                        let mut vsum = 0u64;
                        for (fi, e) in fac {
                            vsum = add_mod(vsum, mul_mod(e as u64, active_rat_vlogs[fi], q), q);
                        }
                        let log_val = mul_mod(vsum, c_inv, q);
                        let cand_x = sub_mod(log_val, sh, q);
                        if pow_mod(g, cand_x, p) == h {
                            x_rec = cand_x;
                            verified = cand_x == x_true;
                            break;
                        }
                    }
                }
            }
            if verified {
                break;
            }
        }
        target_rels += 24;
    }

    let nfs_wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let nfs_total_ops = sieve_ops + la_ops_total + desc_ops_total;

    // 3. Matched F_p^* W = 16 Pollard rho (averaged over 4 targets for low Rayleigh variance)
    let mut rng_rho = SplitMix64::new(p ^ 0x55aa_1234_9876_fedc);
    let mut rho_ops_sum = 0u64;
    let mut rho_wall_sum = 0.0f64;
    let mut rho_all_ok = true;
    for ti in 0..4u64 {
        let tgt_h = if ti == 0 {
            h
        } else {
            let xk = rng_rho.gen_range(2, q - 1);
            pow_mod(g, xk, p)
        };
        let (_rx, rops, rrms, rok) = solve_fp_star_pollard_rho_w16(p, q, g, tgt_h, &mut rng_rho);
        rho_ops_sum += rops;
        rho_wall_sum += rrms;
        rho_all_ok &= rok;
    }
    let rho_ops = (rho_ops_sum + 2) / 4;
    let rho_wall_ms = rho_wall_sum / 4.0;
    let rho_verified = rho_all_ok;
    let _ = x_rec;

    Panel1Row {
        bits,
        p,
        q,
        cofactor: cof,
        g,
        h,
        x_true,
        m: poly.m,
        c1: poly.c1,
        c0: poly.c0,
        disc: poly.disc,
        b_bound,
        fb_rat_size: n_rat,
        fb_alg_size: n_alg,
        relations_used: raw_rels.len(),
        schirokauer_pairs: schir_pairs,
        schirokauer_additive_ok: schir_add_ok,
        schirokauer_norm_trace_ok: schir_nt_ok,
        nfs_sieve_ops: sieve_ops,
        nfs_la_ops: la_ops_total,
        nfs_descent_ops: desc_ops_total,
        nfs_total_ops,
        nfs_wall_ms,
        nfs_verified: verified,
        rho_ops,
        rho_wall_ms,
        rho_verified,
    }
}

pub fn run_panel1(
    bits_list: &[u32],
    schir_pairs: usize,
    max_cof: u64,
    seed_primes: u64,
    seed_targets: u64,
    seed_schir: u64,
    seed_desc: u64,
) -> Vec<Panel1Row> {
    let mut rng_p = SplitMix64::new(seed_primes);
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_s = SplitMix64::new(seed_schir);
    let mut rng_d = SplitMix64::new(seed_desc);
    let mut used = HashSet::new();
    let mut rows = Vec::with_capacity(bits_list.len());
    for &b in bits_list {
        let (p, q, cof, g) = generate_fp_subgroup_prime(b, &mut rng_p, &mut used, max_cof);
        let x_true = rng_t.gen_range(2, q - 1);
        let h = pow_mod(g, x_true, p);
        rows.push(solve_fp_star_nfs_single(
            b,
            p,
            q,
            cof,
            g,
            h,
            x_true,
            schir_pairs,
            &mut rng_s,
            &mut rng_d,
        ));
    }
    rows
}

// ============================================================================
// Panel 2: Degree-d Base-m Norm Compression & q-Stride Periodicity (24 Primes 20..56b)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub bits: u32,
    pub p: u64,
    pub m2: u64,
    pub m3: u64,
    pub d2_rat_ratio: f64,
    pub d2_alg_ratio: f64,
    pub d3_rat_ratio: f64,
    pub d3_alg_ratio: f64,
    pub stride_checks: usize,
    pub stride_exact_ok: usize,
    pub ideal_root_checks: usize,
    pub ideal_root_ok: usize,
}

fn generate_prime_of_bits(bits: u32, rng: &mut SplitMix64, used: &mut HashSet<u64>) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = if bits == 64 {
        u64::MAX
    } else {
        (1u64 << bits) - 1
    };
    loop {
        let cand = (rng.gen_range(lo, hi) | 1) | lo;
        if !used.contains(&cand) && is_prime(cand) {
            used.insert(cand);
            return cand;
        }
    }
}

pub fn run_panel2(
    bits_list: &[u32],
    norm_samples: usize,
    stride_primes: &[u64],
    stride_checks_per_q: usize,
    seed_primes: u64,
    seed_samples: u64,
    seed_strides: u64,
) -> Vec<Panel2Row> {
    let mut rng_p = SplitMix64::new(seed_primes);
    let mut rng_s = SplitMix64::new(seed_samples);
    let mut rng_k = SplitMix64::new(seed_strides);
    let mut used = HashSet::new();
    let mut rows = Vec::with_capacity(bits_list.len());

    for &b in bits_list {
        let p = generate_prime_of_bits(b, &mut rng_p, &mut used);
        let log2_p = (p as f64).log2();
        let poly2 = QuadPoly::select_base_m(p);
        let poly3 = CubicPoly::select_base_m(p);
        assert_eq!(poly2.eval_m(), p as i128);
        assert_eq!(poly3.eval_m(), p as i128);

        // Degree-2 balanced sieve box: |a| ~ sqrt(m2), b in 1..=3
        let a2_max = isqrt_u64(poly2.m).max(8);
        let mut d2_rat_sum = 0.0f64;
        let mut d2_alg_sum = 0.0f64;
        let mut cnt2 = 0usize;
        while cnt2 < norm_samples {
            let bv = rng_s.gen_range(1, 4) as i64;
            let av_u = rng_s.gen_range(1, a2_max + 1);
            if gcd_u64(av_u, bv as u64) != 1 {
                continue;
            }
            let av = if rng_s.next_u64() & 1 == 0 {
                av_u as i64
            } else {
                -(av_u as i64)
            };
            let rat = ((av as i128) - (bv as i128) * (poly2.m as i128)).abs();
            let alg = poly2.homog(av, bv).abs();
            if rat > 1 && alg > 1 {
                d2_rat_sum += (rat as f64).log2() / log2_p;
                d2_alg_sum += (alg as f64).log2() / log2_p;
                cnt2 += 1;
            }
        }

        // Degree-3 balanced sieve box: |a| ~ cbrt(m3), b in 1..=2
        let a3_max = icbrt_u64(poly3.m).max(6);
        let mut d3_rat_sum = 0.0f64;
        let mut d3_alg_sum = 0.0f64;
        let mut cnt3 = 0usize;
        while cnt3 < norm_samples {
            let bv = rng_s.gen_range(1, 3) as i64;
            let av_u = rng_s.gen_range(1, a3_max + 1);
            if gcd_u64(av_u, bv as u64) != 1 {
                continue;
            }
            let av = if rng_s.next_u64() & 1 == 0 {
                av_u as i64
            } else {
                -(av_u as i64)
            };
            let rat = ((av as i128) - (bv as i128) * (poly3.m as i128)).abs();
            let alg = poly3.homog(av, bv).abs();
            if rat > 1 && alg > 1 {
                d3_rat_sum += (rat as f64).log2() / log2_p;
                d3_alg_sum += (alg as f64).log2() / log2_p;
                cnt3 += 1;
            }
        }

        // Exact q-stride ideal periodicity checks for d = 2 and d = 3
        let mut stride_checks = 0usize;
        let mut stride_exact_ok = 0usize;
        let mut ideal_root_checks = 0usize;
        let mut ideal_root_ok = 0usize;

        for &q in stride_primes {
            let q128 = q as i128;
            let roots2 = poly2.roots_mod_prime(q);
            let roots3 = poly3.roots_mod_prime(q);
            for _ in 0..stride_checks_per_q {
                let a = (rng_k.gen_range(1, 2000) as i64) - 1000;
                let bv = rng_k.gen_range(1, 200) as i64;
                let k = (rng_k.gen_range(1, 50) as i64) * if rng_k.next_u64() & 1 == 0 { 1 } else { -1 };

                // d = 2
                let v2_0 = poly2.homog(a, bv).rem_euclid(q128);
                let v2_k = poly2.homog(a + k * (q as i64), bv).rem_euclid(q128);
                stride_checks += 1;
                if v2_0 == v2_k {
                    stride_exact_ok += 1;
                }
                if let Some(&r) = roots2.first() {
                    let a_root = bv * (r as i64) + k * (q as i64);
                    ideal_root_checks += 1;
                    if poly2.homog(a_root, bv).rem_euclid(q128) == 0 {
                        ideal_root_ok += 1;
                    }
                }

                // d = 3
                let v3_0 = poly3.homog(a, bv).rem_euclid(q128);
                let v3_k = poly3.homog(a + k * (q as i64), bv).rem_euclid(q128);
                stride_checks += 1;
                if v3_0 == v3_k {
                    stride_exact_ok += 1;
                }
                if let Some(&r) = roots3.first() {
                    let a_root = bv * (r as i64) + k * (q as i64);
                    ideal_root_checks += 1;
                    if poly3.homog(a_root, bv).rem_euclid(q128) == 0 {
                        ideal_root_ok += 1;
                    }
                }
            }
        }

        rows.push(Panel2Row {
            bits: b,
            p,
            m2: poly2.m,
            m3: poly3.m,
            d2_rat_ratio: d2_rat_sum / (cnt2 as f64),
            d2_alg_ratio: d2_alg_sum / (cnt2 as f64),
            d3_rat_ratio: d3_rat_sum / (cnt3 as f64),
            d3_alg_ratio: d3_alg_sum / (cnt3 as f64),
            stride_checks,
            stride_exact_ok,
            ideal_root_checks,
            ideal_root_ok,
        });
    }
    rows
}

// ============================================================================
// Prime-Field Elliptic Curves E(F_p): y^2 = x^3 + A*x + B
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct EcCurve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub trace: i64,
    pub gen: EcPoint,
}

impl EcCurve {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => {
                if y == 0 {
                    EcPoint::Affine(x, 0)
                } else {
                    EcPoint::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) | (q, EcPoint::Inf) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return EcPoint::Inf;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let inv = match mod_inv(den, self.p) {
                        Some(v) => v,
                        None => return EcPoint::Inf,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = mod_inv(den, self.p).unwrap();
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut pt: EcPoint) -> EcPoint {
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

    pub fn mul_signed(&self, k: i64, pt: EcPoint) -> EcPoint {
        if k >= 0 {
            self.mul(k as u64, pt)
        } else {
            self.neg(self.mul(k.unsigned_abs(), pt))
        }
    }

    pub fn lift_x(&self, x: u64) -> Option<EcPoint> {
        let x = x % self.p;
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
        let y = sqrt_mod_p(rhs, self.p)?;
        let y_can = y.min(self.p - y);
        Some(EcPoint::Affine(x, y_can))
    }

    pub fn frobenius(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => EcPoint::Affine(pow_mod(x, self.p, self.p), pow_mod(y, self.p, self.p)),
        }
    }
}

/// Fast exact prime-order detection in the Hasse interval via BSGS.
fn find_prime_order_bsgs(p: u64, a: u64, b: u64, pt: EcPoint) -> Option<u64> {
    let tmp = EcCurve {
        bits: 0,
        p,
        a,
        b,
        order: 0,
        trace: 0,
        gen: pt,
    };
    let h_rad = 2 * isqrt_u64(p) + 2;
    let m = tmp.mul(p + 1, pt);
    let step = isqrt_u64(h_rad) + 1;

    let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity((step + 2) as usize);
    let mut cur = EcPoint::Inf;
    for j in 0..=step {
        baby.entry(cur).or_insert(j);
        cur = tmp.add(cur, pt);
    }
    let giant = tmp.mul(step, pt);
    let neg_giant = tmp.neg(giant);

    let mut found: Vec<u64> = Vec::new();
    let max_i = h_rad / step + 1;

    // Positive t: [p+1 - t]P = O => [t]P = M => M - i*step*P = j*P => t = i*step + j
    let mut gpos = m;
    for i in 0..=max_i {
        if let Some(&j) = baby.get(&gpos) {
            let t = i * step + j;
            if t <= h_rad && p + 1 > t {
                let n = p + 1 - t;
                if tmp.mul(n, pt) == EcPoint::Inf {
                    found.push(n);
                }
            }
        }
        gpos = tmp.add(gpos, neg_giant);
    }

    // Negative t: [p+1 + |t|]P = O => M + i*step*P = j*P => |t| = i*step - j (or M + j*P = -i*step*P)
    // Equivalent: [|t|]P = -M => -M - i*step*P = j*P
    let mut gneg = tmp.neg(m);
    for i in 0..=max_i {
        if let Some(&j) = baby.get(&gneg) {
            let abs_t = i * step + j;
            if abs_t > 0 && abs_t <= h_rad {
                let n = p + 1 + abs_t;
                if tmp.mul(n, pt) == EcPoint::Inf {
                    found.push(n);
                }
            }
        }
        gneg = tmp.add(gneg, neg_giant);
    }

    found.sort_unstable();
    found.dedup();
    if found.len() != 1 {
        return None;
    }
    let n = found[0];
    // For b >= 12 (p >= 2048), any prime n > 4*sqrt(p) is strictly unique in Hasse interval
    if n > 2 * h_rad && n != p && n != p + 1 && is_prime(n) {
        Some(n)
    } else {
        None
    }
}

pub fn generate_cold_curves(bits_list: &[u32], seed: u64) -> Vec<EcCurve> {
    let mut rng = SplitMix64::new(seed);
    let mut used_p = HashSet::new();
    let mut curves = Vec::with_capacity(bits_list.len());

    for &b in bits_list {
        let p = generate_prime_of_bits(b, &mut rng, &mut used_p);
        loop {
            let a = rng.gen_range(1, p);
            let bv = rng.gen_range(1, p);
            let disc = add_mod(
                mul_mod(4, mul_mod(a, mul_mod(a, a, p), p), p),
                mul_mod(27, mul_mod(bv, bv, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            // Pick a random point on the curve
            let mut gen_opt = None;
            let probe = EcCurve {
                bits: b,
                p,
                a,
                b: bv,
                order: 0,
                trace: 0,
                gen: EcPoint::Inf,
            };
            for _ in 0..32 {
                let x = rng.gen_range(1, p);
                if let Some(pt) = probe.lift_x(x) {
                    if let EcPoint::Affine(_, y) = pt {
                        if y != 0 {
                            gen_opt = Some(pt);
                            break;
                        }
                    }
                }
            }
            let Some(gen) = gen_opt else {
                continue;
            };
            if let Some(order) = find_prime_order_bsgs(p, a, bv, gen) {
                let trace = (p as i64) + 1 - (order as i64);
                let curve = EcCurve {
                    bits: b,
                    p,
                    a,
                    b: bv,
                    order,
                    trace,
                    gen,
                };
                debug_assert!(curve.is_on_curve(gen));
                debug_assert_eq!(curve.mul(order, gen), EcPoint::Inf);
                curves.push(curve);
                break;
            }
        }
    }
    curves
}

// ============================================================================
// Panel 3: Cold Prime-Field E(F_p) Triple NFS Obstruction (28 Curves, 28,000 Targets)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub trace: i64,
    // 3A
    pub hom_pairs: usize,
    pub mult_hom_fails: usize,
    pub add_hom_fails: usize,
    pub nfs_smooth_pairs: usize,
    pub nfs_x_lifted_to_ec: usize,
    pub nfs_all_factors_lifted: usize,
    pub nfs_valid_ec_factorizations: usize,
    // 3B
    pub stride_checks: usize,
    pub stride_hits: usize,
    pub stride_expected_null: f64,
    pub stride_var_null: f64,
    // 3C
    pub frob_triples: usize,
    pub frob_pi_fixed_ok: usize,
    pub frob_collapse_ok: usize,
    pub frob_mean_norm_ratio: f64,
    pub frob_min_norm_ratio: f64,
}

fn harvest_two_sided_smooth_pairs(
    poly: &QuadPoly,
    b_bound: u64,
    count: usize,
) -> Vec<SmoothPair> {
    let fb_rat = primes_up_to(b_bound);
    let alg_primes: Vec<u64> = fb_rat
        .iter()
        .copied()
        .filter(|&rp| !poly.roots_mod_prime(rp).is_empty())
        .collect();
    let mut out = Vec::with_capacity(count);
    let mut b_cur = 1i64;
    let a_lim = 800i64;
    while out.len() < count && b_cur < 2000 {
        for a in -a_lim..=a_lim {
            if a == 0 || gcd_u64(a.unsigned_abs(), b_cur as u64) != 1 {
                continue;
            }
            let r_val = (a as i128) - (b_cur as i128) * (poly.m as i128);
            let a_val = poly.homog(a, b_cur);
            if r_val.abs() <= 1 || a_val.abs() <= 1 {
                continue;
            }
            if let Some((r_fac, _)) = trial_factor_over_primes(r_val.unsigned_abs(), &fb_rat) {
                // Require genuinely composite rational side (>= 2 prime factors with multiplicity)
                let total_e: u32 = r_fac.iter().map(|&(_, e)| e).sum();
                if total_e < 2 {
                    continue;
                }
                if trial_factor_over_primes(a_val.unsigned_abs(), &alg_primes).is_some() {
                    out.push((a, b_cur, r_fac));
                    if out.len() >= count {
                        break;
                    }
                }
            }
        }
        b_cur += 1;
    }
    out
}

pub fn run_panel3(
    curves: &[EcCurve],
    hom_pairs: usize,
    smooth_pairs: usize,
    stride_primes: &[u64],
    stride_starts_per_q: usize,
    stride_steps: usize,
    frob_triples: usize,
    seed_hom: u64,
    seed_stride: u64,
    seed_frob: u64,
) -> Vec<Panel3CurveRow> {
    let mut rng_h = SplitMix64::new(seed_hom);
    let mut rng_s = SplitMix64::new(seed_stride);
    let mut rng_f = SplitMix64::new(seed_frob);
    let mut rows = Vec::with_capacity(curves.len());

    for curve in curves {
        // ---- 3A: Non-homomorphism & Smoothness Closure Failure ----
        let mut mult_fails = 0usize;
        let mut add_fails = 0usize;
        for _ in 0..hom_pairs {
            let u = rng_h.gen_range(1, curve.order);
            let mut v = rng_h.gen_range(1, curve.order);
            while v == u || (u + v).is_multiple_of(curve.order) {
                v = rng_h.gen_range(1, curve.order);
            }
            let p1 = curve.mul(u, curve.gen);
            let p2 = curve.mul(v, curve.gen);
            let p3 = curve.add(p1, p2);
            if let (EcPoint::Affine(x1, _), EcPoint::Affine(x2, _), EcPoint::Affine(x3, _)) =
                (p1, p2, p3)
            {
                if x3 != mul_mod(x1, x2, curve.p) {
                    mult_fails += 1;
                }
                if x3 != add_mod(x1, x2, curve.p) {
                    add_fails += 1;
                }
            }
        }

        // Two-sided NFS smooth pairs mapped to E(F_p)
        let poly = QuadPoly::select_base_m(curve.p);
        let b_bound = 211u64;
        let fb_rat = primes_up_to(b_bound);
        let lifted_fb: Vec<Option<EcPoint>> = fb_rat.iter().map(|&pr| curve.lift_x(pr)).collect();
        let pairs = harvest_two_sided_smooth_pairs(&poly, b_bound, smooth_pairs);
        let mut x_lifted = 0usize;
        let mut all_fac_lifted = 0usize;
        let mut valid_ec_fac = 0usize;
        for &(a, b_cur, ref r_fac) in &pairs {
            let x_val = ((a as i128) - (b_cur as i128) * (poly.m as i128))
                .rem_euclid(curve.p as i128) as u64;
            if let Some(px) = curve.lift_x(x_val) {
                x_lifted += 1;
                let mut sum_pt = EcPoint::Inf;
                let mut all_ok = true;
                for &(fi, e) in r_fac {
                    if let Some(pf) = lifted_fb[fi] {
                        sum_pt = curve.add(sum_pt, curve.mul(e as u64, pf));
                    } else {
                        all_ok = false;
                        break;
                    }
                }
                if all_ok {
                    all_fac_lifted += 1;
                    if px == sum_pt || px == curve.neg(sum_pt) {
                        valid_ec_fac += 1;
                    }
                }
            }
        }

        // ---- 3B: Ideal q-Stride Sieve Collapse on E(F_p) ----
        let mut s_checks = 0usize;
        let mut s_hits = 0usize;
        let mut s_exp = 0.0f64;
        let mut s_var = 0.0f64;
        for &q in stride_primes {
            let step_pt = curve.mul(q, curve.gen);
            let p_q = (((curve.p - 1) / q) + 1) as f64 / (curve.p as f64);
            let mut starts_found = 0usize;
            while starts_found < stride_starts_per_q {
                let a = rng_s.gen_range(1, curve.order);
                let mut cur = curve.mul(a, curve.gen);
                if let EcPoint::Affine(x0, _) = cur {
                    if x0.is_multiple_of(q) {
                        starts_found += 1;
                        for _ in 0..stride_steps {
                            cur = curve.add(cur, step_pt);
                            s_checks += 1;
                            if let EcPoint::Affine(xk, _) = cur {
                                if xk.is_multiple_of(q) {
                                    s_hits += 1;
                                }
                            }
                        }
                        s_exp += (stride_steps as f64) * p_q;
                        s_var += (stride_steps as f64) * p_q * (1.0 - p_q);
                    }
                }
            }
        }

        // ---- 3C: Frobenius Z[pi] Collapse on E(F_p) ----
        let log2_p = (curve.p as f64).log2();
        let mut frob_pi_ok = 0usize;
        let mut frob_col_ok = 0usize;
        let mut norm_ratio_sum = 0.0f64;
        let mut norm_ratio_min = f64::INFINITY;
        for _ in 0..frob_triples {
            let k = rng_f.gen_range(1, curve.order);
            let pt = curve.mul(k, curve.gen);
            let mut a = (rng_f.gen_range(0, 1001) as i64) - 500;
            let bv = rng_f.gen_range(1, 501) as i64;
            while a == 0 || gcd_u64(a.unsigned_abs(), bv as u64) != 1 {
                a = (rng_f.gen_range(0, 1001) as i64) - 500;
            }
            let pi_pt = curve.frobenius(pt);
            if pi_pt == pt {
                frob_pi_ok += 1;
            }
            let lhs = curve.add(curve.mul_signed(a, pt), curve.neg(curve.mul_signed(bv, pi_pt)));
            let rhs = curve.mul_signed(a - bv, pt);
            if lhs == rhs {
                frob_col_ok += 1;
            }
            // N_{Z[pi]/Z}(a - b*pi) = a^2 - t*a*b + p*b^2
            let a128 = a as i128;
            let b128 = bv as i128;
            let t128 = curve.trace as i128;
            let p128 = curve.p as i128;
            let norm = a128 * a128 - t128 * a128 * b128 + p128 * b128 * b128;
            debug_assert!(norm > 0);
            let ratio = (norm as f64).log2() / log2_p;
            norm_ratio_sum += ratio;
            if ratio < norm_ratio_min {
                norm_ratio_min = ratio;
            }
        }

        rows.push(Panel3CurveRow {
            bits: curve.bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            order: curve.order,
            trace: curve.trace,
            hom_pairs,
            mult_hom_fails: mult_fails,
            add_hom_fails: add_fails,
            nfs_smooth_pairs: pairs.len(),
            nfs_x_lifted_to_ec: x_lifted,
            nfs_all_factors_lifted: all_fac_lifted,
            nfs_valid_ec_factorizations: valid_ec_fac,
            stride_checks: s_checks,
            stride_hits: s_hits,
            stride_expected_null: s_exp,
            stride_var_null: s_var,
            frob_triples,
            frob_pi_fixed_ok: frob_pi_ok,
            frob_collapse_ok: frob_col_ok,
            frob_mean_norm_ratio: norm_ratio_sum / (frob_triples as f64),
            frob_min_norm_ratio: norm_ratio_min,
        });
    }
    rows
}

// ============================================================================
// Panel 4: End-to-End Live Benchmarks (W=16 Negation EC Pollard Rho & Probes)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel4EcRow {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub rho_targets: usize,
    pub rho_verified: usize,
    pub rho_mean_ops: f64,
    pub rho_mean_wall_ms: f64,
    pub rho_peak_bytes: usize,
    pub nfs_probe_rels_harvested: usize,
    pub nfs_probe_valid_ec_rels: usize,
    pub nfs_probe_ops: u64,
    pub nfs_probe_solved: bool,
    pub frob_probe_smooth_norms: usize,
    pub frob_probe_independent_2d_rels: usize,
    pub frob_probe_ops: u64,
    pub frob_probe_solved: bool,
}

fn solve_ec_pollard_rho_w16_neg(
    curve: &EcCurve,
    q_pt: EcPoint,
    rng: &mut SplitMix64,
) -> (u64, u64, f64, usize, bool) {
    let t0 = Instant::now();
    let n = curve.order;
    let half_p = curve.p / 2;
    let mut ops = 0u64;
    // W = 16 table: 16 * (EcPoint + u64 + u64) = 16 * 32 = 512 B + state = 608 B O(1) RAM
    let peak_bytes = 16 * (std::mem::size_of::<EcPoint>() + 16) + 96;

    for _attempt in 0..32 {
        let mut r_pts = [EcPoint::Inf; 16];
        let mut r_a = [0u64; 16];
        let mut r_b = [0u64; 16];
        for i in 0..16 {
            let a = rng.gen_range(1, n);
            let b = rng.gen_range(1, n);
            r_a[i] = a;
            r_b[i] = b;
            r_pts[i] = curve.add(curve.mul(a, curve.gen), curve.mul(b, q_pt));
        }

        // Negation-reduced canonical step with deterministic 2-cycle escape
        let canon = |pt: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64, bool) {
            match pt {
                EcPoint::Affine(nx, ny) if ny > half_p => {
                    let ca = if a == 0 { 0 } else { n - a };
                    let cb = if b == 0 { 0 } else { n - b };
                    (EcPoint::Affine(nx, curve.p - ny), ca, cb, true)
                }
                _ => (pt, a, b, false),
            }
        };
        let hash_pt = |pt: EcPoint| -> usize {
            match pt {
                EcPoint::Inf => 0usize,
                EcPoint::Affine(x, _) => ((x ^ (x >> 4) ^ (x >> 9)) & 15) as usize,
            }
        };
        let step = |pt: EcPoint, a: u64, b: u64, ops: &mut u64| -> (EcPoint, u64, u64) {
            let idx = hash_pt(pt);
            let next = curve.add(pt, r_pts[idx]);
            *ops += 1;
            let (mut cp, mut ca, mut cb, flipped) =
                canon(next, add_mod(a, r_a[idx], n), add_mod(b, r_b[idx], n));
            // Escape exact negation 2-cycle: flipped && hash(cp) == idx
            let mut esc = 0usize;
            while (flipped || esc > 0) && hash_pt(cp) == idx && esc < 4 {
                esc += 1;
                let idx2 = (idx + esc) & 15;
                let n2 = curve.add(cp, r_pts[idx2]);
                *ops += 1;
                let (c2, a2, b2, _) =
                    canon(n2, add_mod(ca, r_a[idx2], n), add_mod(cb, r_b[idx2], n));
                cp = c2;
                ca = a2;
                cb = b2;
            }
            (cp, ca, cb)
        };

        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let p0_raw = curve.add(curve.mul(a0, curve.gen), curve.mul(b0, q_pt));
        let (p0, a0, b0, _) = canon(p0_raw, a0, b0);
        let (mut tp, mut ta, mut tb) = (p0, a0, b0);
        let (mut hp, mut ha, mut hb) = step(p0, a0, b0, &mut ops);
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 40 * isqrt_u64(n) + 2048;
        let mut steps_taken = 0u64;

        while tp != hp && steps_taken < max_steps {
            if power == lam {
                tp = hp;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            (hp, ha, hb) = step(hp, ha, hb, &mut ops);
            lam += 1;
            steps_taken += 1;
        }
        if tp != hp {
            continue;
        }
        let db = sub_mod(hb, tb, n);
        if db == 0 {
            continue;
        }
        let da = sub_mod(ta, ha, n);
        if let Some(inv_db) = mod_inv(db, n) {
            let k_rec = mul_mod(da, inv_db, n);
            if curve.mul(k_rec, curve.gen) == q_pt {
                return (
                    k_rec,
                    ops,
                    t0.elapsed().as_secs_f64() * 1000.0,
                    peak_bytes,
                    true,
                );
            }
            // Check negated scalar in case of opposite sign branch
            let k_neg = (n - k_rec) % n;
            if curve.mul(k_neg, curve.gen) == q_pt {
                return (
                    k_neg,
                    ops,
                    t0.elapsed().as_secs_f64() * 1000.0,
                    peak_bytes,
                    true,
                );
            }
        }
    }
    (
        0,
        ops,
        t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes,
        false,
    )
}

pub fn run_panel4(
    curves: &[EcCurve],
    targets_per_curve: usize,
    probe_budget: usize,
    seed_targets: u64,
    seed_walks: u64,
) -> Vec<Panel4EcRow> {
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_w = SplitMix64::new(seed_walks);
    let mut rows = Vec::with_capacity(curves.len());
    let fb_probe = primes_up_to(97);

    for curve in curves {
        // 1. Live W = 16 negation Pollard rho
        let mut verified = 0usize;
        let mut ops_sum = 0u64;
        let mut wall_sum = 0.0f64;
        let mut peak_b = 0usize;
        for _ in 0..targets_per_curve {
            let k_true = rng_t.gen_range(2, curve.order - 1);
            let q_pt = curve.mul(k_true, curve.gen);
            let (k_rec, ops, wms, pb, ok) = solve_ec_pollard_rho_w16_neg(curve, q_pt, &mut rng_w);
            if ok && k_rec == k_true {
                verified += 1;
            }
            ops_sum += ops;
            wall_sum += wms;
            peak_b = peak_b.max(pb);
        }

        // 2. Live cold_ec_nfs_base_m_sieve_probe
        let poly = QuadPoly::select_base_m(curve.p);
        let lifted_fb: Vec<Option<EcPoint>> =
            fb_probe.iter().map(|&pr| curve.lift_x(pr)).collect();
        let pairs = harvest_two_sided_smooth_pairs(&poly, 97, probe_budget);
        let mut valid_ec_rels = 0usize;
        let mut nfs_probe_ops = (pairs.len() as u64) * (fb_probe.len() as u64);
        for &(a, b_cur, ref r_fac) in &pairs {
            let x_val = ((a as i128) - (b_cur as i128) * (poly.m as i128))
                .rem_euclid(curve.p as i128) as u64;
            nfs_probe_ops += 1;
            if let Some(px) = curve.lift_x(x_val) {
                let mut sum_pt = EcPoint::Inf;
                let mut all_ok = true;
                for &(fi, e) in r_fac {
                    if let Some(pf) = lifted_fb[fi] {
                        sum_pt = curve.add(sum_pt, curve.mul(e as u64, pf));
                        nfs_probe_ops += 1;
                    } else {
                        all_ok = false;
                        break;
                    }
                }
                if all_ok && (px == sum_pt || px == curve.neg(sum_pt)) {
                    valid_ec_rels += 1;
                }
            }
        }
        // Need >= 20 independent valid EC relations to solve linear system
        let nfs_probe_solved = valid_ec_rels >= 20;

        // 3. Live cold_ec_frobenius_norm_nfs_probe
        // Sieve Z[pi] norm N(a - b*pi) = a^2 - t*a*b + p*b^2 for B-smoothness;
        // test if (a - b*pi)(G) yields ANY point distinct from trivial 1D [a - b]G.
        let mut frob_smooth = 0usize;
        let mut frob_indep_2d = 0usize;
        let mut frob_ops = 0u64;
        let pi_g = curve.frobenius(curve.gen);
        let mut b_cur = 1i64;
        while frob_smooth < probe_budget && b_cur <= 64 {
            for a in -256i64..=256 {
                if a == 0 || gcd_u64(a.unsigned_abs(), b_cur as u64) != 1 {
                    continue;
                }
                let norm = (a as i128) * (a as i128)
                    - (curve.trace as i128) * (a as i128) * (b_cur as i128)
                    + (curve.p as i128) * (b_cur as i128) * (b_cur as i128);
                frob_ops += 1;
                if let Some((_, td_ops)) = trial_factor_over_primes(norm.unsigned_abs(), &fb_probe)
                {
                    frob_ops += td_ops;
                    frob_smooth += 1;
                    let act = curve.add(
                        curve.mul_signed(a, curve.gen),
                        curve.neg(curve.mul_signed(b_cur, pi_g)),
                    );
                    let triv = curve.mul_signed(a - b_cur, curve.gen);
                    if act != triv {
                        frob_indep_2d += 1;
                    }
                    if frob_smooth >= probe_budget {
                        break;
                    }
                }
            }
            b_cur += 1;
        }
        let frob_probe_solved = frob_indep_2d > 0;

        rows.push(Panel4EcRow {
            bits: curve.bits,
            p: curve.p,
            order: curve.order,
            rho_targets: targets_per_curve,
            rho_verified: verified,
            rho_mean_ops: (ops_sum as f64) / (targets_per_curve as f64),
            rho_mean_wall_ms: wall_sum / (targets_per_curve as f64),
            rho_peak_bytes: peak_b,
            nfs_probe_rels_harvested: pairs.len(),
            nfs_probe_valid_ec_rels: valid_ec_rels,
            nfs_probe_ops,
            nfs_probe_solved,
            frob_probe_smooth_norms: frob_smooth,
            frob_probe_independent_2d_rels: frob_indep_2d,
            frob_probe_ops: frob_ops,
            frob_probe_solved,
        });
    }
    rows
}

// ============================================================================
// OLS Linear Regression with 95% Confidence Interval
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r2: f64,
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut rss = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let e = y - (intercept + slope * x);
        rss += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - rss / syy } else { 1.0 };
    let df = (xs.len() as f64 - 2.0).max(1.0);
    let se_slope = (rss / df / sxx).sqrt();
    // Conservative t_{0.975} multiplier for n >= 16 (~2.12)
    let t_mult = if xs.len() >= 25 { 2.056 } else { 2.120 };
    OlsFit {
        slope,
        intercept,
        ci95_low: slope - t_mult * se_slope,
        ci95_high: slope + t_mult * se_slope,
        r2,
    }
}

// ============================================================================
// Release Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_base_m_polynomial_identities() {
        for &p in &[10007u64, 65537, 1_048_583, 1_000_000_007, 1_099_511_627_791] {
            let q2 = QuadPoly::select_base_m(p);
            assert_eq!(q2.eval_m(), p as i128);
            assert!(q2.c1.unsigned_abs() <= q2.m);
            assert!(q2.c0.unsigned_abs() <= q2.m);
            let q3 = CubicPoly::select_base_m(p);
            assert_eq!(q3.eval_m(), p as i128);
            assert!(q3.c2.unsigned_abs() <= q3.m);
            assert!(q3.c1.unsigned_abs() <= q3.m);
            assert!(q3.c0.unsigned_abs() <= q3.m);
        }
    }

    #[test]
    fn test_q_stride_ideal_periodicity() {
        let p = 1_000_000_007u64;
        let q2 = QuadPoly::select_base_m(p);
        let q3 = CubicPoly::select_base_m(p);
        for &q in &[3u64, 5, 7, 11, 13, 29, 97] {
            for a in -20i64..=20 {
                for b in 1i64..=5 {
                    for k in -3i64..=3 {
                        assert_eq!(
                            q2.homog(a + k * (q as i64), b).rem_euclid(q as i128),
                            q2.homog(a, b).rem_euclid(q as i128)
                        );
                        assert_eq!(
                            q3.homog(a + k * (q as i64), b).rem_euclid(q as i128),
                            q3.homog(a, b).rem_euclid(q as i128)
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn test_schirokauer_additivity_exact() {
        let p = 65537u64;
        let q = 257u64;
        let poly = QuadPoly::select_maximal_real(p, q);
        let eps = schirokauer_eps(&poly, q);
        let q2 = q * q;
        let c1_m = (poly.c1 as i128).rem_euclid(q2 as i128) as u64;
        let c0_m = (poly.c0 as i128).rem_euclid(q2 as i128) as u64;
        let mut rng = SplitMix64::new(42);
        let mut checked = 0;
        for _ in 0..50 {
            let u0 = (rng.gen_range(1, 200) as i64) - 100;
            let u1 = (rng.gen_range(1, 200) as i64) - 100;
            let v0 = (rng.gen_range(1, 200) as i64) - 100;
            let v1 = (rng.gen_range(1, 200) as i64) - 100;
            if poly.homog(u0, -u1).rem_euclid(q as i128) == 0
                || poly.homog(v0, -v1).rem_euclid(q as i128) == 0
            {
                continue;
            }
            let lu = schirokauer_map(&poly, u0, u1, q, eps);
            let lv = schirokauer_map(&poly, v0, v1, q, eps);
            let uv = quad_mul_mod(
                (
                    (u0 as i128).rem_euclid(q2 as i128) as u64,
                    (u1 as i128).rem_euclid(q2 as i128) as u64,
                ),
                (
                    (v0 as i128).rem_euclid(q2 as i128) as u64,
                    (v1 as i128).rem_euclid(q2 as i128) as u64,
                ),
                c1_m,
                c0_m,
                q2,
            );
            let (r0, r1) = quad_pow_mod(uv, eps, c1_m, c0_m, q2);
            let luv = (((r0 - 1) / q) % q, (r1 / q) % q);
            assert_eq!(luv.0, add_mod(lu.0, lv.0, q));
            assert_eq!(luv.1, add_mod(lu.1, lv.1, q));
            checked += 1;
        }
        assert!(checked >= 40);
    }

    #[test]
    fn test_live_nfs_fp_star_dlp_smoke() {
        let rows = run_panel1(&[14, 16, 18, 20], 20, 12, 101, 102, 103, 104);
        assert_eq!(rows.len(), 4);
        for r in &rows {
            assert!(r.nfs_verified, "NFS failed on p={} q={}", r.p, r.q);
            assert!(r.rho_verified, "Rho failed on p={} q={}", r.p, r.q);
            assert_eq!(r.schirokauer_additive_ok, r.schirokauer_pairs);
        }
    }

    #[test]
    fn test_cold_curve_frobenius_collapse_and_rho() {
        let curves = generate_cold_curves(&[12, 14], 777);
        assert_eq!(curves.len(), 2);
        let p3 = run_panel3(&curves, 50, 50, &[3, 5, 7], 4, 5, 50, 11, 12, 13);
        for r in &p3 {
            assert_eq!(r.frob_pi_fixed_ok, 50);
            assert_eq!(r.frob_collapse_ok, 50);
            assert_eq!(r.nfs_valid_ec_factorizations, 0);
            assert!(r.frob_mean_norm_ratio >= 1.0);
        }
        let p4 = run_panel4(&curves, 2, 32, 21, 22);
        for r in &p4 {
            assert_eq!(r.rho_verified, 2);
            assert!(!r.nfs_probe_solved);
            assert!(!r.frob_probe_solved);
        }
    }
}
