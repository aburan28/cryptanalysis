//! Exact Euclidean continued fractions, Wiener/Legendre recovery, exact 2D Gauss-Lagrange
//! `L_inf` Dirichlet minimal-box computation, and EC convergent probing.

use std::collections::BTreeSet;

use crate::arith::{isqrt_u128, mod_inv_u64};
use crate::ec::{Curve, Point};

#[derive(Clone, Copy, Debug)]
pub struct Convergent {
    pub step: usize,
    pub p: u128,
    pub q: u128,
}

/// Exact Euclidean continued-fraction convergents of `num / den`.
pub fn cf_convergents(mut num: u128, mut den: u128) -> Vec<Convergent> {
    assert!(den > 0);
    let mut out = Vec::with_capacity(64);
    let mut p_prev2: u128 = 0;
    let mut p_prev1: u128 = 1;
    let mut q_prev2: u128 = 1;
    let mut q_prev1: u128 = 0;
    let mut step = 0usize;
    while den != 0 {
        let a = num / den;
        let rem = num % den;
        let p_cur = a * p_prev1 + p_prev2;
        let q_cur = a * q_prev1 + q_prev2;
        out.push(Convergent {
            step,
            p: p_cur,
            q: q_cur,
        });
        p_prev2 = p_prev1;
        p_prev1 = p_cur;
        q_prev2 = q_prev1;
        q_prev1 = q_cur;
        num = den;
        den = rem;
        step += 1;
    }
    out
}

/// Legendre continued-fraction recovery: returns the step index where `(p_j, q_j) == (true_a, true_b)`.
pub fn legendre_cf_recover(u: u128, n: u128, true_a: u128, true_b: u128) -> Option<usize> {
    for c in cf_convergents(u, n) {
        if c.p == true_a && c.q == true_b {
            return Some(c.step);
        }
    }
    None
}

/// Live Wiener continued-fraction attack on small-`d` RSA `(n, e)`.
/// Returns `Some((d, p, q, hitting_step, total_cf_steps))`.
pub fn wiener_rsa_recover(n: u128, e: u128) -> Option<(u128, u128, u128, usize, usize)> {
    let convs = cf_convergents(e, n);
    let total_steps = convs.len();
    for c in convs {
        let k = c.p;
        let d = c.q;
        if k == 0 || d == 0 {
            continue;
        }
        let ed = e.checked_mul(d)?;
        if ed <= 1 || !(ed - 1).is_multiple_of(k) {
            continue;
        }
        let phi = (ed - 1) / k;
        if phi >= n {
            continue;
        }
        let s = n - phi + 1;
        let s2 = match s.checked_mul(s) {
            Some(v) => v,
            None => continue,
        };
        let four_n = 4u128 * n;
        if s2 < four_n {
            continue;
        }
        let disc = s2 - four_n;
        let r = isqrt_u128(disc);
        if r * r != disc {
            continue;
        }
        if !(s + r).is_multiple_of(2) || s < r {
            continue;
        }
        let q_fac = (s + r) / 2;
        let p_fac = (s - r) / 2;
        if p_fac > 1 && q_fac > 1 && p_fac * q_fac == n {
            return Some((d, p_fac, q_fac, c.step, total_steps));
        }
    }
    None
}

/// Exact minimum `L_inf` box radius `M(k) = min_{(a, b) != (0, 0), k*b == a mod N} max(|a|, |b|)`
/// via 2D Gauss-Lagrange reduction on `L(N, k) = <(N, 0), (k, 1)>` followed by exact
/// exhaustive `L_inf` search over `alpha, beta in {-2, -1, 0, 1, 2}`.
///
/// Returns `(a, b, m_k)` with `b > 0`, `k * b == a (mod N)`, and `m_k = max(|a|, b)`.
pub fn exact_dirichlet_min_box(n: u64, k: u64) -> (i64, i64, u64) {
    assert!(n >= 2 && k > 0 && k < n);
    let mut u = (n as i128, 0i128);
    let mut v = (k as i128, 1i128);

    // 2D Gauss-Lagrange L2 basis reduction (strictly decreasing on `2*|dot| > nu`).
    loop {
        let nu = u.0 * u.0 + u.1 * u.1;
        let nv = v.0 * v.0 + v.1 * v.1;
        if nv < nu {
            std::mem::swap(&mut u, &mut v);
            continue;
        }
        let dot = u.0 * v.0 + u.1 * v.1;
        if 2 * dot.abs() <= nu {
            break;
        }
        // Round dot / nu to nearest integer; guaranteed nonzero since 2*|dot| > nu.
        let mu = if dot >= 0 {
            (2 * dot + nu) / (2 * nu)
        } else {
            -((-2 * dot + nu) / (2 * nu))
        };
        v.0 -= mu * u.0;
        v.1 -= mu * u.1;
    }

    // Because {u, v} is Gauss-Lagrange L2-reduced (angle in [pi/3, 2pi/3]),
    // any L_inf-shortest nonzero vector in L(N, k) satisfies |alpha|, |beta| <= 2.
    let mut best_rad = i128::MAX;
    let mut best_vec = (0i128, 0i128);
    for alpha in -2i128..=2 {
        for beta in -2i128..=2 {
            if alpha == 0 && beta == 0 {
                continue;
            }
            let mut a = alpha * u.0 + beta * v.0;
            let mut b = alpha * u.1 + beta * v.1;
            if b < 0 || (b == 0 && a < 0) {
                a = -a;
                b = -b;
            }
            let rad = a.abs().max(b.abs());
            if rad < best_rad || (rad == best_rad && b > 0 && (best_vec.1 == 0 || b < best_vec.1)) {
                best_rad = rad;
                best_vec = (a, b);
            }
        }
    }

    let (a, b) = best_vec;
    debug_assert!(b > 0, "Dirichlet bound forces b != 0 for 0 < k < N");
    debug_assert_eq!(
        ((k as i128) * b - a).rem_euclid(n as i128),
        0,
        "Dirichlet congruence violated"
    );
    (a as i64, b as i64, best_rad as u64)
}

#[derive(Clone, Debug)]
pub struct CfProbeStats {
    pub num_convergents: usize,
    pub unique_candidates: usize,
    pub hit: bool,
}

/// Expand the exact continued fraction of `num / den` and test EVERY convergent `(p_j, q_j)`
/// directly in `E(F_p)` via the recurrence `[p_j]G = [a_j]([p_{j-1}]G) + [p_{j-2}]G` and
/// `[q_j]Q = [a_j]([q_{j-1}]Q) + [q_{j-2}]Q`, checking `[q_j]Q == +- [p_j]G`.
///
/// Also counts exact distinct nonzero candidate residues `+- p_j * q_j^{-1} mod N` tested
/// across all convergents for exact random-null calibration.
pub fn probe_observable_cf(
    curve: &Curve,
    g: Point,
    q: Point,
    mut num: u64,
    mut den: u64,
) -> CfProbeStats {
    assert!(den > 0);
    let n = curve.order;
    let mut ops = 0u64;

    let mut p_prev2: u64 = 0;
    let mut p_prev1: u64 = 1;
    let mut q_prev2: u64 = 1;
    let mut q_prev1: u64 = 0;

    let mut pt_p_prev2 = Point::Infinity; // [0]G
    let mut pt_p_prev1 = g; // [1]G
    let mut pt_q_prev2 = q; // [1]Q
    let mut pt_q_prev1 = Point::Infinity; // [0]Q

    let mut num_convergents = 0usize;
    let mut hit = false;
    let mut unique_cands: BTreeSet<u64> = BTreeSet::new();

    while den != 0 {
        let a = num / den;
        let rem = num % den;

        let p_cur = ((a as u128) * (p_prev1 as u128) + (p_prev2 as u128)) as u64;
        let q_cur = ((a as u128) * (q_prev1 as u128) + (q_prev2 as u128)) as u64;

        let pt_p_cur = curve.add(curve.mul(a, pt_p_prev1, &mut ops), pt_p_prev2, &mut ops);
        let pt_q_cur = curve.add(curve.mul(a, pt_q_prev1, &mut ops), pt_q_prev2, &mut ops);

        num_convergents += 1;

        let q_mod = q_cur % n;
        let p_mod = p_cur % n;
        if q_mod != 0 && p_mod != 0 {
            if let Some(q_inv) = mod_inv_u64(q_mod, n) {
                let c_pos = (((p_mod as u128) * (q_inv as u128)) % (n as u128)) as u64;
                let c_neg = n - c_pos;
                unique_cands.insert(c_pos);
                unique_cands.insert(c_neg);
            }
            // Direct group test `[q_j]Q == +- [p_j]G` via x-coordinate equality.
            if let (Point::Affine { x: xq, .. }, Point::Affine { x: xp, .. }) = (pt_q_cur, pt_p_cur)
                && xq == xp
            {
                hit = true;
            }
        }

        p_prev2 = p_prev1;
        p_prev1 = p_cur;
        q_prev2 = q_prev1;
        q_prev1 = q_cur;

        pt_p_prev2 = pt_p_prev1;
        pt_p_prev1 = pt_p_cur;
        pt_q_prev2 = pt_q_prev1;
        pt_q_prev1 = pt_q_cur;

        num = den;
        den = rem;
    }

    CfProbeStats {
        num_convergents,
        unique_candidates: unique_cands.len(),
        hit,
    }
}
