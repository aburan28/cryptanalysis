//! Explicit genus-3 addition and doubling for the imaginary model
//! `y² = f(x)`, `deg f = 7`, `h = 0` (`--explicit-add`, default off).
//!
//! The generic-position group law (both inputs reduced of weight 3, the `u`'s
//! coprime for addition / `gcd(u, 2v) = 1` for doubling, and the reduced sum
//! again of weight 3) is computed by a fixed, branch-free sequence of
//! `F_p` operations that specialises Cantor's composition-and-reduction to
//! degree 3: the only field inversions are one to invert a residue modulo the
//! cubic `u` (via the 3×3 multiplication matrix, so `O(1)` field operations and
//! no polynomial `xgcd`) and one per reduction step to normalise the quotient
//! to monic. Division by a monic polynomial is done without a field inversion.
//!
//! Every path that is **not** generic in this sense — either input of weight
//! below 3, non-coprime `u`'s (equal, opposite, or sharing a root), or a sum
//! that does not reduce to weight 3 — returns [`None`]; the caller
//! ([`super::cantor::HyperellipticCurve::add_divisors`]) then falls back to the
//! generic Cantor path and increments a counter, so the two paths together
//! realise exactly the same group law. The equivalence is a differential unit
//! test ([`super::cantor`] tests) against Cantor over ≥10⁵ random pairs and
//! every enumerable special case, and the index-calculus identity gate E0 on
//! full runs: the flag changes only the field-operation counts and the time,
//! never the divisors, the random stream, the relations or the logarithm.
//!
//! References (odd-characteristic genus-3 explicit formulae; the one-inversion
//! idea and the specialisation to degree 3): Pelzl–Wollinger–Guajardo–Paar
//! (CHES 2003 / ePrint 2003/026), Kuroki–Gonda–Matsuo–Chao–Tsujii (SCIS 2002),
//! Fan–Gong (CACR 2006-38). This module reimplements the generic cases and
//! verifies them against Cantor rather than transcribing a particular table.

use super::cantor::{Divisor, HyperellipticCurve};
use super::fp::{Fe, Fp};
use super::poly::Poly;

/// Quotient and remainder of `a` by the **monic** polynomial `m`
/// (`deg m ≥ 1`), using no field inversion. Returns `(q, r)` with
/// `a = q·m + r`, `deg r < deg m`.
fn divrem_monic(a: &Poly, m: &Poly, k: &Fp) -> (Poly, Poly) {
    let dm = m.degree().expect("monic divisor is nonzero");
    debug_assert!(m.leading() == Fe::ONE, "divisor must be monic");
    let mut r = a.c.clone();
    if r.len() < dm + 1 {
        return (Poly::zero(), a.clone());
    }
    let mut q = vec![Fe::ZERO; r.len() - dm];
    // r has at least dm+1 coefficients; reduce from the top.
    for i in (dm..r.len()).rev() {
        let coeff = r[i];
        if coeff.is_zero() {
            continue;
        }
        q[i - dm] = coeff;
        // r -= coeff · x^{i-dm} · m
        for j in 0..=dm {
            let t = k.mul(coeff, m.c[j]);
            r[i - dm + j] = k.sub(r[i - dm + j], t);
        }
    }
    (Poly::from_fe(q, k), Poly::from_fe(r, k))
}

/// Remainder of `a` modulo the monic polynomial `m`, no field inversion.
fn rem_monic(a: &Poly, m: &Poly, k: &Fp) -> Poly {
    divrem_monic(a, m, k).1
}

/// Reduce the three-coefficient residue `(e0 + e1·x + e2·x²)` of `x^j · a`
/// modulo the monic cubic `u = x³ + c2 x² + c1 x + c0`: used to build the
/// multiplication-by-`a` matrix. `col[j]` is `(x^j · a) mod u` in the basis
/// `1, x, x²`.
fn mult_matrix(a: &Poly, u: &Poly, k: &Fp) -> [[Fe; 3]; 3] {
    // columns: a, (x a) mod u, (x^2 a) mod u
    let mut cols = [[Fe::ZERO; 3]; 3];
    let mut cur = rem_monic(a, u, k); // deg <= 2
    for col in cols.iter_mut() {
        for (i, slot) in col.iter_mut().enumerate() {
            *slot = cur.c.get(i).copied().unwrap_or(Fe::ZERO);
        }
        // multiply by x and reduce mod u
        let mut shifted = vec![Fe::ZERO];
        shifted.extend_from_slice(&cur.c);
        cur = rem_monic(&Poly::from_fe(shifted, k), u, k);
    }
    cols
}

/// Inverse of the residue `a` (deg ≤ 2) in `F_p[x]/(u)`, `u` monic of degree 3,
/// via the 3×3 multiplication matrix and one field inversion. [`None`] when `a`
/// is not invertible (the determinant, i.e. the resultant `Res(a, u)`, is zero).
fn inv_mod_u(a: &Poly, u: &Poly, k: &Fp) -> Option<Poly> {
    let m = mult_matrix(a, u, k); // m[col][row]; column j = (x^j a) mod u
    // Work with rows/cols explicitly: matrix M with M[r][c] = m[c][r].
    let mm = |r: usize, c: usize| m[c][r];
    // determinant (cofactor expansion along row 0)
    let minor = |r0: usize, r1: usize, c0: usize, c1: usize| {
        k.sub(k.mul(mm(r0, c0), mm(r1, c1)), k.mul(mm(r0, c1), mm(r1, c0)))
    };
    let m00 = minor(1, 2, 1, 2);
    let m01 = minor(1, 2, 0, 2);
    let m02 = minor(1, 2, 0, 1);
    let det = k.sub(
        k.add(k.mul(mm(0, 0), m00), k.mul(mm(0, 2), m02)),
        k.mul(mm(0, 1), m01),
    );
    if det.is_zero() {
        return None;
    }
    let invdet = k.inv(det)?;
    // We need s with M·s = e0 = (1,0,0)^T, i.e. s = M^{-1} e0.
    // (M^{-1})_{i,0} = cofactor_{0,i} / det  (adjugate = transpose of cofactors).
    // cofactor_{0,0}=+m00, cofactor_{0,1}=-m01, cofactor_{0,2}=+m02.
    let s0 = k.mul(m00, invdet);
    let s1 = k.mul(k.neg(m01), invdet);
    let s2 = k.mul(m02, invdet);
    Some(Poly::from_fe(vec![s0, s1, s2], k))
}

/// One Cantor reduction step for the imaginary `h = 0` model: given a
/// semi-reduced `(u, v)` with `u` monic, `deg u > 3`, `u | v² − f`, return the
/// next `(u_new, v_new)` with `u_new` monic. One field inversion (the monic
/// normalisation). Returns [`None`] if the exact division fails (should not
/// happen for a genuine semi-reduced pair; a guard, not a fallback path).
fn reduce_step(curve: &HyperellipticCurve, u: &Poly, v: &Poly, k: &Fp) -> Option<(Poly, Poly)> {
    // num = f - v^2  (h = 0); u | num
    let num = curve.f.sub(&v.sqr(k), k);
    let (q, r) = divrem_monic(&num, u, k);
    if !r.is_zero() {
        return None;
    }
    // u_new = monic(q)  (one inversion)
    let lead = q.leading();
    let inv = k.inv(lead)?;
    let u_new = q.mul_scalar(inv, k);
    // v_new = (-v) mod u_new
    let v_new = rem_monic(&v.neg(k), &u_new, k);
    Some((u_new, v_new))
}

/// Explicit generic addition of two weight-3 reduced divisors with coprime
/// `u`'s, imaginary `h = 0` genus-3 model. Returns [`None`] on any non-generic
/// configuration (weight below 3, non-coprime `u`'s, or a sum not of weight 3),
/// so the caller falls back to Cantor. Field inversions: one for the
/// inverse-mod-`u` and one per reduction step (two), i.e. three per addition.
pub fn explicit_add(curve: &HyperellipticCurve, a: &Divisor, b: &Divisor) -> Option<Divisor> {
    if !curve.h.is_zero() || curve.genus != 3 {
        return None;
    }
    let k = &curve.field;
    if a.degree() != 3 || b.degree() != 3 {
        return None;
    }
    let (u1, v1) = (&a.u, &a.v);
    let (u2, v2) = (&b.u, &b.v);
    // residue a1 = u1 mod u2 = u1 - u2 (both monic deg 3)
    let a1 = u1.sub(u2, k);
    if a1.is_zero() {
        return None; // u1 == u2: not coprime (equal or opposite divisor)
    }
    let s = inv_mod_u(&a1, u2, k)?; // u1^{-1} mod u2, or None if not coprime
    // t = ((v2 - v1) * s) mod u2
    let diff = v2.sub(v1, k);
    let t = rem_monic(&diff.mul(&s, k), u2, k);
    // V = v1 + u1 * t   (deg <= 5), U = u1 * u2 (monic, deg 6)
    let bigv = v1.add(&u1.mul(&t, k), k);
    let bigu = u1.mul(u2, k);
    finish_reduction(curve, bigu, bigv, k)
}

/// Explicit generic doubling of a weight-3 reduced divisor with `gcd(u, 2v)=1`,
/// imaginary `h = 0` genus-3 model. Returns [`None`] on any non-generic
/// configuration. Field inversions: one for `(2v)^{-1} mod u` and one per
/// reduction step, i.e. three per doubling.
pub fn explicit_double(curve: &HyperellipticCurve, a: &Divisor, k: &Fp) -> Option<Divisor> {
    if !curve.h.is_zero() || curve.genus != 3 {
        return None;
    }
    if a.degree() != 3 {
        return None;
    }
    let (u, v) = (&a.u, &a.v);
    // z = (f - v^2)/u   (u | f - v^2 for a reduced divisor), deg z = 4
    let num = curve.f.sub(&v.sqr(k), k);
    let (z, r) = divrem_monic(&num, u, k);
    if !r.is_zero() {
        return None;
    }
    // need w = z * (2v)^{-1} mod u ; (2v) reduced mod u
    let two_v = v.add(v, k);
    let two_v_red = rem_monic(&two_v, u, k);
    if two_v_red.is_zero() {
        return None; // 2v ≡ 0 mod u (char 2 excluded already; v with u|2v)
    }
    let inv2v = inv_mod_u(&two_v_red, u, k)?; // None if gcd(u,2v) != 1
    let w = rem_monic(&z.mul(&inv2v, k), u, k);
    // V = v + u*w (deg <= 5), U = u^2 (monic deg 6)
    let bigv = v.add(&u.mul(&w, k), k);
    let bigu = u.sqr(k);
    finish_reduction(curve, bigu, bigv, k)
}

/// Shared tail: reduce a semi-reduced `(U, V)` with `U` monic of degree 6 down
/// to weight 3 by two [`reduce_step`]s, rejecting (as [`None`]) any result that
/// is not a genuine weight-3 reduced divisor.
fn finish_reduction(
    curve: &HyperellipticCurve,
    bigu: Poly,
    bigv: Poly,
    k: &Fp,
) -> Option<Divisor> {
    // deg U = 6 -> 4 -> 3
    let (u4, v4) = reduce_step(curve, &bigu, &bigv, k)?;
    if u4.degree()? != 4 {
        return None; // not the generic two-step reduction
    }
    let (u3, v3) = reduce_step(curve, &u4, &v4, k)?;
    if u3.degree()? != 3 {
        return None; // generic result must be weight 3
    }
    if v3.deg() >= 3 {
        return None;
    }
    Some(Divisor { u: u3, v: v3 })
}
