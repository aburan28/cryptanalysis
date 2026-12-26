#![forbid(unsafe_code)]

//! Elliptic curves over `F_p` and `F_{p^3}`, exact Semaev `S_3` slice ideal
//! `I_slice(Q, B) = <S_3(x_1, x_2, x_Q), P_B(x_1)>` with `O(D)` structured multiplication
//! operators + dense `D x D` multiplication matrices, `F_{p^2}`/`F_{p^3}` Weil-descent
//! `S_3`/`S_4^{sym}` builders, and matched cold `<-1>`-Pollard rho (`W = 16`).

use std::collections::HashMap;
use std::time::Instant;

use crate::field::{
    add_mod, find_non_residue, inv_mod, is_prime, mul_mod, neg_mod, sqrt_mod, sub_mod, Fp2, Fp3,
    Fp3Ctx, OpCounter, SplitMix64, UniPoly,
};
use crate::poly::{Mon, MonomialOrder, MulMatrix, Poly, SparseMulOps};

// ============================================================================
// Elliptic Curve E(F_p)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: PointFp,
}

impl CurveFp {
    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Inf => true,
            PointFp::Aff(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Aff(x, y) => PointFp::Aff(x, neg_mod(y, self.p)),
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp, ops: &mut OpCounter) -> PointFp {
        let p = self.p;
        match (p1, p2) {
            (PointFp::Inf, q) | (q, PointFp::Inf) => q,
            (PointFp::Aff(x1, y1), PointFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return PointFp::Inf;
                    }
                    // Doubling
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    ops.add_mul(2);
                    let inv = inv_mod(den, p).expect("nonzero 2y");
                    ops.add_inv(1);
                    let lam = mul_mod(num, inv, p);
                    let x3 = sub_mod(mul_mod(lam, lam, p), add_mod(x1, x1, p), p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    ops.add_mul(3);
                    PointFp::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let inv = inv_mod(den, p).expect("nonzero dx");
                    ops.add_inv(1);
                    let lam = mul_mod(num, inv, p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    ops.add_mul(3);
                    PointFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_scalar(&self, mut base: PointFp, mut k: u64, ops: &mut OpCounter) -> PointFp {
        let mut acc = PointFp::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp {
        let mut dummy = OpCounter::default();
        loop {
            let x = rng.gen_range(self.p);
            let x3 = mul_mod(mul_mod(x, x, self.p), x, self.p);
            let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = sqrt_mod(rhs, self.p, &mut dummy) {
                if y != 0 {
                    return PointFp::Aff(x, y);
                }
            }
        }
    }
}

/// Fast Hasse-interval BSGS order check for prime-order `E(F_p)` (`p >= 64`).
/// Returns `Some(N)` if `#E(F_p) = N` is prime and `N != p`.
fn check_prime_order_fp(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, PointFp)> {
    // Check non-singular: 4 a^3 + 27 b^2 != 0 mod p
    let a3 = mul_mod(mul_mod(a, a, p), a, p);
    let b2 = mul_mod(b, b, p);
    let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
    if disc == 0 {
        return None;
    }
    let tmp = CurveFp {
        p,
        a,
        b,
        order: 0,
        gen: PointFp::Inf,
    };
    let pt = tmp.random_point(rng);
    let mut ops = OpCounter::default();

    let two_sqrt = ((4.0 * (p as f64)).sqrt().ceil() as u64) + 2;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let width = hi - lo + 1;
    let m = (width as f64).sqrt().ceil() as u64 + 1;

    // Baby steps: j * P for j = 0..m
    let mut table: HashMap<PointFp, u64> = HashMap::with_capacity(m as usize + 2);
    let mut cur = PointFp::Inf;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = tmp.add(cur, pt, &mut ops);
    }
    let step = cur; // +m * P
    let mut gamma = tmp.mul_scalar(pt, lo, &mut ops);
    let mut candidates = Vec::new();
    for i in 0..=m {
        if let Some(&j) = table.get(&tmp.neg(gamma)) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi {
                candidates.push(cand);
            }
        }
        gamma = tmp.add(gamma, step, &mut ops);
    }
    candidates.sort_unstable();
    candidates.dedup();
    // Since 2 * lo > hi for p >= 37, any prime candidate N in [lo, hi] that kills P MUST equal #E(F_p)
    for &n in &candidates {
        if n != p && is_prime(n) && tmp.mul_scalar(pt, n, &mut ops) == PointFp::Inf {
            // Confirm on a second independent point
            let pt2 = tmp.random_point(rng);
            if tmp.mul_scalar(pt2, n, &mut ops) == PointFp::Inf {
                return Some((n, pt));
            }
        }
    }
    None
}

/// Generate a cold prime-order `E(F_p)` curve of exact bit length `bits` (`p in [2^{bits-1}, 2^bits)`).
pub fn gen_cold_prime_curve_fp(bits: u32, rng: &mut SplitMix64) -> CurveFp {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand_p = (lo + rng.gen_range(span)) | 1;
        if !is_prime(cand_p) {
            continue;
        }
        for _ in 0..24 {
            let a = 1 + rng.gen_range(cand_p - 1);
            let b = 1 + rng.gen_range(cand_p - 1);
            if let Some((order, gen)) = check_prime_order_fp(cand_p, a, b, rng) {
                return CurveFp {
                    p: cand_p,
                    a,
                    b,
                    order,
                    gen,
                };
            }
        }
    }
}

/// Build the exact polynomial `S_3(x_1, x_2, x_q)` in `F_p[x_1, x_2]`.
pub fn semaev_s3_poly_fp(curve: &CurveFp, x_q: u64, order: MonomialOrder) -> Poly {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let xq = x_q % p;
    let xq2 = mul_mod(xq, xq, p);
    let a2 = mul_mod(a, a, p);
    let m = |e0: u16, e1: u16| Mon { e: [e0, e1, 0] };

    // S_3(x_1, x_2, x_q) = (x_1 - x_2)^2 x_q^2 - 2((x_1 + x_2)(x_1 x_2 + A) + 2B) x_q
    //                      + (x_1 x_2 - A)^2 - 4 B (x_1 + x_2)
    let terms = vec![
        // (x_1^2 - 2 x_1 x_2 + x_2^2) x_q^2
        (m(2, 0), xq2),
        (m(1, 1), neg_mod(mul_mod(2, xq2, p), p)),
        (m(0, 2), xq2),
        // -2 x_q (x_1^2 x_2 + x_1 x_2^2 + A x_1 + A x_2 + 2 B)
        (m(2, 1), neg_mod(mul_mod(2, xq, p), p)),
        (m(1, 2), neg_mod(mul_mod(2, xq, p), p)),
        (m(1, 0), neg_mod(mul_mod(2, mul_mod(a, xq, p), p), p)),
        (m(0, 1), neg_mod(mul_mod(2, mul_mod(a, xq, p), p), p)),
        (m(0, 0), neg_mod(mul_mod(4, mul_mod(b, xq, p), p), p)),
        // x_1^2 x_2^2 - 2 A x_1 x_2 + A^2 - 4 B x_1 - 4 B x_2
        (m(2, 2), 1),
        (m(1, 1), neg_mod(mul_mod(2, a, p), p)),
        (m(0, 0), a2),
        (m(1, 0), neg_mod(mul_mod(4, b, p), p)),
        (m(0, 1), neg_mod(mul_mod(4, b, p), p)),
    ];
    Poly::from_terms(terms, p, order)
}

/// Evaluate `S_3(x_1, x_2, x_q) = 0` directly for fixed `x_1` and `x_q` by solving the quadratic
/// `(x_1 - x_q)^2 x_2^2 + c_1(x_1) x_2 + c_0(x_1) = 0` over `F_p`, returning all `F_p`-roots `x_2`.
pub fn direct_s3_x2_roots(
    curve: &CurveFp,
    x1: u64,
    x_q: u64,
    ops: &mut OpCounter,
) -> Vec<u64> {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let d = sub_mod(x1, x_q, p);
    let q2 = mul_mod(d, d, p);
    ops.add_mul(1);
    if q2 == 0 {
        return Vec::new();
    }
    let s = add_mod(x1, x_q, p);
    let pr = mul_mod(x1, x_q, p);
    let q1 = neg_mod(
        mul_mod(
            2,
            add_mod(mul_mod(s, add_mod(pr, a, p), p), mul_mod(2, b, p), p),
            p,
        ),
        p,
    );
    let pa = sub_mod(pr, a, p);
    let q0 = sub_mod(mul_mod(pa, pa, p), mul_mod(4, mul_mod(b, s, p), p), p);
    ops.add_mul(7);

    // Discriminant q1^2 - 4 q2 q0
    let disc = sub_mod(mul_mod(q1, q1, p), mul_mod(4, mul_mod(q2, q0, p), p), p);
    ops.add_mul(3);
    let Some(sr) = sqrt_mod(disc, p, ops) else {
        return Vec::new();
    };
    let inv2q2 = inv_mod(mul_mod(2, q2, p), p).expect("nonzero 2 q2");
    ops.add_mul(1);
    ops.add_inv(1);
    let r1 = mul_mod(sub_mod(sr, q1, p), inv2q2, p);
    let r2 = mul_mod(sub_mod(neg_mod(sr, p), q1, p), inv2q2, p);
    ops.add_mul(2);
    if r1 == r2 {
        vec![r1]
    } else {
        vec![r1, r2]
    }
}

// ============================================================================
// Exact Semaev Slice Ideal I_slice(Q, B) = <S_3(x_1, x_2, x_Q), P_B(x_1)>
// ============================================================================

/// Always-zero-dimensional Semaev slice algebra `A = F_p[x_1, x_2] / <S_3(x_1, x_2, x_Q), P_B(x_1)>`
/// with exact staircase basis `{x_1^i x_2^j : 0 <= i < |B|, 0 <= j < 2}` of dimension `D = 2 |B|`.
/// Provides BOTH:
/// 1. Exact `O(D)` structured operators `M_{x_1}` and `M_{x_2}` (using Ruffini division by `x_1 - x_Q`)
///    for `O(D^2)` Sparse Wiedemann RUR, AND
/// 2. Exact dense `D x D` multiplication matrices `M_{x_1}, M_{x_2}` for `O(D^3)` FGLM,
///    commutativity verification `M_{x_1} M_{x_2} == M_{x_2} M_{x_1}`, and Stickelberger verification.
#[derive(Clone, Debug)]
pub struct SemaevSlice {
    pub p: u64,
    pub b_len: usize,
    pub dim: usize,
    pub x_q: u64,
    /// Monic `P_B(x_1)` coefficients `0..=b_len` (`pb[b_len] == 1`).
    pub pb: Vec<u64>,
    /// Precomputed `P_B(x_Q)^{-1} mod p` for `O(|B|)` Ruffini division by `(x_1 - x_Q)`.
    pub inv_pb_xq: u64,
    /// `c_1(x_1)` = coeff of `x_2` in `S_3(x_1, x_2, x_Q)` (degree `<= 2`, `[c1_0, c1_1, c1_2]`).
    pub c1: [u64; 3],
    /// `c_0(x_1)` = constant term in `x_2` of `S_3(x_1, x_2, x_Q)` (degree `<= 2`, `[c0_0, c0_1, c0_2]`).
    pub c0: [u64; 3],
    pub basis: Vec<Mon>,
}

impl SemaevSlice {
    pub fn new(curve: &CurveFp, x_q: u64, pb_poly: &UniPoly, ops: &mut OpCounter) -> Option<Self> {
        let p = curve.p;
        let b_len = pb_poly.deg()?;
        let pb_at_xq = pb_poly.eval(x_q, p, ops);
        let inv_pb_xq = inv_mod(pb_at_xq, p)?;
        ops.add_inv(1);

        let a = curve.a;
        let b = curve.b;
        let xq = x_q % p;
        let xq2 = mul_mod(xq, xq, p);
        let a2 = mul_mod(a, a, p);
        ops.add_mul(2);

        // S_3(x_1, x_2, x_Q) = (x_1 - x_Q)^2 x_2^2 + c_1(x_1) x_2 + c_0(x_1)
        // c_1(x_1) = -2 x_Q x_1^2 + (-2 x_Q^2 - 2 A) x_1 + (-2 A x_Q - 4 B)
        let c1_2 = neg_mod(mul_mod(2, xq, p), p);
        let c1_1 = neg_mod(add_mod(mul_mod(2, xq2, p), mul_mod(2, a, p), p), p);
        let c1_0 = neg_mod(
            add_mod(mul_mod(2, mul_mod(a, xq, p), p), mul_mod(4, b, p), p),
            p,
        );
        // c_0(x_1) = x_Q^2 x_1^2 + (-2 A x_Q - 4 B) x_1 + (A^2 - 4 B x_Q)
        let c0_2 = xq2;
        let c0_1 = c1_0;
        let c0_0 = sub_mod(a2, mul_mod(4, mul_mod(b, xq, p), p), p);
        ops.add_mul(7);

        let mut pb = vec![0u64; b_len + 1];
        for (i, slot) in pb.iter_mut().enumerate() {
            *slot = pb_poly.coeff(i);
        }

        let mut basis = Vec::with_capacity(2 * b_len);
        for j in 0..2u16 {
            for i in 0..(b_len as u16) {
                basis.push(Mon { e: [i, j, 0] });
            }
        }

        Some(Self {
            p,
            b_len,
            dim: 2 * b_len,
            x_q: xq,
            pb,
            inv_pb_xq,
            c1: [c1_0, c1_1, c1_2],
            c0: [c0_0, c0_1, c0_2],
            basis,
        })
    }

    /// Exact `O(|B|)` multiplication of `f(x_1)` (deg `< |B|`) by `x_1` modulo `P_B(x_1)`.
    fn mul_by_x1_mod_pb(&self, f: &[u64], ops: &mut OpCounter) -> Vec<u64> {
        let n = self.b_len;
        let top = f[n - 1];
        let mut out = vec![0u64; n];
        out[1..n].copy_from_slice(&f[..(n - 1)]);
        if top != 0 {
            for (i, slot) in out.iter_mut().enumerate() {
                let pbi = self.pb[i];
                if pbi != 0 {
                    *slot = sub_mod(*slot, mul_mod(top, pbi, self.p), self.p);
                    ops.add_mul(1);
                }
            }
        }
        out
    }

    /// Exact `O(|B|)` multiplication of `f(x_1)` (deg `< |B|`) by quadratic `q(x_1) = q0 + q1 x_1 + q2 x_1^2` mod `P_B(x_1)`.
    fn mul_by_quad_mod_pb(&self, f: &[u64], q: [u64; 3], ops: &mut OpCounter) -> Vec<u64> {
        let n = self.b_len;
        let fx = self.mul_by_x1_mod_pb(f, ops);
        let fx2 = self.mul_by_x1_mod_pb(&fx, ops);
        let mut out = vec![0u64; n];
        for i in 0..n {
            let t0 = mul_mod(q[0], f[i], self.p);
            let t1 = mul_mod(q[1], fx[i], self.p);
            let t2 = mul_mod(q[2], fx2[i], self.p);
            ops.add_mul(3);
            out[i] = add_mod(add_mod(t0, t1, self.p), t2, self.p);
        }
        out
    }

    /// Exact `O(|B|)` computation of `h(x_1) * (x_1 - x_Q)^{-1} mod P_B(x_1)` via Ruffini synthetic division:
    /// Find `c = -h(x_Q) * P_B(x_Q)^{-1}` so `(x_1 - x_Q) | (h(x_1) + c P_B(x_1))`, then divide in `|B|` fmuls!
    fn div_by_x1_minus_xq_mod_pb(&self, h: &[u64], ops: &mut OpCounter) -> Vec<u64> {
        let n = self.b_len;
        let p = self.p;
        // Evaluate h(x_Q) via Horner
        let mut hx = 0u64;
        for &coeff in h.iter().rev() {
            hx = add_mod(mul_mod(hx, self.x_q, p), coeff, p);
            ops.add_mul(1);
        }
        let c = neg_mod(mul_mod(hx, self.inv_pb_xq, p), p);
        ops.add_mul(1);

        // Synthetic division of `g(x_1) = h(x_1) + c * P_B(x_1)` (deg n, top coeff c) by `(x_1 - x_Q)`
        let mut out = vec![0u64; n];
        let mut carry = c;
        for i in (0..n).rev() {
            out[i] = carry;
            let gi = add_mod(h[i], mul_mod(c, self.pb[i], p), p);
            carry = add_mod(mul_mod(carry, self.x_q, p), gi, p);
            ops.add_mul(2);
        }
        debug_assert_eq!(carry, 0, "Ruffini remainder must be identically zero");
        out
    }

    /// Exact `O(D)` application of `M_{x_1}` to `v = (f_0, f_1) in F_p^{2|B|}`.
    pub fn apply_mx1(&self, v: &[u64], ops: &mut OpCounter) -> Vec<u64> {
        let n = self.b_len;
        let mut out = Vec::with_capacity(2 * n);
        out.extend_from_slice(&self.mul_by_x1_mod_pb(&v[..n], ops));
        out.extend_from_slice(&self.mul_by_x1_mod_pb(&v[n..], ops));
        out
    }

    /// Exact `O(D)` application of `M_{x_1}^T` to `u = (u_0, u_1) in F_p^{2|B|}`.
    pub fn apply_mx1_transpose(&self, u: &[u64], ops: &mut OpCounter) -> Vec<u64> {
        let n = self.b_len;
        let p = self.p;
        let mut out = vec![0u64; 2 * n];
        for blk in 0..2 {
            let off = blk * n;
            for i in 0..(n - 1) {
                out[off + i] = u[off + i + 1];
            }
            let mut acc = 0u64;
            for i in 0..n {
                if u[off + i] != 0 && self.pb[i] != 0 {
                    acc = add_mod(acc, mul_mod(self.pb[i], u[off + i], p), p);
                    ops.add_mul(1);
                }
            }
            out[off + n - 1] = neg_mod(acc, p);
        }
        out
    }

    /// Exact `O(D)` application of `M_{x_2}` to `v = (f_0, f_1) in F_p^{2|B|}`:
    /// `x_2 * (f_0 + f_1 x_2) = f_0 x_2 + f_1 x_2^2`
    /// where `x_2^2 = -(c_1(x_1) x_2 + c_0(x_1)) * (x_1 - x_Q)^{-2} mod P_B(x_1)`.
    pub fn apply_mx2(&self, v: &[u64], ops: &mut OpCounter) -> Vec<u64> {
        let n = self.b_len;
        let f0 = &v[..n];
        let f1 = &v[n..];
        let mut out = vec![0u64; 2 * n];
        // f_0 * x_2 -> upper block
        out[n..].copy_from_slice(f0);

        if f1.iter().all(|&x| x == 0) {
            return out;
        }
        // w = f_1 * (x_1 - x_Q)^{-2} mod P_B(x_1) in O(|B|)
        let w1 = self.div_by_x1_minus_xq_mod_pb(f1, ops);
        let w2 = self.div_by_x1_minus_xq_mod_pb(&w1, ops);

        let term0 = self.mul_by_quad_mod_pb(&w2, self.c0, ops);
        let term1 = self.mul_by_quad_mod_pb(&w2, self.c1, ops);
        for i in 0..n {
            out[i] = neg_mod(term0[i], self.p);
            out[n + i] = sub_mod(out[n + i], term1[i], self.p);
        }
        out
    }

    /// Build exact dense `D x D` multiplication matrices `[M_{x_1}, M_{x_2}]` for `FGLM`,
    /// commutativity checking, and Stickelberger verification.
    pub fn build_mul_matrices(&self, ops: &mut OpCounter) -> [MulMatrix; 2] {
        let d = self.dim;
        let mut cols1 = Vec::with_capacity(d);
        let mut cols2 = Vec::with_capacity(d);
        let mut ej = vec![0u64; d];
        for j in 0..d {
            ej[j] = 1;
            cols1.push(self.apply_mx1(&ej, ops));
            cols2.push(self.apply_mx2(&ej, ops));
            ej[j] = 0;
        }
        [
            MulMatrix::from_dense_cols(cols1),
            MulMatrix::from_dense_cols(cols2),
        ]
    }
}

impl SparseMulOps for SemaevSlice {
    fn dim(&self) -> usize {
        self.dim
    }
    fn nvars(&self) -> usize {
        2
    }
    fn apply_var(&self, var: usize, v: &[u64], ops: &mut OpCounter) -> Vec<u64> {
        match var {
            0 => self.apply_mx1(v, ops),
            1 => self.apply_mx2(v, ops),
            _ => unreachable!(),
        }
    }
    fn apply_var_transpose(&self, var: usize, u: &[u64], ops: &mut OpCounter) -> Vec<u64> {
        match var {
            0 => self.apply_mx1_transpose(u, ops),
            _ => panic!("only var 0 transpose is needed for 2-variable SemaevSlice RUR"),
        }
    }
}

// ============================================================================
// Matched Cold <-1>-Pollard Rho (W = 16) over E(F_p)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub ops: OpCounter,
    pub wall_ns: u64,
}

#[inline]
fn canonical_neg_fp(pt: PointFp, a: u64, b: u64, p: u64, n: u64) -> (PointFp, u64, u64) {
    match pt {
        PointFp::Inf => (PointFp::Inf, a, b),
        PointFp::Aff(x, y) => {
            if y > p - y {
                (PointFp::Aff(x, p - y), neg_mod(a, n), neg_mod(b, n))
            } else {
                (pt, a, b)
            }
        }
    }
}

pub fn pollard_rho_neg_w16_fp(curve: &CurveFp, target_q: PointFp, seed: u64) -> RhoResult {
    let t0 = Instant::now();
    let n = curve.order;
    let p = curve.p;
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(seed);

    // O(1) well-mixed walk table using powers of two [2^0..2^4]G and [2^0..2^4]Q (8 doublings + ~24 adds)
    let mut g_pow = [PointFp::Inf; 5];
    let mut q_pow = [PointFp::Inf; 5];
    g_pow[0] = curve.gen;
    q_pow[0] = target_q;
    for k in 1..5 {
        g_pow[k] = curve.add(g_pow[k - 1], g_pow[k - 1], &mut ops);
        q_pow[k] = curve.add(q_pow[k - 1], q_pow[k - 1], &mut ops);
    }
    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    let mut step_p = [PointFp::Inf; 16];
    for w in 0..16 {
        let ma = 1 + (rng.next_u64() % 31);
        let mb = 1 + (rng.next_u64() % 31);
        step_a[w] = ma % n;
        step_b[w] = mb % n;
        let mut pt = PointFp::Inf;
        for k in 0..5 {
            if (ma >> k) & 1 == 1 {
                pt = curve.add(pt, g_pow[k], &mut ops);
            }
            if (mb >> k) & 1 == 1 {
                pt = curve.add(pt, q_pow[k], &mut ops);
            }
        }
        step_p[w] = pt;
    }

    let mut steps = 0u64;
    for restart in 0..32u64 {
        let mut seen: HashMap<u64, (u64, u64)> = HashMap::new();
        let mut a = 0u64;
        let mut b = 0u64;
        let mut cur = PointFp::Inf;
        for _ in 0..4 {
            let idx = (rng.next_u64() & 15) as usize;
            a = add_mod(a, step_a[idx], n);
            b = add_mod(b, step_b[idx], n);
            cur = curve.add(cur, step_p[idx], &mut ops);
        }
        let (c0, a0, b0) = canonical_neg_fp(cur, a, b, p, n);
        cur = c0;
        a = a0;
        b = b0;
        let mut prev_x = u64::MAX;

        let max_steps = ((n as f64).sqrt() as u64).saturating_mul(16).max(512);
        for _ in 0..max_steps {
            let x_key = match cur {
                PointFp::Inf => u64::MAX,
                PointFp::Aff(x, _) => x,
            };
            if let Some(&(oa, ob)) = seen.get(&x_key) {
                if ob != b {
                    let num = sub_mod(oa, a, n);
                    let den = sub_mod(b, ob, n);
                    if let Some(inv_d) = inv_mod(den, n) {
                        let k = mul_mod(num, inv_d, n);
                        let mut chk = OpCounter::default();
                        if curve.mul_scalar(curve.gen, k, &mut chk) == target_q {
                            return RhoResult {
                                recovered_k: k,
                                verified: true,
                                steps,
                                ops,
                                wall_ns: t0.elapsed().as_nanos() as u64,
                            };
                        }
                    }
                }
                // Try negated collision (oa, ob) -> (-oa, -ob)
                let noa = neg_mod(oa, n);
                let nob = neg_mod(ob, n);
                if nob != b {
                    let num = sub_mod(noa, a, n);
                    let den = sub_mod(b, nob, n);
                    if let Some(inv_d) = inv_mod(den, n) {
                        let k = mul_mod(num, inv_d, n);
                        let mut chk = OpCounter::default();
                        if curve.mul_scalar(curve.gen, k, &mut chk) == target_q {
                            return RhoResult {
                                recovered_k: k,
                                verified: true,
                                steps,
                                ops,
                                wall_ns: t0.elapsed().as_nanos() as u64,
                            };
                        }
                    }
                }
                // Trivial cycle -> restart walk
                break;
            }
            seen.insert(x_key, (a, b));

            // Pick walk step via x-coordinate hash, with 1-step fruitless-cycle escape
            let mut idx = ((x_key.wrapping_mul(0x9e37_79b9) ^ restart) & 15) as usize;
            let nxt_raw = curve.add(cur, step_p[idx], &mut ops);
            let na = add_mod(a, step_a[idx], n);
            let nb = add_mod(b, step_b[idx], n);
            let (mut nc, mut ca, mut cb) = canonical_neg_fp(nxt_raw, na, nb, p, n);
            steps += 1;
            if let PointFp::Aff(nx, _) = nc {
                if nx == prev_x {
                    idx = (idx + 1) & 15;
                    let esc_raw = curve.add(cur, step_p[idx], &mut ops);
                    let ea = add_mod(a, step_a[idx], n);
                    let eb = add_mod(b, step_b[idx], n);
                    let (ec, eca, ecb) = canonical_neg_fp(esc_raw, ea, eb, p, n);
                    nc = ec;
                    ca = eca;
                    cb = ecb;
                    steps += 1;
                }
            }
            prev_x = x_key;
            cur = nc;
            a = ca;
            b = cb;
        }
    }
    RhoResult {
        recovered_k: 0,
        verified: false,
        steps,
        ops,
        wall_ns: t0.elapsed().as_nanos() as u64,
    }
}

// ============================================================================
// Elliptic Curves over F_{p^3}, Weil Descent S_3 / S_4^{sym}, & Matched Rho
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp3 {
    Inf,
    Aff(Fp3, Fp3),
}

#[derive(Clone, Debug)]
pub struct CurveFp3 {
    pub ctx: Fp3Ctx,
    pub a: Fp3,
    pub b: Fp3,
    pub full_order: u64,
    pub sub_order: u64,
    pub gen: PointFp3,
}

impl CurveFp3 {
    pub fn neg(&self, pt: PointFp3) -> PointFp3 {
        match pt {
            PointFp3::Inf => PointFp3::Inf,
            PointFp3::Aff(x, y) => PointFp3::Aff(x, self.ctx.neg(y)),
        }
    }

    pub fn add(&self, p1: PointFp3, p2: PointFp3, ops: &mut OpCounter) -> PointFp3 {
        match (p1, p2) {
            (PointFp3::Inf, q) | (q, PointFp3::Inf) => q,
            (PointFp3::Aff(x1, y1), PointFp3::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.ctx.add(y1, y2).is_zero() {
                        return PointFp3::Inf;
                    }
                    let x1_2 = self.ctx.sqr(x1, ops);
                    let num = self.ctx.add(self.ctx.scale(x1_2, 3), self.a);
                    let den = self.ctx.add(y1, y1);
                    let inv = self.ctx.inv(den, ops).expect("nonzero 2y");
                    let lam = self.ctx.mul(num, inv, ops);
                    let lam2 = self.ctx.sqr(lam, ops);
                    let x3 = self.ctx.sub(lam2, self.ctx.add(x1, x1));
                    let y3 = self.ctx.sub(self.ctx.mul(lam, self.ctx.sub(x1, x3), ops), y1);
                    PointFp3::Aff(x3, y3)
                } else {
                    let num = self.ctx.sub(y2, y1);
                    let den = self.ctx.sub(x2, x1);
                    let inv = self.ctx.inv(den, ops).expect("nonzero dx");
                    let lam = self.ctx.mul(num, inv, ops);
                    let lam2 = self.ctx.sqr(lam, ops);
                    let x3 = self.ctx.sub(self.ctx.sub(lam2, x1), x2);
                    let y3 = self.ctx.sub(self.ctx.mul(lam, self.ctx.sub(x1, x3), ops), y1);
                    PointFp3::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_scalar(&self, mut base: PointFp3, mut k: u64, ops: &mut OpCounter) -> PointFp3 {
        let mut acc = PointFp3::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp3 {
        let mut dummy = OpCounter::default();
        let p = self.ctx.p;
        loop {
            let x = Fp3 {
                c0: rng.gen_range(p),
                c1: rng.gen_range(p),
                c2: rng.gen_range(p),
            };
            let x2 = self.ctx.sqr(x, &mut dummy);
            let x3 = self.ctx.mul(x2, x, &mut dummy);
            let rhs = self.ctx.add(self.ctx.add(x3, self.ctx.mul(self.a, x, &mut dummy)), self.b);
            if let Some(y) = self.ctx.sqrt(rhs, &mut dummy) {
                if !y.is_zero() {
                    return PointFp3::Aff(x, y);
                }
            }
        }
    }

    /// Subfield factor base `F = {P in E(F_{p^3}) : x(P) in F_p}` (`|F| ~ p/2 ~ N^{1/3}`).
    pub fn subfield_factor_base(&self, ops: &mut OpCounter) -> Vec<(u64, PointFp3)> {
        let p = self.ctx.p;
        let mut fb = Vec::new();
        for x0 in 0..p {
            let x = Fp3::from_fp(x0, p);
            let x2 = self.ctx.sqr(x, ops);
            let x3 = self.ctx.mul(x2, x, ops);
            let rhs = self.ctx.add(self.ctx.add(x3, self.ctx.mul(self.a, x, ops)), self.b);
            if let Some(y) = self.ctx.sqrt(rhs, ops) {
                if !y.is_zero() {
                    // Pick canonical sign
                    let ny = self.ctx.neg(y);
                    let cy = if (y.c0, y.c1, y.c2) <= (ny.c0, ny.c1, ny.c2) {
                        y
                    } else {
                        ny
                    };
                    fb.push((x0, PointFp3::Aff(x, cy)));
                }
            }
        }
        fb
    }
}

/// Generate a non-subfield curve `E / F_{p^3}` with prime order `N = #E(F_{p^3})` (`N ~ p^3`).
pub fn gen_curve_fp3(p: u64, rng: &mut SplitMix64) -> CurveFp3 {
    let ctx = Fp3Ctx::new(p);
    let q = p * p * p;
    let two_sqrt = ((4.0 * (q as f64)).sqrt().ceil() as u64) + 2;
    let lo = (q + 1).saturating_sub(two_sqrt);
    let hi = q + 1 + two_sqrt;
    let width = hi - lo + 1;
    let m = (width as f64).sqrt().ceil() as u64 + 1;

    let mut dummy = OpCounter::default();
    loop {
        // Ensure non-subfield curve (c1, c2 nonzero) so Weil descent is genuinely non-degenerate
        let a = Fp3 {
            c0: 1 + rng.gen_range(p - 1),
            c1: 1 + rng.gen_range(p - 1),
            c2: rng.gen_range(p),
        };
        let b = Fp3 {
            c0: 1 + rng.gen_range(p - 1),
            c1: rng.gen_range(p),
            c2: 1 + rng.gen_range(p - 1),
        };
        // Non-singular check
        let a2 = ctx.sqr(a, &mut dummy);
        let a3 = ctx.mul(a2, a, &mut dummy);
        let b2 = ctx.sqr(b, &mut dummy);
        if ctx.add(ctx.scale(a3, 4), ctx.scale(b2, 27)).is_zero() {
            continue;
        }
        let tmp = CurveFp3 {
            ctx: ctx.clone(),
            a,
            b,
            full_order: 0,
            sub_order: 0,
            gen: PointFp3::Inf,
        };
        let pt = tmp.random_point(rng);
        let mut table: HashMap<PointFp3, u64> = HashMap::with_capacity(m as usize + 2);
        let mut cur = PointFp3::Inf;
        for j in 0..m {
            table.entry(cur).or_insert(j);
            cur = tmp.add(cur, pt, &mut dummy);
        }
        let step = cur; // +m * P
        let mut gamma = tmp.mul_scalar(pt, lo, &mut dummy);
        let mut found_n = None;
        for i in 0..=m {
            if let Some(&j) = table.get(&tmp.neg(gamma)) {
                let cand = lo + i * m + j;
                if cand >= lo
                    && cand <= hi
                    && is_prime(cand)
                    && tmp.mul_scalar(pt, cand, &mut dummy) == PointFp3::Inf
                {
                    let pt2 = tmp.random_point(rng);
                    if tmp.mul_scalar(pt2, cand, &mut dummy) == PointFp3::Inf {
                        found_n = Some(cand);
                        break;
                    }
                }
            }
            gamma = tmp.add(gamma, step, &mut dummy);
        }
        if let Some(n) = found_n {
            let cand_curve = CurveFp3 {
                ctx: ctx.clone(),
                a,
                b,
                full_order: n,
                sub_order: n,
                gen: pt,
            };
            // Ensure generic non-depleted subfield factor base |F| >= p/2 - 1
            let fb_cnt = cand_curve.subfield_factor_base(&mut dummy).len() as u64;
            if fb_cnt >= p / 2 {
                return cand_curve;
            }
        }
    }
}

#[inline]
fn canonical_neg_fp3(pt: PointFp3, a: u64, b: u64, ctx: &Fp3Ctx, n: u64) -> (PointFp3, u64, u64) {
    match pt {
        PointFp3::Inf => (PointFp3::Inf, a, b),
        PointFp3::Aff(x, y) => {
            let ny = ctx.neg(y);
            if (y.c0, y.c1, y.c2) > (ny.c0, ny.c1, ny.c2) {
                (PointFp3::Aff(x, ny), neg_mod(a, n), neg_mod(b, n))
            } else {
                (pt, a, b)
            }
        }
    }
}

pub fn pollard_rho_neg_w16_fp3(curve: &CurveFp3, target_q: PointFp3, seed: u64) -> RhoResult {
    let t0 = Instant::now();
    let n = curve.sub_order;
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(seed);

    // O(1) well-mixed walk table using powers of two [2^0..2^4]G and [2^0..2^4]Q
    let mut g_pow = [PointFp3::Inf; 5];
    let mut q_pow = [PointFp3::Inf; 5];
    g_pow[0] = curve.gen;
    q_pow[0] = target_q;
    for k in 1..5 {
        g_pow[k] = curve.add(g_pow[k - 1], g_pow[k - 1], &mut ops);
        q_pow[k] = curve.add(q_pow[k - 1], q_pow[k - 1], &mut ops);
    }
    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    let mut step_p = [PointFp3::Inf; 16];
    for w in 0..16 {
        let ma = 1 + (rng.next_u64() % 31);
        let mb = 1 + (rng.next_u64() % 31);
        step_a[w] = ma % n;
        step_b[w] = mb % n;
        let mut pt = PointFp3::Inf;
        for k in 0..5 {
            if (ma >> k) & 1 == 1 {
                pt = curve.add(pt, g_pow[k], &mut ops);
            }
            if (mb >> k) & 1 == 1 {
                pt = curve.add(pt, q_pow[k], &mut ops);
            }
        }
        step_p[w] = pt;
    }

    let mut steps = 0u64;
    for restart in 0..32u64 {
        let mut seen: HashMap<Fp3, (u64, u64)> = HashMap::new();
        let mut a = 0u64;
        let mut b = 0u64;
        let mut cur_raw = PointFp3::Inf;
        for _ in 0..4 {
            let idx = (rng.next_u64() & 15) as usize;
            a = add_mod(a, step_a[idx], n);
            b = add_mod(b, step_b[idx], n);
            cur_raw = curve.add(cur_raw, step_p[idx], &mut ops);
        }
        let (mut cur, mut ca, mut cb) = canonical_neg_fp3(cur_raw, a, b, &curve.ctx, n);
        let mut prev_x: Option<Fp3> = None;

        let max_steps = ((n as f64).sqrt() as u64).saturating_mul(16).max(512);
        for _ in 0..max_steps {
            let PointFp3::Aff(xk, _) = cur else {
                break;
            };
            if let Some(&(oa, ob)) = seen.get(&xk) {
                for (ta, tb) in [(oa, ob), (neg_mod(oa, n), neg_mod(ob, n))] {
                    if tb != cb {
                        let num = sub_mod(ta, ca, n);
                        let den = sub_mod(cb, tb, n);
                        if let Some(inv_d) = inv_mod(den, n) {
                            let k = mul_mod(num, inv_d, n);
                            let mut chk = OpCounter::default();
                            if curve.mul_scalar(curve.gen, k, &mut chk) == target_q {
                                return RhoResult {
                                    recovered_k: k,
                                    verified: true,
                                    steps,
                                    ops,
                                    wall_ns: t0.elapsed().as_nanos() as u64,
                                };
                            }
                        }
                    }
                }
                break;
            }
            seen.insert(xk, (ca, cb));

            let h = xk
                .c0
                .wrapping_mul(0x9e37_79b9)
                ^ xk.c1.wrapping_mul(0xbf58_476d)
                ^ xk.c2.wrapping_mul(0x94d0_49bb)
                ^ restart;
            let mut idx = (h & 15) as usize;
            let nxt_raw = curve.add(cur, step_p[idx], &mut ops);
            a = add_mod(ca, step_a[idx], n);
            b = add_mod(cb, step_b[idx], n);
            let (mut nc, mut nca, mut ncb) = canonical_neg_fp3(nxt_raw, a, b, &curve.ctx, n);
            steps += 1;
            if let PointFp3::Aff(nx, _) = nc {
                if Some(nx) == prev_x {
                    idx = (idx + 1) & 15;
                    let esc_raw = curve.add(cur, step_p[idx], &mut ops);
                    let ea = add_mod(ca, step_a[idx], n);
                    let eb = add_mod(cb, step_b[idx], n);
                    let (ec, eca, ecb) = canonical_neg_fp3(esc_raw, ea, eb, &curve.ctx, n);
                    nc = ec;
                    nca = eca;
                    ncb = ecb;
                    steps += 1;
                }
            }
            prev_x = Some(xk);
            cur = nc;
            ca = nca;
            cb = ncb;
        }
    }
    RhoResult {
        recovered_k: 0,
        verified: false,
        steps,
        ops,
        wall_ns: t0.elapsed().as_nanos() as u64,
    }
}

/// Expand `S_3^{sym}(e_1, e_2; x_q) = 0` over `F_{p^2}` into 2 quadratic equations in `F_p[e_1, e_2]` (`D = 4`).
pub fn weil_descent_s3_sym_fp2(a: Fp2, b: Fp2, x_q: Fp2, p: u64, order: MonomialOrder) -> Vec<Poly> {
    let nr = find_non_residue(p);
    let xq2 = x_q.mul(x_q, nr, p);
    let a2 = a.mul(a, nr, p);
    let axq = a.mul(x_q, nr, p);
    let bxq = b.mul(x_q, nr, p);
    let m = |e0: u16, e1: u16| Mon { e: [e0, e1, 0] };

    let mut t0 = Vec::new();
    let mut t1 = Vec::new();
    let mut push = |mon: Mon, v: Fp2| {
        if v.c0 != 0 {
            t0.push((mon, v.c0));
        }
        if v.c1 != 0 {
            t1.push((mon, v.c1));
        }
    };
    push(m(2, 0), xq2);
    push(m(0, 1), Fp2::ZERO.sub(xq2.scale(4 % p, p), p));
    push(m(1, 1), Fp2::ZERO.sub(x_q.scale(2 % p, p), p));
    push(m(1, 0), Fp2::ZERO.sub(axq.scale(2 % p, p), p));
    push(m(0, 0), Fp2::ZERO.sub(bxq.scale(4 % p, p), p));
    push(m(0, 2), Fp2::ONE);
    push(m(0, 1), Fp2::ZERO.sub(a.scale(2 % p, p), p));
    push(m(0, 0), a2);
    push(m(1, 0), Fp2::ZERO.sub(b.scale(4 % p, p), p));
    vec![Poly::from_terms(t0, p, order), Poly::from_terms(t1, p, order)]
}

/// Expand `S_3^{sym}(e_1, e_2, e_3) = (e_2 - A)^2 - 4 e_1 (e_3 + B) = 0` over `F_{p^3}` into
/// 3 equations in `F_p[e_1, e_2, e_3]` (`D = 1` constant independent of `p`).
pub fn weil_descent_s3_sym_fp3_3var(
    ctx: &Fp3Ctx,
    a: Fp3,
    b: Fp3,
    order: MonomialOrder,
) -> Vec<Poly> {
    let mut dummy = OpCounter::default();
    let p = ctx.p;
    let a2 = ctx.sqr(a, &mut dummy);
    let m = |e0: u16, e1: u16, e2: u16| Mon { e: [e0, e1, e2] };
    let mut ts = [Vec::new(), Vec::new(), Vec::new()];
    let mut push = |mon: Mon, v: Fp3| {
        if v.c0 != 0 {
            ts[0].push((mon, v.c0));
        }
        if v.c1 != 0 {
            ts[1].push((mon, v.c1));
        }
        if v.c2 != 0 {
            ts[2].push((mon, v.c2));
        }
    };
    push(m(0, 2, 0), Fp3::ONE);
    push(m(0, 1, 0), ctx.neg(ctx.scale(a, 2 % p)));
    push(m(0, 0, 0), a2);
    push(m(1, 0, 1), ctx.neg(Fp3::from_fp(4 % p, p)));
    push(m(1, 0, 0), ctx.neg(ctx.scale(b, 4 % p)));
    ts.into_iter().map(|t| Poly::from_terms(t, p, order)).collect()
}

/// Evaluate exact `S_4(x_1, x_2, x_3, x_4) = Res_z(S_3(x_1, x_2, z), S_3(x_3, x_4, z))` over `F_{p^3}`.
pub fn eval_s4_fp3(
    ctx: &Fp3Ctx,
    a: Fp3,
    b: Fp3,
    xs: [u64; 3],
    x4: Fp3,
    ops: &mut OpCounter,
) -> Fp3 {
    let s3_c = |u: Fp3, v: Fp3, ops: &mut OpCounter| -> (Fp3, Fp3, Fp3) {
        let p = ctx.p;
        let d = ctx.sub(u, v);
        let c2 = ctx.sqr(d, ops);
        let s = ctx.add(u, v);
        let pr = ctx.mul(u, v, ops);
        let inner = ctx.add(ctx.mul(s, ctx.add(pr, a), ops), ctx.scale(b, 2 % p));
        let c1 = ctx.neg(ctx.scale(inner, 2 % p));
        let pa = ctx.sub(pr, a);
        let c0 = ctx.sub(ctx.sqr(pa, ops), ctx.scale(ctx.mul(b, s, ops), 4 % p));
        (c2, c1, c0)
    };
    let (a2, a1, a0) = s3_c(Fp3::from_fp(xs[0], ctx.p), Fp3::from_fp(xs[1], ctx.p), ops);
    let (b2, b1, b0) = s3_c(Fp3::from_fp(xs[2], ctx.p), x4, ops);
    let t1 = ctx.sub(ctx.mul(a2, b0, ops), ctx.mul(a0, b2, ops));
    let t2 = ctx.sub(ctx.mul(a2, b1, ops), ctx.mul(a1, b2, ops));
    let t3 = ctx.sub(ctx.mul(a1, b0, ops), ctx.mul(a0, b1, ops));
    ctx.sub(ctx.sqr(t1, ops), ctx.mul(t2, t3, ops))
}

/// Precomputed `35 x 35` inverse Vandermonde interpolator for exact symmetric
/// `S_4^{sym}(e_1, e_2, e_3; x_r) = Res_z(S_3(x_1, x_2, z), S_3(x_3, x_r, z))` over `F_{p^3}`.
#[derive(Clone, Debug)]
pub struct S4SymInterpolator {
    pub p: u64,
    pub mons: Vec<Mon>,
    pub sample_triples: Vec<(u64, u64, u64)>,
    pub inv_vand: Vec<Vec<u64>>,
}

impl S4SymInterpolator {
    pub fn new(p: u64) -> Self {
        let mut mons = Vec::with_capacity(35);
        for d in 0..=4u16 {
            for i in 0..=d {
                for j in 0..=(d - i) {
                    let k = d - i - j;
                    mons.push(Mon { e: [i, j, k] });
                }
            }
        }
        assert_eq!(mons.len(), 35);
        let mut rng = SplitMix64::new(0x54a5_81b0_u64 ^ p);
        loop {
            let mut basis_rows: Vec<(usize, Vec<u64>)> = Vec::with_capacity(35);
            let mut triples = Vec::with_capacity(35);
            let mut mat = vec![vec![0u64; 70]; 35];
            let mut tries = 0usize;
            while triples.len() < 35 && tries < 2000 {
                tries += 1;
                let x1 = rng.gen_range(p);
                let x2 = rng.gen_range(p);
                let x3 = rng.gen_range(p);
                let e1 = add_mod(add_mod(x1, x2, p), x3, p);
                let e2 = add_mod(
                    add_mod(mul_mod(x1, x2, p), mul_mod(x1, x3, p), p),
                    mul_mod(x2, x3, p),
                    p,
                );
                let e3 = mul_mod(mul_mod(x1, x2, p), x3, p);
                let pows = |v: u64| -> [u64; 5] {
                    let v2 = mul_mod(v, v, p);
                    let v3 = mul_mod(v2, v, p);
                    let v4 = mul_mod(v2, v2, p);
                    [1, v, v2, v3, v4]
                };
                let pe1 = pows(e1);
                let pe2 = pows(e2);
                let pe3 = pows(e3);
                let mut row = vec![0u64; 35];
                for (c, mon) in mons.iter().enumerate() {
                    row[c] = mul_mod(
                        mul_mod(pe1[mon.e[0] as usize], pe2[mon.e[1] as usize], p),
                        pe3[mon.e[2] as usize],
                        p,
                    );
                }
                // Check linear independence incrementally
                let mut tmp = row.clone();
                for (pc, brow) in &basis_rows {
                    let f = tmp[*pc];
                    if f != 0 {
                        for c in 0..35 {
                            if brow[c] != 0 {
                                tmp[c] = sub_mod(tmp[c], mul_mod(f, brow[c], p), p);
                            }
                        }
                    }
                }
                if let Some(piv) = (0..35).find(|&c| tmp[c] != 0) {
                    let inv = inv_mod(tmp[piv], p).expect("nonzero pivot");
                    for x in &mut tmp {
                        *x = mul_mod(*x, inv, p);
                    }
                    basis_rows.push((piv, tmp));
                    let r = triples.len();
                    mat[r][..35].copy_from_slice(&row);
                    mat[r][35 + r] = 1;
                    triples.push((x1, x2, x3));
                }
            }
            if triples.len() < 35 {
                continue;
            }
            let mut ok = true;
            for col in 0..35 {
                let mut piv = col;
                while piv < 35 && mat[piv][col] == 0 {
                    piv += 1;
                }
                if piv == 35 {
                    ok = false;
                    break;
                }
                mat.swap(col, piv);
                let inv = inv_mod(mat[col][col], p).expect("nonzero pivot");
                for item in &mut mat[col][col..70] {
                    *item = mul_mod(*item, inv, p);
                }
                let piv_row = mat[col].clone();
                for (r, row) in mat.iter_mut().enumerate() {
                    if r != col && row[col] != 0 {
                        let f = row[col];
                        for (cell, &pv) in row[col..70].iter_mut().zip(&piv_row[col..70]) {
                            *cell = sub_mod(*cell, mul_mod(f, pv, p), p);
                        }
                    }
                }
            }
            if ok {
                let inv_vand = mat.into_iter().map(|row| row[35..70].to_vec()).collect();
                return Self {
                    p,
                    mons,
                    sample_triples: triples,
                    inv_vand,
                };
            }
        }
    }

    pub fn build_fp3_system(
        &self,
        ctx: &Fp3Ctx,
        a: Fp3,
        b: Fp3,
        x_r: Fp3,
        order: MonomialOrder,
        ops: &mut OpCounter,
    ) -> Vec<Poly> {
        let mut vals = Vec::with_capacity(35);
        for &(x1, x2, x3) in &self.sample_triples {
            vals.push(eval_s4_fp3(ctx, a, b, [x1, x2, x3], x_r, ops));
        }
        let mut ts = [Vec::new(), Vec::new(), Vec::new()];
        for r in 0..35 {
            let mut s0 = 0u64;
            let mut s1 = 0u64;
            let mut s2 = 0u64;
            for (&w, val) in self.inv_vand[r].iter().zip(&vals) {
                if w != 0 {
                    s0 = add_mod(s0, mul_mod(w, val.c0, self.p), self.p);
                    s1 = add_mod(s1, mul_mod(w, val.c1, self.p), self.p);
                    s2 = add_mod(s2, mul_mod(w, val.c2, self.p), self.p);
                    ops.add_mul(3);
                }
            }
            if s0 != 0 {
                ts[0].push((self.mons[r], s0));
            }
            if s1 != 0 {
                ts[1].push((self.mons[r], s1));
            }
            if s2 != 0 {
                ts[2].push((self.mons[r], s2));
            }
        }
        ts.into_iter().map(|t| Poly::from_terms(t, self.p, order)).collect()
    }
}

/// Solve `M * x = rhs mod N` (prime `N`) where columns `0..ncols-1` are factor-base logs
/// and column `ncols-1` is the secret `k`.
pub fn solve_ic_linear_system_mod_n(
    mut rows: Vec<Vec<u64>>,
    ncols: usize,
    n: u64,
    ops: &mut OpCounter,
) -> Option<u64> {
    let nrows = rows.len();
    let mut piv = 0usize;
    let mut piv_cols = vec![usize::MAX; ncols];
    for col in 0..ncols {
        let Some(r) = (piv..nrows).find(|&r| rows[r][col] != 0) else {
            continue;
        };
        rows.swap(piv, r);
        let inv = inv_mod(rows[piv][col], n)?;
        ops.add_inv(1);
        for item in &mut rows[piv][col..=ncols] {
            if *item != 0 {
                *item = mul_mod(*item, inv, n);
                ops.add_mul(1);
            }
        }
        let piv_row = rows[piv].clone();
        for (r_idx, row) in rows.iter_mut().enumerate().take(nrows) {
            if r_idx != piv && row[col] != 0 {
                let f = row[col];
                for k in col..=ncols {
                    let pv = piv_row[k];
                    if pv != 0 {
                        row[k] = sub_mod(row[k], mul_mod(f, pv, n), n);
                        ops.add_mul(1);
                    }
                }
            }
        }
        piv_cols[col] = piv;
        piv += 1;
        if piv == nrows {
            break;
        }
    }
    let k_row = piv_cols[ncols - 1];
    if k_row == usize::MAX {
        return None;
    }
    if (0..(ncols - 1)).any(|c| rows[k_row][c] != 0) {
        return None;
    }
    Some(rows[k_row][ncols])
}
