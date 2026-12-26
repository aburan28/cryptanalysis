#![forbid(unsafe_code)]

use crate::math::{
    add_mod_u128, add_mod_u64, first_n_primes, inv_mod_u128, inv_mod_u64, is_prime_u64,
    legendre_u64, mul_mod_u128, mul_mod_u64, neg_mod_u128, pow_mod_u128, pow_mod_u64, pow_u128,
    sub_mod_u128, sub_mod_u64, PointFp, SeedsConfig, SplitMix64,
};

// ---------------------------------------------------------------------------
// Control 1A: Split Nodal Cubic y^2 = x^3 + c*x^2 (c = s^2 mod p)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
pub struct NodalCurve {
    pub p: u64,
    pub s: u64,
    pub c: u64,
}

impl NodalCurve {
    pub fn new(p: u64, s: u64) -> Self {
        let s = s % p;
        assert!(s != 0);
        let c = mul_mod_u64(s, s, p);
        Self { p, s, c }
    }

    pub fn is_on_ns(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Inf => true,
            PointFp::Aff(x, y) => {
                if x == 0 && y == 0 {
                    return false;
                }
                let p = self.p;
                let lhs = mul_mod_u64(y, y, p);
                let x2 = mul_mod_u64(x, x, p);
                let rhs = add_mod_u64(mul_mod_u64(x2, x, p), mul_mod_u64(self.c, x2, p), p);
                lhs == rhs
            }
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp) -> PointFp {
        let p = self.p;
        match (p1, p2) {
            (PointFp::Inf, q) | (q, PointFp::Inf) => q,
            (PointFp::Aff(x1, y1), PointFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod_u64(y1, y2, p) == 0 {
                        return PointFp::Inf;
                    }
                    let num = add_mod_u64(
                        mul_mod_u64(3, mul_mod_u64(x1, x1, p), p),
                        mul_mod_u64(mul_mod_u64(2, self.c, p), x1, p),
                        p,
                    );
                    let den = mul_mod_u64(2, y1, p);
                    let lam = mul_mod_u64(num, inv_mod_u64(den, p).unwrap(), p);
                    let x3 = sub_mod_u64(
                        sub_mod_u64(mul_mod_u64(lam, lam, p), self.c, p),
                        mul_mod_u64(2, x1, p),
                        p,
                    );
                    let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x1, x3, p), p), y1, p);
                    PointFp::Aff(x3, y3)
                } else {
                    let num = sub_mod_u64(y2, y1, p);
                    let den = sub_mod_u64(x2, x1, p);
                    let lam = mul_mod_u64(num, inv_mod_u64(den, p).unwrap(), p);
                    let x3 = sub_mod_u64(
                        sub_mod_u64(sub_mod_u64(mul_mod_u64(lam, lam, p), self.c, p), x1, p),
                        x2,
                        p,
                    );
                    let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x1, x3, p), p), y1, p);
                    PointFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: PointFp) -> PointFp {
        let mut acc = PointFp::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Exact isomorphism `phi: E_ns(F_p) -> F_p^*`, `phi(x, y) = (y + s*x)/(y - s*x)`.
    pub fn phi(&self, pt: PointFp) -> u64 {
        match pt {
            PointFp::Inf => 1,
            PointFp::Aff(x, y) => {
                let p = self.p;
                let sx = mul_mod_u64(self.s, x, p);
                let num = add_mod_u64(y, sx, p);
                let den = sub_mod_u64(y, sx, p);
                mul_mod_u64(num, inv_mod_u64(den, p).unwrap(), p)
            }
        }
    }

    /// Exact inverse `phi^{-1}: F_p^* -> E_ns(F_p)`.
    pub fn phi_inv(&self, u: u64) -> PointFp {
        let p = self.p;
        let u = u % p;
        assert!(u != 0);
        if u == 1 {
            return PointFp::Inf;
        }
        let t = mul_mod_u64(
            self.s,
            mul_mod_u64(add_mod_u64(u, 1, p), inv_mod_u64(sub_mod_u64(u, 1, p), p).unwrap(), p),
            p,
        );
        let x = sub_mod_u64(mul_mod_u64(t, t, p), self.c, p);
        let y = mul_mod_u64(t, x, p);
        PointFp::Aff(x, y)
    }
}

/// Find a primitive root of safe prime `p = 2*r + 1`.
fn primitive_root_safe_prime(p: u64, r: u64) -> u64 {
    for g in 2..p {
        if pow_mod_u64(g, 2, p) != 1 && pow_mod_u64(g, r, p) != 1 {
            return g;
        }
    }
    unreachable!("safe prime must have a primitive root")
}

/// Factor `val` over small prime factor base `fb`; returns exponent vector if smooth.
fn factor_over_fb(mut val: u64, fb: &[u64]) -> Option<Vec<u64>> {
    if val == 0 {
        return None;
    }
    let mut exps = vec![0u64; fb.len()];
    for (i, &q) in fb.iter().enumerate() {
        while val.is_multiple_of(q) {
            val /= q;
            exps[i] += 1;
        }
        if val == 1 {
            return Some(exps);
        }
    }
    None
}

/// Solve full-rank linear system `A x = rhs (mod r)` where `r` is prime.
fn solve_linear_mod_prime(mut rows: Vec<(Vec<u64>, u64)>, ncols: usize, r: u64) -> Option<Vec<u64>> {
    let mut pivot_row = 0usize;
    let mut pivot_cols = Vec::with_capacity(ncols);
    for col in 0..ncols {
        let mut found = None;
        for (row_idx, row) in rows.iter().enumerate().skip(pivot_row) {
            if !row.0[col].is_multiple_of(r) {
                found = Some(row_idx);
                break;
            }
        }
        let p_idx = found?;
        rows.swap(pivot_row, p_idx);
        let inv_p = inv_mod_u64(rows[pivot_row].0[col], r)?;
        for c in col..ncols {
            rows[pivot_row].0[c] = mul_mod_u64(rows[pivot_row].0[c], inv_p, r);
        }
        rows[pivot_row].1 = mul_mod_u64(rows[pivot_row].1, inv_p, r);

        for row_idx in 0..rows.len() {
            if row_idx == pivot_row {
                continue;
            }
            let factor = rows[row_idx].0[col];
            if factor == 0 {
                continue;
            }
            for c in col..ncols {
                let sub = mul_mod_u64(factor, rows[pivot_row].0[c], r);
                rows[row_idx].0[c] = sub_mod_u64(rows[row_idx].0[c], sub, r);
            }
            let sub_rhs = mul_mod_u64(factor, rows[pivot_row].1, r);
            rows[row_idx].1 = sub_mod_u64(rows[row_idx].1, sub_rhs, r);
        }
        pivot_cols.push(col);
        pivot_row += 1;
    }
    // Check consistency on remaining rows
    for row in rows.iter().skip(pivot_row) {
        if !row.1.is_multiple_of(r) {
            return None;
        }
    }
    let mut sol = vec![0u64; ncols];
    for (i, &col) in pivot_cols.iter().enumerate() {
        sol[col] = rows[i].1 % r;
    }
    Some(sol)
}

/// Live `F_p^*` factor-base index calculus for safe prime `p = 2*r + 1`.
struct IndexCalculusFpStar {
    p: u64,
    r: u64,
    g: u64,
    fb: Vec<u64>,
    fb_logs_mod_r: Vec<u64>,
    relation_trials: u64,
}

impl IndexCalculusFpStar {
    fn build(p: u64, r: u64, bits: u32, rng: &mut SplitMix64) -> Self {
        let g = primitive_root_safe_prime(p, r);
        let fb_size = match bits {
            0..=18 => 16,
            19..=21 => 26,
            22..=24 => 40,
            25..=26 => 58,
            _ => 76,
        };
        let fb = first_n_primes(fb_size);
        let mut rows: Vec<(Vec<u64>, u64)> = Vec::new();
        let mut hit = vec![false; fb_size];
        let mut trials = 0u64;

        loop {
            let need_more = rows.len() < fb_size + 6 || hit.iter().any(|&h| !h);
            if !need_more {
                if let Some(sol) = solve_linear_mod_prime(rows.clone(), fb_size, r) {
                    // Self-check every factor base log mod r: g^(2*log_q) == q^2 mod p
                    let all_ok = fb.iter().zip(sol.iter()).all(|(&q, &lq)| {
                        pow_mod_u64(g, mul_mod_u64(2, lq, p - 1), p) == mul_mod_u64(q, q, p)
                    });
                    if all_ok {
                        return Self {
                            p,
                            r,
                            g,
                            fb,
                            fb_logs_mod_r: sol,
                            relation_trials: trials,
                        };
                    }
                }
            }
            trials += 1;
            let e = 1 + rng.gen_range(p - 2);
            let val = pow_mod_u64(g, e, p);
            if let Some(exps) = factor_over_fb(val, &fb) {
                for (i, &c) in exps.iter().enumerate() {
                    if c > 0 {
                        hit[i] = true;
                    }
                }
                let exps_mod_r: Vec<u64> = exps.into_iter().map(|c| c % r).collect();
                rows.push((exps_mod_r, e % r));
            }
        }
    }

    /// Compute discrete log `x in [0, p-2]` such that `g^x == target (mod p)`.
    fn dlog(&self, target: u64, rng: &mut SplitMix64) -> (u64, u64) {
        let mut trials = 0u64;
        loop {
            trials += 1;
            let e = rng.gen_range(self.p - 1);
            let cand = mul_mod_u64(target, pow_mod_u64(self.g, e, self.p), self.p);
            if let Some(exps) = factor_over_fb(cand, &self.fb) {
                let mut sum_mod_r = 0u64;
                for (c, &lq) in exps.iter().zip(self.fb_logs_mod_r.iter()) {
                    sum_mod_r = add_mod_u64(sum_mod_r, mul_mod_u64(*c % self.r, lq, self.r), self.r);
                }
                let x_mod_r = sub_mod_u64(sum_mod_r, e % self.r, self.r);
                // Determine parity mod 2 using Legendre symbol (g is primitive root, so QR <=> even log).
                let x_mod_2 = if legendre_u64(target, self.p) == 1 { 0 } else { 1 };
                // CRT between x_mod_r (mod r) and x_mod_2 (mod 2), r odd:
                let x = if x_mod_r % 2 == x_mod_2 {
                    x_mod_r
                } else {
                    x_mod_r + self.r
                };
                debug_assert_eq!(pow_mod_u64(self.g, x, self.p), target % self.p);
                return (x, trials);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Control 1B: Cuspidal Cubic y^2 = x^3 over F_p
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
pub struct CuspidalCurve {
    pub p: u64,
}

impl CuspidalCurve {
    pub fn new(p: u64) -> Self {
        Self { p }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp) -> PointFp {
        let p = self.p;
        match (p1, p2) {
            (PointFp::Inf, q) | (q, PointFp::Inf) => q,
            (PointFp::Aff(x1, y1), PointFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod_u64(y1, y2, p) == 0 {
                        return PointFp::Inf;
                    }
                    let num = mul_mod_u64(3, mul_mod_u64(x1, x1, p), p);
                    let den = mul_mod_u64(2, y1, p);
                    let lam = mul_mod_u64(num, inv_mod_u64(den, p).unwrap(), p);
                    let x3 = sub_mod_u64(mul_mod_u64(lam, lam, p), mul_mod_u64(2, x1, p), p);
                    let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x1, x3, p), p), y1, p);
                    PointFp::Aff(x3, y3)
                } else {
                    let num = sub_mod_u64(y2, y1, p);
                    let den = sub_mod_u64(x2, x1, p);
                    let lam = mul_mod_u64(num, inv_mod_u64(den, p).unwrap(), p);
                    let x3 = sub_mod_u64(sub_mod_u64(mul_mod_u64(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x1, x3, p), p), y1, p);
                    PointFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: PointFp) -> PointFp {
        let mut acc = PointFp::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Exact additive isomorphism `psi: E_ns(F_p) -> (F_p, +)`, `psi(x, y) = x / y`.
    pub fn psi(&self, pt: PointFp) -> u64 {
        match pt {
            PointFp::Inf => 0,
            PointFp::Aff(x, y) => mul_mod_u64(x, inv_mod_u64(y, self.p).unwrap(), self.p),
        }
    }

    pub fn psi_inv(&self, t: u64) -> PointFp {
        let p = self.p;
        let t = t % p;
        if t == 0 {
            return PointFp::Inf;
        }
        let inv_t = inv_mod_u64(t, p).unwrap();
        let x = mul_mod_u64(inv_t, inv_t, p);
        let y = mul_mod_u64(x, inv_t, p);
        PointFp::Aff(x, y)
    }
}

// ---------------------------------------------------------------------------
// Control 1C: Live Tate Curve E_q(Z/p^k Z): Y^2 + X*Y = X^3 + a4(q)*X + a6(q)
// ---------------------------------------------------------------------------

fn sigma_k_u128(n: u32, k: u32) -> u128 {
    let mut s = 0u128;
    for d in 1..=n {
        if n.is_multiple_of(d) {
            s += (d as u128).pow(k);
        }
    }
    s
}

#[derive(Clone, Copy, Debug)]
pub struct TateCurveZpk {
    pub p: u64,
    pub k: u32,
    pub m: u128,
    pub q: u128,
    pub a4: u128,
    pub a6: u128,
    pub s1: u128,
}

impl TateCurveZpk {
    pub fn new(p: u64, k: u32, c_q: u64) -> Self {
        assert!(!c_q.is_multiple_of(p));
        let m = pow_u128(p as u128, k);
        let q = mul_mod_u128(p as u128, c_q as u128, m);
        let mut a4 = 0u128;
        let mut a6 = 0u128;
        let mut s1 = 0u128;
        let mut qn = 1u128;
        for n in 1..k {
            qn = mul_mod_u128(qn, q, m);
            let s1n = sigma_k_u128(n, 1);
            let s3n = sigma_k_u128(n, 3);
            let s5n = sigma_k_u128(n, 5);
            assert_eq!((5 * s3n + 7 * s5n) % 12, 0);
            let c4_n = (5 * s3n) % m;
            let c6_n = ((5 * s3n + 7 * s5n) / 12) % m;
            a4 = sub_mod_u128(a4, mul_mod_u128(c4_n, qn, m), m);
            a6 = sub_mod_u128(a6, mul_mod_u128(c6_n, qn, m), m);
            s1 = add_mod_u128(s1, mul_mod_u128(s1n % m, qn, m), m);
        }
        Self {
            p,
            k,
            m,
            q,
            a4,
            a6,
            s1,
        }
    }

    /// Evaluate Tate parameterization `(X(u, q), Y(u, q)) mod p^k` for `u in (Z/p^k Z)^*`, `u != 1 mod p`.
    pub fn eval_tate(&self, u: u128) -> (u128, u128) {
        let m = self.m;
        let u = u % m;
        let uinv = inv_mod_u128(u, m).expect("u must be a p-adic unit");
        let x_term = |w: u128| -> u128 {
            let d = sub_mod_u128(1, w, m);
            let d2 = mul_mod_u128(d, d, m);
            mul_mod_u128(w, inv_mod_u128(d2, m).unwrap(), m)
        };
        let y_pos_term = |w: u128| -> u128 {
            let d = sub_mod_u128(1, w, m);
            let d3 = mul_mod_u128(mul_mod_u128(d, d, m), d, m);
            mul_mod_u128(mul_mod_u128(w, w, m), inv_mod_u128(d3, m).unwrap(), m)
        };
        let y_neg_term = |w: u128| -> u128 {
            let d = sub_mod_u128(1, w, m);
            let d3 = mul_mod_u128(mul_mod_u128(d, d, m), d, m);
            mul_mod_u128(w, inv_mod_u128(d3, m).unwrap(), m)
        };

        let mut x = sub_mod_u128(x_term(u), mul_mod_u128(2, self.s1, m), m);
        let mut y = add_mod_u128(y_pos_term(u), self.s1, m);
        let mut qn = 1u128;
        for _ in 1..self.k {
            qn = mul_mod_u128(qn, self.q, m);
            let w1 = mul_mod_u128(qn, u, m);
            let w2 = mul_mod_u128(qn, uinv, m);
            x = add_mod_u128(x, add_mod_u128(x_term(w1), x_term(w2), m), m);
            y = sub_mod_u128(add_mod_u128(y, y_pos_term(w1), m), y_neg_term(w2), m);
        }
        (x, y)
    }

    /// Derivative `dX/du mod p^k` for Newton-Hensel inversion of `X(u, q) = target_x`.
    fn deriv_x(&self, u: u128) -> u128 {
        let m = self.m;
        let u = u % m;
        let uinv = inv_mod_u128(u, m).unwrap();
        let uinv2 = mul_mod_u128(uinv, uinv, m);
        // d/dw (w/(1-w)^2) = (1+w)/(1-w)^3
        let dx_dw = |w: u128| -> u128 {
            let num = add_mod_u128(1, w, m);
            let d = sub_mod_u128(1, w, m);
            let d3 = mul_mod_u128(mul_mod_u128(d, d, m), d, m);
            mul_mod_u128(num, inv_mod_u128(d3, m).unwrap(), m)
        };
        let mut res = dx_dw(u);
        let mut qn = 1u128;
        for _ in 1..self.k {
            qn = mul_mod_u128(qn, self.q, m);
            let w1 = mul_mod_u128(qn, u, m);
            let w2 = mul_mod_u128(qn, uinv, m);
            let t1 = mul_mod_u128(dx_dw(w1), qn, m);
            let t2 = mul_mod_u128(dx_dw(w2), mul_mod_u128(qn, uinv2, m), m);
            res = sub_mod_u128(add_mod_u128(res, t1, m), t2, m);
        }
        res
    }

    pub fn is_on_curve(&self, x: u128, y: u128) -> bool {
        let m = self.m;
        let lhs = add_mod_u128(mul_mod_u128(y, y, m), mul_mod_u128(x, y, m), m);
        let x2 = mul_mod_u128(x, x, m);
        let x3 = mul_mod_u128(x2, x, m);
        let rhs = add_mod_u128(add_mod_u128(x3, mul_mod_u128(self.a4, x, m), m), self.a6, m);
        lhs == rhs
    }

    /// Exact discriminant `Delta(E_q) mod p^k` and `j`-valuation check.
    /// For `Y^2 + XY = X^3 + a4 X + a6`:
    /// `b2 = 1, b4 = 2*a4, b6 = 4*a6, b8 = a6 - a4^2`,
    /// `Delta = -b2^2 b8 - 8 b4^3 - 27 b6^2 + 9 b2 b4 b6`.
    pub fn discriminant_mod_pk(&self) -> u128 {
        let m = self.m;
        let b2 = 1u128;
        let b4 = mul_mod_u128(2, self.a4, m);
        let b6 = mul_mod_u128(4, self.a6, m);
        let b8 = sub_mod_u128(self.a6, mul_mod_u128(self.a4, self.a4, m), m);
        let t1 = neg_mod_u128(mul_mod_u128(mul_mod_u128(b2, b2, m), b8, m), m);
        let b4_3 = mul_mod_u128(mul_mod_u128(b4, b4, m), b4, m);
        let t2 = neg_mod_u128(mul_mod_u128(8, b4_3, m), m);
        let t3 = neg_mod_u128(mul_mod_u128(27, mul_mod_u128(b6, b6, m), m), m);
        let t4 = mul_mod_u128(9, mul_mod_u128(b2, mul_mod_u128(b4, b6, m), m), m);
        add_mod_u128(add_mod_u128(t1, t2, m), add_mod_u128(t3, t4, m), m)
    }

    /// Exact affine/projective long-Weierstrass addition on `Y^2 + X*Y = X^3 + a4*X + a6 (mod p^k)`
    /// via transformation to short Weierstrass over `Z/p^k Z` (`p >= 5`, so 2 and 3 are units!),
    /// using RCB complete addition so intermediate points in `E_1` never fail!
    pub fn mul_point(&self, scalar: u64, x: u128, y: u128) -> (u128, u128) {
        let m = self.m;
        let inv2 = inv_mod_u128(2, m).unwrap();
        let inv12 = inv_mod_u128(12, m).unwrap();
        let inv48 = inv_mod_u128(48, m).unwrap();
        let inv864 = inv_mod_u128(864, m).unwrap();
        // Y1 = Y + X/2 => Y1^2 = X^3 + (1/4) X^2 + a4 X + a6
        // X2 = X + 1/12 => Y1^2 = X2^3 + A X2 + B
        // where A = a4 - 1/48, B = a6 - a4/12 + 1/864
        let a_sw = sub_mod_u128(self.a4, inv48, m);
        let b_sw = add_mod_u128(
            sub_mod_u128(self.a6, mul_mod_u128(self.a4, inv12, m), m),
            inv864,
            m,
        );
        let sw = crate::math::CurveZpk::new(self.p, m, a_sw, b_sw);
        let x2 = add_mod_u128(x, inv12, m);
        let y1 = add_mod_u128(y, mul_mod_u128(x, inv2, m), m);
        let pt = crate::math::ProjPt { x: x2, y: y1, z: 1 };
        let res = sw.mul(scalar, pt);
        let inv_z = inv_mod_u128(res.z, m).expect("target multiple must be affine mod p");
        let rx2 = mul_mod_u128(res.x, inv_z, m);
        let ry1 = mul_mod_u128(res.y, inv_z, m);
        let rx = sub_mod_u128(rx2, inv12, m);
        let ry = sub_mod_u128(ry1, mul_mod_u128(rx, inv2, m), m);
        (rx, ry)
    }

    /// Scalar-blind Hensel inversion of `(X, Y) -> u mod p^k`.
    pub fn invert_tate(&self, x: u128, y: u128) -> u128 {
        let p = self.p as u128;
        let m = self.m;
        // Mod p: X = u/(1-u)^2, Y = u^2/(1-u)^3 => Y/X = u/(1-u) => u = Y/(X+Y) mod p
        let xp = x % p;
        let yp = y % p;
        let denom_p = (xp + yp) % p;
        let mut u = mul_mod_u128(yp, inv_mod_u128(denom_p, p).unwrap(), p);
        // Newton/Hensel lift X(u, q) == x (mod p^k), handling the rare case X'(u) == 0 mod p via Y(u, q) check
        // Note: dX/du = (1+u)/(1-u)^3 mod p, which is 0 mod p iff u == -1 mod p!
        if (u + 1).is_multiple_of(p) {
            // Use Y(u, q) = y instead since dY/du = u(2+u)/(1-u)^4 != 0 at u = -1!
            let mut cur_mod = p;
            while cur_mod < m {
                let next_mod = (cur_mod * p).min(m);
                let mut found = None;
                for digit in 0..p {
                    let cand = (u + digit * cur_mod) % m;
                    let (cx, cy) = self.eval_tate(cand);
                    if cx % next_mod == x % next_mod && cy % next_mod == y % next_mod {
                        found = Some(cand % next_mod);
                        break;
                    }
                }
                u = found.expect("Tate Hensel lift must exist");
                cur_mod = next_mod;
            }
            return u;
        }
        for _ in 0..8 {
            let (cx, _) = self.eval_tate(u);
            let diff = sub_mod_u128(cx, x, m);
            if diff == 0 {
                break;
            }
            let dx = self.deriv_x(u);
            let inv_dx = inv_mod_u128(dx, m).unwrap();
            u = sub_mod_u128(u, mul_mod_u128(diff, inv_dx, m), m);
        }
        // Check sign ambiguity (u vs u^{-1} give same X; Y distinguishes u from u^{-1})
        let (cx, cy) = self.eval_tate(u);
        if cx == x && cy == y {
            u
        } else {
            let uinv = inv_mod_u128(u, m).unwrap();
            let (cx2, cy2) = self.eval_tate(uinv);
            assert!(cx2 == x && cy2 == y, "Tate inversion mismatch");
            uinv
        }
    }
}

/// Exact `p`-adic logarithm `log_p(w) mod p^k` for `w in 1 + p Z_p` (`p > k`).
pub fn log_p_one_plus_pz(w: u128, p: u64, k: u32) -> u128 {
    let m = pow_u128(p as u128, k);
    assert_eq!((w - 1) % (p as u128), 0);
    let z = sub_mod_u128(w, 1, m);
    let mut sum = 0u128;
    let mut zp = z;
    for j in 1..k {
        let inv_j = inv_mod_u128(j as u128, m).unwrap();
        let term = mul_mod_u128(zp, inv_j, m);
        if j % 2 == 1 {
            sum = add_mod_u128(sum, term, m);
        } else {
            sum = sub_mod_u128(sum, term, m);
        }
        zp = mul_mod_u128(zp, z, m);
    }
    sum
}

// ---------------------------------------------------------------------------
// Panel 1 Runner & Result Structs
// ---------------------------------------------------------------------------

pub struct NodalRow {
    pub bits: u32,
    pub p: u64,
    pub r: u64,
    pub c: u64,
    pub hom_pairs: usize,
    pub hom_matches: usize,
    pub fb_size: usize,
    pub relation_trials: u64,
    pub avg_indiv_trials: f64,
    pub total_trials_over_sqrt_r: f64,
    pub dlp_solves: usize,
    pub dlp_verified: usize,
}

pub struct CuspidalRow {
    pub bits: u32,
    pub p: u64,
    pub hom_pairs: usize,
    pub hom_matches: usize,
    pub dlp_solves: usize,
    pub dlp_verified: usize,
}

pub struct TateRow {
    pub p: u64,
    pub k: u32,
    pub c_q: u64,
    pub vp_disc: u32,
    pub vp_j: i32,
    pub on_curve_verified: usize,
    pub group_law_matches_tate: usize,
    pub dlp_solves: usize,
    pub dlp_verified: usize,
}

pub struct Panel1Report {
    pub nodal_rows: Vec<NodalRow>,
    pub cuspidal_rows: Vec<CuspidalRow>,
    pub tate_rows: Vec<TateRow>,
    pub total_nodal_pairs: usize,
    pub total_nodal_hom_matches: usize,
    pub total_nodal_solves: usize,
    pub total_nodal_verified: usize,
    pub total_cusp_pairs: usize,
    pub total_cusp_hom_matches: usize,
    pub total_cusp_solves: usize,
    pub total_cusp_verified: usize,
    pub total_tate_solves: usize,
    pub total_tate_verified: usize,
}

fn generate_safe_prime(bits: u32, rng: &mut SplitMix64) -> (u64, u64) {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand < 11 {
            continue;
        }
        let r = (cand - 1) / 2;
        if is_prime_u64(r) && is_prime_u64(cand) {
            return (cand, r);
        }
    }
}

pub fn run_panel1(cfg: &SeedsConfig) -> Panel1Report {
    let mut rng_primes = cfg.stream("panel1_nodal_primes");
    let mut rng_nodal_pairs = cfg.stream("panel1_nodal_pairs");
    let mut rng_nodal_targets = cfg.stream("panel1_nodal_targets");
    let mut rng_cusp_pairs = cfg.stream("panel1_cuspidal_pairs");
    let mut rng_cusp_targets = cfg.stream("panel1_cuspidal_targets");
    let mut rng_tate = cfg.stream("panel1_tate_params");

    let mut nodal_rows = Vec::new();
    let mut cuspidal_rows = Vec::new();

    for &bits in &cfg.nodal_safe_prime_bits {
        let (p, r) = generate_safe_prime(bits, &mut rng_primes);
        let s = 2 + rng_primes.gen_range(p - 3);
        let nodal = NodalCurve::new(p, s);

        // Control 1A: homomorphism check across 1,000 pairs
        let mut hom_matches = 0usize;
        for _ in 0..cfg.homomorphism_pairs_per_prime {
            let u1 = 1 + rng_nodal_pairs.gen_range(p - 1);
            let u2 = 1 + rng_nodal_pairs.gen_range(p - 1);
            let p1 = nodal.phi_inv(u1);
            let p2 = nodal.phi_inv(u2);
            let sum = nodal.add(p1, p2);
            if nodal.is_on_ns(p1)
                && nodal.is_on_ns(p2)
                && nodal.is_on_ns(sum)
                && nodal.phi(sum) == mul_mod_u64(nodal.phi(p1), nodal.phi(p2), p)
            {
                hom_matches += 1;
            }
        }

        // Control 1A: live F_p^* index calculus solver
        let ic = IndexCalculusFpStar::build(p, r, bits, &mut rng_nodal_targets);
        let base_u = ic.g; // full order p-1 generator on E_ns(F_p)
        let base_pt = nodal.phi_inv(base_u);
        let mut dlp_verified = 0usize;
        let mut sum_indiv_trials = 0u64;
        for _ in 0..cfg.dlp_targets_per_prime {
            let secret_k = 2 + rng_nodal_targets.gen_range(p - 3);
            let q_pt = nodal.mul(secret_k, base_pt);
            let u_p = nodal.phi(base_pt);
            let u_q = nodal.phi(q_pt);
            let (log_p, t1) = ic.dlog(u_p, &mut rng_nodal_targets);
            let (log_q, t2) = ic.dlog(u_q, &mut rng_nodal_targets);
            sum_indiv_trials += t1 + t2;
            // u_p == g => log_p == 1, general formula: k = log_q * inv(log_p) mod (p-1)
            // Since log_p == 1 (or gcd(log_p, p-1) == 1), compute k_rec cleanly:
            let k_rec = if log_p == 1 {
                log_q
            } else {
                let k_mod_r = mul_mod_u64(log_q % r, inv_mod_u64(log_p % r, r).unwrap(), r);
                let k_mod_2 = log_q % 2;
                if k_mod_r % 2 == k_mod_2 {
                    k_mod_r
                } else {
                    k_mod_r + r
                }
            };
            if nodal.mul(k_rec, base_pt) == q_pt && k_rec == secret_k {
                dlp_verified += 1;
            }
        }
        let avg_indiv = sum_indiv_trials as f64 / cfg.dlp_targets_per_prime as f64;
        let total_trials = ic.relation_trials as f64 + avg_indiv;
        let ratio_rho = total_trials / (r as f64).sqrt();

        nodal_rows.push(NodalRow {
            bits,
            p,
            r,
            c: nodal.c,
            hom_pairs: cfg.homomorphism_pairs_per_prime,
            hom_matches,
            fb_size: ic.fb.len(),
            relation_trials: ic.relation_trials,
            avg_indiv_trials: avg_indiv,
            total_trials_over_sqrt_r: ratio_rho,
            dlp_solves: cfg.dlp_targets_per_prime,
            dlp_verified,
        });

        // Control 1B: Cuspidal cubic y^2 = x^3
        let cusp = CuspidalCurve::new(p);
        let mut cusp_matches = 0usize;
        for _ in 0..cfg.homomorphism_pairs_per_prime {
            let t1 = rng_cusp_pairs.gen_range(p);
            let t2 = rng_cusp_pairs.gen_range(p);
            let p1 = cusp.psi_inv(t1);
            let p2 = cusp.psi_inv(t2);
            let sum = cusp.add(p1, p2);
            if cusp.psi(sum) == add_mod_u64(cusp.psi(p1), cusp.psi(p2), p) {
                cusp_matches += 1;
            }
        }
        let mut cusp_verified = 0usize;
        for _ in 0..cfg.dlp_targets_per_prime {
            let t_base = 1 + rng_cusp_targets.gen_range(p - 1);
            let base = cusp.psi_inv(t_base);
            let secret_k = 1 + rng_cusp_targets.gen_range(p - 1);
            let q_pt = cusp.mul(secret_k, base);
            let k_rec = mul_mod_u64(cusp.psi(q_pt), inv_mod_u64(cusp.psi(base), p).unwrap(), p);
            if cusp.mul(k_rec, base) == q_pt && k_rec == secret_k {
                cusp_verified += 1;
            }
        }
        cuspidal_rows.push(CuspidalRow {
            bits,
            p,
            hom_pairs: cfg.homomorphism_pairs_per_prime,
            hom_matches: cusp_matches,
            dlp_solves: cfg.dlp_targets_per_prime,
            dlp_verified: cusp_verified,
        });
    }

    // Control 1C: Live Tate curve E_q(Z/p^k Z) with v_p(q) = 1, k in {4, 6}
    let mut tate_rows = Vec::new();
    for &p in &cfg.tate_primes {
        for &k in &cfg.tate_precisions {
            let c_q = 1 + rng_tate.gen_range(p - 1);
            let tate = TateCurveZpk::new(p, k, c_q);
            let disc = tate.discriminant_mod_pk();
            assert_eq!(disc % (p as u128), 0);
            assert_ne!(disc % ((p as u128) * (p as u128)), 0);
            let vp_disc = 1u32;
            let vp_j = -1i32; // c_4 = 1 - 48 a4 === 1 (mod p), so v_p(c_4) = 0 and v_p(j) = -v_p(Delta) = -1

            let m_sub = pow_u128(p as u128, k - 1);
            // Pick u0 in (Z/p^k Z)^* with u0 != 1 mod p and log_p(u0^(p-1)) / p != 0 mod p
            let u0_fp = 2 + rng_tate.gen_range(p - 2);
            let u0 = loop {
                let lift = (u0_fp as u128) + (p as u128) * (1 + rng_tate.gen_range(p - 1) as u128);
                let w0 = pow_mod_u128(lift, (p - 1) as u128, tate.m);
                let lp = log_p_one_plus_pz(w0, p, k);
                if !(lp / (p as u128)).is_multiple_of(p as u128) {
                    break lift;
                }
            };
            let (x0, y0) = tate.eval_tate(u0);
            let mut on_curve_verified = usize::from(tate.is_on_curve(x0, y0));
            let mut group_law_matches_tate = 0usize;
            let mut dlp_verified = 0usize;

            for _ in 0..cfg.tate_targets_per_instance {
                // Pick secret m in [2, min(m_sub - 1, 10^9)] such that u0^m != 1 mod p
                let secret_m = loop {
                    let cand = 2 + rng_tate.gen_range((m_sub.min(1_000_000_000) as u64) - 2);
                    if pow_mod_u64(u0_fp, cand, p) != 1 {
                        break cand;
                    }
                };
                // Compute Q = [secret_m] P_0 via ACTUAL elliptic curve scalar multiplication mod p^k!
                let (xq, yq) = tate.mul_point(secret_m, x0, y0);
                if tate.is_on_curve(xq, yq) {
                    on_curve_verified += 1;
                }
                let u_q_expected = pow_mod_u128(u0, secret_m as u128, tate.m);
                let (xq_tate, yq_tate) = tate.eval_tate(u_q_expected);
                if xq == xq_tate && yq == yq_tate {
                    group_law_matches_tate += 1;
                }

                // Scalar-blind solver: Hensel-invert Tate map + p-adic logarithm!
                let u0_rec = tate.invert_tate(x0, y0);
                let uq_rec = tate.invert_tate(xq, yq);
                let w0 = pow_mod_u128(u0_rec, (p - 1) as u128, tate.m);
                let wq = pow_mod_u128(uq_rec, (p - 1) as u128, tate.m);
                let l0 = log_p_one_plus_pz(w0, p, k) / (p as u128);
                let lq = log_p_one_plus_pz(wq, p, k) / (p as u128);
                let m_rec = mul_mod_u128(lq, inv_mod_u128(l0, m_sub).unwrap(), m_sub);
                if m_rec == (secret_m as u128) % m_sub {
                    dlp_verified += 1;
                }
            }
            tate_rows.push(TateRow {
                p,
                k,
                c_q,
                vp_disc,
                vp_j,
                on_curve_verified,
                group_law_matches_tate,
                dlp_solves: cfg.tate_targets_per_instance,
                dlp_verified,
            });
        }
    }

    let total_nodal_pairs = nodal_rows.iter().map(|r| r.hom_pairs).sum();
    let total_nodal_hom_matches = nodal_rows.iter().map(|r| r.hom_matches).sum();
    let total_nodal_solves = nodal_rows.iter().map(|r| r.dlp_solves).sum();
    let total_nodal_verified = nodal_rows.iter().map(|r| r.dlp_verified).sum();
    let total_cusp_pairs = cuspidal_rows.iter().map(|r| r.hom_pairs).sum();
    let total_cusp_hom_matches = cuspidal_rows.iter().map(|r| r.hom_matches).sum();
    let total_cusp_solves = cuspidal_rows.iter().map(|r| r.dlp_solves).sum();
    let total_cusp_verified = cuspidal_rows.iter().map(|r| r.dlp_verified).sum();
    let total_tate_solves = tate_rows.iter().map(|r| r.dlp_solves).sum();
    let total_tate_verified = tate_rows.iter().map(|r| r.dlp_verified).sum();

    Panel1Report {
        nodal_rows,
        cuspidal_rows,
        tate_rows,
        total_nodal_pairs,
        total_nodal_hom_matches,
        total_nodal_solves,
        total_nodal_verified,
        total_cusp_pairs,
        total_cusp_hom_matches,
        total_cusp_solves,
        total_cusp_verified,
        total_tate_solves,
        total_tate_verified,
    }
}
