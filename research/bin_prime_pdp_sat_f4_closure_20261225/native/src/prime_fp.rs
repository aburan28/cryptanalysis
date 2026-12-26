//! Prime-field E(F_p) elliptic curve arithmetic, S_3 summation polynomial,
//! exact hash-table MITM, bit-blasted modular-arithmetic CNF, native F_p msolve F4,
//! and verified Pollard rho baseline for Panel 3.

use std::collections::HashMap;
use std::time::Instant;

use crate::gf2n::SplitMix64;
use crate::solvers::CnfBuilder;

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) != 0 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, p: u64) -> u64 {
    assert!(!a.is_multiple_of(p), "inversion of 0 mod {p}");
    mod_pow(a, p - 2, p)
}

/// Square root mod prime p (exact Tonelli-Shanks / small-p direct).
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let z = (2..p)
        .find(|&cand| mod_pow(cand, (p - 1) / 2, p) == p - 1)
        .unwrap();
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mod_mul(t, t, p);
        while tmp != 1 {
            tmp = mod_mul(tmp, tmp, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r.min(p - r))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FpPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct FpCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

impl FpCurve {
    pub fn new(p: u64, a: u64, b: u64, order: u64) -> Self {
        Self { p, a, b, order }
    }

    pub fn is_on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Inf => true,
            FpPoint::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    pub fn lift_x(&self, x: u64) -> Option<FpPoint> {
        let x2 = mod_mul(x, x, self.p);
        let rhs = mod_add(
            mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
            self.b,
            self.p,
        );
        let y = mod_sqrt(rhs, self.p)?;
        let pt = FpPoint::Affine(x, y);
        debug_assert!(self.is_on_curve(pt));
        Some(pt)
    }

    pub fn neg(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Affine(x, y) => FpPoint::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: FpPoint, p2: FpPoint) -> FpPoint {
        match (p1, p2) {
            (FpPoint::Inf, r) | (r, FpPoint::Inf) => r,
            (FpPoint::Affine(x1, y1), FpPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || y1 == 0 {
                        return FpPoint::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_mul(2, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_mul(2, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    FpPoint::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p), self.p);
                    let x3 = mod_sub(
                        mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    FpPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul_scalar(&self, mut base: FpPoint, mut k: u64) -> FpPoint {
        let mut acc = FpPoint::Inf;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn count_points(&self) -> u64 {
        let mut cnt = 1u64;
        for x in 0..self.p {
            let x2 = mod_mul(x, x, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if rhs == 0 {
                cnt += 1;
            } else if mod_pow(rhs, (self.p - 1) / 2, self.p) == 1 {
                cnt += 2;
            }
        }
        cnt
    }

    /// Collect `fb_size` distinct on-curve x-coordinates (skipping y=0 2-torsion),
    /// choosing the smallest contiguous window `start` in ascending x-order that leaves
    /// at least 3 UNSAT targets in E(F_p) so all seeded UNSAT draws are distinct.
    pub fn build_factor_base(&self, fb_size: usize) -> Vec<u64> {
        let mut all_x = Vec::new();
        for x in 1..self.p {
            if let Some(FpPoint::Affine(px, py)) = self.lift_x(x)
                && py != 0
            {
                all_x.push(px);
            }
        }
        assert!(all_x.len() >= fb_size, "insufficient on-curve points for factor base");
        for start in 0..=(all_x.len() - fb_size) {
            let cand = &all_x[start..start + fb_size];
            let mut unsat_found = 0usize;
            for &qx in &all_x {
                if let Some(q) = self.lift_x(qx)
                    && !mitm_s3_fp(self, cand, q).is_sat
                {
                    unsat_found += 1;
                    if unsat_found >= 3 {
                        return cand.to_vec();
                    }
                }
            }
        }
        all_x[..fb_size].to_vec()
    }

    /// Exact prime-field Semaev S_3(x1, x2, xq) mod p:
    /// (x1 - x2)^2 xq^2 - 2((x1+x2)(x1*x2 + a) + 2b) xq + (x1*x2 - a)^2 - 4b(x1+x2).
    pub fn eval_s3(&self, x1: u64, x2: u64, xq: u64) -> u64 {
        let p = self.p;
        let diff = mod_sub(x1, x2, p);
        let s = mod_add(x1, x2, p);
        let u = mod_mul(x1, x2, p);
        let t1 = mod_mul(mod_mul(diff, diff, p), mod_mul(xq, xq, p), p);
        let inner = mod_add(
            mod_mul(s, mod_add(u, self.a, p), p),
            mod_mul(2, self.b, p),
            p,
        );
        let t2 = mod_mul(mod_mul(2, inner, p), xq, p);
        let ua = mod_sub(u, self.a, p);
        let t3 = mod_mul(ua, ua, p);
        let t4 = mod_mul(mod_mul(4, self.b, p), s, p);
        mod_sub(mod_add(mod_sub(t1, t2, p), t3, p), t4, p)
    }

    /// Verify +-P1 +- P2 == Q for on-curve lifted points P1, P2.
    pub fn verify_s3_on_curve(&self, x1: u64, x2: u64, q: FpPoint) -> bool {
        let (Some(p1), Some(p2)) = (self.lift_x(x1), self.lift_x(x2)) else {
            return false;
        };
        for a in [p1, self.neg(p1)] {
            for b in [p2, self.neg(p2)] {
                if self.add(a, b) == q {
                    return true;
                }
            }
        }
        false
    }
}

#[derive(Clone, Debug)]
pub struct FpMitmResult {
    pub is_sat: bool,
    pub witness: Option<(u64, u64)>,
    pub ec_verified: bool,
    pub mitm_ops: u64,
    pub wall_ms: f64,
}

/// Exact hash-table MITM for prime-field S_3(x1, x2, xq) == 0 with x1, x2 in B.
/// Runs in O(|B|) curve additions!
pub fn mitm_s3_fp(curve: &FpCurve, fb: &[u64], q: FpPoint) -> FpMitmResult {
    let t0 = Instant::now();
    let mut fb_set: HashMap<u64, FpPoint> = HashMap::with_capacity(fb.len() * 2);
    for &x in fb {
        let pt = curve.lift_x(x).expect("fb x on curve");
        fb_set.insert(x, pt);
    }
    let mut ops = 0u64;
    let mut witness = None;
    for &x1 in fb {
        let p1 = fb_set[&x1];
        for cand in [p1, curve.neg(p1)] {
            ops += 1;
            let rem = curve.add(q, curve.neg(cand));
            if let FpPoint::Affine(x2, _) = rem
                && fb_set.contains_key(&x2)
            {
                witness = Some((x1, x2));
                break;
            }
        }
        if witness.is_some() {
            break;
        }
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let ec_verified = witness
        .map(|(x1, x2)| curve.verify_s3_on_curve(x1, x2, q))
        .unwrap_or(false);
    FpMitmResult {
        is_sat: witness.is_some(),
        witness,
        ec_verified,
        mitm_ops: ops,
        wall_ms,
    }
}

// =============================================================================
// Bit-Blasted Modular Arithmetic CNF over F_p for S_3(x1, x2, xQ) == 0 mod p
// =============================================================================

fn cnf_full_adder(cnf: &mut CnfBuilder, a: i32, b: i32, cin: Option<i32>) -> (i32, i32) {
    match cin {
        None => {
            let s = cnf.xor_gate(a, b);
            let c = cnf.and_gate(a, b);
            (s, c)
        }
        Some(ci) => {
            let ab = cnf.xor_gate(a, b);
            let s = cnf.xor_gate(ab, ci);
            let g1 = cnf.and_gate(a, b);
            let g2 = cnf.and_gate(ab, ci);
            let c = cnf.or_gate(g1, g2);
            (s, c)
        }
    }
}

/// Unsigned ripple-carry addition of two `w`-bit vectors -> `(w+1)`-bit sum.
fn cnf_add_unsigned(cnf: &mut CnfBuilder, a: &[i32], b: &[i32]) -> Vec<i32> {
    let w = a.len().max(b.len());
    let mut out = Vec::with_capacity(w + 1);
    let mut carry: Option<i32> = None;
    for i in 0..w {
        match (a.get(i).copied(), b.get(i).copied(), carry) {
            (Some(av), Some(bv), ci) => {
                let (s, c) = cnf_full_adder(cnf, av, bv, ci);
                out.push(s);
                carry = Some(c);
            }
            (Some(av), None, Some(ci)) | (None, Some(av), Some(ci)) => {
                let (s, c) = cnf_full_adder(cnf, av, ci, None);
                out.push(s);
                carry = Some(c);
            }
            (Some(av), None, None) | (None, Some(av), None) => {
                out.push(av);
                carry = None;
            }
            (None, None, Some(ci)) => {
                out.push(ci);
                carry = None;
            }
            (None, None, None) => {}
        }
    }
    if let Some(ci) = carry {
        out.push(ci);
    }
    out
}

/// Add a known unsigned constant `k` to a bit-vector `a`.
fn cnf_add_const(cnf: &mut CnfBuilder, a: &[i32], k: u64) -> Vec<i32> {
    if k == 0 {
        return a.to_vec();
    }
    let kw = 64 - k.leading_zeros() as usize;
    let w = a.len().max(kw);
    let mut out = Vec::with_capacity(w + 1);
    let mut carry: Option<i32> = None;
    let mut const_carry = false;
    for i in 0..w {
        let kb = ((k >> i) & 1) != 0;
        let av = a.get(i).copied();
        match (av, carry, kb, const_carry) {
            (Some(x), Some(ci), true, false) | (Some(x), Some(ci), false, true) => {
                // x + ci + 1 => sum = !(x ^ ci), cout = x | ci
                let ab = cnf.xor_gate(x, ci);
                let s = -ab;
                let c = cnf.or_gate(x, ci);
                out.push(s);
                carry = Some(c);
                const_carry = false;
            }
            (Some(x), Some(ci), false, false) => {
                let (s, c) = cnf_full_adder(cnf, x, ci, None);
                out.push(s);
                carry = Some(c);
            }
            (Some(x), Some(ci), true, true) => {
                // x + ci + 2 => sum = x ^ ci, cout = 1 + (x & ci) -> impossible unless carry propagates
                // Handle cleanly via explicit true var
                let one = cnf.new_var();
                cnf.add_clause(vec![one]);
                let (s1, c1) = cnf_full_adder(cnf, x, ci, Some(one));
                let _ = s1;
                let _ = c1;
                unreachable!("const_carry is never true simultaneously with Some(carry)");
            }
            (Some(x), None, true, false) | (Some(x), None, false, true) => {
                // x + 1 => sum = -x, carry = x
                out.push(-x);
                carry = Some(x);
                const_carry = false;
            }
            (Some(x), None, true, true) => {
                // x + 2 => sum = x, const_carry = true
                out.push(x);
                const_carry = true;
            }
            (Some(x), None, false, false) => {
                out.push(x);
            }
            (None, Some(ci), true, false) | (None, Some(ci), false, true) => {
                out.push(-ci);
                carry = Some(ci);
                const_carry = false;
            }
            (None, Some(ci), false, false) => {
                out.push(ci);
                carry = None;
            }
            (None, Some(_), true, true) => {
                unreachable!("const_carry is never true simultaneously with Some(carry)");
            }
            (None, None, kb_, cc_) => {
                let sum = u8::from(kb_) + u8::from(cc_);
                let bit = (sum & 1) != 0;
                const_carry = (sum >> 1) != 0;
                let v = cnf.new_var();
                cnf.add_clause(vec![if bit { v } else { -v }]);
                out.push(v);
            }
        }
    }
    if let Some(ci) = carry {
        out.push(ci);
    } else if const_carry {
        let v = cnf.new_var();
        cnf.add_clause(vec![v]);
        out.push(v);
    }
    out
}

/// Shift-and-add multiplication of `a` (w_a bits) and `b` (w_b bits) -> exact unsigned product.
fn cnf_mul_unsigned(cnf: &mut CnfBuilder, a: &[i32], b: &[i32]) -> Vec<i32> {
    let mut acc: Vec<i32> = Vec::new();
    for (j, &bj) in b.iter().enumerate() {
        let mut partial = Vec::with_capacity(j + a.len());
        if j > 0 {
            let zero = cnf.new_var();
            cnf.add_clause(vec![-zero]);
            partial.resize(j, zero);
        }
        for &ai in a {
            partial.push(cnf.and_gate(ai, bj));
        }
        if acc.is_empty() {
            acc = partial;
        } else {
            acc = cnf_add_unsigned(cnf, &acc, &partial);
        }
    }
    acc
}

/// Multiply bit-vector `a` by a known unsigned constant `k`.
fn cnf_mul_const(cnf: &mut CnfBuilder, a: &[i32], k: u64) -> Vec<i32> {
    if k == 0 {
        let z = cnf.new_var();
        cnf.add_clause(vec![-z]);
        return vec![z];
    }
    let mut acc: Vec<i32> = Vec::new();
    for bit in 0..64 {
        if ((k >> bit) & 1) != 0 {
            let mut shifted = Vec::with_capacity(bit + a.len());
            if bit > 0 {
                let zero = cnf.new_var();
                cnf.add_clause(vec![-zero]);
                shifted.resize(bit, zero);
            }
            shifted.extend_from_slice(a);
            if acc.is_empty() {
                acc = shifted;
            } else {
                acc = cnf_add_unsigned(cnf, &acc, &shifted);
            }
        }
    }
    acc
}

/// Constrain unsigned bit-vector `x` to satisfy `x < bound` (`bound > 0`).
fn cnf_constrain_lt(cnf: &mut CnfBuilder, x: &[i32], bound: u64) {
    // x < bound <=> x <= bound - 1.
    let limit = bound - 1;
    let w = x.len();
    // eq_hi: true iff x[j] == limit[j] for all j > k.
    // Whenever limit[k] == 0: forbid (eq_hi AND x[k] == 1).
    let mut eq_hi: Option<i32> = None;
    for k in (0..w).rev() {
        let lb = ((limit >> k) & 1) != 0;
        if !lb {
            match eq_hi {
                None => cnf.add_clause(vec![-x[k]]),
                Some(eh) => cnf.add_clause(vec![-eh, -x[k]]),
            }
        }
        if k > 0 {
            let bit_eq = if lb { x[k] } else { -x[k] };
            eq_hi = match eq_hi {
                None => Some(bit_eq),
                Some(eh) => {
                    let t = cnf.new_var();
                    cnf.add_clause(vec![-eh, -bit_eq, t]);
                    cnf.add_clause(vec![eh, -t]);
                    cnf.add_clause(vec![bit_eq, -t]);
                    Some(t)
                }
            };
        }
    }
}

/// Constrain two unsigned bit-vectors `a` and `b` to represent the same integer.
fn cnf_constrain_eq_vecs(cnf: &mut CnfBuilder, a: &[i32], b: &[i32]) {
    let w = a.len().max(b.len());
    for i in 0..w {
        match (a.get(i).copied(), b.get(i).copied()) {
            (Some(av), Some(bv)) => {
                cnf.add_clause(vec![-av, bv]);
                cnf.add_clause(vec![av, -bv]);
            }
            (Some(av), None) | (None, Some(av)) => {
                cnf.add_clause(vec![-av]);
            }
            (None, None) => {}
        }
    }
}

/// Constrain `r = val mod p` (`0 <= r < p`), given `val < max_val`.
fn cnf_mod_reduce(cnf: &mut CnfBuilder, val: &[i32], p: u64, b_bits: usize, max_q: u64) -> Vec<i32> {
    let r = cnf.new_vec(b_bits);
    cnf_constrain_lt(cnf, &r, p);
    let q_bits = (64 - max_q.leading_zeros() as usize).max(1);
    let q = cnf.new_vec(q_bits);
    cnf_constrain_lt(cnf, &q, max_q + 1);
    let qp = cnf_mul_const(cnf, &q, p);
    let qp_plus_r = cnf_add_unsigned(cnf, &qp, &r);
    cnf_constrain_eq_vecs(cnf, val, &qp_plus_r);
    r
}

/// Constrain `x` (`b_bits` vector) to lie in factor base `fb` via exact one-hot selector.
fn cnf_constrain_in_fb(cnf: &mut CnfBuilder, x: &[i32], fb: &[u64]) {
    let sel = cnf.new_vec(fb.len());
    // At least one selector true
    cnf.add_clause(sel.clone());
    // Pairwise at-most-one (fb.len() <= 32 -> <= 496 tiny binary clauses)
    for i in 0..sel.len() {
        for j in (i + 1)..sel.len() {
            cnf.add_clause(vec![-sel[i], -sel[j]]);
        }
    }
    // sel[j] -> (x == fb[j])
    for (&sv, &val) in sel.iter().zip(fb.iter()) {
        for (bit, &xv) in x.iter().enumerate() {
            if ((val >> bit) & 1) != 0 {
                cnf.add_clause(vec![-sv, xv]);
            } else {
                cnf.add_clause(vec![-sv, -xv]);
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct FpEncodedInstance {
    pub dimacs: String,
    pub cnf_vars: usize,
    pub cnf_clauses: usize,
    pub x1_vars: Vec<i32>,
    pub x2_vars: Vec<i32>,
    pub msolve_input: String,
}

/// Build matched bit-blasted CNF and native F_p msolve system for S_3(x1, x2, xq) == 0 mod p
/// with x1, x2 in `fb`.
pub fn encode_fp_s3(curve: &FpCurve, b_bits: usize, fb: &[u64], xq: u64) -> FpEncodedInstance {
    let p = curve.p;
    let mut cnf = CnfBuilder::new();
    let x1 = cnf.new_vec(b_bits);
    let x2 = cnf.new_vec(b_bits);
    cnf_constrain_in_fb(&mut cnf, &x1, fb);
    cnf_constrain_in_fb(&mut cnf, &x2, fb);

    // s = (x1 + x2) mod p
    let s_raw = cnf_add_unsigned(&mut cnf, &x1, &x2);
    let s = cnf_mod_reduce(&mut cnf, &s_raw, p, b_bits, 1);

    // u = (x1 * x2) mod p
    let u_raw = cnf_mul_unsigned(&mut cnf, &x1, &x2);
    let u = cnf_mod_reduce(&mut cnf, &u_raw, p, b_bits, p - 1);

    // s2 = (s * s) mod p
    let s2_raw = cnf_mul_unsigned(&mut cnf, &s, &s);
    let s2 = cnf_mod_reduce(&mut cnf, &s2_raw, p, b_bits, p - 1);

    // u2 = (u * u) mod p
    let u2_raw = cnf_mul_unsigned(&mut cnf, &u, &u);
    let u2 = cnf_mod_reduce(&mut cnf, &u2_raw, p, b_bits, p - 1);

    // su = (s * u) mod p
    let su_raw = cnf_mul_unsigned(&mut cnf, &s, &u);
    let su = cnf_mod_reduce(&mut cnf, &su_raw, p, b_bits, p - 1);

    // Exact linear combination mod p:
    // c_s2 = xq^2
    // c_u2 = 1
    // c_su = -2 * xq
    // c_s  = -2 * a * xq - 4 * b
    // c_u  = -4 * xq^2 - 2 * a
    // c_0  = a^2 - 4 * b * xq
    let xq2 = mod_mul(xq, xq, p);
    let c_s2 = xq2;
    let c_su = mod_sub(0, mod_mul(2, xq, p), p);
    let c_s = mod_sub(
        0,
        mod_add(mod_mul(2, mod_mul(curve.a, xq, p), p), mod_mul(4, curve.b, p), p),
        p,
    );
    let c_u = mod_sub(
        0,
        mod_add(mod_mul(4, xq2, p), mod_mul(2, curve.a, p), p),
        p,
    );
    let c_0 = mod_sub(
        mod_mul(curve.a, curve.a, p),
        mod_mul(4, mod_mul(curve.b, xq, p), p),
        p,
    );

    let t_s2 = cnf_mul_const(&mut cnf, &s2, c_s2);
    let t_su = cnf_mul_const(&mut cnf, &su, c_su);
    let t_s = cnf_mul_const(&mut cnf, &s, c_s);
    let t_u = cnf_mul_const(&mut cnf, &u, c_u);
    let mut sum = cnf_add_unsigned(&mut cnf, &t_s2, &u2);
    sum = cnf_add_unsigned(&mut cnf, &sum, &t_su);
    sum = cnf_add_unsigned(&mut cnf, &sum, &t_s);
    sum = cnf_add_unsigned(&mut cnf, &sum, &t_u);
    sum = cnf_add_const(&mut cnf, &sum, c_0);

    // Constrain sum == 0 mod p (i.e. sum == q * p, with max_q <= 5 * p).
    let max_sum = (c_s2 + 1 + c_su + c_s + c_u) * (p - 1) + c_0;
    let max_q = max_sum / p;
    let q_bits = (64 - max_q.leading_zeros() as usize).max(1);
    let q_fin = cnf.new_vec(q_bits);
    cnf_constrain_lt(&mut cnf, &q_fin, max_q + 1);
    let qp = cnf_mul_const(&mut cnf, &q_fin, p);
    cnf_constrain_eq_vecs(&mut cnf, &sum, &qp);

    // Native F_p msolve input:
    // S3(x1, x2, xq) = x1^2*x2^2 + c21*x1^2*x2 + c21*x1*x2^2 + c20*x1^2 + c11*x1*x2 + c20*x2^2 + c10*x1 + c10*x2 + c00
    let c21 = mod_sub(0, mod_mul(2, xq, p), p);
    let c20 = xq2;
    let c11 = mod_sub(0, mod_mul(2, mod_add(xq2, curve.a, p), p), p);
    let c10 = c_s;
    let c00 = c_0;
    let s3_poly = format!(
        "x1^2*x2^2+{c21}*x1^2*x2+{c21}*x1*x2^2+{c20}*x1^2+{c11}*x1*x2+{c20}*x2^2+{c10}*x1+{c10}*x2+{c00}"
    );
    let fb_coeffs = build_monic_poly(fb, p);
    let p_x1 = fmt_univariate("x1", &fb_coeffs);
    let p_x2 = fmt_univariate("x2", &fb_coeffs);
    let msolve_input = format!("x1,x2\n{p}\n{s3_poly},\n{p_x1},\n{p_x2}\n");

    FpEncodedInstance {
        dimacs: cnf.to_dimacs(),
        cnf_vars: cnf.num_vars(),
        cnf_clauses: cnf.num_clauses(),
        x1_vars: x1,
        x2_vars: x2,
        msolve_input,
    }
}

fn build_monic_poly(roots: &[u64], p: u64) -> Vec<u64> {
    let mut poly = vec![1u64];
    for &r in roots {
        let mut next = vec![0u64; poly.len() + 1];
        for (i, &c) in poly.iter().enumerate() {
            next[i + 1] = mod_add(next[i + 1], c, p);
            next[i] = mod_sub(next[i], mod_mul(c, r, p), p);
        }
        poly = next;
    }
    poly
}

fn fmt_univariate(var: &str, coeffs: &[u64]) -> String {
    let mut terms = Vec::new();
    for (deg, &c) in coeffs.iter().enumerate() {
        if c != 0 {
            match deg {
                0 => terms.push(c.to_string()),
                1 => terms.push(format!("{c}*{var}")),
                d => terms.push(format!("{c}*{var}^{d}")),
            }
        }
    }
    terms.join("+")
}

/// Extract (x1, x2) from a prime-field SAT model.
pub fn extract_fp_x(model: &[bool], x1_vars: &[i32], x2_vars: &[i32]) -> (u64, u64) {
    let decode = |vs: &[i32]| -> u64 {
        let mut val = 0u64;
        for (i, &v) in vs.iter().enumerate() {
            let idx = v as usize;
            if idx < model.len() && model[idx] {
                val |= 1u64 << i;
            }
        }
        val
    };
    (decode(x1_vars), decode(x2_vars))
}

#[derive(Clone, Debug)]
pub struct PollardRhoOut {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub wall_ms: f64,
}

/// Verified r=16-adding Pollard rho baseline on prime-order E(F_p).
pub fn pollard_rho_fp(
    curve: &FpCurve,
    g_pt: FpPoint,
    target: FpPoint,
    rng: &mut SplitMix64,
) -> PollardRhoOut {
    let t0 = Instant::now();
    let n = curve.order;
    const R: usize = 16;
    let mut step_a = [0u64; R];
    let mut step_b = [0u64; R];
    let mut step_pt = [FpPoint::Inf; R];
    for i in 0..R {
        step_a[i] = 1 + (rng.next_u64() % (n - 1));
        step_b[i] = 1 + (rng.next_u64() % (n - 1));
        step_pt[i] = curve.add(
            curve.mul_scalar(g_pt, step_a[i]),
            curve.mul_scalar(target, step_b[i]),
        );
    }

    let step = |pt: FpPoint, a: u64, b: u64| -> (FpPoint, u64, u64) {
        let idx = match pt {
            FpPoint::Inf => 0,
            FpPoint::Affine(x, y) => ((x.wrapping_mul(31) ^ y) as usize) % R,
        };
        (
            curve.add(pt, step_pt[idx]),
            mod_add(a, step_a[idx], n),
            mod_add(b, step_b[idx], n),
        )
    };

    let mut total_steps = 0u64;
    for _attempt in 0..32 {
        let a0 = 1 + (rng.next_u64() % (n - 1));
        let b0 = 1 + (rng.next_u64() % (n - 1));
        let p0 = curve.add(curve.mul_scalar(g_pt, a0), curve.mul_scalar(target, b0));
        let (mut tx, mut ta, mut tb) = (p0, a0, b0);
        let (mut hx, mut ha, mut hb) = (p0, a0, b0);
        for _ in 0..(20 * n) {
            let nt = step(tx, ta, tb);
            tx = nt.0;
            ta = nt.1;
            tb = nt.2;
            let nh1 = step(hx, ha, hb);
            let nh2 = step(nh1.0, nh1.1, nh1.2);
            hx = nh2.0;
            ha = nh2.1;
            hb = nh2.2;
            total_steps += 3;
            if tx == hx {
                let db = mod_sub(hb, tb, n);
                if db != 0 {
                    let da = mod_sub(ta, ha, n);
                    let k = mod_mul(da, mod_inv(db, n), n);
                    let verified = curve.mul_scalar(g_pt, k) == target;
                    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
                    return PollardRhoOut {
                        recovered_k: k,
                        verified,
                        steps: total_steps,
                        wall_ms,
                    };
                }
                break;
            }
        }
    }
    PollardRhoOut {
        recovered_k: 0,
        verified: false,
        steps: total_steps,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}
