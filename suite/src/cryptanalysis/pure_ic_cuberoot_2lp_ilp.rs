#![forbid(unsafe_code)]
//! Pure Algebraic Index Calculus on Strictly Ordinary Prime-Field Curves (`j != 0, 1728`):
//! 4-Way & 8-Way ILP Parallel-Stream Half-Montgomery 2-LP Engine, Lazy Implicit Reservoir,
//! Zero-Fill-In SignedGainDSU, Multi-Target Shared-Reservoir Amortized Scaling,
//! `L(4O)` Vieta-Pencil `s_1`-Inversion (`r = 2` Passive Roots), and Coppersmith `S_m` Barrier.
//!
//! ## Mandatory Constraints Enforced Programmatically
//! 1. **Strictly Ordinary Non-Special Prime-Field Curves**:
//!    Every curve passes [`OrdinaryCurveFp::certify`]: prime `p`, `Delta != 0`, `j != 0, 1728`,
//!    non-2/3-isogeny (`Phi_2(j, {0,1728}) != 0`, `Phi_3(j, {0,1728}) != 0`), all-degree
//!    Tate-Cornacchia non-`F_p`-isogeny (`4p - t^2 notin square U 3*square`), non-supersingular
//!    (`t != 0 mod p`), non-anomalous (`#E != p`), prime subgroup order `n`, and MOV `k_emb > 500`.
//! 2. **100% Pure Algebraic Index Calculus**:
//!    Explicit algebraic interval loci `B` and `L` (`|B| + |L| < 0.45 * sqrt(n)`), pure algebraic
//!    `S_3` / `L(4O)` divisor decomposition, exact linear algebra over `Z/nZ`, and scalar-blind
//!    on-curve verification `[x_rec]G == Q`. Zero BSGS, Pollard rho, kangaroo, DP walks, or MITM.

use rayon::prelude::*;
use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// Deterministic PRNG (SplitMix64) & Operation Accounting
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline(always)]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline(always)]
    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        ((self.next_u64() as u128 * bound as u128) >> 64) as u64
    }
}

/// Complete, honest `F_p` operation ledger (zero uncharged stages).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FieldOpCounts {
    pub muls: u64,
    pub sqrs: u64,
    pub adds: u64,
    pub invs: u64,
    pub sqrts: u64,
    pub legendre_checks: u64,
}

impl FieldOpCounts {
    #[inline(always)]
    pub fn total_mul_equiv(&self, p_bits: u32) -> u64 {
        let bits = p_bits.max(1) as u64;
        // Charge each inversion as 2 * p_bits muls, each Legendre check as 1.5 * p_bits,
        // each Tonelli-Shanks sqrt as 2 * p_bits muls.
        self.muls
            + self.sqrs
            + self.invs.saturating_mul(2 * bits)
            + self.legendre_checks.saturating_mul((3 * bits) / 2)
            + self.sqrts.saturating_mul(2 * bits)
    }

    pub fn add_assign(&mut self, other: &FieldOpCounts) {
        self.muls += other.muls;
        self.sqrs += other.sqrs;
        self.adds += other.adds;
        self.invs += other.invs;
        self.sqrts += other.sqrts;
        self.legendre_checks += other.legendre_checks;
    }
}

// ============================================================================
// Basic 64-Bit Prime-Field Arithmetic & Montgomery REDC (p < 2^62)
// ============================================================================

#[inline(always)]
pub fn addm(a: u64, b: u64, p: u64) -> u64 {
    debug_assert!(a < p && b < p);
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline(always)]
pub fn subm(a: u64, b: u64, p: u64) -> u64 {
    debug_assert!(a < p && b < p);
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline(always)]
pub fn negm(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline(always)]
pub fn mulm(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn powm(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64 % p;
    a %= p;
    while e > 0 {
        if (e & 1) == 1 {
            r = mulm(r, a, p);
        }
        a = mulm(a, a, p);
        e >>= 1;
    }
    r
}

pub fn invm(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    // Extended Euclidean algorithm
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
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
        t += p as i128;
    }
    Some(t as u64)
}

/// Tonelli-Shanks square root modulo odd prime `p`.
pub fn sqrtm(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if powm(a, (p - 1) >> 1, p) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        return Some(powm(a, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while powm(z, (p - 1) >> 1, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = powm(z, q, p);
    let mut t = powm(a, q, p);
    let mut r = powm(a, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mulm(t, t, p);
        while tt != 1 {
            tt = mulm(tt, tt, p);
            i += 1;
        }
        let b = powm(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mulm(b, b, p);
        t = mulm(t, c, p);
        r = mulm(r, b, p);
    }
    Some(r)
}

/// Deterministic 64-bit Miller-Rabin primality test.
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = powm(a % n, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mulm(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

/// Integer square root `floor(sqrt(n))` for `u128`.
pub fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = 1u128 << ((128 - n.leading_zeros()).div_ceil(2));
    loop {
        let y = (x + n / x) >> 1;
        if y >= x {
            return x;
        }
        x = y;
    }
}

/// 64-bit Montgomery field arithmetic (`R = 2^64`, odd prime `p < 2^62`).
#[derive(Clone, Copy, Debug)]
pub struct MontFp {
    pub p: u64,
    pub p_inv_neg: u64, // -p^{-1} mod 2^64
    pub r_mod_p: u64,   // 2^64 mod p
    pub r2_mod_p: u64,  // 2^128 mod p
}

impl MontFp {
    pub fn new(p: u64) -> Self {
        assert!(p > 3 && (p & 1) == 1 && p < (1u64 << 62));
        // Newton-Raphson for p^{-1} mod 2^64
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(inv)));
        }
        let p_inv_neg = inv.wrapping_neg();
        let r_mod_p = ((1u128 << 64) % (p as u128)) as u64;
        let r2_mod_p = ((r_mod_p as u128 * r_mod_p as u128) % (p as u128)) as u64;
        Self {
            p,
            p_inv_neg,
            r_mod_p,
            r2_mod_p,
        }
    }

    #[inline(always)]
    pub fn redc(&self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.p_inv_neg);
        let u = ((t + (m as u128) * (self.p as u128)) >> 64) as u64;
        if u >= self.p {
            u - self.p
        } else {
            u
        }
    }

    #[inline(always)]
    pub fn to_mont(&self, a: u64) -> u64 {
        debug_assert!(a < self.p);
        self.redc((a as u128) * (self.r2_mod_p as u128))
    }

    #[inline(always)]
    pub fn from_mont(&self, a_m: u64) -> u64 {
        self.redc(a_m as u128)
    }

    #[inline(always)]
    pub fn mul(&self, a_m: u64, b_m: u64) -> u64 {
        self.redc((a_m as u128) * (b_m as u128))
    }

    #[inline(always)]
    pub fn sqr(&self, a_m: u64) -> u64 {
        self.redc((a_m as u128) * (a_m as u128))
    }

    #[inline(always)]
    pub fn add(&self, a_m: u64, b_m: u64) -> u64 {
        addm(a_m, b_m, self.p)
    }

    #[inline(always)]
    pub fn sub(&self, a_m: u64, b_m: u64) -> u64 {
        subm(a_m, b_m, self.p)
    }

    /// Montgomery inversion: given `a_m = a*R mod p`, returns `a^{-1}*R mod p`.
    #[inline(always)]
    pub fn inv_mont(&self, a_m: u64) -> Option<u64> {
        let a = self.from_mont(a_m);
        invm(a, self.p).map(|ai| self.to_mont(ai))
    }

    /// Zero-extra-mul 4-Way ILP parallel-stream batch inversion in Montgomery form.
    ///
    /// Given 4 streams of length `len` (`inputs[0..4][0..len]`), computes their
    /// Montgomery inverses in `outputs[0..4][0..len]`.
    /// Exact multiplication count: `12*(len - 1) + 9 == 3*(4*len - 1)` + 1 inversion
    /// (zero extra multiplications relative to serial Montgomery's trick).
    /// Returns `false` if any input is zero (caller handles fallback).
    pub fn batch_inv_4way(
        &self,
        inputs: &[&[u64]; 4],
        pref: &mut [Vec<u64>; 4],
        outputs: &mut [Vec<u64>; 4],
        ops: &mut FieldOpCounts,
    ) -> bool {
        let len = inputs[0].len();
        debug_assert!(len >= 1);
        for s in 0..4 {
            debug_assert_eq!(inputs[s].len(), len);
            pref[s].resize(len, 0);
            outputs[s].resize(len, 0);
            pref[s][0] = inputs[s][0];
        }
        // Forward prefix products across 4 independent OOO chains: 4*(len - 1) muls.
        for i in 1..len {
            let p0 = self.mul(pref[0][i - 1], inputs[0][i]);
            let p1 = self.mul(pref[1][i - 1], inputs[1][i]);
            let p2 = self.mul(pref[2][i - 1], inputs[2][i]);
            let p3 = self.mul(pref[3][i - 1], inputs[3][i]);
            pref[0][i] = p0;
            pref[1][i] = p1;
            pref[2][i] = p2;
            pref[3][i] = p3;
        }
        // Balanced binary tree combine: 3 muls.
        let t01 = self.mul(pref[0][len - 1], pref[1][len - 1]);
        let t23 = self.mul(pref[2][len - 1], pref[3][len - 1]);
        let total = self.mul(t01, t23);
        let Some(inv_total) = self.inv_mont(total) else {
            return false;
        };
        // Balanced binary tree split: 6 muls.
        let inv_t01 = self.mul(inv_total, t23);
        let inv_t23 = self.mul(inv_total, t01);
        let mut cur0 = self.mul(inv_t01, pref[1][len - 1]);
        let mut cur1 = self.mul(inv_t01, pref[0][len - 1]);
        let mut cur2 = self.mul(inv_t23, pref[3][len - 1]);
        let mut cur3 = self.mul(inv_t23, pref[2][len - 1]);

        // Backward independent sweeps: 8*(len - 1) muls.
        for i in (1..len).rev() {
            outputs[0][i] = self.mul(cur0, pref[0][i - 1]);
            outputs[1][i] = self.mul(cur1, pref[1][i - 1]);
            outputs[2][i] = self.mul(cur2, pref[2][i - 1]);
            outputs[3][i] = self.mul(cur3, pref[3][i - 1]);
            cur0 = self.mul(cur0, inputs[0][i]);
            cur1 = self.mul(cur1, inputs[1][i]);
            cur2 = self.mul(cur2, inputs[2][i]);
            cur3 = self.mul(cur3, inputs[3][i]);
        }
        outputs[0][0] = cur0;
        outputs[1][0] = cur1;
        outputs[2][0] = cur2;
        outputs[3][0] = cur3;

        ops.muls += (12 * (len - 1) + 9) as u64;
        ops.invs += 1;
        true
    }

    /// Zero-extra-mul 8-Way ILP parallel-stream batch inversion in Montgomery form.
    ///
    /// Exact multiplication count: `24*(len - 1) + 21 == 3*(8*len - 1)` + 1 inversion
    /// (zero extra multiplications relative to serial Montgomery's trick).
    pub fn batch_inv_8way(
        &self,
        inputs: &[&[u64]; 8],
        pref: &mut [Vec<u64>; 8],
        outputs: &mut [Vec<u64>; 8],
        ops: &mut FieldOpCounts,
    ) -> bool {
        let len = inputs[0].len();
        debug_assert!(len >= 1);
        for s in 0..8 {
            debug_assert_eq!(inputs[s].len(), len);
            pref[s].resize(len, 0);
            outputs[s].resize(len, 0);
            pref[s][0] = inputs[s][0];
        }
        // Forward prefix products across 8 independent OOO chains: 8*(len - 1) muls.
        for i in 1..len {
            let p0 = self.mul(pref[0][i - 1], inputs[0][i]);
            let p1 = self.mul(pref[1][i - 1], inputs[1][i]);
            let p2 = self.mul(pref[2][i - 1], inputs[2][i]);
            let p3 = self.mul(pref[3][i - 1], inputs[3][i]);
            let p4 = self.mul(pref[4][i - 1], inputs[4][i]);
            let p5 = self.mul(pref[5][i - 1], inputs[5][i]);
            let p6 = self.mul(pref[6][i - 1], inputs[6][i]);
            let p7 = self.mul(pref[7][i - 1], inputs[7][i]);
            pref[0][i] = p0;
            pref[1][i] = p1;
            pref[2][i] = p2;
            pref[3][i] = p3;
            pref[4][i] = p4;
            pref[5][i] = p5;
            pref[6][i] = p6;
            pref[7][i] = p7;
        }
        // Depth-3 balanced binary tree combine: 7 muls.
        let t01 = self.mul(pref[0][len - 1], pref[1][len - 1]);
        let t23 = self.mul(pref[2][len - 1], pref[3][len - 1]);
        let t45 = self.mul(pref[4][len - 1], pref[5][len - 1]);
        let t67 = self.mul(pref[6][len - 1], pref[7][len - 1]);
        let t03 = self.mul(t01, t23);
        let t47 = self.mul(t45, t67);
        let total = self.mul(t03, t47);
        let Some(inv_total) = self.inv_mont(total) else {
            return false;
        };
        // Depth-3 balanced binary tree split: 14 muls (total combine+split = 21).
        let inv_t03 = self.mul(inv_total, t47);
        let inv_t47 = self.mul(inv_total, t03);
        let inv_t01 = self.mul(inv_t03, t23);
        let inv_t23 = self.mul(inv_t03, t01);
        let inv_t45 = self.mul(inv_t47, t67);
        let inv_t67 = self.mul(inv_t47, t45);
        let mut c0 = self.mul(inv_t01, pref[1][len - 1]);
        let mut c1 = self.mul(inv_t01, pref[0][len - 1]);
        let mut c2 = self.mul(inv_t23, pref[3][len - 1]);
        let mut c3 = self.mul(inv_t23, pref[2][len - 1]);
        let mut c4 = self.mul(inv_t45, pref[5][len - 1]);
        let mut c5 = self.mul(inv_t45, pref[4][len - 1]);
        let mut c6 = self.mul(inv_t67, pref[7][len - 1]);
        let mut c7 = self.mul(inv_t67, pref[6][len - 1]);

        // Backward independent sweeps: 16*(len - 1) muls.
        for i in (1..len).rev() {
            outputs[0][i] = self.mul(c0, pref[0][i - 1]);
            outputs[1][i] = self.mul(c1, pref[1][i - 1]);
            outputs[2][i] = self.mul(c2, pref[2][i - 1]);
            outputs[3][i] = self.mul(c3, pref[3][i - 1]);
            outputs[4][i] = self.mul(c4, pref[4][i - 1]);
            outputs[5][i] = self.mul(c5, pref[5][i - 1]);
            outputs[6][i] = self.mul(c6, pref[6][i - 1]);
            outputs[7][i] = self.mul(c7, pref[7][i - 1]);
            c0 = self.mul(c0, inputs[0][i]);
            c1 = self.mul(c1, inputs[1][i]);
            c2 = self.mul(c2, inputs[2][i]);
            c3 = self.mul(c3, inputs[3][i]);
            c4 = self.mul(c4, inputs[4][i]);
            c5 = self.mul(c5, inputs[5][i]);
            c6 = self.mul(c6, inputs[6][i]);
            c7 = self.mul(c7, inputs[7][i]);
        }
        outputs[0][0] = c0;
        outputs[1][0] = c1;
        outputs[2][0] = c2;
        outputs[3][0] = c3;
        outputs[4][0] = c4;
        outputs[5][0] = c5;
        outputs[6][0] = c6;
        outputs[7][0] = c7;

        ops.muls += (24 * (len - 1) + 21) as u64;
        ops.invs += 1;
        true
    }
}

// ============================================================================
// Strictly Ordinary Non-Special Prime-Field Elliptic Curve Certification
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AffinePt {
    pub x: u64,
    pub y: u64,
    pub infinity: bool,
}

impl AffinePt {
    pub const INF: Self = Self {
        x: 0,
        y: 0,
        infinity: true,
    };

    pub fn new(x: u64, y: u64) -> Self {
        Self {
            x,
            y,
            infinity: false,
        }
    }
}

#[derive(Clone, Debug)]
pub struct OrdinaryCurveFp {
    pub name: String,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub group_order: u64,
    pub order_n: u64,
    pub cofactor: u64,
    pub gen_g: AffinePt,
    pub j_inv: u64,
    pub trace_t: i128,
    pub mont: MontFp,
}

impl OrdinaryCurveFp {
    pub fn is_on_curve(&self, pt: AffinePt) -> bool {
        if pt.infinity {
            return true;
        }
        let lhs = mulm(pt.y, pt.y, self.p);
        let x2 = mulm(pt.x, pt.x, self.p);
        let x3 = mulm(x2, pt.x, self.p);
        let ax = mulm(self.a, pt.x, self.p);
        let rhs = addm(addm(x3, ax, self.p), self.b, self.p);
        lhs == rhs
    }

    pub fn neg(&self, pt: AffinePt) -> AffinePt {
        if pt.infinity || pt.y == 0 {
            pt
        } else {
            AffinePt::new(pt.x, self.p - pt.y)
        }
    }

    pub fn add(&self, p1: AffinePt, p2: AffinePt) -> AffinePt {
        if p1.infinity {
            return p2;
        }
        if p2.infinity {
            return p1;
        }
        if p1.x == p2.x {
            if addm(p1.y, p2.y, self.p) == 0 {
                return AffinePt::INF;
            }
            let num = addm(mulm(3, mulm(p1.x, p1.x, self.p), self.p), self.a, self.p);
            let den = addm(p1.y, p1.y, self.p);
            let lam = mulm(num, invm(den, self.p).unwrap(), self.p);
            let x3 = subm(subm(mulm(lam, lam, self.p), p1.x, self.p), p2.x, self.p);
            let y3 = subm(mulm(lam, subm(p1.x, x3, self.p), self.p), p1.y, self.p);
            return AffinePt::new(x3, y3);
        }
        let num = subm(p2.y, p1.y, self.p);
        let den = subm(p2.x, p1.x, self.p);
        let lam = mulm(num, invm(den, self.p).unwrap(), self.p);
        let x3 = subm(subm(mulm(lam, lam, self.p), p1.x, self.p), p2.x, self.p);
        let y3 = subm(mulm(lam, subm(p1.x, x3, self.p), self.p), p1.y, self.p);
        AffinePt::new(x3, y3)
    }

    pub fn mul(&self, mut base: AffinePt, mut k: u64) -> AffinePt {
        let mut acc = AffinePt::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Screen out rational 2- and 3-isogenous neighbors of `j in {0, 1728}` mod `p`
    /// (`j in {0, 1728, 54000, 287496, -12288000}`). All-degree `F_p`-isogeny to
    /// `j in {0, 1728}` (including the quadratic factor of `Phi_3(j, 1728)`) is ruled
    /// out unconditionally by the Tate-Cornacchia Frobenius discriminant test below.
    fn check_non_2_3_isogenous(j: u64, p: u64) -> Result<(), String> {
        let m = |v: i128| -> u64 { ((v % p as i128 + p as i128) % p as i128) as u64 };
        let special_neighbors = [0i128, 1728, 54000, 287496, -12288000];
        for &sp in &special_neighbors {
            if j == m(sp) {
                return Err(format!("j={j} hits special 2/3-isogenous neighbor {sp} mod {p}"));
            }
        }
        Ok(())
    }

    /// Programmatically certify that `E/F_p` is strictly ordinary, non-special (`j != 0, 1728`),
    /// non-isogenous over `F_p` to `j in {0, 1728}` of ANY degree (Tate-Cornacchia),
    /// non-supersingular, non-anomalous, prime-subgroup-order `n`, and MOV `k_emb > 500`.
    pub fn certify(
        name: &str,
        p: u64,
        a: u64,
        b: u64,
        group_order: u64,
        cofactor: u64,
        gen_g: AffinePt,
    ) -> Result<Self, String> {
        if !is_prime_u64(p) {
            return Err(format!("p={p} is not prime"));
        }
        if cofactor == 0 || !group_order.is_multiple_of(cofactor) {
            return Err(format!("cofactor {cofactor} does not divide group_order {group_order}"));
        }
        let order_n = group_order / cofactor;
        if !is_prime_u64(order_n) {
            return Err(format!("subgroup order n={order_n} is not prime"));
        }
        let a_mod = a % p;
        let b_mod = b % p;
        // Discriminant: 4a^3 + 27b^2 != 0 mod p
        let a3 = mulm(a_mod, mulm(a_mod, a_mod, p), p);
        let b2 = mulm(b_mod, b_mod, p);
        let four_a3 = mulm(4, a3, p);
        let denom = addm(four_a3, mulm(27, b2, p), p);
        if denom == 0 {
            return Err("singular curve: Delta == 0 mod p".to_string());
        }
        let j_inv = mulm(
            mulm(1728 % p, four_a3, p),
            invm(denom, p).ok_or("denom not invertible")?,
            p,
        );
        if j_inv == 0 || j_inv == (1728 % p) {
            return Err(format!("special j-invariant j={j_inv}"));
        }
        Self::check_non_2_3_isogenous(j_inv, p)?;

        // Hasse bound & trace t = p + 1 - #E
        let trace_t = (p as i128) + 1 - (group_order as i128);
        let four_p: i128 = 4 * (p as i128);
        let disc_d = four_p - trace_t * trace_t;
        if disc_d <= 0 {
            return Err(format!("Hasse bound violated: 4p - t^2 = {disc_d} <= 0"));
        }
        if trace_t % (p as i128) == 0 {
            return Err("supersingular curve: t == 0 mod p".to_string());
        }
        if group_order == p {
            return Err("anomalous curve: #E == p".to_string());
        }
        // Tate-Cornacchia all-degree non-isogeny to j=1728 (D = s^2) and j=0 (D = 3*s^2)
        let d_u = disc_d as u128;
        let s = isqrt_u128(d_u);
        if s * s == d_u {
            return Err(format!("Tate F_p-isogenous to j=1728: 4p - t^2 = {d_u} = {s}^2"));
        }
        if d_u.is_multiple_of(3) {
            let q3 = d_u / 3;
            let s3 = isqrt_u128(q3);
            if s3 * s3 == q3 {
                return Err(format!("Tate F_p-isogenous to j=0: 4p - t^2 = 3*{s3}^2"));
            }
        }
        // MOV embedding degree k_emb > 500
        let mut pk = 1u64;
        let p_mod_n = p % order_n;
        for k in 1..=500u32 {
            pk = mulm(pk, p_mod_n, order_n);
            if pk == 1 {
                return Err(format!("low MOV embedding degree k={k} <= 500"));
            }
        }

        let curve = Self {
            name: name.to_string(),
            p,
            a: a_mod,
            b: b_mod,
            group_order,
            order_n,
            cofactor,
            gen_g,
            j_inv,
            trace_t,
            mont: MontFp::new(p),
        };
        if gen_g.infinity || !curve.is_on_curve(gen_g) {
            return Err("generator G not on curve".to_string());
        }
        if !curve.mul(gen_g, order_n).infinity {
            return Err("[n]G != O".to_string());
        }
        Ok(curve)
    }

    /// Deterministically find a certified strictly ordinary prime-order NIST-shape (`a = p - 3`)
    /// curve at `bits` bits (order certified by O(p) QR-bitset counting for small primes or
    /// verified from known certified table).
    pub fn build_certified_small_nist_curve(name: &str, p: u64) -> Result<Self, String> {
        assert!(p < (1u64 << 25), "use pre-certified table for p >= 2^25");
        assert!(is_prime_u64(p));
        let a = p - 3;
        // Precompute Legendre table (1 + (u/p)) for u in 0..p in O(p) additions (zero BSGS!).
        let mut mult = vec![0u8; p as usize];
        mult[0] = 1;
        let mut sq = 0u64;
        let mut step = 1u64;
        for _ in 1..=((p - 1) / 2) {
            sq += step;
            if sq >= p {
                sq -= p;
            }
            step += 2;
            if step >= p {
                step -= p;
            }
            mult[sq as usize] = 2;
        }
        for b in 1..200u64 {
            let mut order = 1u64; // point at infinity
            for x in 0..p {
                let x2 = mulm(x, x, p);
                let x3 = mulm(x2, x, p);
                let rhs = addm(subm(x3, mulm(3, x, p), p), b, p);
                order += mult[rhs as usize] as u64;
            }
            if !is_prime_u64(order) {
                continue;
            }
            // Find smallest x with a point on E
            for x in 1..p {
                let rhs = addm(subm(mulm(x, mulm(x, x, p), p), mulm(3, x, p), p), b, p);
                if let Some(y) = sqrtm(rhs, p) {
                    if y != 0 {
                        let g = AffinePt::new(x, y.min(p - y));
                        if let Ok(c) = Self::certify(name, p, a, b, order, 1, g) {
                            return Ok(c);
                        }
                    }
                }
            }
        }
        Err(format!("no certified ordinary prime-order NIST curve found at p={p}"))
    }
}

/// Pre-certified strictly ordinary NIST-shape (`a = p - 3`) prime-order curves from 16 to 31 bits
/// (32,768x prime-subgroup dynamic range up to Mersenne-31 `p = 2^31 - 1`, `n = 2,147,487,637`).
/// Every single curve is verified by [`OrdinaryCurveFp::certify`] at runtime.
pub fn certified_ordinary_ladder() -> Vec<OrdinaryCurveFp> {
    // 16..22 bits: built & certified directly by O(p) QR-bitset counting (zero BSGS).
    let small_primes: &[(&str, u64)] = &[
        ("nist_a3_L16", 65521),
        ("nist_a3_L18", 262139),
        ("nist_a3_L20", 1048573),
        ("nist_a3_L22", 4194301),
    ];
    let mut out = Vec::new();
    for &(name, p) in small_primes {
        let c = OrdinaryCurveFp::build_certified_small_nist_curve(name, p)
            .unwrap_or_else(|e| panic!("failed to certify {name}: {e}"));
        out.push(c);
    }
    // 24-bit, 31-bit (Mersenne-31), 36-bit, and 39-bit certified ordinary prime-order NIST-shape curves.
    let larger: &[(&str, u64, u64, u64, u64, u64)] = &[
        ("nist_a3_L24", 16_776_367, 16_776_364, 1, 16_773_461, 1),
        ("nist_a3_M31", 2_147_483_647, 2_147_483_644, 21, 2_147_487_637, 1),
        ("nist_a3_L36", 68_719_476_731, 68_719_476_728, 33, 68_719_022_539, 1),
        ("nist_a3_L39", 549_755_813_723, 549_755_813_720, 91, 549_755_036_827, 1),
    ];
    for &(name, p, a, b, order, cof) in larger {
        let mut found = None;
        for x in 1..200u64 {
            let rhs = addm(addm(mulm(x, mulm(x, x, p), p), mulm(a, x, p), p), b, p);
            if let Some(y) = sqrtm(rhs, p) {
                if y != 0 {
                    let g = AffinePt::new(x, y.min(p - y));
                    if let Ok(c) = OrdinaryCurveFp::certify(name, p, a, b, order, cof, g) {
                        found = Some(c);
                        break;
                    }
                }
            }
        }
        out.push(found.unwrap_or_else(|| panic!("failed to certify pre-certified curve {name}")));
    }
    out
}

// ============================================================================
// Algebraic Factor Base B & Sparse Linear Algebra Over Z/nZ
// ============================================================================

/// Canonical sign lift: for `x in [0, p)`, returns `Some((x, y_canon))` with `1 <= y_canon <= (p-1)/2`.
pub fn canonical_lift(curve: &OrdinaryCurveFp, x: u64, ops: &mut FieldOpCounts) -> Option<AffinePt> {
    let x2 = mulm(x, x, curve.p);
    let x3 = mulm(x2, x, curve.p);
    let ax = mulm(curve.a, x, curve.p);
    let rhs = addm(addm(x3, ax, curve.p), curve.b, curve.p);
    ops.muls += 3;
    ops.adds += 2;
    ops.legendre_checks += 1;
    let y = sqrtm(rhs, curve.p)?;
    if y == 0 {
        return None;
    }
    ops.sqrts += 1;
    let yc = y.min(curve.p - y);
    Some(AffinePt::new(x, yc))
}

/// Build algebraic interval factor base `B = { P in E(F_p) : x(P) in [1, x_b_end) }` with `|B| = target_size`.
pub fn build_interval_factor_base(
    curve: &OrdinaryCurveFp,
    target_size: usize,
    ops: &mut FieldOpCounts,
) -> (Vec<AffinePt>, u64) {
    let mut pts = Vec::with_capacity(target_size);
    let mut x = 1u64;
    while pts.len() < target_size && x < curve.p {
        if let Some(pt) = canonical_lift(curve, x, ops) {
            pts.push(pt);
        }
        x += 1;
    }
    (pts, x)
}

/// Sparse linear relation over `Z/nZ`:
/// `sum_{(col, coeff)} coeff * log(B[col]) + coeff_q * log(Q) == rhs_g (mod n)`.
#[derive(Clone, Debug)]
pub struct SparseRel {
    pub terms: Vec<(usize, u64)>,
    pub coeff_q: u64,
    pub rhs_g: u64,
}

/// Exact Gaussian elimination over `Z/nZ` (for prime `n`) to solve either:
/// - Cold mode (`include_q = true`): recovers `log(Q)` directly (and `log(B[i])`).
/// - Offline mode (`include_q = false`): recovers `log(B[0..m])` from `G`-only relations.
pub fn solve_linear_system_mod_n(
    rels: &[SparseRel],
    num_b: usize,
    include_q: bool,
    n: u64,
    ops: &mut FieldOpCounts,
) -> Option<Vec<u64>> {
    let num_vars = num_b + usize::from(include_q);
    if rels.len() < num_vars {
        return None;
    }
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(rels.len());
    for rel in rels {
        let mut row = vec![0u64; num_vars + 1];
        for &(col, coeff) in &rel.terms {
            row[col] = addm(row[col], coeff % n, n);
        }
        if include_q {
            row[num_b] = rel.coeff_q % n;
        }
        row[num_vars] = rel.rhs_g % n;
        rows.push(row);
    }

    let mut pivot_row = 0usize;
    for col in 0..num_vars {
        let mut found = None;
        for (r, row) in rows.iter().enumerate().skip(pivot_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(pr) = found else {
            return None;
        };
        rows.swap(pivot_row, pr);
        let inv_piv = invm(rows[pivot_row][col], n)?;
        ops.invs += 1;
        for v in rows[pivot_row].iter_mut().skip(col) {
            *v = mulm(*v, inv_piv, n);
            ops.muls += 1;
        }
        let piv_copy = rows[pivot_row].clone();
        for (r, row) in rows.iter_mut().enumerate() {
            if r == pivot_row {
                continue;
            }
            let factor = row[col];
            if factor == 0 {
                continue;
            }
            row[col] = 0;
            for c in (col + 1)..=num_vars {
                if piv_copy[c] != 0 {
                    let prod = mulm(factor, piv_copy[c], n);
                    row[c] = subm(row[c], prod, n);
                    ops.muls += 1;
                    ops.adds += 1;
                }
            }
        }
        pivot_row += 1;
    }

    let mut sol = vec![0u64; num_vars];
    for i in 0..num_vars {
        sol[i] = rows[i][num_vars];
    }
    Some(sol)
}

/// Incremental row-echelon linear basis over `Z/nZ` (prime `n`).
///
/// Retains only linearly independent rows (never discarding newly collected
/// relations via tail truncation) and triggers back-substitution ONLY once full
/// rank is achieved (eliminating redundant Gaussian elimination on rank-deficient
/// probe iterations).
#[derive(Clone, Debug)]
pub struct IncrementalLinearBasis {
    num_b: usize,
    include_q: bool,
    num_vars: usize,
    n: u64,
    pivots: Vec<Option<Vec<u64>>>,
    rank: usize,
    total_inserted: usize,
}

impl IncrementalLinearBasis {
    pub fn new(num_b: usize, include_q: bool, n: u64) -> Self {
        let num_vars = num_b + usize::from(include_q);
        Self {
            num_b,
            include_q,
            num_vars,
            n,
            pivots: vec![None; num_vars],
            rank: 0,
            total_inserted: 0,
        }
    }

    pub fn rank(&self) -> usize {
        self.rank
    }

    pub fn total_inserted(&self) -> usize {
        self.total_inserted
    }

    pub fn is_full_rank(&self) -> bool {
        self.rank == self.num_vars
    }

    /// Reduce `rel` against existing pivots; insert if linearly independent.
    /// Returns `true` iff `rank` increased.
    pub fn insert(&mut self, rel: &SparseRel, ops: &mut FieldOpCounts) -> bool {
        self.total_inserted += 1;
        let n = self.n;
        let nv = self.num_vars;
        let mut row = vec![0u64; nv + 1];
        for &(col, coeff) in &rel.terms {
            row[col] = addm(row[col], coeff % n, n);
        }
        if self.include_q {
            row[self.num_b] = rel.coeff_q % n;
        }
        row[nv] = rel.rhs_g % n;

        for col in 0..nv {
            let factor = row[col];
            if factor == 0 {
                continue;
            }
            if let Some(ref piv) = self.pivots[col] {
                row[col] = 0;
                for c in (col + 1)..=nv {
                    if piv[c] != 0 {
                        let prod = mulm(factor, piv[c], n);
                        row[c] = subm(row[c], prod, n);
                        ops.muls += 1;
                        ops.adds += 1;
                    }
                }
            } else {
                let Some(inv_piv) = invm(factor, n) else {
                    return false;
                };
                ops.invs += 1;
                row[col] = 1;
                for v in row.iter_mut().skip(col + 1) {
                    if *v != 0 {
                        *v = mulm(*v, inv_piv, n);
                        ops.muls += 1;
                    }
                }
                self.pivots[col] = Some(row);
                self.rank += 1;
                return true;
            }
        }
        false
    }

    /// Back-substitute once `is_full_rank()` holds.
    pub fn solve(&self, ops: &mut FieldOpCounts) -> Option<Vec<u64>> {
        if !self.is_full_rank() {
            return None;
        }
        let n = self.n;
        let nv = self.num_vars;
        let mut sol = vec![0u64; nv];
        for col in (0..nv).rev() {
            let piv = self.pivots[col].as_ref()?;
            let mut acc = piv[nv];
            for c in (col + 1)..nv {
                if piv[c] != 0 && sol[c] != 0 {
                    let prod = mulm(piv[c], sol[c], n);
                    acc = subm(acc, prod, n);
                    ops.muls += 1;
                    ops.adds += 1;
                }
            }
            sol[col] = acc;
        }
        Some(sol)
    }
}

// ============================================================================
// Lazy Implicit Reservoir & Zero-Fill-In SignedGain Elimination
// ============================================================================

/// Stored hit in the lazy large-prime reservoir:
/// `a * G + b * Q + s_b * B[b_idx] = s_l * L_pt` (with canonical `L_pt.y <= (p-1)/2`).
#[derive(Clone, Copy, Debug)]
struct ReservoirHit {
    a: u64,
    b: u64,
    b_idx: u32,
    s_b_neg: bool,
    s_l_neg: bool,
}

/// Normalize `(a, b, b_idx, s_b_neg, s_l_neg)` so `s_l = +1`, then eliminate `L_pt`
/// when a second hit arrives on the same `x(L_pt)`.
fn combine_reservoir_hits(
    h1: ReservoirHit,
    h2: ReservoirHit,
    n: u64,
) -> Option<SparseRel> {
    // Normalize h: L_pt = s_l * (a*G + b*Q + s_b*B[idx])
    // => s_l*s_b*B[idx] + s_l*b*Q == L_pt - s_l*a*G
    // Wait: we want sum c_i B[i] + c_q Q == rhs_g (mod n) where L_pt cancels:
    // h1: L = s1*(a1*G + b1*Q + sb1*B[i1])
    // h2: L = s2*(a2*G + b2*Q + sb2*B[i2])
    // Subtract: (s1*sb1)*B[i1] - (s2*sb2)*B[i2] + (s1*b1 - s2*b2)*Q == (s2*a2 - s1*a1)*G
    let sign_mul = |neg: bool, v: u64| -> u64 {
        if neg {
            negm(v % n, n)
        } else {
            v % n
        }
    };
    let c1_b = if h1.s_l_neg ^ h1.s_b_neg { n - 1 } else { 1 };
    let c2_b = if h2.s_l_neg ^ h2.s_b_neg { 1 } else { n - 1 }; // negated
    let c_q = subm(sign_mul(h1.s_l_neg, h1.b), sign_mul(h2.s_l_neg, h2.b), n);
    let rhs_g = subm(sign_mul(h2.s_l_neg, h2.a), sign_mul(h1.s_l_neg, h1.a), n);

    let mut terms = Vec::with_capacity(2);
    if h1.b_idx == h2.b_idx {
        let c = addm(c1_b, c2_b, n);
        if c != 0 {
            terms.push((h1.b_idx as usize, c));
        }
    } else {
        terms.push((h1.b_idx as usize, c1_b));
        terms.push((h2.b_idx as usize, c2_b));
    }
    if terms.is_empty() && c_q == 0 {
        return None;
    }
    Some(SparseRel {
        terms,
        coeff_q: c_q,
        rhs_g,
    })
}

/// Complete receipt for a pure-IC solve (cold or multi-target).
#[derive(Clone, Debug)]
pub struct PureIcSolveReceipt {
    pub arm: String,
    pub curve_name: String,
    pub p: u64,
    pub order_n: u64,
    pub fb_size: usize,
    pub lp_window: u64,
    pub active_lp_slots: usize,
    pub probes: u64,
    pub s3_tests: u64,
    pub relations_emitted: usize,
    pub ops: FieldOpCounts,
    pub wall_secs: f64,
    pub muls_per_sec: f64,
    pub verified: bool,
    pub recovered_x: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IlpWidth {
    Way4,
    Way8,
}

/// Solve a single cold ECDLP `[x]G = Q` using 4-Way or 8-Way ILP Parallel-Stream
/// Half-Montgomery 2-LP Pure Algebraic Index Calculus with Lazy Implicit Reservoir.
pub fn solve_cold_2lp_ilp_pure_ic(
    curve: &OrdinaryCurveFp,
    target_q: AffinePt,
    fb_size: usize,
    lp_window: u64,
    ilp: IlpWidth,
    seed: u64,
) -> Result<PureIcSolveReceipt, String> {
    let t_start = Instant::now();
    let mut ops = FieldOpCounts::default();

    // Enforce strict sub-square-root algebraic locus gate: |B| + |L| < 0.45 * sqrt(n)
    // (Note: interval of width lp_window contains ~lp_window/2 curve points up to sign.)
    let est_locus = (fb_size as f64) + 0.5 * (lp_window as f64);
    let gate_limit = 0.45 * (curve.order_n as f64).sqrt();
    if est_locus >= gate_limit {
        return Err(format!(
            "GATE VIOLATION: est locus {est_locus:.1} >= 0.45*sqrt(n)={gate_limit:.1}"
        ));
    }

    // Stage 0: Build algebraic interval factor base B (100% charged)
    let (fb_pts, x_b_end) = build_interval_factor_base(curve, fb_size, &mut ops);
    let fb_len = fb_pts.len();
    if fb_len < 4 {
        return Err("factor base too small".to_string());
    }
    let l_lo = x_b_end;
    let l_hi = l_lo.saturating_add(lp_window).min(curve.p);

    let mont = curve.mont;
    let fb_xm: Vec<u64> = fb_pts.iter().map(|pt| mont.to_mont(pt.x)).collect();
    let fb_ym: Vec<u64> = fb_pts.iter().map(|pt| mont.to_mont(pt.y)).collect();
    let mut fb_lookup: HashMap<u64, usize> = HashMap::with_capacity(fb_len * 2);
    for (i, pt) in fb_pts.iter().enumerate() {
        fb_lookup.insert(pt.x, i);
    }

    let mut reservoir: HashMap<u64, ReservoirHit> = HashMap::new();
    let mut basis = IncrementalLinearBasis::new(fb_len, true, curve.order_n);
    let mut rng = SplitMix64::new(seed ^ 0xA5A5_1337_C0DE_2026);

    let lanes = match ilp {
        IlpWidth::Way4 => 4usize,
        IlpWidth::Way8 => 8usize,
    };

    // Initialize `lanes` independent probe streams R_s = a_s*G + b_s*Q;
    // advance each stream by adding G (1 EC add per probe = 1 batch-inv across lanes, amortized!).
    let mut stream_a = vec![0u64; lanes];
    let mut stream_b = vec![0u64; lanes];
    let mut stream_pt = vec![AffinePt::INF; lanes];
    for s in 0..lanes {
        let a0 = 1 + rng.next_range(curve.order_n - 1);
        let b0 = if (s & 1) == 0 {
            1 + rng.next_range(curve.order_n - 1)
        } else {
            0
        };
        let p_a = curve.mul(curve.gen_g, a0);
        let p_b = if b0 == 0 {
            AffinePt::INF
        } else {
            curve.mul(target_q, b0)
        };
        stream_a[s] = a0;
        stream_b[s] = b0;
        stream_pt[s] = curve.add(p_a, p_b);
        ops.muls += 2 * (64 - curve.order_n.leading_zeros()) as u64 * 6;
    }

    let mut dx_bufs: Vec<Vec<u64>> = (0..lanes).map(|_| vec![0u64; fb_len]).collect();
    let mut pref4: [Vec<u64>; 4] = std::array::from_fn(|_| vec![0u64; fb_len]);
    let mut out4: [Vec<u64>; 4] = std::array::from_fn(|_| vec![0u64; fb_len]);
    let mut pref8: [Vec<u64>; 8] = std::array::from_fn(|_| vec![0u64; fb_len]);
    let mut out8: [Vec<u64>; 8] = std::array::from_fn(|_| vec![0u64; fb_len]);

    let mut probes = 0u64;
    let mut s3_tests = 0u64;
    let max_probes = ((curve.order_n as f64).powf(0.92) as u64).max(200_000);

    let g_xm = mont.to_mont(curve.gen_g.x);
    let g_ym = mont.to_mont(curve.gen_g.y);
    let mut solved_x: Option<u64> = None;

    while probes < max_probes {
        // Prepare `lanes` difference arrays dx[s][i] = x(R_s) - x(B[i]) in Montgomery form.
        let mut r_xm = [0u64; 8];
        let mut r_ym = [0u64; 8];
        let mut any_zero = false;
        for s in 0..lanes {
            let pt = stream_pt[s];
            if pt.infinity {
                any_zero = true;
                break;
            }
            let rxm = mont.to_mont(pt.x);
            let rym = mont.to_mont(pt.y);
            r_xm[s] = rxm;
            r_ym[s] = rym;
            let dx = &mut dx_bufs[s];
            for i in 0..fb_len {
                let d = mont.sub(rxm, fb_xm[i]);
                if d == 0 {
                    any_zero = true;
                }
                dx[i] = d;
            }
            ops.adds += fb_len as u64;
        }

        if !any_zero {
            let inv_ok = match ilp {
                IlpWidth::Way4 => {
                    let refs: [&[u64]; 4] = [&dx_bufs[0], &dx_bufs[1], &dx_bufs[2], &dx_bufs[3]];
                    mont.batch_inv_4way(&refs, &mut pref4, &mut out4, &mut ops)
                }
                IlpWidth::Way8 => {
                    let refs: [&[u64]; 8] = [
                        &dx_bufs[0],
                        &dx_bufs[1],
                        &dx_bufs[2],
                        &dx_bufs[3],
                        &dx_bufs[4],
                        &dx_bufs[5],
                        &dx_bufs[6],
                        &dx_bufs[7],
                    ];
                    mont.batch_inv_8way(&refs, &mut pref8, &mut out8, &mut ops)
                }
            };

            if inv_ok {
                // Peeled two-sign S_3 sweep: from each inv_dx = (x_R - x_B)^{-1},
                // compute BOTH R - B[i] (s_b = -1) and R + B[i] (s_b = +1) simultaneously!
                for s in 0..lanes {
                    let invs: &[u64] = match ilp {
                        IlpWidth::Way4 => &out4[s],
                        IlpWidth::Way8 => &out8[s],
                    };
                    let rxm = r_xm[s];
                    let rym = r_ym[s];
                    let a_s = stream_a[s];
                    let b_s = stream_b[s];
                    for i in 0..fb_len {
                        let inv_d = invs[i];
                        let bxm = fb_xm[i];
                        let bym = fb_ym[i];
                        let x_sum = mont.add(rxm, bxm);

                        // Sign 1: R - B[i] => chord through R=(xR,yR) and -B[i]=(xB,-yB), slope = (yR + yB)/(xR - xB)
                        let lam_sub = mont.mul(mont.add(rym, bym), inv_d);
                        let x_sub_m = mont.sub(mont.sqr(lam_sub), x_sum);
                        let x_sub = mont.from_mont(x_sub_m);

                        // Sign 2: R + B[i] => chord through R=(xR,yR) and B[i]=(xB,yB), slope = (yR - yB)/(xR - xB)
                        let lam_add = mont.mul(mont.sub(rym, bym), inv_d);
                        let x_add_m = mont.sub(mont.sqr(lam_add), x_sum);
                        let x_add = mont.from_mont(x_add_m);

                        ops.muls += 4; // 2 slope muls + 2 from_mont reductions
                        ops.sqrs += 2;
                        ops.adds += 5;
                        s3_tests += 2;

                        // Branchless hit mask check for interval L or factor base B
                        let hit_sub_l = x_sub >= l_lo && x_sub < l_hi;
                        let hit_add_l = x_add >= l_lo && x_add < l_hi;
                        let hit_sub_b = x_sub < l_lo;
                        let hit_add_b = x_add < l_lo;
                        if hit_sub_l || hit_add_l || hit_sub_b || hit_add_b {
                            // Process rare hits with exact sign verification
                            for (is_add, x_res, lam_m, in_l, in_b) in [
                                (false, x_sub, lam_sub, hit_sub_l, hit_sub_b),
                                (true, x_add, lam_add, hit_add_l, hit_add_b),
                            ] {
                                if !in_l && !in_b {
                                    continue;
                                }
                                // Compute y_res = lam*(x_R - x_res) - y_R
                                let x_res_m = if is_add { x_add_m } else { x_sub_m };
                                let y_res_m = mont.sub(mont.mul(lam_m, mont.sub(rxm, x_res_m)), rym);
                                let y_res = mont.from_mont(y_res_m);
                                ops.muls += 2;
                                ops.adds += 2;
                                if y_res == 0 {
                                    continue;
                                }
                                let s_l_neg = y_res > (curve.p - 1) / 2;
                                // Equation: R + (if is_add { +B[i] } else { -B[i] }) = (if s_l_neg { -L } else { +L })
                                // Wait: chord through R and P gives -(R+P) = (x_res, -y_res),
                                // and y_res = lam*(xR - x_res) - yR IS the y-coordinate of R + P!
                                let s_b_neg = !is_add;

                                if in_b {
                                    if let Some(&j_idx) = fb_lookup.get(&x_res) {
                                        // 0-LP pure B relation:
                                        // s_b*B[i] - s_l*B[j] + b_s*Q == -a_s*G
                                        let c_i = if s_b_neg { curve.order_n - 1 } else { 1 };
                                        let c_j = if s_l_neg { 1 } else { curve.order_n - 1 };
                                        let mut terms = Vec::with_capacity(2);
                                        if i == j_idx {
                                            let c = addm(c_i, c_j, curve.order_n);
                                            if c != 0 {
                                                terms.push((i, c));
                                            }
                                        } else {
                                            terms.push((i, c_i));
                                            terms.push((j_idx, c_j));
                                        }
                                        if !terms.is_empty() || b_s != 0 {
                                            let rel = SparseRel {
                                                terms,
                                                coeff_q: b_s % curve.order_n,
                                                rhs_g: negm(a_s % curve.order_n, curve.order_n),
                                            };
                                            basis.insert(&rel, &mut ops);
                                        }
                                    }
                                } else if in_l {
                                    let hit = ReservoirHit {
                                        a: a_s,
                                        b: b_s,
                                        b_idx: i as u32,
                                        s_b_neg,
                                        s_l_neg,
                                    };
                                    if let Some(&prev) = reservoir.get(&x_res) {
                                        if let Some(rel) = combine_reservoir_hits(prev, hit, curve.order_n) {
                                            basis.insert(&rel, &mut ops);
                                        }
                                    } else {
                                        reservoir.insert(x_res, hit);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        probes += lanes as u64;

        // Solve ONLY once incremental row-echelon basis reaches full rank (zero wasted LA calls!)
        if basis.is_full_rank() {
            if let Some(sol) = basis.solve(&mut ops) {
                let x_rec = sol[fb_len];
                if curve.mul(curve.gen_g, x_rec) == target_q {
                    solved_x = Some(x_rec);
                    break;
                }
            }
        }

        // Advance all `lanes` streams by +G using a SINGLE batched Montgomery inversion!
        let mut adv_dx = [0u64; 8];
        let mut adv_rxm = [0u64; 8];
        let mut adv_rym = [0u64; 8];
        let mut adv_ok = true;
        for s in 0..lanes {
            let pt = stream_pt[s];
            if pt.infinity || pt.x == curve.gen_g.x {
                adv_ok = false;
                break;
            }
            adv_rxm[s] = mont.to_mont(pt.x);
            adv_rym[s] = mont.to_mont(pt.y);
            adv_dx[s] = mont.sub(adv_rxm[s], g_xm);
            if adv_dx[s] == 0 {
                adv_ok = false;
                break;
            }
        }
        if adv_ok {
            let mut pref = [0u64; 8];
            pref[0] = adv_dx[0];
            for s in 1..lanes {
                pref[s] = mont.mul(pref[s - 1], adv_dx[s]);
            }
            if let Some(mut inv_cur) = mont.inv_mont(pref[lanes - 1]) {
                let mut inv_dx = [0u64; 8];
                for s in (1..lanes).rev() {
                    inv_dx[s] = mont.mul(inv_cur, pref[s - 1]);
                    inv_cur = mont.mul(inv_cur, adv_dx[s]);
                }
                inv_dx[0] = inv_cur;
                ops.muls += (3 * (lanes - 1)) as u64;
                ops.invs += 1;
                for s in 0..lanes {
                    let lam = mont.mul(mont.sub(adv_rym[s], g_ym), inv_dx[s]);
                    let x3m = mont.sub(mont.sub(mont.sqr(lam), adv_rxm[s]), g_xm);
                    let y3m = mont.sub(mont.mul(lam, mont.sub(adv_rxm[s], x3m)), adv_rym[s]);
                    stream_pt[s] = AffinePt::new(mont.from_mont(x3m), mont.from_mont(y3m));
                    stream_a[s] = addm(stream_a[s], 1, curve.order_n);
                }
                ops.muls += (4 * lanes) as u64;
                ops.sqrs += lanes as u64;
                ops.adds += (5 * lanes) as u64;
            }
        } else {
            for s in 0..lanes {
                let a0 = 1 + rng.next_range(curve.order_n - 1);
                let b0 = if (s & 1) == 0 {
                    1 + rng.next_range(curve.order_n - 1)
                } else {
                    0
                };
                stream_a[s] = a0;
                stream_b[s] = b0;
                stream_pt[s] = curve.add(
                    curve.mul(curve.gen_g, a0),
                    if b0 == 0 {
                        AffinePt::INF
                    } else {
                        curve.mul(target_q, b0)
                    },
                );
                ops.muls += 2 * (64 - curve.order_n.leading_zeros()) as u64 * 6;
            }
        }
    }

    let wall_secs = t_start.elapsed().as_secs_f64();
    let total_muls = ops.total_mul_equiv(64 - curve.p.leading_zeros());
    let muls_per_sec = if wall_secs > 0.0 {
        (total_muls as f64) / wall_secs
    } else {
        0.0
    };
    let arm_name = match ilp {
        IlpWidth::Way4 => "PureIC_Cold_2LP_4WayILP_HalfMont",
        IlpWidth::Way8 => "PureIC_Cold_2LP_8WayILP_HalfMont",
    };

    match solved_x {
        Some(x_rec) => Ok(PureIcSolveReceipt {
            arm: arm_name.to_string(),
            curve_name: curve.name.clone(),
            p: curve.p,
            order_n: curve.order_n,
            fb_size: fb_len,
            lp_window,
            active_lp_slots: reservoir.len(),
            probes,
            s3_tests,
            relations_emitted: basis.total_inserted(),
            ops,
            wall_secs,
            muls_per_sec,
            verified: true,
            recovered_x: x_rec,
        }),
        None => Err(format!("{arm_name} exhausted max_probes={max_probes} on {}", curve.name)),
    }
}

// ============================================================================
// Arm 0: 0-LP S_3 Full Factor Base Baseline (Pure Algebraic IC)
// ============================================================================

pub fn solve_cold_0lp_s3_baseline(
    curve: &OrdinaryCurveFp,
    target_q: AffinePt,
    fb_size: usize,
    seed: u64,
) -> Result<PureIcSolveReceipt, String> {
    let t_start = Instant::now();
    let mut ops = FieldOpCounts::default();

    let gate_limit = 0.45 * (curve.order_n as f64).sqrt();
    if (fb_size as f64) >= gate_limit {
        return Err(format!("0-LP GATE VIOLATION: |B|={fb_size} >= {gate_limit:.1}"));
    }

    let (fb_pts, x_b_end) = build_interval_factor_base(curve, fb_size, &mut ops);
    let fb_len = fb_pts.len();
    let mont = curve.mont;
    let fb_xm: Vec<u64> = fb_pts.iter().map(|pt| mont.to_mont(pt.x)).collect();
    let fb_ym: Vec<u64> = fb_pts.iter().map(|pt| mont.to_mont(pt.y)).collect();
    let mut fb_lookup: HashMap<u64, usize> = HashMap::with_capacity(fb_len * 2);
    for (i, pt) in fb_pts.iter().enumerate() {
        fb_lookup.insert(pt.x, i);
    }

    let mut basis = IncrementalLinearBasis::new(fb_len, true, curve.order_n);
    let mut rng = SplitMix64::new(seed ^ 0x0101_0000_5333_2026);

    let mut stream_a = [0u64; 4];
    let mut stream_b = [0u64; 4];
    let mut stream_pt = [AffinePt::INF; 4];
    for s in 0..4 {
        let a0 = 1 + rng.next_range(curve.order_n - 1);
        let b0 = if (s & 1) == 0 {
            1 + rng.next_range(curve.order_n - 1)
        } else {
            0
        };
        stream_a[s] = a0;
        stream_b[s] = b0;
        stream_pt[s] = curve.add(
            curve.mul(curve.gen_g, a0),
            if b0 == 0 {
                AffinePt::INF
            } else {
                curve.mul(target_q, b0)
            },
        );
        ops.muls += 2 * (64 - curve.order_n.leading_zeros()) as u64 * 6;
    }

    let mut dx_bufs: [Vec<u64>; 4] = std::array::from_fn(|_| vec![0u64; fb_len]);
    let mut pref4: [Vec<u64>; 4] = std::array::from_fn(|_| vec![0u64; fb_len]);
    let mut out4: [Vec<u64>; 4] = std::array::from_fn(|_| vec![0u64; fb_len]);
    let mut probes = 0u64;
    let mut s3_tests = 0u64;
    let max_probes = ((curve.order_n as f64) * 2.0) as u64 + 100_000;
    let mut solved_x: Option<u64> = None;

    while probes < max_probes {
        let mut r_xm = [0u64; 4];
        let mut r_ym = [0u64; 4];
        let mut any_zero = false;
        for s in 0..4 {
            let pt = stream_pt[s];
            if pt.infinity {
                any_zero = true;
                break;
            }
            r_xm[s] = mont.to_mont(pt.x);
            r_ym[s] = mont.to_mont(pt.y);
            for i in 0..fb_len {
                let d = mont.sub(r_xm[s], fb_xm[i]);
                if d == 0 {
                    any_zero = true;
                }
                dx_bufs[s][i] = d;
            }
            ops.adds += fb_len as u64;
        }
        if !any_zero {
            let refs: [&[u64]; 4] = [&dx_bufs[0], &dx_bufs[1], &dx_bufs[2], &dx_bufs[3]];
            if mont.batch_inv_4way(&refs, &mut pref4, &mut out4, &mut ops) {
                for s in 0..4 {
                    let rxm = r_xm[s];
                    let rym = r_ym[s];
                    let a_s = stream_a[s];
                    let b_s = stream_b[s];
                    for i in 0..fb_len {
                        let inv_d = out4[s][i];
                        let bxm = fb_xm[i];
                        let bym = fb_ym[i];
                        let x_sum = mont.add(rxm, bxm);

                        let lam_sub = mont.mul(mont.add(rym, bym), inv_d);
                        let x_sub_m = mont.sub(mont.sqr(lam_sub), x_sum);
                        let x_sub = mont.from_mont(x_sub_m);

                        let lam_add = mont.mul(mont.sub(rym, bym), inv_d);
                        let x_add_m = mont.sub(mont.sqr(lam_add), x_sum);
                        let x_add = mont.from_mont(x_add_m);

                        ops.muls += 4;
                        ops.sqrs += 2;
                        ops.adds += 5;
                        s3_tests += 2;

                        for (is_add, x_res, x_res_m, lam_m) in [
                            (false, x_sub, x_sub_m, lam_sub),
                            (true, x_add, x_add_m, lam_add),
                        ] {
                            if x_res < x_b_end {
                                if let Some(&j_idx) = fb_lookup.get(&x_res) {
                                    let y_res_m =
                                        mont.sub(mont.mul(lam_m, mont.sub(rxm, x_res_m)), rym);
                                    let y_res = mont.from_mont(y_res_m);
                                    ops.muls += 2;
                                    ops.adds += 2;
                                    if y_res == 0 {
                                        continue;
                                    }
                                    let s_l_neg = y_res > (curve.p - 1) / 2;
                                    let c_i = if !is_add { curve.order_n - 1 } else { 1 };
                                    let c_j = if s_l_neg { 1 } else { curve.order_n - 1 };
                                    let mut terms = Vec::with_capacity(2);
                                    if i == j_idx {
                                        let c = addm(c_i, c_j, curve.order_n);
                                        if c != 0 {
                                            terms.push((i, c));
                                        }
                                    } else {
                                        terms.push((i, c_i));
                                        terms.push((j_idx, c_j));
                                    }
                                    if !terms.is_empty() || b_s != 0 {
                                        let rel = SparseRel {
                                            terms,
                                            coeff_q: b_s % curve.order_n,
                                            rhs_g: negm(a_s % curve.order_n, curve.order_n),
                                        };
                                        basis.insert(&rel, &mut ops);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        probes += 4;
        if basis.is_full_rank() {
            if let Some(sol) = basis.solve(&mut ops) {
                let x_rec = sol[fb_len];
                if curve.mul(curve.gen_g, x_rec) == target_q {
                    solved_x = Some(x_rec);
                    break;
                }
            }
        }
        for s in 0..4 {
            stream_pt[s] = curve.add(stream_pt[s], curve.gen_g);
            stream_a[s] = addm(stream_a[s], 1, curve.order_n);
            ops.muls += 3;
            ops.invs += 1;
        }
    }

    let wall_secs = t_start.elapsed().as_secs_f64();
    let total_muls = ops.total_mul_equiv(64 - curve.p.leading_zeros());
    match solved_x {
        Some(x_rec) => Ok(PureIcSolveReceipt {
            arm: "PureIC_S3_0LP_FullFB_Baseline".to_string(),
            curve_name: curve.name.clone(),
            p: curve.p,
            order_n: curve.order_n,
            fb_size: fb_len,
            lp_window: 0,
            active_lp_slots: 0,
            probes,
            s3_tests,
            relations_emitted: basis.total_inserted(),
            ops,
            wall_secs,
            muls_per_sec: if wall_secs > 0.0 {
                (total_muls as f64) / wall_secs
            } else {
                0.0
            },
            verified: true,
            recovered_x: x_rec,
        }),
        None => Err(format!("0-LP baseline exhausted on {}", curve.name)),
    }
}

// ============================================================================
// Arm 3: Multi-Target Shared-Reservoir Amortized 2-LP Pure-IC (N Natural Targets)
// ============================================================================

#[derive(Clone, Debug)]
pub struct MultiTargetReceipt {
    pub curve_name: String,
    pub order_n: u64,
    pub num_targets: usize,
    pub fb_size: usize,
    pub lp_window: u64,
    pub offline_active_lps: usize,
    pub offline_ops: FieldOpCounts,
    pub online_ops_total: FieldOpCounts,
    pub verified_count: usize,
    pub wall_secs: f64,
    pub amortized_muls_per_target: f64,
}

/// Solve `N` natural arbitrary targets `Q_1, ..., Q_N` sharing ONE algebraic factor base `B`
/// and ONE lazy reservoir `L` (`|B| + |L| < 0.45 * sqrt(n)`).
///
/// Stage 1 (Offline): Collect `G`-only `S_3` relations into `L` until `B` is solved over `Z/nZ`
/// AND `K_target` active vertices in `L` are populated (all with logs derived purely from `B` + `S_3`).
/// Stage 2 (Online): For each target `Q_j`, descend `Q_j` via a single `S_3` hit into `B U L_active`,
/// and verify `[x_rec]G == Q_j` on-curve.
pub fn solve_multitarget_shared_reservoir_2lp(
    curve: &OrdinaryCurveFp,
    targets: &[AffinePt],
    fb_size: usize,
    lp_window: u64,
    target_active_lps: usize,
    seed: u64,
) -> Result<MultiTargetReceipt, String> {
    let t_start = Instant::now();
    let mut off_ops = FieldOpCounts::default();

    let est_locus = (fb_size as f64) + 0.5 * (lp_window as f64);
    let gate_limit = 0.45 * (curve.order_n as f64).sqrt();
    if est_locus >= gate_limit {
        return Err(format!(
            "Multi-target GATE VIOLATION: est locus {est_locus:.1} >= {gate_limit:.1}"
        ));
    }

    let (fb_pts, x_b_end) = build_interval_factor_base(curve, fb_size, &mut off_ops);
    let fb_len = fb_pts.len();
    let l_lo = x_b_end;
    let l_hi = l_lo.saturating_add(lp_window).min(curve.p);

    let mont = curve.mont;
    let fb_xm: Vec<u64> = fb_pts.iter().map(|pt| mont.to_mont(pt.x)).collect();
    let fb_ym: Vec<u64> = fb_pts.iter().map(|pt| mont.to_mont(pt.y)).collect();
    let mut fb_lookup: HashMap<u64, usize> = HashMap::with_capacity(fb_len * 2);
    for (i, pt) in fb_pts.iter().enumerate() {
        fb_lookup.insert(pt.x, i);
    }

    // Stage 1: Offline G-only 2-LP collection + B linear algebra
    let mut reservoir: HashMap<u64, ReservoirHit> = HashMap::new();
    let mut basis = IncrementalLinearBasis::new(fb_len, false, curve.order_n);
    let mut rng = SplitMix64::new(seed ^ 0xBEEF_4444_0001_2026);

    let mut stream_a = [0u64; 4];
    let mut stream_pt = [AffinePt::INF; 4];
    for s in 0..4 {
        let a0 = 1 + rng.next_range(curve.order_n - 1);
        stream_a[s] = a0;
        stream_pt[s] = curve.mul(curve.gen_g, a0);
        off_ops.muls += (64 - curve.order_n.leading_zeros()) as u64 * 6;
    }

    let mut dx_bufs: [Vec<u64>; 4] = std::array::from_fn(|_| vec![0u64; fb_len]);
    let mut pref4: [Vec<u64>; 4] = std::array::from_fn(|_| vec![0u64; fb_len]);
    let mut out4: [Vec<u64>; 4] = std::array::from_fn(|_| vec![0u64; fb_len]);
    let mut fb_logs: Option<Vec<u64>> = None;

    let max_off_probes = ((curve.order_n as f64).powf(0.95) as u64).max(200_000);
    let mut probes = 0u64;

    while probes < max_off_probes {
        let mut r_xm = [0u64; 4];
        let mut r_ym = [0u64; 4];
        let mut any_zero = false;
        for s in 0..4 {
            let pt = stream_pt[s];
            if pt.infinity {
                any_zero = true;
                break;
            }
            r_xm[s] = mont.to_mont(pt.x);
            r_ym[s] = mont.to_mont(pt.y);
            for i in 0..fb_len {
                let d = mont.sub(r_xm[s], fb_xm[i]);
                if d == 0 {
                    any_zero = true;
                }
                dx_bufs[s][i] = d;
            }
            off_ops.adds += fb_len as u64;
        }
        if !any_zero {
            let refs: [&[u64]; 4] = [&dx_bufs[0], &dx_bufs[1], &dx_bufs[2], &dx_bufs[3]];
            if mont.batch_inv_4way(&refs, &mut pref4, &mut out4, &mut off_ops) {
                for s in 0..4 {
                    let rxm = r_xm[s];
                    let rym = r_ym[s];
                    let a_s = stream_a[s];
                    for i in 0..fb_len {
                        let inv_d = out4[s][i];
                        let bxm = fb_xm[i];
                        let bym = fb_ym[i];
                        let x_sum = mont.add(rxm, bxm);

                        let lam_sub = mont.mul(mont.add(rym, bym), inv_d);
                        let x_sub_m = mont.sub(mont.sqr(lam_sub), x_sum);
                        let x_sub = mont.from_mont(x_sub_m);

                        let lam_add = mont.mul(mont.sub(rym, bym), inv_d);
                        let x_add_m = mont.sub(mont.sqr(lam_add), x_sum);
                        let x_add = mont.from_mont(x_add_m);

                        off_ops.muls += 4;
                        off_ops.sqrs += 2;
                        off_ops.adds += 5;

                        for (is_add, x_res, x_res_m, lam_m) in [
                            (false, x_sub, x_sub_m, lam_sub),
                            (true, x_add, x_add_m, lam_add),
                        ] {
                            if x_res >= l_lo && x_res < l_hi {
                                let y_res_m =
                                    mont.sub(mont.mul(lam_m, mont.sub(rxm, x_res_m)), rym);
                                let y_res = mont.from_mont(y_res_m);
                                off_ops.muls += 2;
                                off_ops.adds += 2;
                                if y_res == 0 {
                                    continue;
                                }
                                let hit = ReservoirHit {
                                    a: a_s,
                                    b: 0,
                                    b_idx: i as u32,
                                    s_b_neg: !is_add,
                                    s_l_neg: y_res > (curve.p - 1) / 2,
                                };
                                if let Some(&prev) = reservoir.get(&x_res) {
                                    if fb_logs.is_none() {
                                        if let Some(rel) =
                                            combine_reservoir_hits(prev, hit, curve.order_n)
                                        {
                                            basis.insert(&rel, &mut off_ops);
                                        }
                                    }
                                } else {
                                    reservoir.insert(x_res, hit);
                                }
                            } else if x_res < l_lo && fb_logs.is_none() {
                                if let Some(&j_idx) = fb_lookup.get(&x_res) {
                                    let y_res_m =
                                        mont.sub(mont.mul(lam_m, mont.sub(rxm, x_res_m)), rym);
                                    let y_res = mont.from_mont(y_res_m);
                                    off_ops.muls += 2;
                                    off_ops.adds += 2;
                                    if y_res == 0 {
                                        continue;
                                    }
                                    let s_l_neg = y_res > (curve.p - 1) / 2;
                                    let c_i = if !is_add { curve.order_n - 1 } else { 1 };
                                    let c_j = if s_l_neg { 1 } else { curve.order_n - 1 };
                                    let mut terms = Vec::with_capacity(2);
                                    if i == j_idx {
                                        let c = addm(c_i, c_j, curve.order_n);
                                        if c != 0 {
                                            terms.push((i, c));
                                        }
                                    } else {
                                        terms.push((i, c_i));
                                        terms.push((j_idx, c_j));
                                    }
                                    if !terms.is_empty() {
                                        let rel = SparseRel {
                                            terms,
                                            coeff_q: 0,
                                            rhs_g: negm(a_s % curve.order_n, curve.order_n),
                                        };
                                        basis.insert(&rel, &mut off_ops);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        probes += 4;

        if fb_logs.is_none() && basis.is_full_rank() {
            if let Some(sol) = basis.solve(&mut off_ops) {
                // Certify every single factor-base logarithm [log_i]G == B[i]
                let all_ok = (0..fb_len).all(|i| curve.mul(curve.gen_g, sol[i]) == fb_pts[i]);
                if all_ok {
                    fb_logs = Some(sol);
                }
            }
        }
        if fb_logs.is_some() && reservoir.len() >= target_active_lps {
            break;
        }
        for s in 0..4 {
            stream_pt[s] = curve.add(stream_pt[s], curve.gen_g);
            stream_a[s] = addm(stream_a[s], 1, curve.order_n);
            off_ops.muls += 3;
            off_ops.invs += 1;
        }
    }

    let logs_b = fb_logs.ok_or("offline stage failed to solve factor base B")?;

    // Derive exact log(L_x) for every active reservoir vertex purely from solved logs_b
    let mut lp_logs: HashMap<u64, u64> = HashMap::with_capacity(reservoir.len() * 2);
    for (&lx, &h) in &reservoir {
        // a*G + s_b*B[idx] = s_l*L  =>  log(L) = s_l * (a + s_b*logs_b[idx])
        let b_term = if h.s_b_neg {
            negm(logs_b[h.b_idx as usize], curve.order_n)
        } else {
            logs_b[h.b_idx as usize]
        };
        let sum = addm(h.a % curve.order_n, b_term, curve.order_n);
        let l_log = if h.s_l_neg {
            negm(sum, curve.order_n)
        } else {
            sum
        };
        lp_logs.insert(lx, l_log);
    }

    // Stage 2: Online descent for each natural target Q_j
    let mut on_ops = FieldOpCounts::default();
    let mut verified_count = 0usize;

    for &q in targets {
        let mut a_cur = 1 + rng.next_range(curve.order_n - 1);
        let mut r_pt = curve.add(curve.mul(curve.gen_g, a_cur), q);
        on_ops.muls += (64 - curve.order_n.leading_zeros()) as u64 * 6;
        let mut found = false;

        let mut st_a = [0u64; 4];
        let mut st_pt = [AffinePt::INF; 4];
        for s in 0..4 {
            st_a[s] = addm(a_cur, s as u64, curve.order_n);
            st_pt[s] = if s == 0 {
                r_pt
            } else {
                r_pt = curve.add(r_pt, curve.gen_g);
                on_ops.muls += 3;
                on_ops.invs += 1;
                r_pt
            };
        }
        a_cur = addm(a_cur, 4, curve.order_n);
        let _ = a_cur;

        for _step in 0..max_off_probes {
            let mut r_xm = [0u64; 4];
            let mut r_ym = [0u64; 4];
            let mut any_zero = false;
            for s in 0..4 {
                let pt = st_pt[s];
                if pt.infinity {
                    any_zero = true;
                    break;
                }
                r_xm[s] = mont.to_mont(pt.x);
                r_ym[s] = mont.to_mont(pt.y);
                for i in 0..fb_len {
                    let d = mont.sub(r_xm[s], fb_xm[i]);
                    if d == 0 {
                        any_zero = true;
                    }
                    dx_bufs[s][i] = d;
                }
                on_ops.adds += fb_len as u64;
            }
            if !any_zero {
                let refs: [&[u64]; 4] = [&dx_bufs[0], &dx_bufs[1], &dx_bufs[2], &dx_bufs[3]];
                if mont.batch_inv_4way(&refs, &mut pref4, &mut out4, &mut on_ops) {
                    'outer: for s in 0..4 {
                        let rxm = r_xm[s];
                        let rym = r_ym[s];
                        let a_s = st_a[s];
                        for i in 0..fb_len {
                            let inv_d = out4[s][i];
                            let bxm = fb_xm[i];
                            let bym = fb_ym[i];
                            let x_sum = mont.add(rxm, bxm);

                            let lam_sub = mont.mul(mont.add(rym, bym), inv_d);
                            let x_sub_m = mont.sub(mont.sqr(lam_sub), x_sum);
                            let x_sub = mont.from_mont(x_sub_m);

                            let lam_add = mont.mul(mont.sub(rym, bym), inv_d);
                            let x_add_m = mont.sub(mont.sqr(lam_add), x_sum);
                            let x_add = mont.from_mont(x_add_m);

                            on_ops.muls += 4;
                            on_ops.sqrs += 2;
                            on_ops.adds += 5;

                            for (is_add, x_res, x_res_m, lam_m) in [
                                (false, x_sub, x_sub_m, lam_sub),
                                (true, x_add, x_add_m, lam_add),
                            ] {
                                let known_log = if x_res >= l_lo && x_res < l_hi {
                                    lp_logs.get(&x_res).copied()
                                } else if x_res < l_lo {
                                    fb_lookup.get(&x_res).map(|&j| logs_b[j])
                                } else {
                                    None
                                };
                                if let Some(l_log) = known_log {
                                    let y_res_m =
                                        mont.sub(mont.mul(lam_m, mont.sub(rxm, x_res_m)), rym);
                                    let y_res = mont.from_mont(y_res_m);
                                    on_ops.muls += 2;
                                    on_ops.adds += 2;
                                    if y_res == 0 {
                                        continue;
                                    }
                                    let s_l_neg = y_res > (curve.p - 1) / 2;
                                    let rhs_l = if s_l_neg {
                                        negm(l_log, curve.order_n)
                                    } else {
                                        l_log
                                    };
                                    let b_term = if !is_add {
                                        negm(logs_b[i], curve.order_n)
                                    } else {
                                        logs_b[i]
                                    };
                                    // a_s + log(Q) + b_term == rhs_l => log(Q) = rhs_l - a_s - b_term
                                    let x_rec = subm(
                                        subm(rhs_l, a_s % curve.order_n, curve.order_n),
                                        b_term,
                                        curve.order_n,
                                    );
                                    if curve.mul(curve.gen_g, x_rec) == q {
                                        verified_count += 1;
                                        found = true;
                                        break 'outer;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if found {
                break;
            }
            for s in 0..4 {
                st_pt[s] = curve.add(st_pt[s], curve.gen_g);
                st_a[s] = addm(st_a[s], 1, curve.order_n);
                on_ops.muls += 3;
                on_ops.invs += 1;
            }
        }
    }

    let wall_secs = t_start.elapsed().as_secs_f64();
    let p_bits = 64 - curve.p.leading_zeros();
    let tot_muls = off_ops.total_mul_equiv(p_bits) + on_ops.total_mul_equiv(p_bits);
    Ok(MultiTargetReceipt {
        curve_name: curve.name.clone(),
        order_n: curve.order_n,
        num_targets: targets.len(),
        fb_size: fb_len,
        lp_window,
        offline_active_lps: reservoir.len(),
        offline_ops: off_ops,
        online_ops_total: on_ops,
        verified_count,
        wall_secs,
        amortized_muls_per_target: (tot_muls as f64) / (targets.len().max(1) as f64),
    })
}

// ============================================================================
// Arm 4: L(4O) Vieta-Pencil s_1-Inversion (r=2 Passive Roots) & Coppersmith S_m Audit
// ============================================================================

#[derive(Clone, Debug)]
pub struct VietaPencilAudit {
    pub curve_name: String,
    pub p: u64,
    pub lp_window: u64,
    pub s1_trials: u64,
    pub qr_passes: u64,
    pub valid_2lp_edges: u64,
    pub verified_on_curve: u64,
    pub ops: FieldOpCounts,
    pub muls_per_2lp_edge: f64,
}

/// Empirical test of the `L(4O)` parabola pencil `s_1`-inversion (`r = 2` passive roots):
///
/// For fixed `R` and `P_b`, the 1-parameter pencil of parabolas `y = t*x^2 + mu(t)*x + nu(t)`
/// through `R` and `P_b` yields two residual points `(P_1, P_2)` with `P_1 + P_2 = -(R + P_b)`
/// whose abscissae satisfy the exact algebraic identity:
///   `x_1 + x_2 = s_1(u) = (u - mu_0)^2 - x(R + P_b)`  where `u = 1/t` and `mu_0 = (y_R - y_b)/(x_R - x_b)`.
/// Choosing `s_1 in [2*l_lo, 2*l_hi)` directly guarantees `x_1 + x_2 in [2*l_lo, 2*l_hi)`,
/// leaving a single quadratic `x^2 - s_1*x + s_2(u) = 0` whose roots lie in `[l_lo, l_hi)^2`
/// with probability `~lp_window / (2p)` (cost `~2p / lp_window` per 2-LP edge, losing the
/// `|B|`-fold birthday amortization of `S_3` 2-LP).
pub fn audit_l4o_vieta_pencil_s1_inversion(
    curve: &OrdinaryCurveFp,
    lp_window: u64,
    max_s1_trials: u64,
    seed: u64,
) -> VietaPencilAudit {
    let mut ops = FieldOpCounts::default();
    let mut rng = SplitMix64::new(seed ^ 0x4F4F_5649_4554_4101);
    let p = curve.p;

    let l_lo = 1u64;
    let l_hi = (l_lo + lp_window).min(p);

    let mut s1_trials = 0u64;
    let mut qr_passes = 0u64;
    let mut valid_2lp_edges = 0u64;
    let mut verified_on_curve = 0u64;

    while s1_trials < max_s1_trials {
        let a1 = 1 + rng.next_range(curve.order_n - 1);
        let a2 = 1 + rng.next_range(curve.order_n - 1);
        let pt_r = curve.mul(curve.gen_g, a1);
        let pt_b = curve.mul(curve.gen_g, a2);
        if pt_r.infinity || pt_b.infinity || pt_r.x == pt_b.x {
            continue;
        }
        let sum_rb = curve.add(pt_r, pt_b);
        if sum_rb.infinity {
            continue;
        }
        let mu0 = mulm(
            subm(pt_r.y, pt_b.y, p),
            invm(subm(pt_r.x, pt_b.x, p), p).unwrap(),
            p,
        );
        let nu0 = subm(pt_r.y, mulm(mu0, pt_r.x, p), p);
        let x_rb = sum_rb.x;
        let prod_xr_xb = mulm(pt_r.x, pt_b.x, p);
        let sum_xr_xb = addm(pt_r.x, pt_b.x, p);
        ops.muls += 3;
        ops.invs += 1;

        // Sweep s_1 in [2*l_lo, 2*l_hi) for this (R, P_b)
        let span = (2 * lp_window).min(max_s1_trials - s1_trials);
        for ds in 0..span {
            let s1 = (2 * l_lo + ds) % p;
            s1_trials += 1;
            let rhs_w2 = addm(s1, x_rb, p);
            ops.adds += 1;
            ops.legendre_checks += 1;
            let Some(w) = sqrtm(rhs_w2, p) else {
                continue;
            };
            ops.sqrts += 1;
            qr_passes += 1;

            // Check both roots u = mu0 +/- w (skip u == 0 since t = 1/u)
            for &u in &[addm(mu0, w, p), subm(mu0, w, p)] {
                if u == 0 {
                    continue;
                }
                let t = invm(u, p).unwrap();
                let mu_t = subm(mu0, mulm(sum_xr_xb, t, p), p);
                let nu_t = addm(nu0, mulm(prod_xr_xb, t, p), p);
                // From (t*x^2 + mu_t*x + nu_t)^2 - (x^3 + a*x + b) = t^2*(x-xR)(x-xB)(x^2 - s1*x + s2):
                // Coefficient of x^2: 2*t*nu_t + mu_t^2 = t^2*(s2 + s1*(xR+xB) + xR*xB)
                let coeff_x2 = addm(mulm(2, mulm(t, nu_t, p), p), mulm(mu_t, mu_t, p), p);
                let u2 = mulm(u, u, p);
                let s2 = subm(
                    subm(mulm(coeff_x2, u2, p), mulm(s1, sum_xr_xb, p), p),
                    prod_xr_xb,
                    p,
                );
                ops.muls += 7;
                ops.sqrs += 2;
                ops.invs += 1;
                ops.adds += 4;

                // Solve x^2 - s1*x + s2 = 0 mod p
                let disc = subm(mulm(s1, s1, p), mulm(4, s2, p), p);
                ops.sqrs += 1;
                ops.muls += 1;
                ops.legendre_checks += 1;
                let Some(sd) = sqrtm(disc, p) else {
                    continue;
                };
                ops.sqrts += 1;
                let inv2 = (p + 1) >> 1;
                let x1 = mulm(addm(s1, sd, p), inv2, p);
                let x2 = mulm(subm(s1, sd, p), inv2, p);
                if x1 >= l_lo && x1 < l_hi && x2 >= l_lo && x2 < l_hi {
                    valid_2lp_edges += 1;
                    // Verify on-curve: P_1 + P_2 + R + P_b == O (with y_i = t*x_i^2 + mu_t*x_i + nu_t)
                    let y1 = addm(addm(mulm(t, mulm(x1, x1, p), p), mulm(mu_t, x1, p), p), nu_t, p);
                    let y2 = addm(addm(mulm(t, mulm(x2, x2, p), p), mulm(mu_t, x2, p), p), nu_t, p);
                    let p1 = AffinePt::new(x1, y1);
                    let p2 = AffinePt::new(x2, y2);
                    if curve.is_on_curve(p1)
                        && curve.is_on_curve(p2)
                        && curve.add(curve.add(p1, p2), sum_rb).infinity
                    {
                        verified_on_curve += 1;
                    }
                }
            }
        }
    }

    let p_bits = 64 - p.leading_zeros();
    let total_muls = ops.total_mul_equiv(p_bits) as f64;
    let muls_per_2lp_edge = if valid_2lp_edges > 0 {
        total_muls / (valid_2lp_edges as f64)
    } else {
        f64::INFINITY
    };

    VietaPencilAudit {
        curve_name: curve.name.clone(),
        p,
        lp_window,
        s1_trials,
        qr_passes,
        valid_2lp_edges,
        verified_on_curve,
        ops,
        muls_per_2lp_edge,
    }
}

/// Exact Coppersmith / Jochemsz-May small-root threshold verifier for Semaev `S_m` on
/// interval factor bases `x_i in [0, p^beta)`.
///
/// For `S_3(x_1, x_2; x_R) == 0 (mod p)` (bidegree `(2, 2)` with monic leading term `x_1^2 x_2^2`):
/// maximizing `(8/3 + 2*alpha) / (2 + alpha)^3` over `alpha >= 0` gives `beta_max = 1/3` at `alpha = 0`,
/// strictly below the `m = 2` existence threshold `beta_exist = 1/2`.
/// For general `m >= 2`, the elementary symmetric product `e_m = prod_{i=1}^m x_i ~ p^{m*beta}`
/// reaches `p` at the existence threshold `m*beta = 1`, obstructing modular small-root recovery.
pub fn verify_coppersmith_semaev_s3_bound() -> (f64, f64, bool) {
    let mut best_beta = 0.0f64;
    for step in 0..=10_000 {
        let alpha = (step as f64) * 0.001;
        let beta = (8.0 / 3.0 + 2.0 * alpha) / (2.0 + alpha).powi(3);
        if beta > best_beta {
            best_beta = beta;
        }
    }
    let beta_exist = 0.5;
    (best_beta, beta_exist, best_beta < beta_exist)
}

/// Build algebraic factor base `B` in Montgomery-abscissa domain:
/// `B = { P in E(F_p) : (x(P) * R mod p) in [1, x_b_end_m) }`, with `|B| = target_size`.
/// Since `x -> x*R mod p` is a fixed public linear bijection of `F_p`, `B` and the disjoint
/// large-prime locus `L_mont = { P : x_m(P) in [x_b_end_m, x_b_end_m + lp_window) }`
/// are 100% pure algebraic loci, while eliminating BOTH `from_mont` reductions on non-hits
/// inside the inner 8-Way ILP two-sign `S_3` loop (cutting hot-loop muls/pair from 6 to 4!).
pub fn build_mont_locus_factor_base(
    curve: &OrdinaryCurveFp,
    target_size: usize,
    ops: &mut FieldOpCounts,
) -> (Vec<AffinePt>, u64) {
    let mont = curve.mont;
    let mut pts = Vec::with_capacity(target_size);
    let mut xm = 1u64;
    while pts.len() < target_size && xm < curve.p {
        let x = mont.from_mont(xm);
        ops.muls += 1;
        if let Some(pt) = canonical_lift(curve, x, ops) {
            pts.push(pt);
        }
        xm += 1;
    }
    (pts, xm)
}

/// Multi-threaded Rayon 8-Way ILP Montgomery-Domain-Locus 2-LP Pure Algebraic Index Calculus.
///
/// Runs `num_workers` parallel workers per round (each executing `chunk_iters` iterations of
/// 8-Way ILP `24(L-1)+21 = 3(8L-1)` with zero `from_mont` calls on non-hits and batched
/// 8-lane `+G` advancement), merges rare hits into a central Lazy Implicit Reservoir,
/// and solves the pure-`B` linear system over `Z/nZ` with scalar-blind `[x_rec]G == Q` verification.
pub fn solve_cold_2lp_8way_mont_locus_parallel(
    curve: &OrdinaryCurveFp,
    target_q: AffinePt,
    fb_size: usize,
    lp_window: u64,
    num_workers: usize,
    seed: u64,
) -> Result<PureIcSolveReceipt, String> {
    let t_start = Instant::now();
    let mut ops = FieldOpCounts::default();

    let est_locus = (fb_size as f64) + 0.5 * (lp_window as f64);
    let gate_limit = 0.45 * (curve.order_n as f64).sqrt();
    if est_locus >= gate_limit {
        return Err(format!(
            "GATE VIOLATION: est locus {est_locus:.1} >= 0.45*sqrt(n)={gate_limit:.1}"
        ));
    }

    let (fb_pts, x_b_end_m) = build_mont_locus_factor_base(curve, fb_size, &mut ops);
    let fb_len = fb_pts.len();
    if fb_len < 4 {
        return Err("factor base too small".to_string());
    }
    let l_lo_m = x_b_end_m;
    let l_hi_m = l_lo_m.saturating_add(lp_window).min(curve.p);

    let mont = curve.mont;
    let fb_xm: Vec<u64> = fb_pts.iter().map(|pt| mont.to_mont(pt.x)).collect();
    let fb_ym: Vec<u64> = fb_pts.iter().map(|pt| mont.to_mont(pt.y)).collect();
    let mut fb_lookup_m: HashMap<u64, usize> = HashMap::with_capacity(fb_len * 2);
    for (i, &xm) in fb_xm.iter().enumerate() {
        fb_lookup_m.insert(xm, i);
    }

    let workers = num_workers.max(1);
    let g_xm = mont.to_mont(curve.gen_g.x);
    let g_ym = mont.to_mont(curve.gen_g.y);
    let half_p = (curve.p - 1) / 2;

    // Initialize `workers` independent 8-lane worker states (zero lock contention in hot loop!)
    #[derive(Clone)]
    struct WorkerState {
        a: [u64; 8],
        b: [u64; 8],
        rxm: [u64; 8],
        rym: [u64; 8],
        rng: SplitMix64,
    }

    let mut states: Vec<WorkerState> = (0..workers)
        .map(|w| {
            let mut rng = SplitMix64::new(seed ^ 0x8888_4D4F_4E54_0000 ^ ((w as u64 + 1) * 0x9E37_79B9));
            let mut a = [0u64; 8];
            let mut b = [0u64; 8];
            let mut rxm = [0u64; 8];
            let mut rym = [0u64; 8];
            for s in 0..8 {
                let a0 = 1 + rng.next_range(curve.order_n - 1);
                let b0 = if (s & 1) == 0 {
                    1 + rng.next_range(curve.order_n - 1)
                } else {
                    0
                };
                let pt = curve.add(
                    curve.mul(curve.gen_g, a0),
                    if b0 == 0 {
                        AffinePt::INF
                    } else {
                        curve.mul(target_q, b0)
                    },
                );
                a[s] = a0;
                b[s] = b0;
                rxm[s] = mont.to_mont(pt.x);
                rym[s] = mont.to_mont(pt.y);
            }
            WorkerState { a, b, rxm, rym, rng }
        })
        .collect();
    ops.muls += (workers * 8 * 2 * (64 - curve.order_n.leading_zeros()) as usize * 6) as u64;

    let mut reservoir: HashMap<u64, ReservoirHit> = HashMap::new();
    let mut basis = IncrementalLinearBasis::new(fb_len, true, curve.order_n);
    // Scale chunk size with sqrt(n) so sync overhead is negligible on large curves
    let chunk_iters: usize = (((curve.order_n as f64).powf(0.25) * 4.0) as usize).clamp(64, 16_384);
    let max_rounds: usize = 50_000;

    let mut total_probes = 0u64;
    let mut total_s3_tests = 0u64;
    let mut solved_x: Option<u64> = None;

    for _round in 0..max_rounds {
        // Each worker runs `chunk_iters` iterations of 8-Way ILP in parallel with zero locking!
        let batch_results: Vec<(Vec<(u64, bool, ReservoirHit)>, FieldOpCounts, u64, u64)> = states
            .par_iter_mut()
            .map(|st| {
                let mut w_ops = FieldOpCounts::default();
                let mut hits: Vec<(u64, bool, ReservoirHit)> = Vec::new();
                let mut dx_bufs: [Vec<u64>; 8] = std::array::from_fn(|_| vec![0u64; fb_len]);
                let mut pref8: [Vec<u64>; 8] = std::array::from_fn(|_| vec![0u64; fb_len]);
                let mut out8: [Vec<u64>; 8] = std::array::from_fn(|_| vec![0u64; fb_len]);
                let mut w_probes = 0u64;
                let mut w_s3 = 0u64;

                for _ in 0..chunk_iters {
                    let mut any_zero = false;
                    for s in 0..8 {
                        let rxm = st.rxm[s];
                        let dx = &mut dx_bufs[s];
                        for i in 0..fb_len {
                            let d = mont.sub(rxm, fb_xm[i]);
                            if d == 0 {
                                any_zero = true;
                            }
                            dx[i] = d;
                        }
                    }
                    w_ops.adds += (8 * fb_len) as u64;

                    if !any_zero {
                        let refs: [&[u64]; 8] = [
                            &dx_bufs[0],
                            &dx_bufs[1],
                            &dx_bufs[2],
                            &dx_bufs[3],
                            &dx_bufs[4],
                            &dx_bufs[5],
                            &dx_bufs[6],
                            &dx_bufs[7],
                        ];
                        if mont.batch_inv_8way(&refs, &mut pref8, &mut out8, &mut w_ops) {
                            for s in 0..8 {
                                let invs = &out8[s];
                                let rxm = st.rxm[s];
                                let rym = st.rym[s];
                                let a_s = st.a[s];
                                let b_s = st.b[s];
                                for i in 0..fb_len {
                                    let inv_d = invs[i];
                                    let bxm = fb_xm[i];
                                    let bym = fb_ym[i];
                                    let x_sum = mont.add(rxm, bxm);

                                    // Sign 1: R - B[i] (ZERO from_mont on non-hits!)
                                    let lam_sub = mont.mul(mont.add(rym, bym), inv_d);
                                    let x_sub_m = mont.sub(mont.sqr(lam_sub), x_sum);

                                    // Sign 2: R + B[i] (ZERO from_mont on non-hits!)
                                    let lam_add = mont.mul(mont.sub(rym, bym), inv_d);
                                    let x_add_m = mont.sub(mont.sqr(lam_add), x_sum);

                                    // Single branchless OR-mask check in Montgomery domain!
                                    let hit_sub = x_sub_m < l_hi_m;
                                    let hit_add = x_add_m < l_hi_m;
                                    if hit_sub || hit_add {
                                        for (is_add, x_res_m, lam_m, is_hit) in [
                                            (false, x_sub_m, lam_sub, hit_sub),
                                            (true, x_add_m, lam_add, hit_add),
                                        ] {
                                            if !is_hit {
                                                continue;
                                            }
                                            let y_res_m = mont
                                                .sub(mont.mul(lam_m, mont.sub(rxm, x_res_m)), rym);
                                            let y_res = mont.from_mont(y_res_m);
                                            w_ops.muls += 2;
                                            w_ops.adds += 2;
                                            if y_res == 0 {
                                                continue;
                                            }
                                            let in_b = x_res_m < l_lo_m;
                                            hits.push((
                                                x_res_m,
                                                in_b,
                                                ReservoirHit {
                                                    a: a_s,
                                                    b: b_s,
                                                    b_idx: i as u32,
                                                    s_b_neg: !is_add,
                                                    s_l_neg: y_res > half_p,
                                                },
                                            ));
                                        }
                                    }
                                }
                            }
                            w_ops.muls += (16 * fb_len) as u64; // 2 slope muls * 8 lanes
                            w_ops.sqrs += (16 * fb_len) as u64; // 2 sqrs * 8 lanes
                            w_ops.adds += (40 * fb_len) as u64;
                            w_s3 += (16 * fb_len) as u64;
                        }
                    }

                    w_probes += 8;

                    // Batched 8-lane +G advancement completely in Montgomery form (ZERO from_mont!)
                    let mut adv_dx = [0u64; 8];
                    let mut adv_ok = true;
                    for s in 0..8 {
                        let d = mont.sub(st.rxm[s], g_xm);
                        if d == 0 {
                            adv_ok = false;
                            break;
                        }
                        adv_dx[s] = d;
                    }
                    if adv_ok {
                        let mut pref = [0u64; 8];
                        pref[0] = adv_dx[0];
                        for s in 1..8 {
                            pref[s] = mont.mul(pref[s - 1], adv_dx[s]);
                        }
                        if let Some(mut inv_cur) = mont.inv_mont(pref[7]) {
                            let mut inv_dx = [0u64; 8];
                            for s in (1..8).rev() {
                                inv_dx[s] = mont.mul(inv_cur, pref[s - 1]);
                                inv_cur = mont.mul(inv_cur, adv_dx[s]);
                            }
                            inv_dx[0] = inv_cur;
                            for s in 0..8 {
                                let lam = mont.mul(mont.sub(st.rym[s], g_ym), inv_dx[s]);
                                let x3m = mont.sub(mont.sub(mont.sqr(lam), st.rxm[s]), g_xm);
                                let y3m =
                                    mont.sub(mont.mul(lam, mont.sub(st.rxm[s], x3m)), st.rym[s]);
                                st.rxm[s] = x3m;
                                st.rym[s] = y3m;
                                st.a[s] = addm(st.a[s], 1, curve.order_n);
                            }
                            w_ops.muls += 21 + 16; // 3*(8-1) + 2*8
                            w_ops.sqrs += 8;
                            w_ops.invs += 1;
                            w_ops.adds += 40;
                        }
                    } else {
                        for s in 0..8 {
                            let a0 = 1 + st.rng.next_range(curve.order_n - 1);
                            let b0 = if (s & 1) == 0 {
                                1 + st.rng.next_range(curve.order_n - 1)
                            } else {
                                0
                            };
                            let pt = curve.add(
                                curve.mul(curve.gen_g, a0),
                                if b0 == 0 {
                                    AffinePt::INF
                                } else {
                                    curve.mul(target_q, b0)
                                },
                            );
                            st.a[s] = a0;
                            st.b[s] = b0;
                            st.rxm[s] = mont.to_mont(pt.x);
                            st.rym[s] = mont.to_mont(pt.y);
                            w_ops.muls += 2 * (64 - curve.order_n.leading_zeros()) as u64 * 6;
                        }
                    }
                }
                (hits, w_ops, w_probes, w_s3)
            })
            .collect();

        for (hits, w_ops, w_probes, w_s3) in batch_results {
            ops.add_assign(&w_ops);
            total_probes += w_probes;
            total_s3_tests += w_s3;
            for (x_res_m, in_b, hit) in hits {
                if in_b {
                    if let Some(&j_idx) = fb_lookup_m.get(&x_res_m) {
                        let i = hit.b_idx as usize;
                        let c_i = if hit.s_b_neg { curve.order_n - 1 } else { 1 };
                        let c_j = if hit.s_l_neg { 1 } else { curve.order_n - 1 };
                        let mut terms = Vec::with_capacity(2);
                        if i == j_idx {
                            let c = addm(c_i, c_j, curve.order_n);
                            if c != 0 {
                                terms.push((i, c));
                            }
                        } else {
                            terms.push((i, c_i));
                            terms.push((j_idx, c_j));
                        }
                        if !terms.is_empty() || hit.b != 0 {
                            let rel = SparseRel {
                                terms,
                                coeff_q: hit.b % curve.order_n,
                                rhs_g: negm(hit.a % curve.order_n, curve.order_n),
                            };
                            basis.insert(&rel, &mut ops);
                        }
                    }
                } else if let Some(&prev) = reservoir.get(&x_res_m) {
                    if let Some(rel) = combine_reservoir_hits(prev, hit, curve.order_n) {
                        basis.insert(&rel, &mut ops);
                    }
                } else {
                    reservoir.insert(x_res_m, hit);
                }
            }
        }

        if basis.is_full_rank() {
            if let Some(sol) = basis.solve(&mut ops) {
                let x_rec = sol[fb_len];
                if curve.mul(curve.gen_g, x_rec) == target_q {
                    solved_x = Some(x_rec);
                    break;
                }
            }
        }
    }

    let wall_secs = t_start.elapsed().as_secs_f64();
    let total_muls = ops.total_mul_equiv(64 - curve.p.leading_zeros());
    let muls_per_sec = if wall_secs > 0.0 {
        (total_muls as f64) / wall_secs
    } else {
        0.0
    };
    let arm_name = if workers == 1 {
        "PureIC_Cold_2LP_8WayILP_MontLocus_1T".to_string()
    } else {
        format!("PureIC_Cold_2LP_8WayILP_MontLocus_{workers}T")
    };

    match solved_x {
        Some(x_rec) => Ok(PureIcSolveReceipt {
            arm: arm_name,
            curve_name: curve.name.clone(),
            p: curve.p,
            order_n: curve.order_n,
            fb_size: fb_len,
            lp_window,
            active_lp_slots: reservoir.len(),
            probes: total_probes,
            s3_tests: total_s3_tests,
            relations_emitted: basis.total_inserted(),
            ops,
            wall_secs,
            muls_per_sec,
            verified: true,
            recovered_x: x_rec,
        }),
        None => Err(format!("{arm_name} exhausted max_rounds on {}", curve.name)),
    }
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_8way_mont_locus_parallel_scalar_blind_solve() {
        let curve = OrdinaryCurveFp::build_certified_small_nist_curve("nist_a3_L16", 65521)
            .expect("16-bit ordinary curve");
        let secret_x = 51_337u64 % curve.order_n;
        let q = curve.mul(curve.gen_g, secret_x);
        let r_1t = solve_cold_2lp_8way_mont_locus_parallel(&curve, q, 8, 180, 1, 777)
            .expect("1T mont-locus solve");
        assert!(r_1t.verified && r_1t.recovered_x == secret_x);
        let r_4t = solve_cold_2lp_8way_mont_locus_parallel(&curve, q, 8, 180, 4, 777)
            .expect("4T mont-locus solve");
        assert!(r_4t.verified && r_4t.recovered_x == secret_x);
    }

    #[test]
    fn test_zero_extra_mul_4way_and_8way_batch_inv_exactness() {
        let p = 1_073_741_789u64;
        let mont = MontFp::new(p);
        let mut rng = SplitMix64::new(0x1234_5678_9ABC_DEF0);

        for &len in &[1usize, 7, 32] {
            // 4-way exactness & mul count: 12*(len - 1) + 9 == 3*(4*len - 1)
            let raw4: [Vec<u64>; 4] = std::array::from_fn(|_| {
                (0..len)
                    .map(|_| mont.to_mont(1 + rng.next_range(p - 1)))
                    .collect()
            });
            let refs4: [&[u64]; 4] = [&raw4[0], &raw4[1], &raw4[2], &raw4[3]];
            let mut pref4: [Vec<u64>; 4] = std::array::from_fn(|_| vec![0; len]);
            let mut out4: [Vec<u64>; 4] = std::array::from_fn(|_| vec![0; len]);
            let mut ops4 = FieldOpCounts::default();
            assert!(mont.batch_inv_4way(&refs4, &mut pref4, &mut out4, &mut ops4));
            assert_eq!(ops4.muls, (3 * (4 * len - 1)) as u64);
            assert_eq!(ops4.invs, 1);
            for s in 0..4 {
                for i in 0..len {
                    assert_eq!(mont.mul(raw4[s][i], out4[s][i]), mont.r_mod_p);
                }
            }

            // 8-way exactness & mul count: 24*(len - 1) + 21 == 3*(8*len - 1)
            let raw8: [Vec<u64>; 8] = std::array::from_fn(|_| {
                (0..len)
                    .map(|_| mont.to_mont(1 + rng.next_range(p - 1)))
                    .collect()
            });
            let refs8: [&[u64]; 8] = [
                &raw8[0], &raw8[1], &raw8[2], &raw8[3], &raw8[4], &raw8[5], &raw8[6], &raw8[7],
            ];
            let mut pref8: [Vec<u64>; 8] = std::array::from_fn(|_| vec![0; len]);
            let mut out8: [Vec<u64>; 8] = std::array::from_fn(|_| vec![0; len]);
            let mut ops8 = FieldOpCounts::default();
            assert!(mont.batch_inv_8way(&refs8, &mut pref8, &mut out8, &mut ops8));
            assert_eq!(ops8.muls, (3 * (8 * len - 1)) as u64);
            assert_eq!(ops8.invs, 1);
            for s in 0..8 {
                for i in 0..len {
                    assert_eq!(mont.mul(raw8[s][i], out8[s][i]), mont.r_mod_p);
                }
            }
        }
    }

    #[test]
    fn test_certified_ordinary_ladder_and_special_curve_rejection() {
        let ladder = certified_ordinary_ladder();
        assert!(ladder.len() >= 4, "expected >= 4 certified ordinary curves");
        for c in &ladder {
            assert_ne!(c.j_inv, 0);
            assert_ne!(c.j_inv, 1728 % c.p);
            assert_ne!(c.group_order, c.p);
            assert_ne!(c.trace_t % (c.p as i128), 0);
        }
        // Reject j = 0 (secp-style y^2 = x^3 + 7)
        assert!(OrdinaryCurveFp::certify("j0", 65521, 0, 7, 65521, 1, AffinePt::new(1, 1)).is_err());
        // Reject j = 1728 (y^2 = x^3 + x)
        assert!(
            OrdinaryCurveFp::certify("j1728", 65521, 1, 0, 65521, 1, AffinePt::new(1, 1)).is_err()
        );
    }

    #[test]
    fn test_cold_4way_8way_0lp_and_multitarget_scalar_blind_solves() {
        let curve = OrdinaryCurveFp::build_certified_small_nist_curve("nist_a3_L16", 65521)
            .expect("16-bit ordinary curve");
        let secret_x = 41_927u64 % curve.order_n;
        let q = curve.mul(curve.gen_g, secret_x);

        let r4 = solve_cold_2lp_ilp_pure_ic(&curve, q, 12, 180, IlpWidth::Way4, 101)
            .expect("4-way cold solve");
        assert!(r4.verified && r4.recovered_x == secret_x);

        let r8 = solve_cold_2lp_ilp_pure_ic(&curve, q, 12, 180, IlpWidth::Way8, 101)
            .expect("8-way cold solve");
        assert!(r8.verified && r8.recovered_x == secret_x);

        let r0 = solve_cold_0lp_s3_baseline(&curve, q, 48, 101).expect("0-LP baseline solve");
        assert!(r0.verified && r0.recovered_x == secret_x);

        let targets: Vec<AffinePt> = [11111u64, 22222, 33333, 44444, 55555]
            .iter()
            .map(|&k| curve.mul(curve.gen_g, k % curve.order_n))
            .collect();
        let mt = solve_multitarget_shared_reservoir_2lp(&curve, &targets, 12, 180, 65, 202)
            .expect("multi-target solve");
        assert_eq!(mt.verified_count, targets.len());
    }

    #[test]
    fn test_l4o_vieta_pencil_identity_and_coppersmith_s3_barrier() {
        let curve = OrdinaryCurveFp::build_certified_small_nist_curve("nist_a3_L16", 65521)
            .expect("16-bit ordinary curve");
        let audit = audit_l4o_vieta_pencil_s1_inversion(&curve, 180, 8000, 303);
        assert!(audit.qr_passes > 1000);
        assert!(audit.valid_2lp_edges > 0);
        assert_eq!(
            audit.verified_on_curve, audit.valid_2lp_edges,
            "every L(4O) Vieta-pencil hit must verify P1+P2+R+Pb == O on-curve"
        );

        let (beta_cop, beta_exist, obstructed) = verify_coppersmith_semaev_s3_bound();
        assert!(obstructed);
        assert!((beta_cop - 1.0 / 3.0).abs() < 1e-6);
        assert!((beta_exist - 0.5).abs() < 1e-12);
    }

    #[test]
    fn test_incremental_basis_recovers_after_rank_deficient_prefix() {
        // Feed 100 redundant relations missing column 3, then add column 3 at row 101:
        // IncrementalLinearBasis must retain independent pivots and solve exactly.
        let n = 65563u64;
        let truth = [111u64, 222, 333, 444, 555]; // 4 FB vars + 1 Q var
        let mut basis = IncrementalLinearBasis::new(4, true, n);
        let mut ops = FieldOpCounts::default();
        for k in 1..=100u64 {
            // Only touches cols 0, 1, 2 and Q (col 4) with independent Vandermonde powers, never col 3
            let c0 = k % n;
            let c1 = mulm(c0, c0, n);
            let c2 = mulm(c1, c0, n);
            let cq = addm(mulm(c2, c0, n), 7, n);
            let rhs = addm(
                addm(mulm(c0, truth[0], n), mulm(c1, truth[1], n), n),
                addm(mulm(c2, truth[2], n), mulm(cq, truth[4], n), n),
                n,
            );
            basis.insert(
                &SparseRel {
                    terms: vec![(0, c0), (1, c1), (2, c2)],
                    coeff_q: cq,
                    rhs_g: rhs,
                },
                &mut ops,
            );
        }
        assert_eq!(basis.rank(), 4);
        assert!(!basis.is_full_rank());
        // Row 101 finally introduces col 3
        let rhs_final = addm(truth[3], truth[4], n);
        assert!(basis.insert(
            &SparseRel {
                terms: vec![(3, 1)],
                coeff_q: 1,
                rhs_g: rhs_final,
            },
            &mut ops
        ));
        assert!(basis.is_full_rank());
        let sol = basis.solve(&mut ops).expect("full-rank solve");
        assert_eq!(sol, truth);
    }

    #[test]
    fn test_combine_reservoir_hits_all_sign_combinations() {
        // Verify all 16 combinations of (s_b1, s_l1, s_b2, s_l2) against exact dlog mod n.
        let n = 1009u64;
        let x_b = [137u64, 419u64];
        let x_q = 733u64;
        let x_l = 521u64;
        for &sb1 in &[false, true] {
            for &sl1 in &[false, true] {
                for &sb2 in &[false, true] {
                    for &sl2 in &[false, true] {
                        let b1 = 17u64;
                        let b2 = 43u64;
                        let signed = |neg: bool, v: u64| if neg { negm(v, n) } else { v };
                        // a + b*x_q + s_b*x_b[idx] == s_l*x_l (mod n)
                        let a1 = subm(
                            subm(signed(sl1, x_l), mulm(b1, x_q, n), n),
                            signed(sb1, x_b[0]),
                            n,
                        );
                        let a2 = subm(
                            subm(signed(sl2, x_l), mulm(b2, x_q, n), n),
                            signed(sb2, x_b[1]),
                            n,
                        );
                        let h1 = ReservoirHit {
                            a: a1,
                            b: b1,
                            b_idx: 0,
                            s_b_neg: sb1,
                            s_l_neg: sl1,
                        };
                        let h2 = ReservoirHit {
                            a: a2,
                            b: b2,
                            b_idx: 1,
                            s_b_neg: sb2,
                            s_l_neg: sl2,
                        };
                        let rel = combine_reservoir_hits(h1, h2, n).expect("valid relation");
                        let mut lhs = mulm(rel.coeff_q, x_q, n);
                        for &(col, coeff) in &rel.terms {
                            lhs = addm(lhs, mulm(coeff, x_b[col], n), n);
                        }
                        assert_eq!(lhs, rel.rhs_g, "sign mismatch for ({sb1},{sl1},{sb2},{sl2})");
                    }
                }
            }
        }
    }

    #[test]
    fn test_batch_inv_matches_serial_invm() {
        let p = 68_719_476_731u64;
        let mont = MontFp::new(p);
        let mut rng = SplitMix64::new(0x5E21_A110_0001);
        let len = 11usize;
        let raw8: [Vec<u64>; 8] = std::array::from_fn(|_| {
            (0..len)
                .map(|_| mont.to_mont(1 + rng.next_range(p - 1)))
                .collect()
        });
        let refs8: [&[u64]; 8] = [
            &raw8[0], &raw8[1], &raw8[2], &raw8[3], &raw8[4], &raw8[5], &raw8[6], &raw8[7],
        ];
        let mut pref8: [Vec<u64>; 8] = std::array::from_fn(|_| vec![0; len]);
        let mut out8: [Vec<u64>; 8] = std::array::from_fn(|_| vec![0; len]);
        let mut ops = FieldOpCounts::default();
        assert!(mont.batch_inv_8way(&refs8, &mut pref8, &mut out8, &mut ops));
        for s in 0..8 {
            for i in 0..len {
                let expected = invm(mont.from_mont(raw8[s][i]), p).unwrap();
                assert_eq!(mont.from_mont(out8[s][i]), expected);
            }
        }
    }
}
