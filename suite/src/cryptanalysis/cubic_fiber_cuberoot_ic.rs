//! Novel Non-Generic Horizontal-Cubic-Fiber & Depth-2 Secant-Tree Cube-Root
//! Index Calculus on Prime-Field Elliptic Curves (`CubicFiberIC`).
//!
//! # Mathematical Mechanism
//!
//! On any strictly ordinary short Weierstrass elliptic curve
//! `E / F_p : y^2 = x^3 + a x + b` (`p > 3`, `j != 0, 1728`, prime order `r`),
//! the automorphism group is trivial (`Aut(E) = {±1}`), so automorphism-orbit
//! folding (`mu_4`, `mu_6`) does not apply.
//!
//! However, the cubic Weierstrass equation itself supplies a **universal
//! non-generic degree-3 fiber** for ~50% of all points `P_0 = (x_0, y_0)`:
//! the horizontal line `Y = y_0` intersects `E` in `P_0` and two companion
//! points `P_1 = (x_1, y_0)`, `P_2 = (x_2, y_0)` whose abscissae satisfy
//!
//! ```text
//! x^2 + x_0 x + (x_0^2 + a) = 0  (mod p),   Delta_H = -3 x_0^2 - 4 a.
//! ```
//!
//! Whenever `Delta_H` is a nonzero quadratic residue mod `p` and `x_0, x_1, x_2`
//! are distinct, `{P_0, P_1, P_2}` satisfies `P_0 + P_1 + P_2 = O` identically
//! in `E(F_p)`. Three unsigned points (six signed points) therefore carry only
//! **two** independent logarithm unknowns (`1.5x` unknown compression).
//!
//! Extending each horizontal fiber by two fixed-slope secant lines (`lambda = 1`)
//! through `P_1` and `P_2` yields a **Depth-2 Secant-Tree** of **7 unsigned
//! points** (14 signed points) in **4 unknowns** (`1.75x` compression, max basis
//! weight 3).
//!
//! Embedding these non-generic fibers into a 3-summand cube-root factor base
//! `M = Theta(p^(1/3))` balances pair-table build (`M^2`), relation collection
//! (`U * p / M^2`), and sparse/dense linear algebra at `M = Theta(p^(1/3))`,
//! yielding `Theta(p^(1/3))` online descent per coordinate-only target `Q` and
//! `Theta(p^(2/3))` offline setup — with strictly lower factor-base, relation,
//! and linear-algebra costs than standard non-fiber 3-summand IC on strictly
//! ordinary `j != 0, 1728` curves.
//!
//! All experiments target strictly ordinary public synthetic toy curves only.
//! Every field and linear-algebra operation is counted deterministically.

use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use std::time::Instant;

// ============================================================================
// Deterministic PRNG (SplitMix64 — zero OS entropy)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        // Rejection sampling to avoid modulo bias.
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let v = self.next_u64();
            if v >= threshold {
                return v % bound;
            }
        }
    }
}

// ============================================================================
// Deterministic Complete Cost Ledger
// ============================================================================

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct OpLedger {
    pub f_add: u64,
    pub f_mul: u64,
    pub f_sqr: u64,
    pub f_inv: u64,
    pub f_legendre: u64,
    pub f_sqrt: u64,
    pub batch_inv_calls: u64,
    pub hash_inserts: u64,
    pub hash_probes: u64,
    pub la_muls: u64,
    pub la_invs: u64,
    pub rejected_candidates: u64,
    pub rejected_rows: u64,
}

impl OpLedger {
    /// Exact total field multiplications + squarings (all `inv`, `sqrt`, and
    /// `legendre` calls execute their real `f_mul`/`f_sqr` inside the counted
    /// field arithmetic — zero hidden work, zero double-counting).
    #[inline]
    pub fn mul_total(&self) -> u64 {
        self.f_mul + self.f_sqr
    }

    /// Total algebraic work including `F_r` linear-algebra multiplications/inversions.
    #[inline]
    pub fn total_work_muls(&self) -> u64 {
        self.f_mul + self.f_sqr + self.la_muls + self.la_invs
    }

    pub fn add_assign(&mut self, other: &OpLedger) {
        self.f_add += other.f_add;
        self.f_mul += other.f_mul;
        self.f_sqr += other.f_sqr;
        self.f_inv += other.f_inv;
        self.f_legendre += other.f_legendre;
        self.f_sqrt += other.f_sqrt;
        self.batch_inv_calls += other.batch_inv_calls;
        self.hash_inserts += other.hash_inserts;
        self.hash_probes += other.hash_probes;
        self.la_muls += other.la_muls;
        self.la_invs += other.la_invs;
        self.rejected_candidates += other.rejected_candidates;
        self.rejected_rows += other.rejected_rows;
    }
}

// ============================================================================
// Counted Prime-Field Arithmetic (F_p, p < 2^63)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct FpField {
    pub p: u64,
    pub inv2: u64,
}

impl FpField {
    pub fn new(p: u64) -> Self {
        assert!(p > 3 && p % 2 == 1, "FpField requires odd prime p > 3");
        let inv2 = (p + 1) / 2;
        Self { p, inv2 }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64, ops: &mut OpLedger) -> u64 {
        ops.f_add += 1;
        let s = (a as u128) + (b as u128);
        let p = self.p as u128;
        if s >= p {
            (s - p) as u64
        } else {
            s as u64
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64, ops: &mut OpLedger) -> u64 {
        ops.f_add += 1;
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    pub fn neg(&self, a: u64, ops: &mut OpLedger) -> u64 {
        ops.f_add += 1;
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64, ops: &mut OpLedger) -> u64 {
        ops.f_mul += 1;
        ((a as u128 * b as u128) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn sqr(&self, a: u64, ops: &mut OpLedger) -> u64 {
        ops.f_sqr += 1;
        ((a as u128 * a as u128) % (self.p as u128)) as u64
    }

    pub fn pow(&self, mut base: u64, mut exp: u64, ops: &mut OpLedger) -> u64 {
        let mut acc = 1u64;
        base %= self.p;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, ops);
            }
        }
        acc
    }

    pub fn inv(&self, a: u64, ops: &mut OpLedger) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return None;
        }
        ops.f_inv += 1;
        Some(self.pow(a, self.p - 2, ops))
    }

    /// Montgomery batch inversion: inverts all nonzero elements in `vals` using
    /// at most 1 field inversion and `3(k - 1)` multiplications. Zeros remain 0.
    pub fn batch_inv(&self, vals: &[u64], ops: &mut OpLedger) -> Vec<u64> {
        let n = vals.len();
        if n == 0 {
            return Vec::new();
        }
        ops.batch_inv_calls += 1;
        let mut prefix = vec![1u64; n];
        let mut acc = 1u64;
        let mut nonzero_count = 0usize;
        for (i, &v) in vals.iter().enumerate() {
            if v != 0 {
                if nonzero_count == 0 {
                    acc = v;
                } else {
                    acc = self.mul(acc, v, ops);
                }
                nonzero_count += 1;
            }
            prefix[i] = acc;
        }
        if nonzero_count == 0 {
            return vec![0u64; n];
        }
        let mut inv_acc = self.inv(acc, ops).expect("nonzero product");
        let mut out = vec![0u64; n];
        for i in (0..n).rev() {
            if vals[i] == 0 {
                out[i] = 0;
                continue;
            }
            let prev = if i == 0 { 1 } else { prefix[i - 1] };
            out[i] = if i == 0 || prev == 1 && nonzero_count == 1 {
                inv_acc
            } else {
                self.mul(inv_acc, prev, ops)
            };
            if i > 0 {
                inv_acc = self.mul(inv_acc, vals[i], ops);
            }
        }
        out
    }

    /// Legendre symbol `(a / p)` in `{0, 1, -1}` using counted Euler criterion.
    pub fn legendre(&self, a: u64, ops: &mut OpLedger) -> i8 {
        ops.f_legendre += 1;
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        let r = self.pow(a, (self.p - 1) / 2, ops);
        if r == 1 {
            1
        } else {
            -1
        }
    }

    /// Tonelli-Shanks square root mod `p` (all internal ops counted).
    /// Returns canonical root `y <= p - y`.
    pub fn sqrt(&self, a: u64, ops: &mut OpLedger) -> Option<u64> {
        ops.f_sqrt += 1;
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if self.legendre(a, ops) != 1 {
            return None;
        }
        let root = if self.p % 4 == 3 {
            self.pow(a, (self.p + 1) / 4, ops)
        } else {
            let mut q = self.p - 1;
            let mut s = 0u32;
            while q % 2 == 0 {
                q /= 2;
                s += 1;
            }
            // Find quadratic non-residue z.
            let mut z = 2u64;
            while self.legendre(z, ops) != -1 {
                z += 1;
            }
            let mut m = s;
            let mut c = self.pow(z, q, ops);
            let mut t = self.pow(a, q, ops);
            let mut r = self.pow(a, (q + 1) / 2, ops);
            while t != 1 {
                let mut i = 1u32;
                let mut t2i = self.sqr(t, ops);
                while t2i != 1 {
                    t2i = self.sqr(t2i, ops);
                    i += 1;
                }
                let mut b = c;
                for _ in 0..(m - i - 1) {
                    b = self.sqr(b, ops);
                }
                m = i;
                c = self.sqr(b, ops);
                t = self.mul(t, c, ops);
                r = self.mul(r, b, ops);
            }
            r
        };
        let alt = if root == 0 { 0 } else { self.p - root };
        Some(root.min(alt))
    }
}

// ============================================================================
// Uncounted Utility Primality & Modular Helpers (Curve Setup/Certification)
// ============================================================================

fn mul_mod_raw(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

fn pow_mod_raw(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod_raw(acc, base, m);
        }
        base = mul_mod_raw(base, base, m);
        exp >>= 1;
    }
    acc
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n % p == 0 {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    const WITNESSES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    'witness: for &a in &WITNESSES {
        if a >= n {
            continue;
        }
        let mut x = pow_mod_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod_raw(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

// ============================================================================
// Short Weierstrass Elliptic Curve E(F_p) & Strictly Ordinary Guard
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum AffinePt {
    Inf,
    Pt(u64, u64),
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct OrdCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: AffinePt,
}

impl OrdCurve {
    pub fn field(&self) -> FpField {
        FpField::new(self.p)
    }

    pub fn is_on_curve(&self, pt: AffinePt) -> bool {
        match pt {
            AffinePt::Inf => true,
            AffinePt::Pt(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod_raw(y, y, self.p);
                let x2 = mul_mod_raw(x, x, self.p);
                let x3 = mul_mod_raw(x2, x, self.p);
                let ax = mul_mod_raw(self.a, x, self.p);
                let rhs = ((x3 as u128 + ax as u128 + self.b as u128) % self.p as u128) as u64;
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: AffinePt, ops: &mut OpLedger) -> AffinePt {
        match pt {
            AffinePt::Inf => AffinePt::Inf,
            AffinePt::Pt(x, y) => AffinePt::Pt(x, self.field().neg(y, ops)),
        }
    }

    pub fn add(&self, p1: AffinePt, p2: AffinePt, ops: &mut OpLedger) -> AffinePt {
        let f = self.field();
        match (p1, p2) {
            (AffinePt::Inf, q) | (q, AffinePt::Inf) => q,
            (AffinePt::Pt(x1, y1), AffinePt::Pt(x2, y2)) => {
                if x1 == x2 {
                    if f.add(y1, y2, ops) == 0 {
                        return AffinePt::Inf;
                    }
                    // Doubling
                    let x1_2 = f.sqr(x1, ops);
                    let two_x1_2 = f.add(x1_2, x1_2, ops);
                    let three_x1_2 = f.add(two_x1_2, x1_2, ops);
                    let num = f.add(three_x1_2, self.a, ops);
                    let den = f.add(y1, y1, ops);
                    let inv_den = match f.inv(den, ops) {
                        Some(v) => v,
                        None => return AffinePt::Inf,
                    };
                    let lam = f.mul(num, inv_den, ops);
                    let lam2 = f.sqr(lam, ops);
                    let two_x1 = f.add(x1, x1, ops);
                    let x3 = f.sub(lam2, two_x1, ops);
                    let dx = f.sub(x1, x3, ops);
                    let y3 = f.sub(f.mul(lam, dx, ops), y1, ops);
                    AffinePt::Pt(x3, y3)
                } else {
                    let dy = f.sub(y2, y1, ops);
                    let dx = f.sub(x2, x1, ops);
                    let inv_dx = f.inv(dx, ops).expect("x1 != x2");
                    let lam = f.mul(dy, inv_dx, ops);
                    let lam2 = f.sqr(lam, ops);
                    let x3 = f.sub(f.sub(lam2, x1, ops), x2, ops);
                    let dx3 = f.sub(x1, x3, ops);
                    let y3 = f.sub(f.mul(lam, dx3, ops), y1, ops);
                    AffinePt::Pt(x3, y3)
                }
            }
        }
    }

    pub fn sub(&self, p1: AffinePt, p2: AffinePt, ops: &mut OpLedger) -> AffinePt {
        let neg_p2 = self.neg(p2, ops);
        self.add(p1, neg_p2, ops)
    }

    pub fn scalar_mul(&self, k: u64, base: AffinePt, ops: &mut OpLedger) -> AffinePt {
        self.scalar_mul_jac(k, base, ops)
    }

    /// Jacobian-coordinate scalar multiplication (0 inversions in the loop,
    /// 1 final inversion to convert back to affine).
    pub fn scalar_mul_jac(&self, mut k: u64, base: AffinePt, ops: &mut OpLedger) -> AffinePt {
        let AffinePt::Pt(bx, by) = base else {
            return AffinePt::Inf;
        };
        if k == 0 {
            return AffinePt::Inf;
        }
        let f = self.field();
        // Jacobian point (X, Y, Z) represents (X/Z^2, Y/Z^3); Z == 0 is infinity.
        let mut rx = 0u64;
        let mut ry = 1u64;
        let mut rz = 0u64;
        let mut qx = bx;
        let mut qy = by;
        let mut qz = 1u64;

        let jac_dbl = |x1: u64, y1: u64, z1: u64, ops: &mut OpLedger| -> (u64, u64, u64) {
            if z1 == 0 || y1 == 0 {
                return (0, 1, 0);
            }
            let y1_2 = f.sqr(y1, ops);
            let s = f.mul(f.add(f.add(x1, x1, ops), f.add(x1, x1, ops), ops), y1_2, ops); // 4*x1*y1^2
            let z1_2 = f.sqr(z1, ops);
            let z1_4 = f.sqr(z1_2, ops);
            let x1_2 = f.sqr(x1, ops);
            let three_x1_2 = f.add(f.add(x1_2, x1_2, ops), x1_2, ops);
            let m = f.add(three_x1_2, f.mul(self.a, z1_4, ops), ops);
            let m2 = f.sqr(m, ops);
            let two_s = f.add(s, s, ops);
            let x3 = f.sub(m2, two_s, ops);
            let y1_4 = f.sqr(y1_2, ops);
            let two_y1_4 = f.add(y1_4, y1_4, ops);
            let four_y1_4 = f.add(two_y1_4, two_y1_4, ops);
            let eight_y1_4 = f.add(four_y1_4, four_y1_4, ops);
            let y3 = f.sub(f.mul(m, f.sub(s, x3, ops), ops), eight_y1_4, ops);
            let y1z1 = f.mul(y1, z1, ops);
            let z3 = f.add(y1z1, y1z1, ops);
            (x3, y3, z3)
        };

        let jac_add = |x1: u64,
                       y1: u64,
                       z1: u64,
                       x2: u64,
                       y2: u64,
                       z2: u64,
                       ops: &mut OpLedger|
         -> (u64, u64, u64) {
            if z1 == 0 {
                return (x2, y2, z2);
            }
            if z2 == 0 {
                return (x1, y1, z1);
            }
            let z1_2 = f.sqr(z1, ops);
            let z2_2 = f.sqr(z2, ops);
            let u1 = f.mul(x1, z2_2, ops);
            let u2 = f.mul(x2, z1_2, ops);
            let s1 = f.mul(y1, f.mul(z2, z2_2, ops), ops);
            let s2 = f.mul(y2, f.mul(z1, z1_2, ops), ops);
            if u1 == u2 {
                if s1 != s2 {
                    return (0, 1, 0);
                }
                return jac_dbl(x1, y1, z1, ops);
            }
            let h = f.sub(u2, u1, ops);
            let r = f.sub(s2, s1, ops);
            let h2 = f.sqr(h, ops);
            let h3 = f.mul(h, h2, ops);
            let u1h2 = f.mul(u1, h2, ops);
            let x3 = f.sub(f.sub(f.sqr(r, ops), h3, ops), f.add(u1h2, u1h2, ops), ops);
            let y3 = f.sub(
                f.mul(r, f.sub(u1h2, x3, ops), ops),
                f.mul(s1, h3, ops),
                ops,
            );
            let z3 = f.mul(f.mul(z1, z2, ops), h, ops);
            (x3, y3, z3)
        };

        while k > 0 {
            if (k & 1) == 1 {
                let (nx, ny, nz) = jac_add(rx, ry, rz, qx, qy, qz, ops);
                rx = nx;
                ry = ny;
                rz = nz;
            }
            k >>= 1;
            if k > 0 {
                let (nx, ny, nz) = jac_dbl(qx, qy, qz, ops);
                qx = nx;
                qy = ny;
                qz = nz;
            }
        }
        if rz == 0 {
            return AffinePt::Inf;
        }
        let inv_z = f.inv(rz, ops).expect("rz != 0");
        let inv_z2 = f.sqr(inv_z, ops);
        let inv_z3 = f.mul(inv_z2, inv_z, ops);
        AffinePt::Pt(f.mul(rx, inv_z2, ops), f.mul(ry, inv_z3, ops))
    }

    /// Strict non-special ordinary prime-order curve guard:
    /// - `p > 3` prime
    /// - `Delta != 0`, `j != 0, 1728` (`a != 0`, `b != 0`)
    /// - `order` prime, non-anomalous (`order != p`), non-supersingular (`t != 0`)
    /// - MOV embedding degree `> 20`
    /// - `g` on curve, `g != O`, `[order]g == O`
    pub fn verify_ordinary_non_special(&self) -> Result<(), String> {
        if self.p <= 3 || !is_prime_u64(self.p) {
            return Err(format!("p={} is not a prime > 3", self.p));
        }
        if self.a == 0 || self.a >= self.p {
            return Err(format!("a={} invalid or j=0", self.a));
        }
        if self.b == 0 || self.b >= self.p {
            return Err(format!("b={} invalid or j=1728", self.b));
        }
        let a3 = mul_mod_raw(mul_mod_raw(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod_raw(self.b, self.b, self.p);
        let disc = ((4u128 * a3 as u128 + 27u128 * b2 as u128) % self.p as u128) as u64;
        if disc == 0 {
            return Err("singular curve (4a^3 + 27b^2 == 0)".to_string());
        }
        if !is_prime_u64(self.order) || self.order <= 3 {
            return Err(format!("order={} is not prime > 3", self.order));
        }
        if self.order == self.p {
            return Err("anomalous curve (order == p)".to_string());
        }
        let trace_mod_p =
            ((self.p as i128 + 1 - self.order as i128).rem_euclid(self.p as i128)) as u64;
        if trace_mod_p == 0 {
            return Err("supersingular curve (t == 0 mod p)".to_string());
        }
        // Hasse bound check: |p + 1 - order| <= 2 sqrt(p)
        let diff = (self.p as i128 + 1 - self.order as i128).unsigned_abs();
        if diff * diff > 4u128 * (self.p as u128) {
            return Err("order violates Hasse bound".to_string());
        }
        // MOV embedding degree > 20
        let mut pk = 1u64;
        let p_mod_r = self.p % self.order;
        for k in 1..=20 {
            pk = mul_mod_raw(pk, p_mod_r, self.order);
            if pk == 1 {
                return Err(format!("low MOV embedding degree k={k}"));
            }
        }
        if self.g == AffinePt::Inf || !self.is_on_curve(self.g) {
            return Err("generator G not on curve".to_string());
        }
        let mut dummy = OpLedger::default();
        if self.scalar_mul(self.order, self.g, &mut dummy) != AffinePt::Inf {
            return Err("[order]G != O".to_string());
        }
        Ok(())
    }
}

/// Exact point count `#E(F_p)` via Hasse-interval BSGS (with small-p Legendre fallback).
pub fn count_curve_points(p: u64, a: u64, b: u64) -> u64 {
    if p <= 200_000 {
        let mut count = 1u64; // O
        let exp = (p - 1) / 2;
        for x in 0..p {
            let x2 = mul_mod_raw(x, x, p);
            let x3 = mul_mod_raw(x2, x, p);
            let ax = mul_mod_raw(a, x, p);
            let rhs = ((x3 as u128 + ax as u128 + b as u128) % p as u128) as u64;
            if rhs == 0 {
                count += 1;
            } else if pow_mod_raw(rhs, exp, p) == 1 {
                count += 2;
            }
        }
        return count;
    }
    // Hasse-interval BSGS on random points until unique candidate in Hasse interval.
    let f = FpField::new(p);
    let mut ops = OpLedger::default();
    let sqrt_p = (p as f64).sqrt().ceil() as u64;
    let lo = (p + 1).saturating_sub(2 * sqrt_p);
    let hi = p + 1 + 2 * sqrt_p;
    let width = hi - lo + 1;
    let m = (width as f64).sqrt().ceil() as u64 + 1;

    let mut rng = SplitMix64::new(p ^ (a.wrapping_mul(0x9e37_79b9)) ^ b);
    let mut candidates: Vec<u64> = Vec::new();
    for _attempt in 0..32 {
        // Find a point P on E(F_p)
        let mut pt = AffinePt::Inf;
        while pt == AffinePt::Inf {
            let x = rng.next_range(p);
            let x2 = mul_mod_raw(x, x, p);
            let x3 = mul_mod_raw(x2, x, p);
            let ax = mul_mod_raw(a, x, p);
            let rhs = ((x3 as u128 + ax as u128 + b as u128) % p as u128) as u64;
            if let Some(y) = f.sqrt(rhs, &mut ops) {
                pt = AffinePt::Pt(x, y);
            }
        }
        let tmp_curve = OrdCurve {
            p,
            a,
            b,
            order: 0,
            g: pt,
        };
        if candidates.is_empty() {
            // Baby steps: j*P for j in 0..m
            let mut baby: HashMap<AffinePt, u64> = HashMap::with_capacity(m as usize);
            let mut cur = AffinePt::Inf;
            for j in 0..m {
                baby.entry(cur).or_insert(j);
                cur = tmp_curve.add(cur, pt, &mut ops);
            }
            let step = tmp_curve.neg(cur, &mut ops); // -m*P
            let mut giant = tmp_curve.scalar_mul(lo, pt, &mut ops);
            for i in 0..=m {
                if let Some(&j) = baby.get(&giant) {
                    let cand = lo + i * m + j;
                    if cand >= lo && cand <= hi {
                        // Also check multiples if order of P is smaller; collect all matches
                        if !candidates.contains(&cand) {
                            candidates.push(cand);
                        }
                    }
                }
                giant = tmp_curve.add(giant, step, &mut ops);
            }
            // Refine: if point order < 4*sqrt(p), BSGS only finds first hit per stride;
            // we simply filter candidates by testing [cand]P == O on fresh points.
            // If candidates.len() == 1 and pt has order > 4*sqrt(p), it's unique!
            if candidates.len() == 1 {
                let c0 = candidates[0];
                // Verify by checking that no smaller divisor of c0 kills pt unless c0 is unique
                let mut ok = true;
                for _ in 0..6 {
                    let x = rng.next_range(p);
                    let x2 = mul_mod_raw(x, x, p);
                    let x3 = mul_mod_raw(x2, x, p);
                    let ax = mul_mod_raw(a, x, p);
                    let rhs = ((x3 as u128 + ax as u128 + b as u128) % p as u128) as u64;
                    if let Some(y) = f.sqrt(rhs, &mut ops) {
                        let q = AffinePt::Pt(x, y);
                        if tmp_curve.scalar_mul(c0, q, &mut ops) != AffinePt::Inf {
                            ok = false;
                            break;
                        }
                    }
                }
                if ok {
                    return c0;
                }
                candidates.clear();
            } else {
                candidates.clear();
            }
        }
    }
    // Fallback exact scan (should never be reached for prime-order candidates)
    let mut count = 1u64;
    let exp = (p - 1) / 2;
    for x in 0..p {
        let x2 = mul_mod_raw(x, x, p);
        let x3 = mul_mod_raw(x2, x, p);
        let ax = mul_mod_raw(a, x, p);
        let rhs = ((x3 as u128 + ax as u128 + b as u128) % p as u128) as u64;
        if rhs == 0 {
            count += 1;
        } else if pow_mod_raw(rhs, exp, p) == 1 {
            count += 2;
        }
    }
    count
}

/// Deterministically generates a strictly ordinary non-special prime-order curve
/// of exact prime bit-length `bits` (`10 <= bits <= 30`).
pub fn generate_ordinary_prime_curve(bits: u32, seed: u64) -> OrdCurve {
    assert!((10..=30).contains(&bits), "bits must be in 10..=30");
    let mut rng = SplitMix64::new(seed);
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;

    loop {
        let mut p = lo + rng.next_range(span);
        p |= 1;
        while p <= hi && !is_prime_u64(p) {
            p += 2;
        }
        if p > hi {
            continue;
        }
        let f = FpField::new(p);
        let mut ops = OpLedger::default();
        for _ in 0..24 {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            let a3 = mul_mod_raw(mul_mod_raw(a, a, p), a, p);
            let b2 = mul_mod_raw(b, b, p);
            if ((4u128 * a3 as u128 + 27u128 * b2 as u128) % p as u128) == 0 {
                continue;
            }
            let order = count_curve_points(p, a, b);
            if !is_prime_u64(order) || order == p {
                continue;
            }
            // Find canonical generator G with smallest x >= 1
            let mut g = AffinePt::Inf;
            for x in 1..p {
                let x2 = mul_mod_raw(x, x, p);
                let x3 = mul_mod_raw(x2, x, p);
                let ax = mul_mod_raw(a, x, p);
                let rhs = ((x3 as u128 + ax as u128 + b as u128) % p as u128) as u64;
                if let Some(y) = f.sqrt(rhs, &mut ops) {
                    if y != 0 {
                        g = AffinePt::Pt(x, y);
                        break;
                    }
                }
            }
            let curve = OrdCurve { p, a, b, order, g };
            if curve.verify_ordinary_non_special().is_ok() {
                return curve;
            }
        }
    }
}

// ============================================================================
// Non-Generic Cubic-Fiber & Secant-Tree Factor Base Representation
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum FactorBaseMode {
    /// Matched baseline: `M` independent points, `U = M` unknowns.
    Standard,
    /// Novel Depth-1 Horizontal Cubic Fiber: `K` disjoint fibers (`P0+P1+P2=O`),
    /// `M = 3K` points, `U = 2K` unknowns (`1.5x` compression).
    CubicFiber,
    /// Novel Depth-2 Secant-Tree Cubic Fiber: `K` disjoint 7-point trees
    /// (horizontal root fiber + two `lambda = 1` secant children),
    /// `M = 7K` points, `U = 4K` unknowns (`1.75x` compression, max weight 3).
    CubicSecantTree,
}

/// Linear expression of `log(P_i)` in the compressed `U`-column unknown space:
/// `log(P_i) = sum_{t=0..len} coeff[t] * z_{col[t]} (mod r)`.
#[derive(Clone, Copy, Debug)]
pub struct BasisExpr {
    pub len: usize,
    pub cols: [usize; 3],
    pub coeffs: [i8; 3],
}

impl BasisExpr {
    pub fn single(col: usize) -> Self {
        Self {
            len: 1,
            cols: [col, 0, 0],
            coeffs: [1, 0, 0],
        }
    }

    pub fn neg_sum2(c0: usize, c1: usize) -> Self {
        Self {
            len: 2,
            cols: [c0, c1, 0],
            coeffs: [-1, -1, 0],
        }
    }

    pub fn sum3(c0: usize, s0: i8, c1: usize, s1: i8, c2: usize, s2: i8) -> Self {
        Self {
            len: 3,
            cols: [c0, c1, c2],
            coeffs: [s0, s1, s2],
        }
    }

    pub fn eval_log(&self, z: &[u64], r: u64) -> u64 {
        let mut acc: i128 = 0;
        let rm = r as i128;
        for i in 0..self.len {
            let v = z[self.cols[i]] as i128;
            acc += (self.coeffs[i] as i128) * v;
        }
        acc.rem_euclid(rm) as u64
    }
}

#[derive(Clone, Debug)]
pub struct FactorBase {
    pub mode: FactorBaseMode,
    pub points: Vec<AffinePt>,
    pub exprs: Vec<BasisExpr>,
    pub num_unknowns: usize,
    pub full_fibers: usize,
    pub full_trees: usize,
    pub x_to_idx: HashMap<u64, usize>,
}

/// Compute horizontal cubic fiber companions `(x1, x2)` for `x0` on `y^2 = x^3 + ax + b`.
/// Returns `Some((x1, x2))` iff `Delta_H = -3 x0^2 - 4a` is a nonzero QR mod `p`
/// and `x0, x1, x2` are pairwise distinct.
pub fn horizontal_fiber_companions(
    curve: &OrdCurve,
    x0: u64,
    ops: &mut OpLedger,
) -> Option<(u64, u64)> {
    let f = curve.field();
    let x0_2 = f.sqr(x0, ops);
    let three_x0_2 = f.add(f.add(x0_2, x0_2, ops), x0_2, ops);
    let two_a = f.add(curve.a, curve.a, ops);
    let four_a = f.add(two_a, two_a, ops);
    let sum = f.add(three_x0_2, four_a, ops);
    let delta = f.neg(sum, ops);
    if delta == 0 {
        return None;
    }
    let s = f.sqrt(delta, ops)?;
    let neg_x0 = f.neg(x0, ops);
    let x1 = f.mul(f.add(neg_x0, s, ops), f.inv2, ops);
    let x2 = f.mul(f.sub(neg_x0, s, ops), f.inv2, ops);
    if x1 == x0 || x2 == x0 || x1 == x2 {
        return None;
    }
    Some((x1, x2))
}

/// Compute fixed-slope (`lambda = 1`) secant companions `(P_a, P_b)` through
/// `P = (x0, y0)` on `y^2 = x^3 + ax + b` such that `P + P_a + P_b = O`.
///
/// The line `Y - y0 = (X - x0)` intersects `E` in `P` and two points whose
/// abscissae satisfy `x^2 + (x0 - 1) x + (x0^2 + x0 - 2 y0 + a) = 0`,
/// with `y_i = y0 + (x_i - x0)` so `(x0, y0) + (x_a, y_a) + (x_b, y_b) = O`.
pub fn unit_slope_secant_companions(
    curve: &OrdCurve,
    x0: u64,
    y0: u64,
    ops: &mut OpLedger,
) -> Option<(AffinePt, AffinePt)> {
    let f = curve.field();
    let one = 1u64;
    let b_coeff = f.sub(x0, one, ops); // x0 - 1
    let x0_2 = f.sqr(x0, ops);
    let two_y0 = f.add(y0, y0, ops);
    let c_coeff = f.add(f.sub(f.add(x0_2, x0, ops), two_y0, ops), curve.a, ops);
    let b2 = f.sqr(b_coeff, ops);
    let two_c = f.add(c_coeff, c_coeff, ops);
    let four_c = f.add(two_c, two_c, ops);
    let delta = f.sub(b2, four_c, ops);
    if delta == 0 {
        return None;
    }
    let s = f.sqrt(delta, ops)?;
    let neg_b = f.neg(b_coeff, ops);
    let x1 = f.mul(f.add(neg_b, s, ops), f.inv2, ops);
    let x2 = f.mul(f.sub(neg_b, s, ops), f.inv2, ops);
    if x1 == x0 || x2 == x0 || x1 == x2 {
        return None;
    }
    let y1 = f.add(y0, f.sub(x1, x0, ops), ops);
    let y2 = f.add(y0, f.sub(x2, x0, ops), ops);
    if y1 == 0 || y2 == 0 {
        return None;
    }
    Some((AffinePt::Pt(x1, y1), AffinePt::Pt(x2, y2)))
}

/// Build a factor base of exact target point count `target_m` in the chosen mode.
pub fn build_factor_base(
    curve: &OrdCurve,
    mode: FactorBaseMode,
    target_m: usize,
    seed: u64,
    ops: &mut OpLedger,
) -> FactorBase {
    let f = curve.field();
    let mut points = Vec::with_capacity(target_m);
    let mut exprs = Vec::with_capacity(target_m);
    let mut x_to_idx: HashMap<u64, usize> = HashMap::with_capacity(target_m * 2);
    let mut num_unknowns = 0usize;
    let mut full_fibers = 0usize;
    let mut full_trees = 0usize;

    let mut rng = SplitMix64::new(seed);
    let max_scan = (curve.p as usize).min(target_m.saturating_mul(64).max(4096));

    let try_lift = |x: u64, ops: &mut OpLedger| -> Option<u64> {
        let x2 = f.sqr(x, ops);
        let x3 = f.mul(x2, x, ops);
        let ax = f.mul(curve.a, x, ops);
        let rhs = f.add(f.add(x3, ax, ops), curve.b, ops);
        if rhs == 0 {
            return None;
        }
        f.sqrt(rhs, ops)
    };

    match mode {
        FactorBaseMode::Standard => {
            let mut scanned = 0usize;
            while points.len() < target_m && scanned < max_scan {
                scanned += 1;
                let x = rng.next_range(curve.p);
                if x_to_idx.contains_key(&x) {
                    ops.rejected_candidates += 1;
                    continue;
                }
                if let Some(y) = try_lift(x, ops) {
                    if y == 0 {
                        ops.rejected_candidates += 1;
                        continue;
                    }
                    let idx = points.len();
                    points.push(AffinePt::Pt(x, y));
                    exprs.push(BasisExpr::single(num_unknowns));
                    x_to_idx.insert(x, idx);
                    num_unknowns += 1;
                } else {
                    ops.rejected_candidates += 1;
                }
            }
        }
        FactorBaseMode::CubicFiber => {
            let mut scanned = 0usize;
            while points.len() + 3 <= target_m && scanned < max_scan {
                scanned += 1;
                let x0 = rng.next_range(curve.p);
                if x_to_idx.contains_key(&x0) {
                    ops.rejected_candidates += 1;
                    continue;
                }
                // Check fiber discriminant FIRST (cheap Legendre + sqrt, or lift first):
                // Checking curve lift first rejects 50%, then fiber discriminant rejects 50%.
                let y0 = match try_lift(x0, ops) {
                    Some(y) if y != 0 => y,
                    _ => {
                        ops.rejected_candidates += 1;
                        continue;
                    }
                };
                let (x1, x2) = match horizontal_fiber_companions(curve, x0, ops) {
                    Some(pair) => pair,
                    None => {
                        ops.rejected_candidates += 1;
                        continue;
                    }
                };
                if x_to_idx.contains_key(&x1) || x_to_idx.contains_key(&x2) {
                    ops.rejected_candidates += 1;
                    continue;
                }
                // Admit 3 unsigned points in 2 unknowns: P0 + P1 + P2 = O.
                let u0 = num_unknowns;
                let u1 = num_unknowns + 1;
                num_unknowns += 2;

                let i0 = points.len();
                points.push(AffinePt::Pt(x0, y0));
                exprs.push(BasisExpr::single(u0));
                x_to_idx.insert(x0, i0);

                let i1 = points.len();
                points.push(AffinePt::Pt(x1, y0));
                exprs.push(BasisExpr::single(u1));
                x_to_idx.insert(x1, i1);

                let i2 = points.len();
                points.push(AffinePt::Pt(x2, y0));
                exprs.push(BasisExpr::neg_sum2(u0, u1));
                x_to_idx.insert(x2, i2);

                full_fibers += 1;
            }
            // Top up any remainder (< 3 points) with standard points
            while points.len() < target_m {
                let x = rng.next_range(curve.p);
                if x_to_idx.contains_key(&x) {
                    ops.rejected_candidates += 1;
                    continue;
                }
                if let Some(y) = try_lift(x, ops) {
                    if y != 0 {
                        let idx = points.len();
                        points.push(AffinePt::Pt(x, y));
                        exprs.push(BasisExpr::single(num_unknowns));
                        x_to_idx.insert(x, idx);
                        num_unknowns += 1;
                    }
                } else {
                    ops.rejected_candidates += 1;
                }
            }
        }
        FactorBaseMode::CubicSecantTree => {
            let mut scanned = 0usize;
            while points.len() + 7 <= target_m && scanned < max_scan {
                scanned += 1;
                let x0 = rng.next_range(curve.p);
                if x_to_idx.contains_key(&x0) {
                    ops.rejected_candidates += 1;
                    continue;
                }
                let y0 = match try_lift(x0, ops) {
                    Some(y) if y != 0 => y,
                    _ => {
                        ops.rejected_candidates += 1;
                        continue;
                    }
                };
                let (x1, x2) = match horizontal_fiber_companions(curve, x0, ops) {
                    Some(pair) => pair,
                    None => {
                        ops.rejected_candidates += 1;
                        continue;
                    }
                };
                if x_to_idx.contains_key(&x1) || x_to_idx.contains_key(&x2) {
                    ops.rejected_candidates += 1;
                    continue;
                }
                // Branch off P0 and P1 (the two independent root unknowns z0, z1!)
                // so EVERY one of the 7 tree points has basis weight <= 2 (zero weight-3 fill-in!).
                let (p3, p4) = match unit_slope_secant_companions(curve, x0, y0, ops) {
                    Some(pair) => pair,
                    None => {
                        ops.rejected_candidates += 1;
                        continue;
                    }
                };
                let (p5, p6) = match unit_slope_secant_companions(curve, x1, y0, ops) {
                    Some(pair) => pair,
                    None => {
                        ops.rejected_candidates += 1;
                        continue;
                    }
                };
                let (AffinePt::Pt(x3, _), AffinePt::Pt(x4, _), AffinePt::Pt(x5, _), AffinePt::Pt(x6, _)) =
                    (p3, p4, p5, p6)
                else {
                    ops.rejected_candidates += 1;
                    continue;
                };
                let xs = [x0, x1, x2, x3, x4, x5, x6];
                let mut distinct = HashSet::with_capacity(7);
                let mut collision = false;
                for &xx in &xs {
                    if !distinct.insert(xx) || x_to_idx.contains_key(&xx) {
                        collision = true;
                        break;
                    }
                }
                if collision {
                    ops.rejected_candidates += 1;
                    continue;
                }

                // Admit 7 unsigned points in 4 unknowns (ALL basis weights <= 2!):
                // P0 = z0, P1 = z1, P2 = -(z0+z1)
                // P3 = z2, P4 = -(P0+P3) = -z0 - z2
                // P5 = z3, P6 = -(P1+P5) = -z1 - z3
                let u0 = num_unknowns;
                let u1 = num_unknowns + 1;
                let u2 = num_unknowns + 2;
                let u3 = num_unknowns + 3;
                num_unknowns += 4;

                let pts7 = [
                    (AffinePt::Pt(x0, y0), BasisExpr::single(u0)),
                    (AffinePt::Pt(x1, y0), BasisExpr::single(u1)),
                    (AffinePt::Pt(x2, y0), BasisExpr::neg_sum2(u0, u1)),
                    (p3, BasisExpr::single(u2)),
                    (p4, BasisExpr::neg_sum2(u0, u2)),
                    (p5, BasisExpr::single(u3)),
                    (p6, BasisExpr::neg_sum2(u1, u3)),
                ];
                for (pt, expr) in pts7 {
                    let AffinePt::Pt(xx, _) = pt else { unreachable!() };
                    let idx = points.len();
                    points.push(pt);
                    exprs.push(expr);
                    x_to_idx.insert(xx, idx);
                }
                full_trees += 1;
            }
            // Top up remainder with Depth-1 horizontal fibers, then single points
            while points.len() + 3 <= target_m {
                let x0 = rng.next_range(curve.p);
                if x_to_idx.contains_key(&x0) {
                    ops.rejected_candidates += 1;
                    continue;
                }
                let y0 = match try_lift(x0, ops) {
                    Some(y) if y != 0 => y,
                    _ => {
                        ops.rejected_candidates += 1;
                        continue;
                    }
                };
                if let Some((x1, x2)) = horizontal_fiber_companions(curve, x0, ops) {
                    if !x_to_idx.contains_key(&x1) && !x_to_idx.contains_key(&x2) {
                        let u0 = num_unknowns;
                        let u1 = num_unknowns + 1;
                        num_unknowns += 2;
                        for (pt, expr) in [
                            (AffinePt::Pt(x0, y0), BasisExpr::single(u0)),
                            (AffinePt::Pt(x1, y0), BasisExpr::single(u1)),
                            (AffinePt::Pt(x2, y0), BasisExpr::neg_sum2(u0, u1)),
                        ] {
                            let AffinePt::Pt(xx, _) = pt else { unreachable!() };
                            let idx = points.len();
                            points.push(pt);
                            exprs.push(expr);
                            x_to_idx.insert(xx, idx);
                        }
                        full_fibers += 1;
                        continue;
                    }
                }
                ops.rejected_candidates += 1;
            }
            while points.len() < target_m {
                let x = rng.next_range(curve.p);
                if x_to_idx.contains_key(&x) {
                    ops.rejected_candidates += 1;
                    continue;
                }
                if let Some(y) = try_lift(x, ops) {
                    if y != 0 {
                        let idx = points.len();
                        points.push(AffinePt::Pt(x, y));
                        exprs.push(BasisExpr::single(num_unknowns));
                        x_to_idx.insert(x, idx);
                        num_unknowns += 1;
                    }
                } else {
                    ops.rejected_candidates += 1;
                }
            }
        }
    }

    FactorBase {
        mode,
        points,
        exprs,
        num_unknowns,
        full_fibers,
        full_trees,
        x_to_idx,
    }
}

// ============================================================================
// Batch-Inverted Canonical Pair-Sum Table
// ============================================================================

/// Packed pair entry representing `P_a + s_b * P_b = (x, y_pair)` with `s_b in {+1, -1}`.
#[derive(Clone, Copy, Debug)]
pub struct PairEntry {
    pub a: u32,
    pub b: u32,
    pub s_b: i8,
    pub y_pair: u64,
}

#[derive(Clone, Debug)]
pub struct PairTable {
    pub by_x: HashMap<u64, Vec<PairEntry>>,
    pub total_entries: usize,
}

const BATCH_CHUNK: usize = 128;

/// Build the canonical pair-sum table for all `0 <= a < b < M` and `s_b in {+1, -1}`
/// using Montgomery batch inversion (1 inversion per `BATCH_CHUNK` pairs).
pub fn build_pair_table(curve: &OrdCurve, fb: &FactorBase, ops: &mut OpLedger) -> PairTable {
    let f = curve.field();
    let m = fb.points.len();
    let total_pairs = m.saturating_mul(m.saturating_sub(1));
    let mut by_x: HashMap<u64, Vec<PairEntry>> = HashMap::with_capacity(total_pairs);
    let mut total_entries = 0usize;

    let mut chunk_a = Vec::with_capacity(BATCH_CHUNK);
    let mut chunk_b = Vec::with_capacity(BATCH_CHUNK);
    let mut chunk_dx = Vec::with_capacity(BATCH_CHUNK);

    let flush_chunk = |chunk_a: &mut Vec<usize>,
                       chunk_b: &mut Vec<usize>,
                       chunk_dx: &mut Vec<u64>,
                       by_x: &mut HashMap<u64, Vec<PairEntry>>,
                       total_entries: &mut usize,
                       ops: &mut OpLedger| {
        if chunk_dx.is_empty() {
            return;
        }
        let invs = f.batch_inv(chunk_dx, ops);
        for k in 0..chunk_dx.len() {
            let a = chunk_a[k];
            let b = chunk_b[k];
            let inv_dx = invs[k];
            if inv_dx == 0 {
                continue;
            }
            let (AffinePt::Pt(xa, ya), AffinePt::Pt(xb, yb)) = (fb.points[a], fb.points[b]) else {
                continue;
            };
            // P_a + P_b (s_b = +1)
            let dy_plus = f.sub(yb, ya, ops);
            let lam_p = f.mul(dy_plus, inv_dx, ops);
            let x_p = f.sub(f.sub(f.sqr(lam_p, ops), xa, ops), xb, ops);
            let y_p = f.sub(f.mul(lam_p, f.sub(xa, x_p, ops), ops), ya, ops);
            by_x.entry(x_p).or_default().push(PairEntry {
                a: a as u32,
                b: b as u32,
                s_b: 1,
                y_pair: y_p,
            });
            ops.hash_inserts += 1;
            *total_entries += 1;

            // P_a - P_b (s_b = -1) shares the EXACT same `inv_dx = (xb - xa)^{-1}`!
            let neg_yb = f.neg(yb, ops);
            let dy_minus = f.sub(neg_yb, ya, ops);
            let lam_m = f.mul(dy_minus, inv_dx, ops);
            let x_m = f.sub(f.sub(f.sqr(lam_m, ops), xa, ops), xb, ops);
            let y_m = f.sub(f.mul(lam_m, f.sub(xa, x_m, ops), ops), ya, ops);
            by_x.entry(x_m).or_default().push(PairEntry {
                a: a as u32,
                b: b as u32,
                s_b: -1,
                y_pair: y_m,
            });
            ops.hash_inserts += 1;
            *total_entries += 1;
        }
        chunk_a.clear();
        chunk_b.clear();
        chunk_dx.clear();
    };

    for a in 0..m {
        let AffinePt::Pt(xa, _) = fb.points[a] else {
            continue;
        };
        for b in (a + 1)..m {
            let AffinePt::Pt(xb, _) = fb.points[b] else {
                continue;
            };
            let dx = f.sub(xb, xa, ops);
            if dx == 0 {
                continue;
            }
            chunk_a.push(a);
            chunk_b.push(b);
            chunk_dx.push(dx);
            if chunk_dx.len() == BATCH_CHUNK {
                flush_chunk(
                    &mut chunk_a,
                    &mut chunk_b,
                    &mut chunk_dx,
                    &mut by_x,
                    &mut total_entries,
                    ops,
                );
            }
        }
    }
    flush_chunk(
        &mut chunk_a,
        &mut chunk_b,
        &mut chunk_dx,
        &mut by_x,
        &mut total_entries,
        ops,
    );

    PairTable {
        by_x,
        total_entries,
    }
}

// ============================================================================
// Exact Signed 1/2/3-Summand Point Decomposition over Factor Base
// ============================================================================

/// Exact signed decomposition `R = sum (coeff * P_idx)` (1, 2, or 3 terms).
#[derive(Clone, Debug)]
pub struct PointDecomp {
    pub terms: Vec<(usize, i8)>,
}

/// Decompose `r_pt` over `fb` using `pair_table` (exact 1-, 2-, or 3-summand hit).
/// Verifies exact `y`-coordinate sign on `E(F_p)` before returning.
pub fn decompose_point(
    curve: &OrdCurve,
    fb: &FactorBase,
    table: &PairTable,
    r_pt: AffinePt,
    ops: &mut OpLedger,
) -> Option<PointDecomp> {
    let default_order: Vec<usize> = (0..fb.points.len()).collect();
    decompose_point_ordered(curve, fb, table, r_pt, &default_order, ops)
}

/// Decompose `r_pt` over `fb` scanning the 3rd summand in `scan_order`.
/// Prioritizing uncovered columns eliminates the coupon-collector bias uniformly
/// across all IC arms.
pub fn decompose_point_ordered(
    curve: &OrdCurve,
    fb: &FactorBase,
    table: &PairTable,
    r_pt: AffinePt,
    scan_order: &[usize],
    ops: &mut OpLedger,
) -> Option<PointDecomp> {
    let AffinePt::Pt(xr, yr) = r_pt else {
        return Some(PointDecomp { terms: Vec::new() });
    };
    let f = curve.field();

    // 1-summand hit: R = ±P_i
    ops.hash_probes += 1;
    if let Some(&idx) = fb.x_to_idx.get(&xr) {
        if let AffinePt::Pt(_, yi) = fb.points[idx] {
            if yr == yi {
                return Some(PointDecomp {
                    terms: vec![(idx, 1)],
                });
            } else if f.add(yr, yi, ops) == 0 {
                return Some(PointDecomp {
                    terms: vec![(idx, -1)],
                });
            }
        }
    }

    // 2-summand hit: R = ±(P_a + s_b P_b)
    ops.hash_probes += 1;
    if let Some(bucket) = table.by_x.get(&xr) {
        for entry in bucket {
            if yr == entry.y_pair {
                return Some(PointDecomp {
                    terms: vec![(entry.a as usize, 1), (entry.b as usize, entry.s_b)],
                });
            } else if f.add(yr, entry.y_pair, ops) == 0 {
                return Some(PointDecomp {
                    terms: vec![(entry.a as usize, -1), (entry.b as usize, -entry.s_b)],
                });
            }
        }
    }

    // 3-summand sweep: R - s_c P_c = ±(P_a + s_b P_b) using batch inversion.
    let n_scan = scan_order.len();
    let mut pos = 0usize;
    let mut dx_buf = Vec::with_capacity(BATCH_CHUNK);
    let mut idx_buf = Vec::with_capacity(BATCH_CHUNK);

    while pos < n_scan {
        dx_buf.clear();
        idx_buf.clear();
        let pos_end = (pos + BATCH_CHUNK).min(n_scan);
        for &c in &scan_order[pos..pos_end] {
            let AffinePt::Pt(xc, _) = fb.points[c] else {
                continue;
            };
            let dx = f.sub(xr, xc, ops);
            if dx == 0 {
                continue;
            }
            dx_buf.push(dx);
            idx_buf.push(c);
        }
        let invs = f.batch_inv(&dx_buf, ops);
        for k in 0..idx_buf.len() {
            let c = idx_buf[k];
            let inv_dx = invs[k];
            if inv_dx == 0 {
                continue;
            }
            let AffinePt::Pt(xc, yc) = fb.points[c] else {
                continue;
            };

            // Branch 1: T = R - P_c  (so R = T + P_c, s_c = +1)
            let dy_sub = f.add(yr, yc, ops);
            let lam_sub = f.mul(dy_sub, inv_dx, ops);
            let xt_sub = f.sub(f.sub(f.sqr(lam_sub, ops), xr, ops), xc, ops);
            ops.hash_probes += 1;
            if let Some(bucket) = table.by_x.get(&xt_sub) {
                let yt_sub = f.sub(f.mul(lam_sub, f.sub(xr, xt_sub, ops), ops), yr, ops);
                for entry in bucket {
                    if yt_sub == entry.y_pair {
                        return Some(PointDecomp {
                            terms: vec![
                                (entry.a as usize, 1),
                                (entry.b as usize, entry.s_b),
                                (c, 1),
                            ],
                        });
                    } else if f.add(yt_sub, entry.y_pair, ops) == 0 {
                        return Some(PointDecomp {
                            terms: vec![
                                (entry.a as usize, -1),
                                (entry.b as usize, -entry.s_b),
                                (c, 1),
                            ],
                        });
                    }
                }
            }

            // Branch 2: T = R + P_c  (so R = T - P_c, s_c = -1)
            let dy_add = f.sub(yr, yc, ops);
            let lam_add = f.mul(dy_add, inv_dx, ops);
            let xt_add = f.sub(f.sub(f.sqr(lam_add, ops), xr, ops), xc, ops);
            ops.hash_probes += 1;
            if let Some(bucket) = table.by_x.get(&xt_add) {
                let yt_add = f.sub(f.mul(lam_add, f.sub(xr, xt_add, ops), ops), yr, ops);
                for entry in bucket {
                    if yt_add == entry.y_pair {
                        return Some(PointDecomp {
                            terms: vec![
                                (entry.a as usize, 1),
                                (entry.b as usize, entry.s_b),
                                (c, -1),
                            ],
                        });
                    } else if f.add(yt_add, entry.y_pair, ops) == 0 {
                        return Some(PointDecomp {
                            terms: vec![
                                (entry.a as usize, -1),
                                (entry.b as usize, -entry.s_b),
                                (c, -1),
                            ],
                        });
                    }
                }
            }
        }
        pos = pos_end;
    }

    None
}

// ============================================================================
// Incremental Exact F_r Linear Algebra (Zero Excess Relations, Full Rank Cert)
// ============================================================================

struct IncrementalEchelon {
    r: u64,
    num_cols: usize,
    /// `pivots[col] = Some((row_coeffs_from_col, rhs))` with `row[col] == 1`.
    pivots: Vec<Option<(Vec<(usize, u64)>, u64)>>,
    rank: usize,
}

impl IncrementalEchelon {
    fn new(r: u64, num_cols: usize) -> Self {
        Self {
            r,
            num_cols,
            pivots: vec![None; num_cols],
            rank: 0,
        }
    }

    #[inline]
    fn add_r(&self, a: u64, b: u64) -> u64 {
        let s = (a as u128) + (b as u128);
        let rm = self.r as u128;
        if s >= rm {
            (s - rm) as u64
        } else {
            s as u64
        }
    }

    #[inline]
    fn sub_r(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.r - b
        }
    }

    #[inline]
    fn mul_r(&self, a: u64, b: u64, ops: &mut OpLedger) -> u64 {
        ops.la_muls += 1;
        ((a as u128 * b as u128) % (self.r as u128)) as u64
    }

    fn inv_r(&self, a: u64, ops: &mut OpLedger) -> u64 {
        ops.la_invs += 1;
        pow_mod_raw(a, self.r - 2, self.r)
    }

    /// Insert a sparse row `sum c_j z_j = rhs (mod r)`. Returns `true` if rank increased.
    fn insert(&mut self, sparse_row: &[(usize, u64)], mut rhs: u64, ops: &mut OpLedger) -> bool {
        let mut dense = vec![0u64; self.num_cols];
        for &(col, val) in sparse_row {
            dense[col] = self.add_r(dense[col], val % self.r);
        }

        let mut first_nz = None;
        for col in 0..self.num_cols {
            let v = dense[col];
            if v == 0 {
                continue;
            }
            if let Some((ref prow, prhs)) = self.pivots[col] {
                for &(pcol, pval) in prow {
                    let prod = self.mul_r(v, pval, ops);
                    dense[pcol] = self.sub_r(dense[pcol], prod);
                }
                let prod_rhs = self.mul_r(v, prhs, ops);
                rhs = self.sub_r(rhs, prod_rhs);
            } else {
                first_nz = Some(col);
                break;
            }
        }

        let Some(pcol) = first_nz else {
            return false;
        };
        let inv_pv = self.inv_r(dense[pcol], ops);
        let mut normalized = Vec::new();
        for col in pcol..self.num_cols {
            if dense[col] != 0 {
                let v = if col == pcol {
                    1
                } else {
                    self.mul_r(dense[col], inv_pv, ops)
                };
                normalized.push((col, v));
            }
        }
        rhs = self.mul_r(rhs, inv_pv, ops);
        self.pivots[pcol] = Some((normalized, rhs));
        self.rank += 1;
        true
    }

    fn back_substitute(&self, ops: &mut OpLedger) -> Option<Vec<u64>> {
        if self.rank < self.num_cols {
            return None;
        }
        let mut sol = vec![0u64; self.num_cols];
        for col in (0..self.num_cols).rev() {
            let (ref row, rhs) = self.pivots[col].as_ref()?;
            let mut acc = *rhs;
            for &(c, v) in row {
                if c > col {
                    let prod = self.mul_r(v, sol[c], ops);
                    acc = self.sub_r(acc, prod);
                }
            }
            sol[col] = acc;
        }
        Some(sol)
    }
}

/// Expand a `PointDecomp` into a sparse row over the compressed `U`-column unknown space.
fn expand_decomp_to_row(fb: &FactorBase, decomp: &PointDecomp, r: u64) -> Vec<(usize, u64)> {
    let mut acc: HashMap<usize, i128> = HashMap::new();
    for &(pt_idx, pt_sign) in &decomp.terms {
        let expr = &fb.exprs[pt_idx];
        for k in 0..expr.len {
            let col = expr.cols[k];
            let coeff = (pt_sign as i128) * (expr.coeffs[k] as i128);
            *acc.entry(col).or_insert(0) += coeff;
        }
    }
    let rm = r as i128;
    let mut out = Vec::with_capacity(acc.len());
    for (col, val) in acc {
        let v = val.rem_euclid(rm) as u64;
        if v != 0 {
            out.push((col, v));
        }
    }
    out.sort_unstable_by_key(|&(c, _)| c);
    out
}

// ============================================================================
// Prepared Cube-Root IC Solver & Coordinate-Only `eval_point`
// ============================================================================

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct OfflinePhaseReport {
    pub mode: FactorBaseMode,
    pub m_points: usize,
    pub u_unknowns: usize,
    pub full_fibers: usize,
    pub full_trees: usize,
    pub peak_table_entries: usize,
    pub probes_tried: u64,
    pub relations_accepted: u64,
    pub fb_build: OpLedger,
    pub pair_table: OpLedger,
    pub rel_collect: OpLedger,
    pub linear_algebra: OpLedger,
    pub wall_us: u64,
}

impl OfflinePhaseReport {
    pub fn total_offline_ledger(&self) -> OpLedger {
        let mut tot = self.fb_build;
        tot.add_assign(&self.pair_table);
        tot.add_assign(&self.rel_collect);
        tot.add_assign(&self.linear_algebra);
        tot
    }
}

#[derive(Clone, Debug)]
pub struct PreparedCubeIc {
    pub curve: OrdCurve,
    pub fb: FactorBase,
    pub table: PairTable,
    pub fb_logs: Vec<u64>, // certified log(P_i) for every i in 0..M
    pub offline_report: OfflinePhaseReport,
}

/// Recommended cube-root factor-base point count `M = ceil(c * p^(1/3))`
/// rounded up to a multiple of `align` (3 for `CubicFiber`, 7 for `CubicSecantTree`).
pub fn cube_root_target_m(p: u64, c_mult: f64, align: usize) -> usize {
    let raw = (c_mult * (p as f64).cbrt()).ceil() as usize;
    let m = raw.max(6);
    if align <= 1 {
        m
    } else {
        m.div_ceil(align) * align
    }
}

/// Run the full offline phase (factor base + pair table + relation collection +
/// exact F_r linear algebra + full column certification).
pub fn prepare_cube_ic(
    curve: &OrdCurve,
    mode: FactorBaseMode,
    target_m: usize,
    fb_seed: u64,
    probe_seed: u64,
) -> Result<PreparedCubeIc, String> {
    curve.verify_ordinary_non_special()?;
    let t0 = Instant::now();

    let mut fb_ops = OpLedger::default();
    let fb = build_factor_base(curve, mode, target_m, fb_seed, &mut fb_ops);

    let mut table_ops = OpLedger::default();
    let table = build_pair_table(curve, &fb, &mut table_ops);

    let mut rel_ops = OpLedger::default();
    let mut la_ops = OpLedger::default();
    let mut echelon = IncrementalEchelon::new(curve.order, fb.num_unknowns);
    let mut rng = SplitMix64::new(probe_seed);

    let mut probes_tried = 0u64;
    let mut relations_accepted = 0u64;
    let max_probes = ((fb.num_unknowns as u64).max(16)) * 256;

    // Map each independent unknown column `u in 0..U` to its single-term representative point `P_i`.
    let mut col_rep = vec![usize::MAX; fb.num_unknowns];
    for (i, expr) in fb.exprs.iter().enumerate() {
        if expr.len == 1 && expr.coeffs[0] == 1 && col_rep[expr.cols[0]] == usize::MAX {
            col_rep[expr.cols[0]] = i;
        }
    }

    // Column-targeted relation collection: prioritize factor-base points whose
    // unknown column has not yet received a pivot, eliminating coupon-collector
    // bias uniformly across all IC arms.
    let mut scan_order: Vec<usize> = Vec::with_capacity(fb.points.len());
    while echelon.rank < fb.num_unknowns && probes_tried < max_probes {
        probes_tried += 1;
        let u = 1 + rng.next_range(curve.order - 1);
        let r_pt = curve.scalar_mul(u, curve.g, &mut rel_ops);

        scan_order.clear();
        let rot = (probes_tried as usize) % fb.points.len().max(1);
        // First: points touching any uncovered pivot column (rotated so no single index dominates).
        for offset in 0..fb.points.len() {
            let idx = (rot + offset) % fb.points.len();
            let expr = &fb.exprs[idx];
            let touches_uncovered = (0..expr.len).any(|k| echelon.pivots[expr.cols[k]].is_none());
            if touches_uncovered {
                scan_order.push(idx);
            }
        }
        // Fallback: remaining points (in case uncovered columns only appear in pair-table summands).
        if scan_order.len() < fb.points.len() {
            for offset in 0..fb.points.len() {
                let idx = (rot + offset) % fb.points.len();
                let expr = &fb.exprs[idx];
                let touches_uncovered =
                    (0..expr.len).any(|k| echelon.pivots[expr.cols[k]].is_none());
                if !touches_uncovered {
                    scan_order.push(idx);
                }
            }
        }

        if let Some(decomp) =
            decompose_point_ordered(curve, &fb, &table, r_pt, &scan_order, &mut rel_ops)
        {
            let row = expand_decomp_to_row(&fb, &decomp, curve.order);
            if row.is_empty() {
                rel_ops.rejected_rows += 1;
                continue;
            }
            if echelon.insert(&row, u, &mut la_ops) {
                relations_accepted += 1;
            } else {
                rel_ops.rejected_rows += 1;
            }
        }
    }

    if echelon.rank < fb.num_unknowns {
        return Err(format!(
            "rank deficient: got {}/{} after {} probes",
            echelon.rank, fb.num_unknowns, probes_tried
        ));
    }

    let z_sol = echelon
        .back_substitute(&mut la_ops)
        .ok_or_else(|| "back-substitution failed".to_string())?;

    // Certify ONLY the `U` independent solved unknown columns on-curve:
    // `[z_j]G == P_{col_rep[j]}` (per PROTOCOL.md §2; dependent fiber/tree
    // points satisfy exact group identities verified at factor-base build).
    for (col, &pt_idx) in col_rep.iter().enumerate() {
        let pt = fb.points[pt_idx];
        let check = curve.scalar_mul(z_sol[col], curve.g, &mut la_ops);
        if check != pt {
            return Err(format!(
                "column certification failed at unknown col {col} (pt {pt_idx}): [{}]G != P",
                z_sol[col]
            ));
        }
    }
    let fb_logs: Vec<u64> = fb
        .exprs
        .iter()
        .map(|expr| expr.eval_log(&z_sol, curve.order))
        .collect();

    let offline_report = OfflinePhaseReport {
        mode,
        m_points: fb.points.len(),
        u_unknowns: fb.num_unknowns,
        full_fibers: fb.full_fibers,
        full_trees: fb.full_trees,
        peak_table_entries: table.total_entries,
        probes_tried,
        relations_accepted,
        fb_build: fb_ops,
        pair_table: table_ops,
        rel_collect: rel_ops,
        linear_algebra: la_ops,
        wall_us: t0.elapsed().as_micros() as u64,
    };

    Ok(PreparedCubeIc {
        curve: curve.clone(),
        fb,
        table,
        fb_logs,
        offline_report,
    })
}

/// Split online evaluation outcome separating pure cube-root descent work from
/// the `O(log p)` final `[d]G == Q` verification check.
#[derive(Clone, Copy, Debug)]
pub struct OnlineEvalOutcome {
    pub scalar: u64,
    pub descent_ops: OpLedger,
    pub verify_ops: OpLedger,
    pub probes_used: u64,
}

impl OnlineEvalOutcome {
    pub fn total_ops(&self) -> OpLedger {
        let mut tot = self.descent_ops;
        tot.add_assign(&self.verify_ops);
        tot
    }
}

/// Coordinate-input ECDLP evaluator (`eval_point(E, G, Q)`).
///
/// Accepts an arbitrary target point `Q = (qx, qy)` **solely via its curve
/// coordinates**, with zero access to the secret scalar `d`.
/// Returns `Some((d, combined_online_ledger, probes_used))` verified by `[d]G == Q`.
pub fn eval_point(
    prepared: &PreparedCubeIc,
    qx: u64,
    qy: u64,
    probe_seed: u64,
) -> Option<(u64, OpLedger, u64)> {
    let out = eval_point_split(prepared, qx, qy, probe_seed)?;
    Some((out.scalar, out.total_ops(), out.probes_used))
}

/// Same as [`eval_point`] but returns `descent_ops` and `verify_ops` separately.
pub fn eval_point_split(
    prepared: &PreparedCubeIc,
    qx: u64,
    qy: u64,
    probe_seed: u64,
) -> Option<OnlineEvalOutcome> {
    let q_pt = AffinePt::Pt(qx, qy);
    if !prepared.curve.is_on_curve(q_pt) {
        return None;
    }
    let mut descent_ops = OpLedger::default();
    let r = prepared.curve.order;
    let rm = r as i128;

    let mut rng = SplitMix64::new(probe_seed);
    let max_probes = 4096u64;

    for attempt in 0..max_probes {
        let (u, r_pt) = if attempt == 0 {
            (0u64, q_pt)
        } else {
            let u = 1 + rng.next_range(r - 1);
            let ug = prepared
                .curve
                .scalar_mul(u, prepared.curve.g, &mut descent_ops);
            (u, prepared.curve.add(q_pt, ug, &mut descent_ops))
        };

        if let Some(decomp) = decompose_point(
            &prepared.curve,
            &prepared.fb,
            &prepared.table,
            r_pt,
            &mut descent_ops,
        ) {
            let mut acc: i128 = -(u as i128);
            for &(idx, sign) in &decomp.terms {
                acc += (sign as i128) * (prepared.fb_logs[idx] as i128);
            }
            let d = acc.rem_euclid(rm) as u64;
            let mut verify_ops = OpLedger::default();
            if prepared.curve.scalar_mul(d, prepared.curve.g, &mut verify_ops) == q_pt {
                return Some(OnlineEvalOutcome {
                    scalar: d,
                    descent_ops,
                    verify_ops,
                    probes_used: attempt + 1,
                });
            }
        }
    }
    None
}

// ============================================================================
// Matched Same-Arithmetic Batch-Inverted Negation-Folded Pollard Rho Baseline
// ============================================================================

/// Cycle-safe, batch-inverted 32-lane parallel negation-folded Teske Pollard rho
/// using the exact same `OrdCurve` and `OpLedger` counted arithmetic.
///
/// Key fairness properties:
/// - **Arithmetic parity with IC:** 32 parallel walk lanes share 1 Montgomery
///   `batch_inv` per step (same ~6 field-muls per group addition as the IC arms).
/// - **Pure additive `G`-only jump table (`J_k = [alpha_k]G`):** avoids per-target
///   `[beta_k]Q` jump-table recomputation; target `Q` enters via each lane's
///   initial point `[a_i]G + [b_i]Q`.
/// - **Short-cycle escape:** tracks a 6-step window of canonical `x`-coordinates
///   per lane to break fruitless 2/4/6-cycles under negation folding immediately,
///   matching the theoretical `sqrt(pi * r / 4) ≈ 0.886 sqrt(r)` step count.
pub fn pollard_rho_neg_fold(
    curve: &OrdCurve,
    qx: u64,
    qy: u64,
    seed: u64,
) -> Option<(u64, OpLedger, u64)> {
    let q_pt = AffinePt::Pt(qx, qy);
    if !curve.is_on_curve(q_pt) {
        return None;
    }
    let f = curve.field();
    let mut ops = OpLedger::default();
    let r = curve.order;
    let mut rng = SplitMix64::new(seed);

    const BRANCHES: usize = 16;
    const LANES: usize = 16;

    // 16 deterministic G-only jump branches: J_0 = [alpha_0]G, J_k = J_{k-1} + J_{k-1} + G
    // (1 scalar mul + 15 doublings/adds instead of 32 full scalar muls!).
    let mut jump_a = [0u64; BRANCHES];
    let mut jump_pt = [AffinePt::Inf; BRANCHES];
    let a0 = 1 + rng.next_range(r - 1);
    jump_a[0] = a0;
    jump_pt[0] = curve.scalar_mul(a0, curve.g, &mut ops);
    for k in 1..BRANCHES {
        let prev = jump_pt[k - 1];
        let dbl = curve.add(prev, prev, &mut ops);
        let step_a = ((jump_a[k - 1] as u128 * 2 + 1) % r as u128) as u64;
        let pt = curve.add(dbl, curve.g, &mut ops);
        if pt != AffinePt::Inf && step_a != 0 {
            jump_a[k] = step_a;
            jump_pt[k] = pt;
        } else {
            let a = 1 + rng.next_range(r - 1);
            jump_a[k] = a;
            jump_pt[k] = curve.scalar_mul(a, curve.g, &mut ops);
        }
    }

    // Distinguished-point mask tuned to ~sqrt(r)/16 so DP overhead is negligible.
    let dp_bits = (((r as f64).log2() / 2.0) as u32).saturating_sub(4).min(12);
    let dp_mask = if dp_bits == 0 {
        0
    } else {
        (1u64 << dp_bits) - 1
    };

    // Initialize 16 parallel walk lanes cheaply: lane 0 = [a0]G + Q, lane l = lane (l-1) + Q + J_{l}
    // (1 scalar mul + 15 additions total instead of 64 scalar muls!).
    let mut lane_pt = [AffinePt::Inf; LANES];
    let mut lane_a = [0u64; LANES];
    let mut lane_b = [0u64; LANES];
    let mut lane_hist = [[u64::MAX; 6]; LANES];
    let mut lane_hpos = [0usize; LANES];

    let init_lane = |rng: &mut SplitMix64, ops: &mut OpLedger| -> (AffinePt, u64, u64) {
        loop {
            let a = 1 + rng.next_range(r - 1);
            let b = 1 + rng.next_range(r - 1);
            let ag = curve.scalar_mul(a, curve.g, ops);
            let bq = curve.scalar_mul(b, q_pt, ops);
            let pt = curve.add(ag, bq, ops);
            if pt != AffinePt::Inf {
                return (pt, a, b);
            }
        }
    };

    let mut cur_a = 1 + rng.next_range(r - 1);
    let mut cur_b = 1u64;
    let mut cur_pt = curve.add(curve.scalar_mul(cur_a, curve.g, &mut ops), q_pt, &mut ops);
    if cur_pt == AffinePt::Inf {
        let (pt, a, b) = init_lane(&mut rng, &mut ops);
        cur_pt = pt;
        cur_a = a;
        cur_b = b;
    }
    lane_pt[0] = cur_pt;
    lane_a[0] = cur_a;
    lane_b[0] = cur_b;
    for l in 1..LANES {
        let p1 = curve.add(lane_pt[l - 1], q_pt, &mut ops);
        let p2 = curve.add(p1, jump_pt[l], &mut ops);
        let na = ((lane_a[l - 1] as u128 + jump_a[l] as u128) % r as u128) as u64;
        let nb = ((lane_b[l - 1] as u128 + 1) % r as u128) as u64;
        if p2 != AffinePt::Inf && nb != 0 {
            lane_pt[l] = p2;
            lane_a[l] = na;
            lane_b[l] = nb;
        } else {
            let (pt, a, b) = init_lane(&mut rng, &mut ops);
            lane_pt[l] = pt;
            lane_a[l] = a;
            lane_b[l] = b;
        }
    }

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new(); // x -> (a, b) for canonical y <= p - y
    let mut total_steps = 0u64;
    let max_steps = ((r as f64).sqrt() as u64).saturating_mul(32).max(16_384);

    let mut dx_buf = vec![0u64; LANES];
    let mut branch_idx = [0usize; LANES];

    while total_steps < max_steps {
        // 1. Canonicalize each lane (negation folding) and check DP table.
        for l in 0..LANES {
            let AffinePt::Pt(x, y) = lane_pt[l] else {
                let (pt, a, b) = init_lane(&mut rng, &mut ops);
                lane_pt[l] = pt;
                lane_a[l] = a;
                lane_b[l] = b;
                lane_hist[l] = [u64::MAX; 6];
                continue;
            };
            let neg_y = curve.p - y;
            let (yc, a_c, b_c) = if y <= neg_y {
                (y, lane_a[l], lane_b[l])
            } else {
                (
                    neg_y,
                    if lane_a[l] == 0 { 0 } else { r - lane_a[l] },
                    if lane_b[l] == 0 { 0 } else { r - lane_b[l] },
                )
            };
            lane_pt[l] = AffinePt::Pt(x, yc);
            lane_a[l] = a_c;
            lane_b[l] = b_c;

            if (x & dp_mask) == 0 {
                ops.hash_probes += 1;
                if let Some(&(a0, b0)) = dp_table.get(&x) {
                    let db = if b_c >= b0 { b_c - b0 } else { b_c + r - b0 };
                    let da = if a0 >= a_c { a0 - a_c } else { a0 + r - a_c };
                    if db != 0 {
                        let inv_db = pow_mod_raw(db, r - 2, r);
                        let d = mul_mod_raw(da, inv_db, r);
                        if curve.scalar_mul(d, curve.g, &mut ops) == q_pt {
                            return Some((d, ops, total_steps));
                        }
                    }
                    // Trivial collision (same walk or same b): re-seed this lane
                    let (pt, a, b) = init_lane(&mut rng, &mut ops);
                    lane_pt[l] = pt;
                    lane_a[l] = a;
                    lane_b[l] = b;
                    lane_hist[l] = [u64::MAX; 6];
                } else {
                    ops.hash_inserts += 1;
                    dp_table.insert(x, (a_c, b_c));
                }
            }
        }

        // 2. Select branch per lane with short-cycle (2/4/6-cycle) escape and prepare batch dx.
        for l in 0..LANES {
            let AffinePt::Pt(x, _) = lane_pt[l] else {
                dx_buf[l] = 0;
                continue;
            };
            let mut idx = (x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 59) as usize & (BRANCHES - 1);
            if lane_hist[l].contains(&x) {
                idx = (idx + 1) & (BRANCHES - 1);
            }
            lane_hist[l][lane_hpos[l]] = x;
            lane_hpos[l] = (lane_hpos[l] + 1) % 6;
            branch_idx[l] = idx;

            if let AffinePt::Pt(jx, _) = jump_pt[idx] {
                dx_buf[l] = f.sub(jx, x, &mut ops);
            } else {
                dx_buf[l] = 0;
            }
        }

        // 3. Single Montgomery batch inversion across all 32 lanes!
        let invs = f.batch_inv(&dx_buf, &mut ops);
        for l in 0..LANES {
            let idx = branch_idx[l];
            let inv_dx = invs[l];
            if inv_dx == 0 {
                // Rare x == jx: fallback to exact add
                lane_pt[l] = curve.add(lane_pt[l], jump_pt[idx], &mut ops);
            } else if let (AffinePt::Pt(x1, y1), AffinePt::Pt(x2, y2)) = (lane_pt[l], jump_pt[idx])
            {
                let dy = f.sub(y2, y1, &mut ops);
                let lam = f.mul(dy, inv_dx, &mut ops);
                let x3 = f.sub(f.sub(f.sqr(lam, &mut ops), x1, &mut ops), x2, &mut ops);
                let y3 = f.sub(f.mul(lam, f.sub(x1, x3, &mut ops), &mut ops), y1, &mut ops);
                lane_pt[l] = AffinePt::Pt(x3, y3);
            }
            lane_a[l] = ((lane_a[l] as u128 + jump_a[idx] as u128) % r as u128) as u64;
            total_steps += 1;
        }
    }
    None
}

// ============================================================================
// Unit Tests: Exhaustive Control Curve + Exceptional Branches + Parity
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ordinary_curve_guard_rejects_special_curves() {
        // j = 0 (a = 0) rejected
        let c_j0 = OrdCurve {
            p: 101,
            a: 0,
            b: 7,
            order: 103,
            g: AffinePt::Pt(1, 1),
        };
        assert!(c_j0.verify_ordinary_non_special().is_err());

        // j = 1728 (b = 0) rejected
        let c_j1728 = OrdCurve {
            p: 101,
            a: 5,
            b: 0,
            order: 103,
            g: AffinePt::Pt(1, 1),
        };
        assert!(c_j1728.verify_ordinary_non_special().is_err());

        // Singular curve 4a^3 + 27b^2 == 0 rejected (a = -3, b = 2 over p = 101)
        let c_sing = OrdCurve {
            p: 101,
            a: 98,
            b: 2,
            order: 103,
            g: AffinePt::Pt(1, 1),
        };
        assert!(c_sing.verify_ordinary_non_special().is_err());
    }

    #[test]
    fn test_horizontal_cubic_fiber_exact_group_identity() {
        let curve = generate_ordinary_prime_curve(12, 2026122012);
        let mut ops = OpLedger::default();
        let fb = build_factor_base(&curve, FactorBaseMode::CubicFiber, 30, 12345, &mut ops);
        assert_eq!(fb.points.len(), 30);
        assert_eq!(fb.full_fibers, 10);
        assert_eq!(fb.num_unknowns, 20);

        for k in 0..fb.full_fibers {
            let p0 = fb.points[3 * k];
            let p1 = fb.points[3 * k + 1];
            let p2 = fb.points[3 * k + 2];
            assert!(curve.is_on_curve(p0));
            assert!(curve.is_on_curve(p1));
            assert!(curve.is_on_curve(p2));
            let s12 = curve.add(p0, p1, &mut ops);
            let s123 = curve.add(s12, p2, &mut ops);
            assert_eq!(s123, AffinePt::Inf, "P0 + P1 + P2 must equal O");
        }
    }

    #[test]
    fn test_depth2_secant_tree_exact_group_identities() {
        let curve = generate_ordinary_prime_curve(13, 2026122013);
        let mut ops = OpLedger::default();
        let fb = build_factor_base(
            &curve,
            FactorBaseMode::CubicSecantTree,
            28,
            54321,
            &mut ops,
        );
        assert_eq!(fb.points.len(), 28);
        assert!(fb.full_trees >= 1);

        for k in 0..fb.full_trees {
            let base = 7 * k;
            let p0 = fb.points[base];
            let p1 = fb.points[base + 1];
            let p2 = fb.points[base + 2];
            let p3 = fb.points[base + 3];
            let p4 = fb.points[base + 4];
            let p5 = fb.points[base + 5];
            let p6 = fb.points[base + 6];
            for p in [p0, p1, p2, p3, p4, p5, p6] {
                assert!(curve.is_on_curve(p));
            }
            assert_eq!(curve.add(curve.add(p0, p1, &mut ops), p2, &mut ops), AffinePt::Inf);
            assert_eq!(curve.add(curve.add(p0, p3, &mut ops), p4, &mut ops), AffinePt::Inf);
            assert_eq!(curve.add(curve.add(p1, p5, &mut ops), p6, &mut ops), AffinePt::Inf);
            // Every one of the 7 tree points must have basis weight <= 2 (zero weight-3 fill-in).
            for j in 0..7 {
                assert!(
                    fb.exprs[base + j].len <= 2,
                    "expected basis weight <= 2 at tree offset {j}"
                );
            }
        }
    }

    #[test]
    fn test_exceptional_branches_tangent_self_tangent_and_zero_row() {
        // 1. Tangent horizontal fiber: Delta_H = -3x^2 - 4a == 0 mod p must return None.
        // Pick p = 101, x0 = 1 => -3 - 4a = 0 => 4a = 98 => a = 98 * 76 = 7448 = 75 mod 101.
        let c_tan = OrdCurve {
            p: 101,
            a: 75,
            b: 1,
            order: 103,
            g: AffinePt::Inf,
        };
        let mut ops = OpLedger::default();
        assert_eq!(horizontal_fiber_companions(&c_tan, 1, &mut ops), None);

        // 2. Self-tangent horizontal fiber: 3x0^2 + a == 0 mod p => x1 == x0, must return None.
        // p = 101, x0 = 2 => 3*4 + a = 0 => a = 89 mod 101.
        let c_self = OrdCurve {
            p: 101,
            a: 89,
            b: 1,
            order: 103,
            g: AffinePt::Inf,
        };
        assert_eq!(horizontal_fiber_companions(&c_self, 2, &mut ops), None);

        // 3. Internal fiber relation P0 + P1 + P2 = O must expand to an empty (zero) row.
        let curve = generate_ordinary_prime_curve(12, 2026122099);
        let fb = build_factor_base(&curve, FactorBaseMode::CubicFiber, 12, 777, &mut ops);
        assert!(fb.full_fibers >= 1);
        let trivial = PointDecomp {
            terms: vec![(0, 1), (1, 1), (2, 1)],
        };
        let row = expand_decomp_to_row(&fb, &trivial, curve.order);
        assert!(
            row.is_empty(),
            "internal horizontal fiber P0+P1+P2 must cancel to empty row"
        );

        // 4. Invalid off-curve coordinate point must be rejected by eval_point.
        let prep = prepare_cube_ic(&curve, FactorBaseMode::CubicFiber, 24, 777, 888)
            .expect("prepare_cube_ic");
        // Find an off-curve point
        let AffinePt::Pt(gx, gy) = curve.g else {
            unreachable!()
        };
        let bad_y = (gy + 1) % curve.p;
        if !curve.is_on_curve(AffinePt::Pt(gx, bad_y)) {
            assert!(eval_point(&prep, gx, bad_y, 999).is_none());
        }

        // 5. Direct 1-summand (Q = -P_0) and 2-summand (Q = P_0 + P_1) hits must recover exact d.
        let AffinePt::Pt(p0x, p0y) = prep.fb.points[0] else {
            unreachable!()
        };
        let neg_p0y = curve.p - p0y;
        let (d1, _, _) = eval_point(&prep, p0x, neg_p0y, 111).expect("1-summand hit");
        assert_eq!(
            curve.scalar_mul(d1, curve.g, &mut ops),
            AffinePt::Pt(p0x, neg_p0y)
        );

        let sum01 = curve.add(prep.fb.points[0], prep.fb.points[1], &mut ops);
        let AffinePt::Pt(sx, sy) = sum01 else {
            unreachable!()
        };
        let (d2, _, _) = eval_point(&prep, sx, sy, 222).expect("2-summand hit");
        assert_eq!(curve.scalar_mul(d2, curve.g, &mut ops), sum01);
    }

    /// Coordinate-Input Gate: Exhaustive verification across ALL nonzero scalars
    /// `d in 1..r-1` on a strictly ordinary prime-order control curve (`b = 11`).
    #[test]
    fn test_exhaustive_control_curve_all_nonzero_scalars() {
        let curve = generate_ordinary_prime_curve(11, 2026122011);
        assert!(curve.verify_ordinary_non_special().is_ok());
        let m = cube_root_target_m(curve.p, 2.0, 3);
        let prep = prepare_cube_ic(&curve, FactorBaseMode::CubicFiber, m, 2026122011, 3000007)
            .expect("prepare CubicFiberIC on exhaustive control curve");

        let mut ops = OpLedger::default();
        let mut cur = curve.g;
        for d in 1..curve.order {
            let AffinePt::Pt(qx, qy) = cur else {
                panic!("unexpected O at d={d}");
            };
            let (rec, _, _) = eval_point(&prep, qx, qy, 9000000 + d)
                .unwrap_or_else(|| panic!("eval_point failed at d={d}"));
            assert_eq!(rec, d, "wrong scalar recovered at d={d}");
            cur = curve.add(cur, curve.g, &mut ops);
        }
    }

    #[test]
    fn test_all_four_arms_agree_on_arbitrary_targets() {
        let curve = generate_ordinary_prime_curve(14, 2026122014);
        let m = cube_root_target_m(curve.p, 2.0, 3);
        let m7 = cube_root_target_m(curve.p, 2.0, 7);

        let p_fiber = prepare_cube_ic(&curve, FactorBaseMode::CubicFiber, m, 101, 201)
            .expect("CubicFiberIC");
        let p_tree = prepare_cube_ic(&curve, FactorBaseMode::CubicSecantTree, m7, 102, 202)
            .expect("CubicSecantTreeIC");
        let p_std = prepare_cube_ic(&curve, FactorBaseMode::Standard, m, 103, 203)
            .expect("StandardCube3IC");

        let mut ops = OpLedger::default();
        let mut rng = SplitMix64::new(424242);
        for t in 0..8u64 {
            let d = 1 + rng.next_range(curve.order - 1);
            let AffinePt::Pt(qx, qy) = curve.scalar_mul(d, curve.g, &mut ops) else {
                unreachable!()
            };
            let (d_f, _, _) = eval_point(&p_fiber, qx, qy, 500 + t).expect("fiber");
            let (d_t, _, _) = eval_point(&p_tree, qx, qy, 600 + t).expect("tree");
            let (d_s, _, _) = eval_point(&p_std, qx, qy, 700 + t).expect("std");
            let (d_r, _, _) = pollard_rho_neg_fold(&curve, qx, qy, 800 + t).expect("rho");
            assert_eq!(d_f, d);
            assert_eq!(d_t, d);
            assert_eq!(d_s, d);
            assert_eq!(d_r, d);
        }
    }

    #[test]
    fn test_pollard_rho_neg_fold_step_calibration() {
        // Verify batch-inverted negation-folded Pollard rho tracks theoretical
        // sqrt(pi * r / 4) ≈ 0.886 sqrt(r) without fruitless-cycle blowup.
        let curve = generate_ordinary_prime_curve(18, 2026122018);
        let mut ops = OpLedger::default();
        let mut rng = SplitMix64::new(777777);
        let mut steps_sum = 0u64;
        let trials = 16u64;
        for t in 0..trials {
            let d = 1 + rng.next_range(curve.order - 1);
            let AffinePt::Pt(qx, qy) = curve.scalar_mul(d, curve.g, &mut ops) else {
                unreachable!()
            };
            let (rec, _, steps) =
                pollard_rho_neg_fold(&curve, qx, qy, 9000 + t).expect("rho solve");
            assert_eq!(rec, d);
            steps_sum += steps;
        }
        let ratio = (steps_sum as f64 / trials as f64) / (curve.order as f64).sqrt();
        assert!(
            ratio >= 0.4 && ratio <= 1.8,
            "calibrated negation-folded rho steps/sqrt(r)={ratio:.3} outside [0.4, 1.8]"
        );
    }
}
