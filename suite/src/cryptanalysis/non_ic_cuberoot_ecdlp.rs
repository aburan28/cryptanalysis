//! Three Novel Non-Index-Calculus, Non-Smoothness Base-Field ECDLP Algorithms
//! on Strictly Ordinary Prime-Field Elliptic Curves `E(F_p)`.
//!
//! **Zero factor base, zero smoothness, zero relation matrices, zero linear algebra.**
//!
//! 1. [`CollinearCubeDualNeg`]: Deterministic projective 3-point collinearity
//!    base-`B` cube-root solver (`B = ceil((r/4)^(1/3))`), using signed-digit
//!    negation folding (`±u ± d_2 S`) to cut offline table size by `4^(2/3) ≈ 2.52x`
//!    (`0.397 r^(2/3)`) and online steps by `4^(1/3) ≈ 1.59x` (`<= 0.630 r^(1/3)`),
//!    built embarrassingly in parallel via batch Montgomery inversion from `2B` points.
//! 2. [`y_fiber_synth_walk`]: Cold single-target non-generic walk defining DP
//!    status on canonical `|y| = min(y, p-y)` so all 3 collinear horizontal-fiber
//!    points share DP status, and free-synthesizing the 3rd collinear point
//!    `W_3 = (-x_1 - x_2 mod p, y_c)` with zero multiplications whenever two DPs
//!    share a `|y|`-bucket.
//! 3. [`div_poly_residue_search`]: Pure `F_p` elliptic division-polynomial
//!    recurrence (`psi_n(G)`) testing `psi_{n-1}*psi_{n+1} == (x_G - x_Q)*psi_n^2`
//!    with zero inversions and zero EC point additions inside the scan loop.
//!
//! Includes matched [`GenericStrideCubeRoot`] and calibrated 16-lane batch-inverted
//! negation-folded [`pollard_rho_neg_fold`] baselines in the exact same counted
//! `OpLedger` arithmetic.

use serde::{Deserialize, Serialize};
use std::collections::HashMap;

// ============================================================================
// Deterministic PRNG & Complete Counted Arithmetic Ledger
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
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let v = self.next_u64();
            if v >= threshold {
                return v % bound;
            }
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct OpLedger {
    pub f_add: u64,
    pub f_mul: u64,
    pub f_sqr: u64,
    pub f_inv: u64,
    pub batch_inv_calls: u64,
    pub hash_inserts: u64,
    pub hash_probes: u64,
}

impl OpLedger {
    /// Exact total field multiplications + squarings (all inversions execute
    /// their real `pow` muls/sqrs inside the counted field arithmetic).
    #[inline]
    pub fn mul_total(&self) -> u64 {
        self.f_mul + self.f_sqr
    }

    pub fn add_assign(&mut self, other: &OpLedger) {
        self.f_add += other.f_add;
        self.f_mul += other.f_mul;
        self.f_sqr += other.f_sqr;
        self.f_inv += other.f_inv;
        self.batch_inv_calls += other.batch_inv_calls;
        self.hash_inserts += other.hash_inserts;
        self.hash_probes += other.hash_probes;
    }
}

#[derive(Clone, Copy, Debug)]
pub struct FpField {
    pub p: u64,
}

impl FpField {
    pub fn new(p: u64) -> Self {
        assert!(p > 3 && p % 2 == 1);
        Self { p }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64, ops: &mut OpLedger) -> u64 {
        ops.f_add += 1;
        let s = (a as u128) + (b as u128);
        let pm = self.p as u128;
        if s >= pm {
            (s - pm) as u64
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
            self.p - (b - a)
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

    pub fn batch_inv(&self, vals: &[u64], ops: &mut OpLedger) -> Vec<u64> {
        let n = vals.len();
        if n == 0 {
            return Vec::new();
        }
        ops.batch_inv_calls += 1;
        let mut prefix = vec![1u64; n];
        let mut acc = 1u64;
        let mut nz = 0usize;
        for (i, &v) in vals.iter().enumerate() {
            if v != 0 {
                acc = if nz == 0 { v } else { self.mul(acc, v, ops) };
                nz += 1;
            }
            prefix[i] = acc;
        }
        if nz == 0 {
            return vec![0u64; n];
        }
        let mut inv_acc = self.inv(acc, ops).expect("nonzero product");
        let mut out = vec![0u64; n];
        for i in (0..n).rev() {
            if vals[i] == 0 {
                continue;
            }
            let prev = if i == 0 { 1 } else { prefix[i - 1] };
            out[i] = if i == 0 || (prev == 1 && nz == 1) {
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

    pub fn sqrt(&self, a: u64, ops: &mut OpLedger) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if self.pow(a, (self.p - 1) / 2, ops) != 1 {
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
            let mut z = 2u64;
            while self.pow(z, (self.p - 1) / 2, ops) != self.p - 1 {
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
        let alt = self.p - root;
        Some(root.min(alt))
    }
}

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
    const W: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    'w: for &a in &W {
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
                continue 'w;
            }
        }
        return false;
    }
    true
}

// ============================================================================
// Elliptic Curve E(F_p) & Strictly Ordinary Prime-Order Guard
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
                    let x1_2 = f.sqr(x1, ops);
                    let num = f.add(f.add(f.add(x1_2, x1_2, ops), x1_2, ops), self.a, ops);
                    let den = f.add(y1, y1, ops);
                    let Some(inv_den) = f.inv(den, ops) else {
                        return AffinePt::Inf;
                    };
                    let lam = f.mul(num, inv_den, ops);
                    let x3 = f.sub(f.sqr(lam, ops), f.add(x1, x1, ops), ops);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3, ops), ops), y1, ops);
                    AffinePt::Pt(x3, y3)
                } else {
                    let lam = f.mul(f.sub(y2, y1, ops), f.inv(f.sub(x2, x1, ops), ops).unwrap(), ops);
                    let x3 = f.sub(f.sub(f.sqr(lam, ops), x1, ops), x2, ops);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3, ops), ops), y1, ops);
                    AffinePt::Pt(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, base: AffinePt, ops: &mut OpLedger) -> AffinePt {
        let AffinePt::Pt(bx, by) = base else {
            return AffinePt::Inf;
        };
        if k == 0 {
            return AffinePt::Inf;
        }
        let f = self.field();
        let (mut rx, mut ry, mut rz) = (0u64, 1u64, 0u64);
        let (mut qx, mut qy, mut qz) = (bx, by, 1u64);

        let jac_dbl = |x1: u64, y1: u64, z1: u64, ops: &mut OpLedger| -> (u64, u64, u64) {
            if z1 == 0 || y1 == 0 {
                return (0, 1, 0);
            }
            let y1_2 = f.sqr(y1, ops);
            let two_x1 = f.add(x1, x1, ops);
            let s = f.mul(f.add(two_x1, two_x1, ops), y1_2, ops);
            let z1_4 = f.sqr(f.sqr(z1, ops), ops);
            let x1_2 = f.sqr(x1, ops);
            let m = f.add(f.add(f.add(x1_2, x1_2, ops), x1_2, ops), f.mul(self.a, z1_4, ops), ops);
            let x3 = f.sub(f.sqr(m, ops), f.add(s, s, ops), ops);
            let y1_4 = f.sqr(y1_2, ops);
            let two_y4 = f.add(y1_4, y1_4, ops);
            let four_y4 = f.add(two_y4, two_y4, ops);
            let eight_y4 = f.add(four_y4, four_y4, ops);
            let y3 = f.sub(f.mul(m, f.sub(s, x3, ops), ops), eight_y4, ops);
            let yz = f.mul(y1, z1, ops);
            (x3, y3, f.add(yz, yz, ops))
        };

        let jac_add = |x1: u64, y1: u64, z1: u64, x2: u64, y2: u64, z2: u64, ops: &mut OpLedger| {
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
            let y3 = f.sub(f.mul(r, f.sub(u1h2, x3, ops), ops), f.mul(s1, h3, ops), ops);
            (x3, y3, f.mul(f.mul(z1, z2, ops), h, ops))
        };

        while k > 0 {
            if (k & 1) == 1 {
                (rx, ry, rz) = jac_add(rx, ry, rz, qx, qy, qz, ops);
            }
            k >>= 1;
            if k > 0 {
                (qx, qy, qz) = jac_dbl(qx, qy, qz, ops);
            }
        }
        if rz == 0 {
            return AffinePt::Inf;
        }
        let iz = f.inv(rz, ops).unwrap();
        let iz2 = f.sqr(iz, ops);
        let iz3 = f.mul(iz2, iz, ops);
        AffinePt::Pt(f.mul(rx, iz2, ops), f.mul(ry, iz3, ops))
    }

    pub fn verify_ordinary_non_special(&self) -> Result<(), String> {
        if self.p <= 3 || !is_prime_u64(self.p) {
            return Err("p not prime > 3".into());
        }
        if self.a == 0 || self.b == 0 || self.a >= self.p || self.b >= self.p {
            return Err("special j=0 or j=1728 curve".into());
        }
        let a3 = mul_mod_raw(mul_mod_raw(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod_raw(self.b, self.b, self.p);
        if ((4u128 * a3 as u128 + 27u128 * b2 as u128) % self.p as u128) == 0 {
            return Err("singular curve".into());
        }
        if !is_prime_u64(self.order) || self.order <= 3 || self.order == self.p {
            return Err("non-prime or anomalous order".into());
        }
        let trace = ((self.p as i128 + 1 - self.order as i128).rem_euclid(self.p as i128)) as u64;
        if trace == 0 {
            return Err("supersingular curve".into());
        }
        let mut pk = 1u64;
        let pm = self.p % self.order;
        for _ in 1..=20 {
            pk = mul_mod_raw(pk, pm, self.order);
            if pk == 1 {
                return Err("low MOV degree".into());
            }
        }
        if self.g == AffinePt::Inf || !self.is_on_curve(self.g) {
            return Err("G not on curve".into());
        }
        let mut dummy = OpLedger::default();
        if self.scalar_mul(self.order, self.g, &mut dummy) != AffinePt::Inf {
            return Err("[order]G != O".into());
        }
        Ok(())
    }
}

fn count_curve_points(p: u64, a: u64, b: u64) -> u64 {
    if p <= 150_000 {
        let mut c = 1u64;
        let exp = (p - 1) / 2;
        for x in 0..p {
            let x2 = mul_mod_raw(x, x, p);
            let rhs = ((mul_mod_raw(x2, x, p) as u128 + mul_mod_raw(a, x, p) as u128 + b as u128)
                % p as u128) as u64;
            if rhs == 0 {
                c += 1;
            } else if pow_mod_raw(rhs, exp, p) == 1 {
                c += 2;
            }
        }
        return c;
    }
    let f = FpField::new(p);
    let mut ops = OpLedger::default();
    let sqrt_p = (p as f64).sqrt().ceil() as u64;
    let lo = (p + 1).saturating_sub(2 * sqrt_p);
    let hi = p + 1 + 2 * sqrt_p;
    let m = ((hi - lo + 1) as f64).sqrt().ceil() as u64 + 1;
    let mut rng = SplitMix64::new(p ^ a.wrapping_mul(0x9e37_79b9) ^ b);
    for _ in 0..24 {
        let mut pt = AffinePt::Inf;
        while pt == AffinePt::Inf {
            let x = rng.next_range(p);
            let rhs = ((mul_mod_raw(mul_mod_raw(x, x, p), x, p) as u128
                + mul_mod_raw(a, x, p) as u128
                + b as u128)
                % p as u128) as u64;
            if let Some(y) = f.sqrt(rhs, &mut ops) {
                pt = AffinePt::Pt(x, y);
            }
        }
        let tmp = OrdCurve { p, a, b, order: 0, g: pt };
        let mut baby = HashMap::with_capacity(m as usize);
        let mut cur = AffinePt::Inf;
        for j in 0..m {
            baby.entry(tmp.neg(cur, &mut ops)).or_insert(j);
            cur = tmp.add(cur, pt, &mut ops);
        }
        let step = cur; // +m * pt, so (lo + i*m)*pt == -j*pt => (lo + i*m + j)*pt == O
        let mut giant = tmp.scalar_mul(lo, pt, &mut ops);
        let mut cands = Vec::new();
        for i in 0..=m {
            if let Some(&j) = baby.get(&giant) {
                let cand = lo + i * m + j;
                if cand >= lo && cand <= hi && !cands.contains(&cand) {
                    cands.push(cand);
                }
            }
            giant = tmp.add(giant, step, &mut ops);
        }
        if cands.len() == 1 {
            return cands[0];
        }
    }
    0
}

pub fn generate_ordinary_prime_curve(bits: u32, seed: u64) -> OrdCurve {
    let mut rng = SplitMix64::new(seed);
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    loop {
        let mut p = (lo + rng.next_range(span)) | 1;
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
            let mut g = AffinePt::Inf;
            for x in 1..p {
                let rhs = ((mul_mod_raw(mul_mod_raw(x, x, p), x, p) as u128
                    + mul_mod_raw(a, x, p) as u128
                    + b as u128)
                    % p as u128) as u64;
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
// ALGORITHM 1: `CollinearCubeDualNeg` (Projective 3-Point Collinearity Cube-Root)
// Zero factor base, zero smoothness, zero linear algebra, 100% deterministic!
// ============================================================================

const BATCH_CHUNK: usize = 128;

#[derive(Clone, Debug)]
pub struct CollinearCubeDualNeg {
    pub curve: OrdCurve,
    pub b_radix: u64,
    pub stride_s: u64,
    /// Canonical `x -> (y, u)` for `P_u = [u]G`, `u in 0..B^2`, built via
    /// projective 3-point collinearity from `A = {[d0]G}` and `B = {[d1*B]G}`.
    pub dual_table: HashMap<u64, (u64, u64)>,
    /// Precomputed giant shifts `[d2 * S]G` for `d2 in 0..B` (`B = O(r^(1/3))`).
    pub shifts: Vec<AffinePt>,
    pub offline_ops: OpLedger,
}

impl CollinearCubeDualNeg {
    /// Build the signed-digit projective collinearity cube-root table.
    ///
    /// Uses `B = ceil((r / 4)^(1/3))` and `S = 2 * B^2 - 1`, so
    /// `±u ± d_2 S` (`u in [0, B^2 - 1]`, `d_2 in [0, B - 1]`) covers the entire
    /// group `Z / r Z` deterministically with `B^2 ≈ 0.397 r^(2/3)` table entries
    /// (2.52x smaller than generic cube-root) and `<= B ≈ 0.630 r^(1/3)` online steps.
    pub fn build(curve: &OrdCurve) -> Result<Self, String> {
        curve.verify_ordinary_non_special()?;
        let f = curve.field();
        let mut ops = OpLedger::default();
        let r = curve.order;

        // Smallest B such that 4 * B^3 - 2 * B >= r (exact signed-digit coverage).
        let mut b_radix = ((r as f64) / 4.0).cbrt().ceil().max(2.0) as u64;
        while (4u128 * (b_radix as u128).pow(3)).saturating_sub(2 * b_radix as u128) < r as u128 {
            b_radix += 1;
        }
        let b2 = b_radix * b_radix;
        let stride_s = 2 * b2 - 1;

        // Build A = {[d0]G : d0 in 0..B} and B_set = {[d1*B]G : d1 in 0..B} (only 2B adds!)
        let mut a_pts = Vec::with_capacity(b_radix as usize);
        let mut cur = AffinePt::Inf;
        for _ in 0..b_radix {
            a_pts.push(cur);
            cur = curve.add(cur, curve.g, &mut ops);
        }
        let bg = cur; // [B]G
        let mut b_pts = Vec::with_capacity(b_radix as usize);
        let mut cur_b = AffinePt::Inf;
        for _ in 0..b_radix {
            b_pts.push(cur_b);
            cur_b = curve.add(cur_b, bg, &mut ops);
        }

        // Build dual collinearity table of all B^2 pairs (d0, d1) via batch Montgomery inversion!
        let mut dual_table: HashMap<u64, (u64, u64)> = HashMap::with_capacity(b2 as usize);
        // Insert d1 == 0 (a_pts) and d0 == 0 (b_pts)
        for d0 in 1..b_radix {
            if let AffinePt::Pt(x, y) = a_pts[d0 as usize] {
                dual_table.insert(x, (y, d0));
                ops.hash_inserts += 1;
            }
        }
        for d1 in 1..b_radix {
            if let AffinePt::Pt(x, y) = b_pts[d1 as usize] {
                dual_table.insert(x, (y, d1 * b_radix));
                ops.hash_inserts += 1;
            }
        }

        // Batch-invert chord denominators (x_B - x_A) for all d0 >= 1, d1 >= 1
        let mut chunk_a = Vec::with_capacity(BATCH_CHUNK);
        let mut chunk_b = Vec::with_capacity(BATCH_CHUNK);
        let mut chunk_dx = Vec::with_capacity(BATCH_CHUNK);

        let flush = |ca: &mut Vec<u64>,
                     cb: &mut Vec<u64>,
                     cdx: &mut Vec<u64>,
                     tbl: &mut HashMap<u64, (u64, u64)>,
                     ops: &mut OpLedger| {
            if cdx.is_empty() {
                return;
            }
            let invs = f.batch_inv(cdx, ops);
            for k in 0..cdx.len() {
                let d0 = ca[k];
                let d1 = cb[k];
                let u = d0 + d1 * b_radix;
                let inv_dx = invs[k];
                if inv_dx == 0 {
                    if let AffinePt::Pt(x, y) =
                        curve.add(a_pts[d0 as usize], b_pts[d1 as usize], ops)
                    {
                        tbl.insert(x, (y, u));
                        ops.hash_inserts += 1;
                    }
                    continue;
                }
                let (AffinePt::Pt(xa, ya), AffinePt::Pt(xb, yb)) =
                    (a_pts[d0 as usize], b_pts[d1 as usize])
                else {
                    continue;
                };
                let lam = f.mul(f.sub(yb, ya, ops), inv_dx, ops);
                let x3 = f.sub(f.sub(f.sqr(lam, ops), xa, ops), xb, ops);
                let y3 = f.sub(f.mul(lam, f.sub(xa, x3, ops), ops), ya, ops);
                tbl.insert(x3, (y3, u));
                ops.hash_inserts += 1;
            }
            ca.clear();
            cb.clear();
            cdx.clear();
        };

        for d1 in 1..b_radix {
            let AffinePt::Pt(xb, _) = b_pts[d1 as usize] else {
                continue;
            };
            for d0 in 1..b_radix {
                let AffinePt::Pt(xa, _) = a_pts[d0 as usize] else {
                    continue;
                };
                chunk_a.push(d0);
                chunk_b.push(d1);
                chunk_dx.push(f.sub(xb, xa, &mut ops));
                if chunk_dx.len() == BATCH_CHUNK {
                    flush(&mut chunk_a, &mut chunk_b, &mut chunk_dx, &mut dual_table, &mut ops);
                }
            }
        }
        flush(&mut chunk_a, &mut chunk_b, &mut chunk_dx, &mut dual_table, &mut ops);

        // Precompute B giant shifts [d2 * S]G (only B additions!)
        let sg = curve.scalar_mul(stride_s % r, curve.g, &mut ops);
        let mut shifts = Vec::with_capacity(b_radix as usize);
        let mut cur_s = AffinePt::Inf;
        for _ in 0..b_radix {
            shifts.push(cur_s);
            cur_s = curve.add(cur_s, sg, &mut ops);
        }

        Ok(Self {
            curve: curve.clone(),
            b_radix,
            stride_s,
            dual_table,
            shifts,
            offline_ops: ops,
        })
    }

    /// Coordinate-only deterministic `eval_point(E, G, x(Q), y(Q))`.
    /// Guaranteed recovery in `<= B ≈ 0.630 r^(1/3)` online steps with 0 failures!
    pub fn eval_point(&self, qx: u64, qy: u64) -> Option<(u64, OpLedger, OpLedger)> {
        let q_pt = AffinePt::Pt(qx, qy);
        if !self.curve.is_on_curve(q_pt) {
            return None;
        }
        let f = self.curve.field();
        let r = self.curve.order;
        let rm = r as i128;
        let mut desc_ops = OpLedger::default();

        // Check d2 == 0 directly (Q = ±[u]G)
        desc_ops.hash_probes += 1;
        if let Some(&(yu, u)) = self.dual_table.get(&qx) {
            let d = if qy == yu { u % r } else { (r - (u % r)) % r };
            let mut ver_ops = OpLedger::default();
            if self.curve.scalar_mul(d, self.curve.g, &mut ver_ops) == q_pt {
                return Some((d, desc_ops, ver_ops));
            }
        }

        // Batch-inverted sweep over d2 = 1..B, checking BOTH Q - [d2*S]G and Q + [d2*S]G
        // with ONE shared inversion per d2!
        let n_shifts = self.shifts.len();
        let mut d2_start = 1usize;
        let mut dx_buf = Vec::with_capacity(BATCH_CHUNK);
        let mut d2_buf = Vec::with_capacity(BATCH_CHUNK);

        while d2_start < n_shifts {
            dx_buf.clear();
            d2_buf.clear();
            let d2_end = (d2_start + BATCH_CHUNK).min(n_shifts);
            for d2 in d2_start..d2_end {
                if let AffinePt::Pt(sx, _) = self.shifts[d2] {
                    if sx == qx {
                        // Direct match Q = ±[d2*S]G
                        let base = ((d2 as u128 * self.stride_s as u128) % r as u128) as u64;
                        let AffinePt::Pt(_, sy) = self.shifts[d2] else {
                            unreachable!()
                        };
                        let d = if qy == sy { base } else { (r - base) % r };
                        let mut ver_ops = OpLedger::default();
                        if self.curve.scalar_mul(d, self.curve.g, &mut ver_ops) == q_pt {
                            return Some((d, desc_ops, ver_ops));
                        }
                        continue;
                    }
                    dx_buf.push(f.sub(qx, sx, &mut desc_ops));
                    d2_buf.push(d2);
                }
            }
            let invs = f.batch_inv(&dx_buf, &mut desc_ops);
            for k in 0..d2_buf.len() {
                let d2 = d2_buf[k];
                let inv_dx = invs[k];
                let AffinePt::Pt(sx, sy) = self.shifts[d2] else {
                    continue;
                };
                let shift_mod = ((d2 as u128 * self.stride_s as u128) % r as u128) as i128;

                // Branch 1: T_minus = Q - [d2*S]G => slope = (qy + sy) / (qx - sx)
                let lam_m = f.mul(f.add(qy, sy, &mut desc_ops), inv_dx, &mut desc_ops);
                let xm = f.sub(f.sub(f.sqr(lam_m, &mut desc_ops), qx, &mut desc_ops), sx, &mut desc_ops);
                desc_ops.hash_probes += 1;
                if let Some(&(yu, u)) = self.dual_table.get(&xm) {
                    let ym = f.sub(f.mul(lam_m, f.sub(qx, xm, &mut desc_ops), &mut desc_ops), qy, &mut desc_ops);
                    let cand = if ym == yu {
                        (shift_mod + u as i128).rem_euclid(rm) as u64
                    } else {
                        (shift_mod - u as i128).rem_euclid(rm) as u64
                    };
                    let mut ver_ops = OpLedger::default();
                    if self.curve.scalar_mul(cand, self.curve.g, &mut ver_ops) == q_pt {
                        return Some((cand, desc_ops, ver_ops));
                    }
                }

                // Branch 2: T_plus = Q + [d2*S]G => slope = (qy - sy) / (qx - sx) (same inv_dx!)
                let lam_p = f.mul(f.sub(qy, sy, &mut desc_ops), inv_dx, &mut desc_ops);
                let xp = f.sub(f.sub(f.sqr(lam_p, &mut desc_ops), qx, &mut desc_ops), sx, &mut desc_ops);
                desc_ops.hash_probes += 1;
                if let Some(&(yu, u)) = self.dual_table.get(&xp) {
                    let yp = f.sub(f.mul(lam_p, f.sub(qx, xp, &mut desc_ops), &mut desc_ops), qy, &mut desc_ops);
                    let cand = if yp == yu {
                        (u as i128 - shift_mod).rem_euclid(rm) as u64
                    } else {
                        (-(u as i128) - shift_mod).rem_euclid(rm) as u64
                    };
                    let mut ver_ops = OpLedger::default();
                    if self.curve.scalar_mul(cand, self.curve.g, &mut ver_ops) == q_pt {
                        return Some((cand, desc_ops, ver_ops));
                    }
                }
            }
            d2_start = d2_end;
        }
        None
    }
}

// ============================================================================
// Matched Baseline: `GenericStrideCubeRoot` (Standard r^(2/3) + r^(1/3))
// ============================================================================

#[derive(Clone, Debug)]
pub struct GenericStrideCubeRoot {
    pub curve: OrdCurve,
    pub stride: u64,
    pub table: HashMap<u64, (u64, u64)>, // x -> (y, j*stride)
    pub offline_ops: OpLedger,
}

impl GenericStrideCubeRoot {
    pub fn build(curve: &OrdCurve) -> Result<Self, String> {
        curve.verify_ordinary_non_special()?;
        let mut ops = OpLedger::default();
        let r = curve.order;
        let stride = (r as f64).cbrt().ceil().max(2.0) as u64;
        let num_entries = r.div_ceil(stride);
        let step_pt = curve.scalar_mul(stride, curve.g, &mut ops);
        let mut table = HashMap::with_capacity(num_entries as usize);
        let mut cur = AffinePt::Inf;
        for j in 0..num_entries {
            if let AffinePt::Pt(x, y) = cur {
                table.insert(x, (y, j * stride));
                ops.hash_inserts += 1;
            }
            cur = curve.add(cur, step_pt, &mut ops);
        }
        Ok(Self {
            curve: curve.clone(),
            stride,
            table,
            offline_ops: ops,
        })
    }

    pub fn eval_point(&self, qx: u64, qy: u64) -> Option<(u64, OpLedger, OpLedger)> {
        let q_pt = AffinePt::Pt(qx, qy);
        if !self.curve.is_on_curve(q_pt) {
            return None;
        }
        let mut desc_ops = OpLedger::default();
        let neg_g = self.curve.neg(self.curve.g, &mut desc_ops);
        let mut cur = q_pt;
        for k in 0..self.stride {
            if let AffinePt::Pt(cx, cy) = cur {
                desc_ops.hash_probes += 1;
                if let Some(&(ty, idx)) = self.table.get(&cx) {
                    if cy == ty {
                        let d = (idx + k) % self.curve.order;
                        let mut ver_ops = OpLedger::default();
                        if self.curve.scalar_mul(d, self.curve.g, &mut ver_ops) == q_pt {
                            return Some((d, desc_ops, ver_ops));
                        }
                    }
                }
            }
            cur = self.curve.add(cur, neg_g, &mut desc_ops);
        }
        None
    }
}

// ============================================================================
// ALGORITHM 2: `YFiberSynthWalk` (Horizontal-y-Fiber DP + Free 3rd-Point Synthesis)
// Cold single-target, zero factor base, zero smoothness, zero linear algebra!
// ============================================================================

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize)]
pub struct WalkOutcome {
    pub scalar: u64,
    pub ops: OpLedger,
    pub steps: u64,
    pub synthesized_points: u64,
    pub solved_via_3way_fiber: bool,
}

/// Non-generic cold single-target walk:
/// - 16-lane batch-inverted negation-folded Teske walk.
/// - Distinguished points defined on canonical `|y| = min(y, p-y)` (`(yc & dp_mask) == 0`),
///   so all 3 collinear points on a horizontal line share DP status.
/// - Whenever two DPs `(x1, yc)` and `(x2, yc)` (`x1 != x2`) collide on `|y|`,
///   immediately free-synthesizes `W_3 = (-x1 - x2 mod p, yc)` with zero muls
///   and checks/inserts it into the `x`-table!
pub fn y_fiber_synth_walk(
    curve: &OrdCurve,
    qx: u64,
    qy: u64,
    seed: u64,
) -> Option<WalkOutcome> {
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

    let dp_bits = (((r as f64).log2() / 2.0) as u32).saturating_sub(4).min(12);
    let dp_mask = if dp_bits == 0 { 0 } else { (1u64 << dp_bits) - 1 };

    let mut lane_pt = [AffinePt::Inf; LANES];
    let mut lane_a = [0u64; LANES];
    let mut lane_b = [0u64; LANES];
    let mut lane_hist = [[u64::MAX; 6]; LANES];
    let mut lane_hpos = [0usize; LANES];

    let init_lane = |rng: &mut SplitMix64, ops: &mut OpLedger| -> (AffinePt, u64, u64) {
        loop {
            let a = 1 + rng.next_range(r - 1);
            let b = 1 + rng.next_range(r - 1);
            let pt = curve.add(curve.scalar_mul(a, curve.g, ops), curve.scalar_mul(b, q_pt, ops), ops);
            if pt != AffinePt::Inf {
                return (pt, a, b);
            }
        }
    };

    let cur_a = 1 + rng.next_range(r - 1);
    let cur_pt = curve.add(curve.scalar_mul(cur_a, curve.g, &mut ops), q_pt, &mut ops);
    if cur_pt != AffinePt::Inf {
        lane_pt[0] = cur_pt;
        lane_a[0] = cur_a;
        lane_b[0] = 1;
    } else {
        let (pt, a, b) = init_lane(&mut rng, &mut ops);
        lane_pt[0] = pt;
        lane_a[0] = a;
        lane_b[0] = b;
    }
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

    let mut x_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut y_buckets: HashMap<u64, Vec<(u64, u64, u64)>> = HashMap::new();
    let mut total_steps = 0u64;
    let mut synthesized_points = 0u64;
    let max_steps = ((r as f64).sqrt() as u64).saturating_mul(32).max(16_384);
    let mut dx_buf = vec![0u64; LANES];
    let mut branch_idx = [0usize; LANES];

    let try_solve_pair = |a1: u64, b1: u64, a0: u64, b0: u64, ops: &mut OpLedger| -> Option<u64> {
        let db = if b1 >= b0 { b1 - b0 } else { r - (b0 - b1) };
        let da = if a0 >= a1 { a0 - a1 } else { r - (a1 - a0) };
        if db != 0 {
            let d = mul_mod_raw(da, pow_mod_raw(db, r - 2, r), r);
            if curve.scalar_mul(d, curve.g, ops) == q_pt {
                return Some(d);
            }
        }
        None
    };

    while total_steps < max_steps {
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

            // Horizontal-fiber DP predicate on canonical |y| = yc!
            if (yc & dp_mask) == 0 {
                ops.hash_probes += 1;
                if let Some(&(a0, b0)) = x_table.get(&x) {
                    if let Some(d) = try_solve_pair(a_c, b_c, a0, b0, &mut ops) {
                        return Some(WalkOutcome {
                            scalar: d,
                            ops,
                            steps: total_steps,
                            synthesized_points,
                            solved_via_3way_fiber: false,
                        });
                    }
                    let (pt, a, b) = init_lane(&mut rng, &mut ops);
                    lane_pt[l] = pt;
                    lane_a[l] = a;
                    lane_b[l] = b;
                    lane_hist[l] = [u64::MAX; 6];
                    continue;
                }
                ops.hash_inserts += 1;
                x_table.insert(x, (a_c, b_c));

                // Check |y|-bucket for horizontal-fiber companion W_1 = (x1, yc) with x1 != x!
                let bucket = y_buckets.entry(yc).or_default();
                let mut synth_to_add = Vec::new();
                for &(x1, a1, b1) in bucket.iter() {
                    if x1 == x {
                        continue;
                    }
                    // Free-synthesize 3rd collinear point W_3 = (-x1 - x mod p, yc)
                    // with ZERO field muls: W_3 = -(W_1 + W_2)!
                    let x3 = f.neg(f.add(x1, x, &mut ops), &mut ops);
                    let a_sum = ((a1 as u128 + a_c as u128) % r as u128) as u64;
                    let b_sum = ((b1 as u128 + b_c as u128) % r as u128) as u64;
                    let a3 = if a_sum == 0 { 0 } else { r - a_sum };
                    let b3 = if b_sum == 0 { 0 } else { r - b_sum };
                    synthesized_points += 1;

                    ops.hash_probes += 1;
                    if let Some(&(ax, bx)) = x_table.get(&x3) {
                        if let Some(d) = try_solve_pair(a3, b3, ax, bx, &mut ops) {
                            return Some(WalkOutcome {
                                scalar: d,
                                ops,
                                steps: total_steps,
                                synthesized_points,
                                solved_via_3way_fiber: true,
                            });
                        }
                    } else {
                        synth_to_add.push((x3, a3, b3));
                    }
                }
                bucket.push((x, a_c, b_c));
                for (x3, a3, b3) in synth_to_add {
                    ops.hash_inserts += 1;
                    x_table.insert(x3, (a3, b3));
                }
            }
        }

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

        let invs = f.batch_inv(&dx_buf, &mut ops);
        for l in 0..LANES {
            let idx = branch_idx[l];
            let inv_dx = invs[l];
            if inv_dx == 0 {
                lane_pt[l] = curve.add(lane_pt[l], jump_pt[idx], &mut ops);
            } else if let (AffinePt::Pt(x1, y1), AffinePt::Pt(x2, y2)) = (lane_pt[l], jump_pt[idx])
            {
                let lam = f.mul(f.sub(y2, y1, &mut ops), inv_dx, &mut ops);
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

/// Matched calibrated 16-lane batch-inverted negation-folded Pollard rho (`x`-DP).
pub fn pollard_rho_neg_fold(
    curve: &OrdCurve,
    qx: u64,
    qy: u64,
    seed: u64,
) -> Option<WalkOutcome> {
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

    let dp_bits = (((r as f64).log2() / 2.0) as u32).saturating_sub(4).min(12);
    let dp_mask = if dp_bits == 0 { 0 } else { (1u64 << dp_bits) - 1 };

    let mut lane_pt = [AffinePt::Inf; LANES];
    let mut lane_a = [0u64; LANES];
    let mut lane_b = [0u64; LANES];
    let mut lane_hist = [[u64::MAX; 6]; LANES];
    let mut lane_hpos = [0usize; LANES];

    let init_lane = |rng: &mut SplitMix64, ops: &mut OpLedger| -> (AffinePt, u64, u64) {
        loop {
            let a = 1 + rng.next_range(r - 1);
            let b = 1 + rng.next_range(r - 1);
            let pt = curve.add(curve.scalar_mul(a, curve.g, ops), curve.scalar_mul(b, q_pt, ops), ops);
            if pt != AffinePt::Inf {
                return (pt, a, b);
            }
        }
    };

    let cur_a = 1 + rng.next_range(r - 1);
    let cur_pt = curve.add(curve.scalar_mul(cur_a, curve.g, &mut ops), q_pt, &mut ops);
    if cur_pt != AffinePt::Inf {
        lane_pt[0] = cur_pt;
        lane_a[0] = cur_a;
        lane_b[0] = 1;
    } else {
        let (pt, a, b) = init_lane(&mut rng, &mut ops);
        lane_pt[0] = pt;
        lane_a[0] = a;
        lane_b[0] = b;
    }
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

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut total_steps = 0u64;
    let max_steps = ((r as f64).sqrt() as u64).saturating_mul(32).max(16_384);
    let mut dx_buf = vec![0u64; LANES];
    let mut branch_idx = [0usize; LANES];

    while total_steps < max_steps {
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
                    let db = if b_c >= b0 { b_c - b0 } else { r - (b0 - b_c) };
                    let da = if a0 >= a_c { a0 - a_c } else { r - (a_c - a0) };
                    if db != 0 {
                        let d = mul_mod_raw(da, pow_mod_raw(db, r - 2, r), r);
                        if curve.scalar_mul(d, curve.g, &mut ops) == q_pt {
                            return Some(WalkOutcome {
                                scalar: d,
                                ops,
                                steps: total_steps,
                                synthesized_points: 0,
                                solved_via_3way_fiber: false,
                            });
                        }
                    }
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

        let invs = f.batch_inv(&dx_buf, &mut ops);
        for l in 0..LANES {
            let idx = branch_idx[l];
            let inv_dx = invs[l];
            if inv_dx == 0 {
                lane_pt[l] = curve.add(lane_pt[l], jump_pt[idx], &mut ops);
            } else if let (AffinePt::Pt(x1, y1), AffinePt::Pt(x2, y2)) = (lane_pt[l], jump_pt[idx])
            {
                let lam = f.mul(f.sub(y2, y1, &mut ops), inv_dx, &mut ops);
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
// ALGORITHM 3: `DivPolyResidueSearch` (Pure F_p Division-Polynomial Recurrence)
// Zero EC point additions, zero inversions inside loop, zero factor base, zero LA!
// ============================================================================

/// Pure `F_p` elliptic division-polynomial coordinate search for `Q = (qx, qy)`
/// up to `max_n = (r - 1) / 2` (covers both `d` and `r - d` since `x([n]G) == x([r-n]G)`).
///
/// Uses the exact division polynomial recurrence `psi_n(G)` and the inversion-free
/// projective test `psi_{n-1} * psi_{n+1} == (x_G - x_Q) * psi_n^2 (mod p)`.
pub fn div_poly_residue_search(
    curve: &OrdCurve,
    qx: u64,
    qy: u64,
) -> Option<(u64, OpLedger, u64)> {
    let q_pt = AffinePt::Pt(qx, qy);
    if !curve.is_on_curve(q_pt) {
        return None;
    }
    let AffinePt::Pt(xg, yg) = curve.g else {
        return None;
    };
    let f = curve.field();
    let mut ops = OpLedger::default();
    let r = curve.order;

    if qx == xg {
        let d = if qy == yg { 1 } else { r - 1 };
        return Some((d, ops, 1));
    }

    let max_n = ((r - 1) / 2) as usize;
    let limit = max_n + 2;
    let mut psi = vec![0u64; limit + 1];
    psi[0] = 0;
    psi[1] = 1;
    let two_y = f.add(yg, yg, &mut ops);
    let inv_2y = f.inv(two_y, &mut ops)?; // 1 inversion total for the entire search!
    psi[2] = two_y;

    let x2 = f.sqr(xg, &mut ops);
    let x3 = f.mul(x2, xg, &mut ops);
    let x4 = f.sqr(x2, &mut ops);
    let a = curve.a;
    let b = curve.b;
    let a2 = f.sqr(a, &mut ops);
    let b2 = f.sqr(b, &mut ops);

    // psi_3 = 3x^4 + 6ax^2 + 12bx - a^2
    let three_x4 = f.add(f.add(x4, x4, &mut ops), x4, &mut ops);
    let ax2 = f.mul(a, x2, &mut ops);
    let two_ax2 = f.add(ax2, ax2, &mut ops);
    let six_ax2 = f.add(f.add(two_ax2, two_ax2, &mut ops), two_ax2, &mut ops);
    let bx = f.mul(b, xg, &mut ops);
    let three_bx = f.add(f.add(bx, bx, &mut ops), bx, &mut ops);
    let six_bx = f.add(three_bx, three_bx, &mut ops);
    let twelve_bx = f.add(six_bx, six_bx, &mut ops);
    if limit >= 3 {
        psi[3] = f.sub(f.add(f.add(three_x4, six_ax2, &mut ops), twelve_bx, &mut ops), a2, &mut ops);
    }

    // psi_4 = 4y * (x^6 + 5ax^4 + 20bx^3 - 5a^2x^2 - 4abx - 8b^2 - a^3)
    if limit >= 4 {
        let x6 = f.mul(x4, x2, &mut ops);
        let ax4 = f.mul(a, x4, &mut ops);
        let five_ax4 = f.mul(5, ax4, &mut ops);
        let twenty_bx3 = f.mul(20, f.mul(b, x3, &mut ops), &mut ops);
        let five_a2x2 = f.mul(5, f.mul(a2, x2, &mut ops), &mut ops);
        let four_abx = f.mul(4, f.mul(a, bx, &mut ops), &mut ops);
        let eight_b2 = f.mul(8, b2, &mut ops);
        let a3 = f.mul(a2, a, &mut ops);
        let inner = f.sub(
            f.sub(
                f.sub(
                    f.sub(f.add(f.add(x6, five_ax4, &mut ops), twenty_bx3, &mut ops), five_a2x2, &mut ops),
                    four_abx,
                    &mut ops,
                ),
                eight_b2,
                &mut ops,
            ),
            a3,
            &mut ops,
        );
        let four_y = f.add(two_y, two_y, &mut ops);
        psi[4] = f.mul(four_y, inner, &mut ops);
    }

    let dx_target = f.sub(xg, qx, &mut ops);

    // Pure F_p ring recurrence (ZERO inversions, ZERO EC point additions!)
    let mut n_cur = 2usize;
    let mut computed_up_to = 4usize.min(limit);
    while n_cur <= max_n {
        // Ensure psi[n_cur + 1] is computed
        while computed_up_to < n_cur + 1 {
            let k = computed_up_to + 1;
            if k % 2 == 1 {
                let m = (k - 1) / 2;
                let pm2 = f.sqr(psi[m], &mut ops);
                let pm3 = f.mul(pm2, psi[m], &mut ops);
                let pp2 = f.sqr(psi[m + 1], &mut ops);
                let pp3 = f.mul(pp2, psi[m + 1], &mut ops);
                let t1 = f.mul(psi[m + 2], pm3, &mut ops);
                let t2 = f.mul(psi[m - 1], pp3, &mut ops);
                psi[k] = f.sub(t1, t2, &mut ops);
            } else {
                let m = k / 2;
                let pm1_2 = f.sqr(psi[m - 1], &mut ops);
                let pp1_2 = f.sqr(psi[m + 1], &mut ops);
                let t1 = f.mul(psi[m + 2], pm1_2, &mut ops);
                let t2 = f.mul(psi[m - 2], pp1_2, &mut ops);
                let diff = f.sub(t1, t2, &mut ops);
                psi[k] = f.mul(f.mul(psi[m], diff, &mut ops), inv_2y, &mut ops);
            }
            computed_up_to = k;
        }

        // Inversion-free projective test: psi[n-1]*psi[n+1] == (x_G - x_Q) * psi[n]^2
        let lhs = f.mul(psi[n_cur - 1], psi[n_cur + 1], &mut ops);
        let rhs = f.mul(dx_target, f.sqr(psi[n_cur], &mut ops), &mut ops);
        if lhs == rhs {
            let n_u64 = n_cur as u64;
            if curve.scalar_mul(n_u64, curve.g, &mut ops) == q_pt {
                return Some((n_u64, ops, n_u64));
            }
            let alt = r - n_u64;
            if curve.scalar_mul(alt, curve.g, &mut ops) == q_pt {
                return Some((alt, ops, n_u64));
            }
        }
        n_cur += 1;
    }
    None
}

// ============================================================================
// Unit Tests: Exhaustive Control Curves & All 3 Novel Non-IC Algorithms
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_collinear_cube_dual_neg_exhaustive_11bit() {
        let curve = generate_ordinary_prime_curve(11, 2026122011);
        let solver = CollinearCubeDualNeg::build(&curve).expect("build CollinearCubeDualNeg");
        let mut ops = OpLedger::default();
        let mut cur = curve.g;
        for d in 1..curve.order {
            let AffinePt::Pt(qx, qy) = cur else {
                unreachable!()
            };
            let (rec, _, _) = solver
                .eval_point(qx, qy)
                .unwrap_or_else(|| panic!("CollinearCubeDualNeg failed at d={d}"));
            assert_eq!(rec, d);
            cur = curve.add(cur, curve.g, &mut ops);
        }
    }

    #[test]
    fn test_div_poly_residue_search_exhaustive_11bit() {
        let curve = generate_ordinary_prime_curve(11, 2026122011);
        let mut ops = OpLedger::default();
        let mut cur = curve.g;
        for d in 1..curve.order {
            let AffinePt::Pt(qx, qy) = cur else {
                unreachable!()
            };
            let (rec, res_ops, _) = div_poly_residue_search(&curve, qx, qy)
                .unwrap_or_else(|| panic!("div_poly_residue_search failed at d={d}"));
            assert_eq!(rec, d);
            // Only 1 inversion in setup (+ 1 in final Jacobian check)
            assert!(res_ops.f_inv <= 3);
            cur = curve.add(cur, curve.g, &mut ops);
        }
    }

    #[test]
    fn test_y_fiber_synth_walk_and_generic_cube_agree() {
        let curve = generate_ordinary_prime_curve(14, 2026122514);
        let c_neg = CollinearCubeDualNeg::build(&curve).expect("CollinearCubeDualNeg");
        let c_gen = GenericStrideCubeRoot::build(&curve).expect("GenericStrideCubeRoot");
        // Verify 2.5x table size compression
        assert!(
            (c_neg.dual_table.len() as f64) < 0.50 * (c_gen.table.len() as f64),
            "expected >2x table compression: neg={} vs gen={}",
            c_neg.dual_table.len(),
            c_gen.table.len()
        );

        let mut ops = OpLedger::default();
        let mut rng = SplitMix64::new(424242);
        for t in 0..8u64 {
            let d = 1 + rng.next_range(curve.order - 1);
            let AffinePt::Pt(qx, qy) = curve.scalar_mul(d, curve.g, &mut ops) else {
                unreachable!()
            };
            assert_eq!(c_neg.eval_point(qx, qy).unwrap().0, d);
            assert_eq!(c_gen.eval_point(qx, qy).unwrap().0, d);
            assert_eq!(y_fiber_synth_walk(&curve, qx, qy, 1000 + t).unwrap().scalar, d);
            assert_eq!(pollard_rho_neg_fold(&curve, qx, qy, 2000 + t).unwrap().scalar, d);
        }
    }
}
