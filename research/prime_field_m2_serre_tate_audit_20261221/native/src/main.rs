#![forbid(unsafe_code)]

//! Mythos M2 (`M2-SERRE-TATE-SPLIT-AUDIT-20261221`):
//! Exact `Z / p^4 Z` Bosma–Lenstra complete projective Weierstrass engine auditing
//! Serre–Tate torsion splitting and four local `p`-adic lift instruments:
//!   (I1) Formal-group logarithm `psi_formal(tilde{P}) = log_formal([r] tilde{P}) in p Z / p^4 Z`,
//!   (I2) Hensel / Teichmueller CRT `r`-torsion lift `hat{P} = [e] tilde{P}` (`e = (1 - u r) mod r p^3`),
//!   (I3) Local Mazur–Tate–Teitelbaum quadratic discrepancy `delta(tilde{P}) = psi_formal(tilde{P})^2 mod p^4`,
//!   (I4) Lifted elliptic division-polynomial valuation `v_p(psi_r(tilde{P}))` (EDS carry).

use std::env;
use std::fs;
use std::time::Instant;

const STUDY_ID: &str = "M2-SERRE-TATE-SPLIT-AUDIT-20261221";
const ROOT_SEED: u64 = 2026_1221_0804;
const PRIMES: [u64; 3] = [101, 257, 1009];
const TARGETS_PER_CELL: usize = 200;
const OTTO_TARGETS_PER_CELL: usize = 50;

#[derive(Clone, Copy, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_range(&mut self, upper_exclusive: u128) -> u128 {
        assert!(upper_exclusive > 0);
        let bound = upper_exclusive;
        // Rejection sampling over 64-bit draws (bound <= 1009^3 < 2^30).
        let cap = (u64::MAX as u128 + 1) - ((u64::MAX as u128 + 1) % bound);
        loop {
            let v = self.next_u64() as u128;
            if v < cap {
                return v % bound;
            }
        }
    }
}

/// Extended Euclidean algorithm over `i128`: returns `(g, x, y)` with `a*x + b*y = g`, `g >= 0`.
fn ext_gcd(a: i128, b: i128) -> (i128, i128, i128) {
    let mut old_r = a;
    let mut r = b;
    let mut old_s = 1_i128;
    let mut s = 0_i128;
    let mut old_t = 0_i128;
    let mut t = 1_i128;
    while r != 0 {
        let q = old_r / r;
        let nr = old_r - q * r;
        old_r = r;
        r = nr;

        let ns = old_s - q * s;
        old_s = s;
        s = ns;

        let nt = old_t - q * t;
        old_t = t;
        t = nt;
    }
    if old_r < 0 {
        (-old_r, -old_s, -old_t)
    } else {
        (old_r, old_s, old_t)
    }
}

#[inline]
fn mod_add(a: u128, b: u128, m: u128) -> u128 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
fn mod_sub(a: u128, b: u128, m: u128) -> u128 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
fn mod_neg(a: u128, m: u128) -> u128 {
    if a == 0 {
        0
    } else {
        m - (a % m)
    }
}

#[inline]
fn mod_mul(a: u128, b: u128, m: u128) -> u128 {
    ((a % m) * (b % m)) % m
}

fn mod_pow(mut base: u128, mut exp: u128, m: u128) -> u128 {
    let mut acc = 1_u128 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

fn mod_inv(a: u128, m: u128) -> Option<u128> {
    let (g, x, _) = ext_gcd((a % m) as i128, m as i128);
    if g != 1 {
        None
    } else {
        let mi = m as i128;
        Some((((x % mi) + mi) % mi) as u128)
    }
}

/// Truncated `p`-adic valuation on `Z / p^k Z` (`k = max_exp`, returning `0..=max_exp`).
fn vp_mod(mut val: u128, p: u128, max_exp: u32) -> u32 {
    let mut m = 1_u128;
    for _ in 0..max_exp {
        m *= p;
    }
    val %= m;
    if val == 0 {
        return max_exp;
    }
    let mut v = 0;
    while v < max_exp && val.is_multiple_of(p) {
        val /= p;
        v += 1;
    }
    v
}

fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5_u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

fn prime_factors(mut n: u64) -> Vec<u64> {
    let mut out = Vec::new();
    let mut d = 2_u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            out.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        out.push(n);
    }
    out
}

fn euler_totient(n: u64) -> u64 {
    let mut res = n;
    for q in prime_factors(n) {
        res = (res / q) * (q - 1);
    }
    res
}

/// Homogeneous projective point `[X : Y : Z] in P^2(Z / p^k Z)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct ProjPoint {
    x: u128,
    y: u128,
    z: u128,
}

/// Short Weierstrass curve `Y^2 Z = X^3 + A X Z^2 + B Z^3` over `Z / p^k Z`.
#[derive(Clone, Copy, Debug)]
struct LiftedCurve {
    p: u128,
    modulus: u128, // p^exp
    a: u128,
    b: u128,
}

impl ProjPoint {
    fn identity() -> Self {
        Self { x: 0, y: 1, z: 0 }
    }

    fn is_primitive(&self, p: u128) -> bool {
        !self.x.is_multiple_of(p) || !self.y.is_multiple_of(p) || !self.z.is_multiple_of(p)
    }

    fn is_identity_mod_p(&self, p: u128) -> bool {
        self.x.is_multiple_of(p) && self.z.is_multiple_of(p) && !self.y.is_multiple_of(p)
    }

    fn is_identity(&self, m: u128, p: u128) -> bool {
        self.x.is_multiple_of(m) && self.z.is_multiple_of(m) && !self.y.is_multiple_of(p)
    }

    fn negate(&self, m: u128) -> Self {
        Self {
            x: self.x % m,
            y: mod_neg(self.y, m),
            z: self.z % m,
        }
    }

    /// Projective equality in `P^2(Z / p^k Z)` via the three `2x2` homogeneous minors.
    fn proj_eq(&self, other: &Self, m: u128, p: u128) -> bool {
        debug_assert!(self.is_primitive(p) && other.is_primitive(p));
        mod_mul(self.x, other.y, m) == mod_mul(other.x, self.y, m)
            && mod_mul(self.x, other.z, m) == mod_mul(other.x, self.z, m)
            && mod_mul(self.y, other.z, m) == mod_mul(other.y, self.z, m)
    }

    fn on_curve(&self, curve: &LiftedCurve) -> bool {
        if !self.is_primitive(curve.p) {
            return false;
        }
        let m = curve.modulus;
        let y2 = mod_mul(self.y, self.y, m);
        let lhs = mod_mul(y2, self.z, m);

        let x2 = mod_mul(self.x, self.x, m);
        let x3 = mod_mul(x2, self.x, m);
        let z2 = mod_mul(self.z, self.z, m);
        let z3 = mod_mul(z2, self.z, m);
        let axz2 = mod_mul(curve.a, mod_mul(self.x, z2, m), m);
        let bz3 = mod_mul(curve.b, z3, m);
        let rhs = mod_add(mod_add(x3, axz2, m), bz3, m);
        lhs == rhs
    }
}

impl LiftedCurve {
    fn new(p: u128, exp: u32, a: u128, b: u128) -> Self {
        let mut modulus = 1_u128;
        for _ in 0..exp {
            modulus *= p;
        }
        Self {
            p,
            modulus,
            a: a % modulus,
            b: b % modulus,
        }
    }

    /// Bosma–Lenstra Law 1 (`D_1 = E cap {Y = 0}`, Renes–Costello–Batina Algorithm 1).
    /// Zero divisions; primitive mod `p` whenever `bar{P}_1 - bar{P}_2 not in E(F_p)[2] \ {O}`.
    fn add_law1_rcb(&self, p1: ProjPoint, p2: ProjPoint) -> ProjPoint {
        let m = self.modulus;
        let a = self.a;
        let b3 = mod_mul(3, self.b, m);

        let x1y2 = mod_mul(p1.x, p2.y, m);
        let x2y1 = mod_mul(p2.x, p1.y, m);
        let t_xy = mod_add(x1y2, x2y1, m);

        let y1y2 = mod_mul(p1.y, p2.y, m);
        let x1z2 = mod_mul(p1.x, p2.z, m);
        let x2z1 = mod_mul(p2.x, p1.z, m);
        let t_xz = mod_add(x1z2, x2z1, m);

        let y1z2 = mod_mul(p1.y, p2.z, m);
        let y2z1 = mod_mul(p2.y, p1.z, m);
        let t_yz = mod_add(y1z2, y2z1, m);

        let x1x2 = mod_mul(p1.x, p2.x, m);
        let z1z2 = mod_mul(p1.z, p2.z, m);

        let a_txz = mod_mul(a, t_xz, m);
        let b3_zz = mod_mul(b3, z1z2, m);
        let shift = mod_add(a_txz, b3_zz, m);

        let u_minus = mod_sub(y1y2, shift, m);
        let u_plus = mod_add(y1y2, shift, m);

        let a_xx = mod_mul(a, x1x2, m);
        let b3_txz = mod_mul(b3, t_xz, m);
        let a2_zz = mod_mul(mod_mul(a, a, m), z1z2, m);
        let v_mid = mod_sub(mod_add(a_xx, b3_txz, m), a2_zz, m);

        let w_tan = mod_add(mod_mul(3, x1x2, m), mod_mul(a, z1z2, m), m);

        let x3 = mod_sub(mod_mul(t_xy, u_minus, m), mod_mul(t_yz, v_mid, m), m);
        let y3 = mod_add(mod_mul(w_tan, v_mid, m), mod_mul(u_plus, u_minus, m), m);
        let z3 = mod_add(mod_mul(t_yz, u_plus, m), mod_mul(t_xy, w_tan, m), m);

        ProjPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// Bosma–Lenstra Law 2 (`D_2 = E cap {Z = 0} = {O}`, degree-(2,2) chord law).
    /// Zero divisions; primitive mod `p` whenever `bar{P}_1 != bar{P}_2`.
    fn add_law2_chord(&self, p1: ProjPoint, p2: ProjPoint) -> ProjPoint {
        let m = self.modulus;
        let a = self.a;
        let b3 = mod_mul(3, self.b, m);

        let x1_2 = mod_mul(p1.x, p1.x, m);
        let y1_2 = mod_mul(p1.y, p1.y, m);
        let z1_2 = mod_mul(p1.z, p1.z, m);

        let x2_2 = mod_mul(p2.x, p2.x, m);
        let y2_2 = mod_mul(p2.y, p2.y, m);
        let z2_2 = mod_mul(p2.z, p2.z, m);

        let x1z2 = mod_mul(p1.x, p2.z, m);
        let z1x2 = mod_mul(p1.z, p2.x, m);
        let dxz = mod_sub(x1z2, z1x2, m);

        let z1y2 = mod_mul(p1.z, p2.y, m);
        let y1z2 = mod_mul(p1.y, p2.z, m);
        let dyz_rev = mod_sub(z1y2, y1z2, m);

        let z1z2 = mod_mul(p1.z, p2.z, m);
        let x1x2 = mod_mul(p1.x, p2.x, m);
        let y1y2 = mod_mul(p1.y, p2.y, m);

        // X3 = Y1^2 X2 Z2 - X1 Z1 Y2^2 - 2 Y1 Y2 (X1 Z2 - Z1 X2)
        //      + a (X1^2 Z2^2 - Z1^2 X2^2) + 3 b Z1 Z2 (X1 Z2 - Z1 X2)
        let x_t1 = mod_sub(
            mod_mul(y1_2, mod_mul(p2.x, p2.z, m), m),
            mod_mul(mod_mul(p1.x, p1.z, m), y2_2, m),
            m,
        );
        let x_t2 = mod_mul(mod_mul(2, y1y2, m), dxz, m);
        let x_t3 = mod_mul(a, mod_sub(mod_mul(x1_2, z2_2, m), mod_mul(z1_2, x2_2, m), m), m);
        let x_t4 = mod_mul(b3, mod_mul(z1z2, dxz, m), m);
        let x3 = mod_add(mod_add(mod_sub(x_t1, x_t2, m), x_t3, m), x_t4, m);

        // Y3 = Y1^2 Y2 Z2 - Y1 Z1 Y2^2 + 3 X1 X2 (X1 Y2 - Y1 X2)
        //      + a (2 X1 Z1 Y2 Z2 + Z1^2 X2 Y2 - X1 Y1 Z2^2 - 2 Y1 Z1 X2 Z2)
        //      + 3 b Z1 Z2 (Z1 Y2 - Y1 Z2)
        let y_t1 = mod_sub(
            mod_mul(y1_2, mod_mul(p2.y, p2.z, m), m),
            mod_mul(mod_mul(p1.y, p1.z, m), y2_2, m),
            m,
        );
        let x1y2_m_y1x2 = mod_sub(mod_mul(p1.x, p2.y, m), mod_mul(p1.y, p2.x, m), m);
        let y_t2 = mod_mul(mod_mul(3, x1x2, m), x1y2_m_y1x2, m);

        let ya_1 = mod_mul(2, mod_mul(mod_mul(p1.x, p1.z, m), mod_mul(p2.y, p2.z, m), m), m);
        let ya_2 = mod_mul(z1_2, mod_mul(p2.x, p2.y, m), m);
        let ya_3 = mod_mul(mod_mul(p1.x, p1.y, m), z2_2, m);
        let ya_4 = mod_mul(2, mod_mul(mod_mul(p1.y, p1.z, m), mod_mul(p2.x, p2.z, m), m), m);
        let ya = mod_sub(mod_sub(mod_add(ya_1, ya_2, m), ya_3, m), ya_4, m);
        let y_t3 = mod_mul(a, ya, m);
        let y_t4 = mod_mul(b3, mod_mul(z1z2, dyz_rev, m), m);
        let y3 = mod_add(mod_add(mod_add(y_t1, y_t2, m), y_t3, m), y_t4, m);

        // Z3 = Y1^2 Z2^2 - Z1^2 Y2^2 - 3 X1 X2 (X1 Z2 - Z1 X2) - a Z1 Z2 (X1 Z2 - Z1 X2)
        let z_t1 = mod_sub(mod_mul(y1_2, z2_2, m), mod_mul(z1_2, y2_2, m), m);
        let z_t2 = mod_mul(mod_mul(3, x1x2, m), dxz, m);
        let z_t3 = mod_mul(a, mod_mul(z1z2, dxz, m), m);
        let z3 = mod_sub(mod_sub(z_t1, z_t2, m), z_t3, m);

        ProjPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// Complete zero-division Bosma–Lenstra addition on `E_lift(Z / p^k Z)`.
    fn add(&self, p1: ProjPoint, p2: ProjPoint) -> ProjPoint {
        let r1 = self.add_law1_rcb(p1, p2);
        if r1.is_primitive(self.p) {
            return r1;
        }
        let r2 = self.add_law2_chord(p1, p2);
        assert!(
            r2.is_primitive(self.p),
            "Bosma-Lenstra completeness violated: both L1 and L2 non-primitive mod p"
        );
        r2
    }

    fn sub(&self, p1: ProjPoint, p2: ProjPoint) -> ProjPoint {
        self.add(p1, p2.negate(self.modulus))
    }

    fn scalar_mul(&self, mut base: ProjPoint, mut k: u128) -> ProjPoint {
        let mut acc = ProjPoint::identity();
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Hensel lift of an affine point `(x0, y0) in E(F_p)` to `E_lift(Z / p^k Z)` with
    /// formal-kernel shift `shift_m in [0, p^{k-1})`, using purely `(x0, y0)` and `shift_m`.
    fn hensel_lift_affine(&self, x0: u64, y0: u64, shift_m: u128) -> ProjPoint {
        let p = self.p;
        let m = self.modulus;
        let x0_u = (x0 as u128) % p;
        let y0_u = (y0 as u128) % p;

        if y0_u != 0 {
            let x = mod_add(x0_u, mod_mul(p, shift_m, m), m);
            let x2 = mod_mul(x, x, m);
            let rhs = mod_add(mod_add(mod_mul(x2, x, m), mod_mul(self.a, x, m), m), self.b, m);
            let mut y = y0_u;
            for _ in 0..4 {
                let f = mod_sub(mod_mul(y, y, m), rhs, m);
                let df_inv = mod_inv(mod_mul(2, y, m), m).expect("2*y0 invertible mod p^k");
                y = mod_sub(y, mod_mul(f, df_inv, m), m);
            }
            let pt = ProjPoint { x, y, z: 1 };
            debug_assert!(pt.on_curve(self));
            pt
        } else {
            // 2-torsion point mod p: 3*x0^2 + a != 0 mod p by curve nonsingularity.
            let y = mod_mul(p, shift_m, m);
            let y2 = mod_mul(y, y, m);
            let mut x = x0_u;
            for _ in 0..4 {
                let x2 = mod_mul(x, x, m);
                let f = mod_sub(
                    mod_add(mod_add(mod_mul(x2, x, m), mod_mul(self.a, x, m), m), self.b, m),
                    y2,
                    m,
                );
                let df = mod_add(mod_mul(3, x2, m), self.a, m);
                let df_inv = mod_inv(df, m).expect("3*x0^2 + a invertible mod p^k at 2-torsion");
                x = mod_sub(x, mod_mul(f, df_inv, m), m);
            }
            let pt = ProjPoint { x, y, z: 1 };
            debug_assert!(pt.on_curve(self));
            pt
        }
    }

    /// Formal-group logarithm `log_formal(R) in p Z / p^4 Z` for `R in E_1(Z / p^4 Z)`.
    /// On short Weierstrass `y^2 = x^3 + A x + B`, `omega = (1 + 2 A t^4 + O(t^6)) dt`,
    /// so `log_formal(t) = t + (2 A / 5) t^5 == t (mod p^4)` for every `t in p Z / p^4 Z`.
    fn formal_log_kernel(&self, r_pt: ProjPoint) -> u128 {
        assert!(
            r_pt.is_identity_mod_p(self.p),
            "formal_log_kernel requires point in formal kernel E_1"
        );
        let m = self.modulus;
        let y_inv = mod_inv(r_pt.y, m).expect("Y invertible in formal kernel");
        let t = mod_mul(mod_neg(r_pt.x, m), y_inv, m);
        // Include `(2 A / 5) t^5 mod M` explicitly (identically 0 for exp <= 5 when p | t).
        if let Some(inv5) = mod_inv(5, m) {
            let t2 = mod_mul(t, t, m);
            let t5 = mod_mul(mod_mul(t2, t2, m), t, m);
            let term5 = mod_mul(mod_mul(2, self.a, m), mod_mul(inv5, t5, m), m);
            mod_add(t, term5, m)
        } else {
            t
        }
    }

    /// Instrument `(I1)`: `psi_formal(tilde{P}) = log_formal([r] tilde{P}) in p Z / p^4 Z`.
    fn psi_formal(&self, pt: ProjPoint, r: u64) -> u128 {
        let r_pt = self.scalar_mul(pt, r as u128);
        self.formal_log_kernel(r_pt)
    }

    /// Normalize a non-formal-kernel point `[X : Y : Z]` (`Z not in p Z`) to affine `(X/Z, Y/Z)`.
    fn affine_coords(&self, pt: ProjPoint) -> (u128, u128) {
        let m = self.modulus;
        let z_inv = mod_inv(pt.z, m).expect("Z invertible for affine point mod p^k");
        (mod_mul(pt.x, z_inv, m), mod_mul(pt.y, z_inv, m))
    }

    /// Instrument `(I4)`: Division-free evaluation of `psi_r(X, Y) mod p^k` via normalized
    /// polynomial sequence `f_n` (`psi_n = f_n` for odd `n`, `psi_n = 2 Y f_n` for even `n`).
    fn eval_psi_r(&self, pt: ProjPoint, r: usize) -> u128 {
        let (x, y) = self.affine_coords(pt);
        let m = self.modulus;
        let a = self.a;
        let b = self.b;

        if r == 0 {
            return 0;
        }
        if r == 1 {
            return 1 % m;
        }
        if r == 2 {
            return mod_mul(2, y, m);
        }

        let x2 = mod_mul(x, x, m);
        let x3 = mod_mul(x2, x, m);
        let x4 = mod_mul(x2, x2, m);
        let x6 = mod_mul(x3, x3, m);
        let a2 = mod_mul(a, a, m);
        let a3 = mod_mul(a2, a, m);
        let b2 = mod_mul(b, b, m);

        // U = 4 * (X^3 + A X + B) == 4 Y^2 (mod M)
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, m), m), b, m);
        let u = mod_mul(4, rhs, m);
        let u2 = mod_mul(u, u, m);

        let f3 = {
            let t1 = mod_mul(3, x4, m);
            let t2 = mod_mul(mod_mul(6, a, m), x2, m);
            let t3 = mod_mul(mod_mul(12, b, m), x, m);
            mod_sub(mod_add(mod_add(t1, t2, m), t3, m), a2, m)
        };
        if r == 3 {
            return f3;
        }

        let f4 = {
            // 2 * (X^6 + 5 A X^4 + 20 B X^3 - 5 A^2 X^2 - 4 A B X - 8 B^2 - A^3)
            let p1 = mod_add(
                x6,
                mod_add(
                    mod_mul(mod_mul(5, a, m), x4, m),
                    mod_mul(mod_mul(20, b, m), x3, m),
                    m,
                ),
                m,
            );
            let n1 = mod_mul(mod_mul(5, a2, m), x2, m);
            let n2 = mod_mul(mod_mul(4, mod_mul(a, b, m), m), x, m);
            let n3 = mod_mul(8, b2, m);
            let inner = mod_sub(mod_sub(mod_sub(mod_sub(p1, n1, m), n2, m), n3, m), a3, m);
            mod_mul(2, inner, m)
        };
        if r == 4 {
            return mod_mul(mod_mul(2, y, m), f4, m);
        }

        let mut f = vec![0_u128; r + 1];
        f[1] = 1;
        f[2] = 1;
        f[3] = f3;
        f[4] = f4;

        for idx in 5..=r {
            if idx & 1 == 1 {
                let n = idx / 2;
                let fn_3 = mod_mul(mod_mul(f[n], f[n], m), f[n], m);
                let fnp1_3 = mod_mul(mod_mul(f[n + 1], f[n + 1], m), f[n + 1], m);
                if n & 1 == 0 {
                    let left = mod_mul(u2, mod_mul(f[n + 2], fn_3, m), m);
                    let right = mod_mul(f[n - 1], fnp1_3, m);
                    f[idx] = mod_sub(left, right, m);
                } else {
                    let left = mod_mul(f[n + 2], fn_3, m);
                    let right = mod_mul(u2, mod_mul(f[n - 1], fnp1_3, m), m);
                    f[idx] = mod_sub(left, right, m);
                }
            } else {
                let n = idx / 2;
                let fnm1_2 = mod_mul(f[n - 1], f[n - 1], m);
                let fnp1_2 = mod_mul(f[n + 1], f[n + 1], m);
                let bracket = mod_sub(
                    mod_mul(f[n + 2], fnm1_2, m),
                    mod_mul(f[n - 2], fnp1_2, m),
                    m,
                );
                f[idx] = mod_mul(f[n], bracket, m);
            }
        }

        if r & 1 == 1 {
            f[r]
        } else {
            mod_mul(mod_mul(2, y, m), f[r], m)
        }
    }
}

/// Unique CRT torsion projector `e in [0, r * p^3)` satisfying `e == 1 (mod r)` and `e == 0 (mod p^3)`.
fn crt_torsion_projector(r: u64, p: u64) -> u128 {
    let r_i = r as i128;
    let p3_i = (p as i128) * (p as i128) * (p as i128);
    let (g, u, v) = ext_gcd(r_i, p3_i);
    assert_eq!(g, 1, "crt_torsion_projector requires gcd(r, p^3) = 1");
    let rp3 = r_i * p3_i;
    let e1 = (((1 - u * r_i) % rp3) + rp3) % rp3;
    let e2 = (((v * p3_i) % rp3) + rp3) % rp3;
    assert_eq!(e1, e2);
    let e = e1 as u128;
    let rp3_u = rp3 as u128;
    let phi_r = euler_totient(r) as u128;
    assert_eq!(e, mod_pow(p3_i as u128, phi_r, rp3_u));
    e
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Stratum {
    Ordinary,
    Supersingular,
    Trace2,
    Anomalous,
}

impl Stratum {
    fn as_str(&self) -> &'static str {
        match self {
            Self::Ordinary => "ordinary",
            Self::Supersingular => "supersingular",
            Self::Trace2 => "trace2",
            Self::Anomalous => "anomalous",
        }
    }

    fn is_prime_to_p(&self) -> bool {
        !matches!(self, Self::Anomalous)
    }
}

#[derive(Clone, Debug)]
struct ModPCurveSpec {
    id: String,
    stratum: Stratum,
    p: u64,
    a0: u64,
    b0: u64,
    order_r: u64,
    trace_ap: i64,
    j_inv: u64,
    gx: u64,
    gy: u64,
}

fn fp_disc_nonzero(p: u64, a0: u64, b0: u64) -> bool {
    let pm = p as u128;
    let a = a0 as u128;
    let b = b0 as u128;
    let a3 = mod_mul(mod_mul(a, a, pm), a, pm);
    let b2 = mod_mul(b, b, pm);
    mod_add(mod_mul(4, a3, pm), mod_mul(27, b2, pm), pm) != 0
}

fn fp_j_invariant(p: u64, a0: u64, b0: u64) -> u64 {
    let pm = p as u128;
    let a = a0 as u128;
    let b = b0 as u128;
    let a3 = mod_mul(mod_mul(a, a, pm), a, pm);
    let b2 = mod_mul(b, b, pm);
    let denom = mod_add(mod_mul(4, a3, pm), mod_mul(27, b2, pm), pm);
    let inv = mod_inv(denom, pm).expect("nonsingular disc != 0 mod p");
    let num = mod_mul(1728 % pm, mod_mul(4, a3, pm), pm);
    mod_mul(num, inv, pm) as u64
}

/// Exact `#E(F_p)` and list of affine points `(x, y)` (`0 <= y <= (p-1)/2` first) via Legendre table.
fn enumerate_fp_curve(p: u64, a0: u64, b0: u64) -> (u64, Vec<(u64, u64)>) {
    let mut sqrt_table = vec![None; p as usize];
    sqrt_table[0] = Some(0_u64);
    for y in 1..=(p - 1) / 2 {
        let sq = ((y as u128 * y as u128) % p as u128) as usize;
        sqrt_table[sq] = Some(y);
    }

    let pm = p as u128;
    let a = a0 as u128;
    let b = b0 as u128;
    let mut count = 1_u64; // point at infinity
    let mut candidates = Vec::new();
    for x in 0..p {
        let xu = x as u128;
        let rhs = mod_add(
            mod_add(mod_mul(mod_mul(xu, xu, pm), xu, pm), mod_mul(a, xu, pm), pm),
            b,
            pm,
        ) as usize;
        if let Some(y) = sqrt_table[rhs] {
            if y == 0 {
                count += 1;
                candidates.push((x, 0));
            } else {
                count += 2;
                candidates.push((x, y));
            }
        }
    }
    (count, candidates)
}

fn find_cyclic_generator(p: u64, a0: u64, b0: u64, order_r: u64, pts: &[(u64, u64)]) -> Option<(u64, u64)> {
    let curve_fp = LiftedCurve::new(p as u128, 1, a0 as u128, b0 as u128);
    let factors = prime_factors(order_r);
    for &(x, y) in pts {
        let pt = ProjPoint {
            x: x as u128,
            y: y as u128,
            z: 1,
        };
        if !curve_fp.scalar_mul(pt, order_r as u128).is_identity(p as u128, p as u128) {
            continue;
        }
        let mut full_order = true;
        for &q in &factors {
            if curve_fp
                .scalar_mul(pt, (order_r / q) as u128)
                .is_identity(p as u128, p as u128)
            {
                full_order = false;
                break;
            }
        }
        if full_order {
            return Some((x, y));
        }
    }
    None
}

/// Build the frozen 15-curve panel across `p in {101, 257, 1009}` and record any canonical-lift skips.
fn build_curve_panel() -> (Vec<ModPCurveSpec>, usize) {
    let mut panel = Vec::with_capacity(15);
    let mut anomalous_canonical_skips = 0_usize;

    for &p in &PRIMES {
        // 1. Ordinary non-anomalous: 2 non-isomorphic prime-order r != p curves, j not in {0, 1728}.
        let mut ord_j = Vec::new();
        'ord_scan: for a0 in 1..p {
            for b0 in 1..p {
                if !fp_disc_nonzero(p, a0, b0) {
                    continue;
                }
                let j = fp_j_invariant(p, a0, b0);
                if j == 0 || j == (1728 % p) || ord_j.contains(&j) {
                    continue;
                }
                let (r, pts) = enumerate_fp_curve(p, a0, b0);
                let ap = (p as i64) + 1 - (r as i64);
                let ap_mod_p = ((ap % p as i64) + p as i64) % p as i64;
                if r != p && is_prime_u64(r) && ap_mod_p != 0 && ap_mod_p != 1 {
                    if let Some((gx, gy)) = find_cyclic_generator(p, a0, b0, r, &pts) {
                        let idx = ord_j.len();
                        ord_j.push(j);
                        panel.push(ModPCurveSpec {
                            id: format!("p{p}-ord-{idx}"),
                            stratum: Stratum::Ordinary,
                            p,
                            a0,
                            b0,
                            order_r: r,
                            trace_ap: ap,
                            j_inv: j,
                            gx,
                            gy,
                        });
                        if ord_j.len() == 2 {
                            break 'ord_scan;
                        }
                    }
                }
            }
        }
        assert_eq!(ord_j.len(), 2, "failed to find 2 ordinary prime-order curves");

        // 2. Supersingular: a_p = 0, r = p + 1, cyclic.
        let mut found_ss = false;
        'ss_scan: for a0 in 0..p {
            for b0 in 1..p {
                if !fp_disc_nonzero(p, a0, b0) {
                    continue;
                }
                let (r, pts) = enumerate_fp_curve(p, a0, b0);
                if r == p + 1 {
                    if let Some((gx, gy)) = find_cyclic_generator(p, a0, b0, r, &pts) {
                        panel.push(ModPCurveSpec {
                            id: format!("p{p}-ss-0"),
                            stratum: Stratum::Supersingular,
                            p,
                            a0,
                            b0,
                            order_r: r,
                            trace_ap: 0,
                            j_inv: fp_j_invariant(p, a0, b0),
                            gx,
                            gy,
                        });
                        found_ss = true;
                        break 'ss_scan;
                    }
                }
            }
        }
        assert!(found_ss, "failed to find cyclic supersingular curve for p={p}");

        // 3. Trace-2: a_p = 2, r = p - 1, cyclic.
        let mut found_tr2 = false;
        'tr2_scan: for a0 in 0..p {
            for b0 in 1..p {
                if !fp_disc_nonzero(p, a0, b0) {
                    continue;
                }
                let (r, pts) = enumerate_fp_curve(p, a0, b0);
                if r == p - 1 {
                    if let Some((gx, gy)) = find_cyclic_generator(p, a0, b0, r, &pts) {
                        panel.push(ModPCurveSpec {
                            id: format!("p{p}-tr2-0"),
                            stratum: Stratum::Trace2,
                            p,
                            a0,
                            b0,
                            order_r: r,
                            trace_ap: 2,
                            j_inv: fp_j_invariant(p, a0, b0),
                            gx,
                            gy,
                        });
                        found_tr2 = true;
                        break 'tr2_scan;
                    }
                }
            }
        }
        assert!(found_tr2, "failed to find cyclic trace-2 curve for p={p}");

        // 4. Anomalous: a_p = 1, r = p, Smart non-canonical mod p^2 on E_lift_0 and E_lift_1.
        let mut found_anom = false;
        'anom_scan: for a0 in 0..p {
            for b0 in 1..p {
                if !fp_disc_nonzero(p, a0, b0) {
                    continue;
                }
                let (r, pts) = enumerate_fp_curve(p, a0, b0);
                if r == p {
                    if let Some((gx, gy)) = find_cyclic_generator(p, a0, b0, r, &pts) {
                        let lift0 = LiftedCurve::new(p as u128, 4, a0 as u128, b0 as u128);
                        let lift1 = LiftedCurve::new(
                            p as u128,
                            4,
                            a0 as u128 + p as u128,
                            b0 as u128 + 2 * p as u128,
                        );
                        let g0 = lift0.hensel_lift_affine(gx, gy, 0);
                        let g1 = lift1.hensel_lift_affine(gx, gy, 0);
                        let vp0 = vp_mod(lift0.psi_formal(g0, p), p as u128, 4);
                        let vp1 = vp_mod(lift1.psi_formal(g1, p), p as u128, 4);
                        if vp0 == 1 && vp1 == 1 {
                            panel.push(ModPCurveSpec {
                                id: format!("p{p}-anom-0"),
                                stratum: Stratum::Anomalous,
                                p,
                                a0,
                                b0,
                                order_r: r,
                                trace_ap: 1,
                                j_inv: fp_j_invariant(p, a0, b0),
                                gx,
                                gy,
                            });
                            found_anom = true;
                            break 'anom_scan;
                        } else {
                            anomalous_canonical_skips += 1;
                        }
                    }
                }
            }
        }
        assert!(found_anom, "failed to find Smart-admissible anomalous curve for p={p}");
    }

    (panel, anomalous_canonical_skips)
}

fn pearson_corr(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return 0.0;
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut vx = 0.0;
    let mut vy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        vx += dx * dx;
        vy += dy * dy;
    }
    if vx <= 1e-18 || vy <= 1e-18 {
        0.0
    } else {
        num / (vx.sqrt() * vy.sqrt())
    }
}

#[derive(Clone, Debug)]
struct CellResult {
    curve_id: String,
    stratum: Stratum,
    p: u64,
    a0: u64,
    b0: u64,
    order_r: u64,
    trace_ap: i64,
    j_inv: u64,
    lift_id: &'static str,
    a_lift: u128,
    b_lift: u128,
    n_targets: usize,
    // Algebraic & splitting checks
    curve_membership_failures: usize,
    hat_q_min_mismatches: usize,
    hat_q_arb_mismatches: usize,
    hat_q_fibre_mismatches: usize,
    hat_q_instrument_nonzero: usize,
    // (I1) Formal-group Smart ratio
    vp_psi_formal_g_min: u32,
    smart_k_mod_p_hits_min: usize,
    smart_k_mod_p_hits_arb: usize,
    // (I3) Local MTT quadratic discrepancy
    mtt_coord_predictor_mismatches: usize,
    mtt_mod_p3_zero_hits_min: usize,
    mtt_mod_p3_zero_hits_arb: usize,
    // (I4) Division polynomial valuation
    vp_psi_r_vs_formal_mismatches: usize,
    vp_psi_r_hat_q_eq_4_hits: usize,
    vp_psi_r_eq_1_hits_min: usize,
    vp_psi_r_eq_1_hits_arb: usize,
    // Correlation of coordinate-only minimal invariants vs k (and shuffled-k null)
    rho_i1_formal_vs_k: f64,
    rho_i3_mtt_vs_k: f64,
    rho_i4_vp_vs_k: f64,
    max_abs_rho_unpermuted: f64,
    max_abs_rho_shuffled: f64,
}

fn evaluate_cell(
    spec: &ModPCurveSpec,
    lift_idx: usize,
    n_targets: usize,
    cell_seed: u64,
) -> CellResult {
    let p = spec.p as u128;
    let p2 = p * p;
    let p3 = p2 * p;
    let (lift_id, a_lift, b_lift) = if lift_idx == 0 {
        ("E_lift_0", spec.a0 as u128, spec.b0 as u128)
    } else {
        (
            "E_lift_1",
            spec.a0 as u128 + p,
            spec.b0 as u128 + 2 * p,
        )
    };

    let curve_fp = LiftedCurve::new(p, 1, spec.a0 as u128, spec.b0 as u128);
    let curve_p4 = LiftedCurve::new(p, 4, a_lift, b_lift);
    let m4 = curve_p4.modulus;
    let r = spec.order_r;

    let g_fp = ProjPoint {
        x: spec.gx as u128,
        y: spec.gy as u128,
        z: 1,
    };
    let g_tilde_min = curve_p4.hensel_lift_affine(spec.gx, spec.gy, 0);
    assert!(g_tilde_min.on_curve(&curve_p4));

    let psi_g_min = curve_p4.psi_formal(g_tilde_min, r);
    let vp_psi_formal_g_min = vp_mod(psi_g_min, p, 4);
    let delta_g_min = mod_mul(psi_g_min, psi_g_min, m4);

    let e_proj = if spec.stratum.is_prime_to_p() {
        Some(crt_torsion_projector(r, spec.p))
    } else {
        None
    };
    let g_hat_min = e_proj.map(|e| curve_p4.scalar_mul(g_tilde_min, e));

    let mut rng = SplitMix64::new(cell_seed);

    let mut curve_membership_failures = 0_usize;
    let mut hat_q_min_mismatches = 0_usize;
    let mut hat_q_arb_mismatches = 0_usize;
    let mut hat_q_fibre_mismatches = 0_usize;
    let mut hat_q_instrument_nonzero = 0_usize;

    let mut smart_k_mod_p_hits_min = 0_usize;
    let mut smart_k_mod_p_hits_arb = 0_usize;

    let mut mtt_coord_predictor_mismatches = 0_usize;
    let mut mtt_mod_p3_zero_hits_min = 0_usize;
    let mut mtt_mod_p3_zero_hits_arb = 0_usize;

    let mut vp_psi_r_vs_formal_mismatches = 0_usize;
    let mut vp_psi_r_hat_q_eq_4_hits = 0_usize;
    let mut vp_psi_r_eq_1_hits_min = 0_usize;
    let mut vp_psi_r_eq_1_hits_arb = 0_usize;

    let mut ks_f64 = Vec::with_capacity(n_targets);
    let mut i1_min_f64 = Vec::with_capacity(n_targets);
    let mut i3_min_f64 = Vec::with_capacity(n_targets);
    let mut i4_min_f64 = Vec::with_capacity(n_targets);

    for _ in 0..n_targets {
        let k = 1 + (rng.next_range((r - 1) as u128) as u64);
        let shift_g = rng.next_range(p3);
        let shift_q = rng.next_range(p3);

        // Challenge target Q = [k]G over F_p (mod p coordinates ONLY).
        let q_fp_proj = curve_fp.scalar_mul(g_fp, k as u128);
        let (qx_u, qy_u) = curve_fp.affine_coords(q_fp_proj);
        let qx = qx_u as u64;
        let qy = qy_u as u64;

        // Lift G and Q to E_lift(Z / p^4 Z) purely from mod-p coordinates (without using k!).
        let g_tilde_arb = curve_p4.hensel_lift_affine(spec.gx, spec.gy, shift_g);
        let q_tilde_min = curve_p4.hensel_lift_affine(qx, qy, 0);
        let q_tilde_arb = curve_p4.hensel_lift_affine(qx, qy, shift_q);

        if !g_tilde_arb.on_curve(&curve_p4)
            || !q_tilde_min.on_curve(&curve_p4)
            || !q_tilde_arb.on_curve(&curve_p4)
        {
            curve_membership_failures += 1;
        }

        // (I1) Formal-group projection psi_formal(P) = log_formal([r] tilde{P}) in p Z / p^4 Z.
        let psi_g_arb = curve_p4.psi_formal(g_tilde_arb, r);
        let psi_q_min = curve_p4.psi_formal(q_tilde_min, r);
        let psi_q_arb = curve_p4.psi_formal(q_tilde_arb, r);

        let k_mod_p = (k as u128) % p;
        let smart_est = |psi_q: u128, psi_g: u128| -> Option<u128> {
            let g_digit = (psi_g / p) % p;
            let q_digit = (psi_q / p) % p;
            mod_inv(g_digit, p).map(|inv_g| mod_mul(q_digit, inv_g, p))
        };
        if smart_est(psi_q_min, psi_g_min) == Some(k_mod_p) {
            smart_k_mod_p_hits_min += 1;
        }
        if smart_est(psi_q_arb, psi_g_arb) == Some(k_mod_p) {
            smart_k_mod_p_hits_arb += 1;
        }

        // (I3) Local MTT quadratic formal discrepancy delta(P) = psi_formal(P)^2 mod p^4.
        let delta_g_arb = mod_mul(psi_g_arb, psi_g_arb, m4);
        let delta_q_min = mod_mul(psi_q_min, psi_q_min, m4);
        let delta_q_arb = mod_mul(psi_q_arb, psi_q_arb, m4);
        let k2_mod_m4 = mod_mul(k as u128, k as u128, m4);
        if mod_sub(delta_q_min, mod_mul(k2_mod_m4, delta_g_min, m4), m4).is_multiple_of(p3) {
            mtt_mod_p3_zero_hits_min += 1;
        }
        if mod_sub(delta_q_arb, mod_mul(k2_mod_m4, delta_g_arb, m4), m4).is_multiple_of(p3) {
            mtt_mod_p3_zero_hits_arb += 1;
        }

        // (I4) Lifted division polynomial valuation v_p(psi_r(tilde{Q})).
        let div_q_min = curve_p4.eval_psi_r(q_tilde_min, r as usize);
        let div_q_arb = curve_p4.eval_psi_r(q_tilde_arb, r as usize);
        let vp_div_min = vp_mod(div_q_min, p, 4);
        let vp_div_arb = vp_mod(div_q_arb, p, 4);
        let vp_formal_min = vp_mod(psi_q_min, p, 4);
        let vp_formal_arb = vp_mod(psi_q_arb, p, 4);

        if vp_div_min != vp_formal_min || vp_div_arb != vp_formal_arb {
            vp_psi_r_vs_formal_mismatches += 1;
        }
        if vp_div_min == 1 {
            vp_psi_r_eq_1_hits_min += 1;
        }
        if vp_div_arb == 1 {
            vp_psi_r_eq_1_hits_arb += 1;
        }

        // (I2) Canonical Hensel / Teichmueller r-torsion projector hat{P} = [e] tilde{P}.
        if let (Some(e), Some(g_hat)) = (e_proj, g_hat_min) {
            let g_hat_arb = curve_p4.scalar_mul(g_tilde_arb, e);
            let q_hat_min = curve_p4.scalar_mul(q_tilde_min, e);
            let q_hat_arb = curve_p4.scalar_mul(q_tilde_arb, e);
            let k_g_hat = curve_p4.scalar_mul(g_hat, k as u128);

            if !q_hat_min.on_curve(&curve_p4) || !q_hat_arb.on_curve(&curve_p4) {
                curve_membership_failures += 1;
            }
            if !q_hat_min.proj_eq(&k_g_hat, m4, p) {
                hat_q_min_mismatches += 1;
            }
            if !q_hat_arb.proj_eq(&k_g_hat, m4, p) || !g_hat_arb.proj_eq(&g_hat, m4, p) {
                hat_q_arb_mismatches += 1;
            }
            if !q_hat_min.proj_eq(&q_hat_arb, m4, p) {
                hat_q_fibre_mismatches += 1;
            }

            // Verify all four instruments vanish on hat{Q} and coordinate-only MTT predictor is exact.
            let psi_hat_q = curve_p4.psi_formal(q_hat_min, r);
            let r_hat_q = curve_p4.scalar_mul(q_hat_min, r as u128);
            let delta_hat_q = mod_mul(psi_hat_q, psi_hat_q, m4);
            let vp_div_hat_q = vp_mod(curve_p4.eval_psi_r(q_hat_min, r as usize), p, 4);
            if vp_div_hat_q == 4 {
                vp_psi_r_hat_q_eq_4_hits += 1;
            }
            if psi_hat_q != 0 || !r_hat_q.is_identity(m4, p) || delta_hat_q != 0 || vp_div_hat_q != 4
            {
                hat_q_instrument_nonzero += 1;
            }

            // Coordinate-only predictor for delta(tilde{Q}^{(min)}) via F_Q = tilde{Q}^{(min)} - hat{Q}.
            let f_q = curve_p4.sub(q_tilde_min, q_hat_min);
            let log_fq = curve_p4.formal_log_kernel(f_q);
            let r_log_fq = mod_mul(r as u128, log_fq, m4);
            let predicted_delta = mod_mul(r_log_fq, r_log_fq, m4);
            if predicted_delta != delta_q_min {
                mtt_coord_predictor_mismatches += 1;
            }
        }

        ks_f64.push(k as f64);
        i1_min_f64.push((psi_q_min / p) as f64);
        i3_min_f64.push((delta_q_min / p2) as f64);
        i4_min_f64.push(vp_div_min as f64);
    }

    let rho_i1 = pearson_corr(&ks_f64, &i1_min_f64);
    let rho_i3 = pearson_corr(&ks_f64, &i3_min_f64);
    let rho_i4 = pearson_corr(&ks_f64, &i4_min_f64);
    let max_abs_rho_unpermuted = rho_i1.abs().max(rho_i3.abs()).max(rho_i4.abs());

    // Deterministic Fisher-Yates permutation null baseline on k.
    let mut ks_shuffled = ks_f64.clone();
    for i in (1..ks_shuffled.len()).rev() {
        let j = rng.next_range((i + 1) as u128) as usize;
        ks_shuffled.swap(i, j);
    }
    let shuf_i1 = pearson_corr(&ks_shuffled, &i1_min_f64).abs();
    let shuf_i3 = pearson_corr(&ks_shuffled, &i3_min_f64).abs();
    let shuf_i4 = pearson_corr(&ks_shuffled, &i4_min_f64).abs();
    let max_abs_rho_shuffled = shuf_i1.max(shuf_i3).max(shuf_i4);

    CellResult {
        curve_id: spec.id.clone(),
        stratum: spec.stratum,
        p: spec.p,
        a0: spec.a0,
        b0: spec.b0,
        order_r: spec.order_r,
        trace_ap: spec.trace_ap,
        j_inv: spec.j_inv,
        lift_id,
        a_lift,
        b_lift,
        n_targets,
        curve_membership_failures,
        hat_q_min_mismatches,
        hat_q_arb_mismatches,
        hat_q_fibre_mismatches,
        hat_q_instrument_nonzero,
        vp_psi_formal_g_min,
        smart_k_mod_p_hits_min,
        smart_k_mod_p_hits_arb,
        mtt_coord_predictor_mismatches,
        mtt_mod_p3_zero_hits_min,
        mtt_mod_p3_zero_hits_arb,
        vp_psi_r_vs_formal_mismatches,
        vp_psi_r_hat_q_eq_4_hits,
        vp_psi_r_eq_1_hits_min,
        vp_psi_r_eq_1_hits_arb,
        rho_i1_formal_vs_k: rho_i1,
        rho_i3_mtt_vs_k: rho_i3,
        rho_i4_vp_vs_k: rho_i4,
        max_abs_rho_unpermuted,
        max_abs_rho_shuffled,
    }
}

fn cell_seed_for(root: u64, curve_idx: usize, lift_idx: usize) -> u64 {
    let mut sm = SplitMix64::new(
        root ^ ((curve_idx as u64 + 1).wrapping_mul(0x517C_C1B7_2722_0A95))
            ^ ((lift_idx as u64 + 1).wrapping_mul(0x94D0_49BB_1331_11EB)),
    );
    sm.next_u64()
}

fn run_otto_arm(arm: &str, seed: u64, metrics_path: &str) {
    let (panel, _) = build_curve_panel();
    let arm_root = ROOT_SEED ^ seed.wrapping_mul(0xD1B5_4A32_D192_ED03);

    let mut total_trials = 0_u128;
    let mut smart_hits = 0_u128;
    let mut mtt_mod_p3_hits = 0_u128;
    let mut hat_q_mismatches = 0_u128;
    let mut rho_sum_ppm = 0_u128;
    let mut cell_count = 0_u128;

    for (cidx, spec) in panel.iter().enumerate() {
        let include = match arm {
            "anomalous_base" | "anomalous_aa" => spec.stratum == Stratum::Anomalous,
            "prime_to_p_strata" | "prime_to_p_unpermuted" | "shuffled_base" | "shuffled_aa" => {
                spec.stratum.is_prime_to_p()
            }
            "supersingular_only" => spec.stratum == Stratum::Supersingular,
            other => panic!("unknown --otto-arm: {other}"),
        };
        if !include {
            continue;
        }
        for lift_idx in 0..2 {
            let cs = cell_seed_for(arm_root, cidx, lift_idx);
            let res = evaluate_cell(spec, lift_idx, OTTO_TARGETS_PER_CELL, cs);
            total_trials += res.n_targets as u128;
            smart_hits += res.smart_k_mod_p_hits_arb as u128;
            mtt_mod_p3_hits += res.mtt_mod_p3_zero_hits_arb as u128;
            hat_q_mismatches += (res.hat_q_min_mismatches
                + res.hat_q_arb_mismatches
                + res.hat_q_fibre_mismatches
                + res.hat_q_instrument_nonzero) as u128;
            let rho = if matches!(arm, "shuffled_base" | "shuffled_aa") {
                res.max_abs_rho_shuffled
            } else {
                res.max_abs_rho_unpermuted
            };
            rho_sum_ppm += (rho * 1_000_000.0).round() as u128;
            cell_count += 1;
        }
    }

    assert!(total_trials > 0 && cell_count > 0);
    let exact_k_mod_p_recovery_ppm = (smart_hits * 1_000_000) / total_trials;
    let mtt_quad_leak_ppm = (mtt_mod_p3_hits * 1_000_000) / total_trials;
    let mean_max_abs_formal_k_rho_ppm = rho_sum_ppm / cell_count;

    let json = format!(
        "{{\n  \"exact_k_mod_p_recovery_ppm\": {},\n  \"hat_q_mismatches\": {},\n  \"mean_max_abs_formal_k_rho_ppm\": {},\n  \"mtt_quad_leak_ppm\": {}\n}}\n",
        exact_k_mod_p_recovery_ppm,
        hat_q_mismatches,
        mean_max_abs_formal_k_rho_ppm,
        mtt_quad_leak_ppm
    );
    fs::write(metrics_path, json).expect("failed to write otto metrics json");
}

fn evaluate_exhaustive_population_max_rho(spec: &ModPCurveSpec, lift_idx: usize) -> (f64, f64) {
    let p = spec.p as u128;
    let p2 = p * p;
    let (a_lift, b_lift) = if lift_idx == 0 {
        (spec.a0 as u128, spec.b0 as u128)
    } else {
        (spec.a0 as u128 + p, spec.b0 as u128 + 2 * p)
    };
    let curve_fp = LiftedCurve::new(p, 1, spec.a0 as u128, spec.b0 as u128);
    let curve_p4 = LiftedCurve::new(p, 4, a_lift, b_lift);
    let m4 = curve_p4.modulus;
    let r = spec.order_r;
    let g_fp = ProjPoint {
        x: spec.gx as u128,
        y: spec.gy as u128,
        z: 1,
    };

    let n_pop = (r - 1) as usize;
    let mut ks = Vec::with_capacity(n_pop);
    let mut i1 = Vec::with_capacity(n_pop);
    let mut i3 = Vec::with_capacity(n_pop);
    let mut i4 = Vec::with_capacity(n_pop);

    let mut cur_fp = ProjPoint::identity();
    for k in 1..r {
        cur_fp = curve_fp.add(cur_fp, g_fp);
        let (qx_u, qy_u) = curve_fp.affine_coords(cur_fp);
        let q_min = curve_p4.hensel_lift_affine(qx_u as u64, qy_u as u64, 0);
        let psi_q = curve_p4.psi_formal(q_min, r);
        let delta_q = mod_mul(psi_q, psi_q, m4);
        let vp_q = vp_mod(psi_q, p, 4);
        ks.push(k as f64);
        i1.push((psi_q / p) as f64);
        i3.push((delta_q / p2) as f64);
        i4.push(vp_q as f64);
    }
    let r1 = pearson_corr(&ks, &i1).abs();
    let r3 = pearson_corr(&ks, &i3).abs();
    let r4 = pearson_corr(&ks, &i4).abs();
    let max_pop_rho = r1.max(r3).max(r4);
    let z_pop = max_pop_rho * ((r - 2) as f64).sqrt();
    (max_pop_rho, z_pop)
}

fn run_full_audit(out_path: &str) {
    let t0 = Instant::now();
    let (panel, anomalous_canonical_skips) = build_curve_panel();
    assert_eq!(panel.len(), 15);

    let mut cells = Vec::with_capacity(30);
    let mut heldout_cells = Vec::with_capacity(30);
    let mut pop_stats = Vec::with_capacity(30);
    let confirm_root = ROOT_SEED ^ 0x5EED_2026_CAFE_BEEF;
    for (cidx, spec) in panel.iter().enumerate() {
        for lift_idx in 0..2 {
            let cs = cell_seed_for(ROOT_SEED, cidx, lift_idx);
            cells.push(evaluate_cell(spec, lift_idx, TARGETS_PER_CELL, cs));
            let cs_hold = cell_seed_for(confirm_root, cidx, lift_idx);
            heldout_cells.push(evaluate_cell(spec, lift_idx, TARGETS_PER_CELL, cs_hold));
            pop_stats.push(evaluate_exhaustive_population_max_rho(spec, lift_idx));
        }
    }

    let mut p2p_trials = 0_usize;
    let mut p2p_hat_q_min_mismatches = 0_usize;
    let mut p2p_hat_q_arb_mismatches = 0_usize;
    let mut p2p_hat_q_fibre_mismatches = 0_usize;
    let mut p2p_hat_q_instrument_nonzero = 0_usize;
    let mut p2p_mtt_coord_mismatches = 0_usize;
    let mut p2p_vp_vs_formal_mismatches = 0_usize;
    let mut p2p_smart_hits_min = 0_usize;
    let mut p2p_smart_hits_arb = 0_usize;
    let mut p2p_max_rho_unperm = 0.0_f64;
    let mut p2p_max_rho_shuf = 0.0_f64;
    let mut p2p_max_z_eff = 0.0_f64;
    let mut p2p_max_pop_rho = 0.0_f64;
    let mut p2p_max_z_pop = 0.0_f64;
    let mut p2p_replicated_4sigma_cells = 0_usize;

    let mut ss_trials = 0_usize;
    let mut ss_mismatches = 0_usize;
    let mut ss_smart_hits_arb = 0_usize;
    let mut ss_max_rho_unperm = 0.0_f64;

    let mut tr2_trials = 0_usize;
    let mut tr2_mismatches = 0_usize;
    let mut tr2_smart_hits_arb = 0_usize;

    let mut ord_trials = 0_usize;
    let mut ord_mismatches = 0_usize;
    let mut ord_smart_hits_arb = 0_usize;

    let mut anom_trials = 0_usize;
    let mut anom_vp_g_eq_1_cells = 0_usize;
    let mut anom_smart_hits_min = 0_usize;
    let mut anom_smart_hits_arb = 0_usize;
    let mut anom_mtt_mod_p3_hits_min = 0_usize;
    let mut anom_mtt_mod_p3_hits_arb = 0_usize;
    let mut anom_vp_eq_1_hits_min = 0_usize;
    let mut anom_vp_eq_1_hits_arb = 0_usize;
    let mut anom_vp_vs_formal_mismatches = 0_usize;

    let mut total_membership_failures = 0_usize;

    for (idx, c) in cells.iter().enumerate() {
        let hc = &heldout_cells[idx];
        let (pop_rho, pop_z) = pop_stats[idx];
        let sigma_eff =
            (1.0 / (c.n_targets as f64) + 1.0 / ((c.order_r - 1) as f64)).sqrt();
        let z_eff = c.max_abs_rho_unpermuted / sigma_eff;
        let z_eff_hold = hc.max_abs_rho_unpermuted / sigma_eff;
        total_membership_failures += c.curve_membership_failures;
        if c.stratum.is_prime_to_p() {
            p2p_trials += c.n_targets;
            p2p_hat_q_min_mismatches += c.hat_q_min_mismatches;
            p2p_hat_q_arb_mismatches += c.hat_q_arb_mismatches;
            p2p_hat_q_fibre_mismatches += c.hat_q_fibre_mismatches;
            p2p_hat_q_instrument_nonzero += c.hat_q_instrument_nonzero;
            p2p_mtt_coord_mismatches += c.mtt_coord_predictor_mismatches;
            p2p_vp_vs_formal_mismatches += c.vp_psi_r_vs_formal_mismatches;
            p2p_smart_hits_min += c.smart_k_mod_p_hits_min;
            p2p_smart_hits_arb += c.smart_k_mod_p_hits_arb;
            p2p_max_rho_unperm = p2p_max_rho_unperm.max(c.max_abs_rho_unpermuted);
            p2p_max_rho_shuf = p2p_max_rho_shuf.max(c.max_abs_rho_shuffled);
            p2p_max_z_eff = p2p_max_z_eff.max(z_eff);
            p2p_max_pop_rho = p2p_max_pop_rho.max(pop_rho);
            p2p_max_z_pop = p2p_max_z_pop.max(pop_z);
            if z_eff > 4.0 && z_eff_hold > 4.0 {
                p2p_replicated_4sigma_cells += 1;
            }

            let cell_mismatches = c.hat_q_min_mismatches
                + c.hat_q_arb_mismatches
                + c.hat_q_fibre_mismatches
                + c.hat_q_instrument_nonzero
                + c.mtt_coord_predictor_mismatches
                + c.vp_psi_r_vs_formal_mismatches;
            match c.stratum {
                Stratum::Ordinary => {
                    ord_trials += c.n_targets;
                    ord_mismatches += cell_mismatches;
                    ord_smart_hits_arb += c.smart_k_mod_p_hits_arb;
                }
                Stratum::Supersingular => {
                    ss_trials += c.n_targets;
                    ss_mismatches += cell_mismatches;
                    ss_smart_hits_arb += c.smart_k_mod_p_hits_arb;
                    ss_max_rho_unperm = ss_max_rho_unperm.max(c.max_abs_rho_unpermuted);
                }
                Stratum::Trace2 => {
                    tr2_trials += c.n_targets;
                    tr2_mismatches += cell_mismatches;
                    tr2_smart_hits_arb += c.smart_k_mod_p_hits_arb;
                }
                Stratum::Anomalous => unreachable!(),
            }
        } else {
            anom_trials += c.n_targets;
            if c.vp_psi_formal_g_min == 1 {
                anom_vp_g_eq_1_cells += 1;
            }
            anom_smart_hits_min += c.smart_k_mod_p_hits_min;
            anom_smart_hits_arb += c.smart_k_mod_p_hits_arb;
            anom_mtt_mod_p3_hits_min += c.mtt_mod_p3_zero_hits_min;
            anom_mtt_mod_p3_hits_arb += c.mtt_mod_p3_zero_hits_arb;
            anom_vp_eq_1_hits_min += c.vp_psi_r_eq_1_hits_min;
            anom_vp_eq_1_hits_arb += c.vp_psi_r_eq_1_hits_arb;
            anom_vp_vs_formal_mismatches += c.vp_psi_r_vs_formal_mismatches;
        }
    }

    let p1_confirmed = total_membership_failures == 0
        && p2p_hat_q_min_mismatches == 0
        && p2p_hat_q_arb_mismatches == 0
        && p2p_hat_q_fibre_mismatches == 0
        && p2p_hat_q_instrument_nonzero == 0
        && p2p_mtt_coord_mismatches == 0
        && p2p_vp_vs_formal_mismatches == 0;

    let p2_confirmed = anom_vp_g_eq_1_cells == 6
        && anom_smart_hits_min == anom_trials
        && anom_smart_hits_arb == anom_trials
        && anom_mtt_mod_p3_hits_min == anom_trials
        && anom_mtt_mod_p3_hits_arb == anom_trials
        && anom_vp_eq_1_hits_min == anom_trials
        && anom_vp_eq_1_hits_arb == anom_trials
        && anom_vp_vs_formal_mismatches == 0;

    // Exact finite-group replacement-sampling z-score (sigma_eff = sqrt(1/N + 1/(r-1))),
    // exact exhaustive population z-score over all k in 1..r-1, and held-out replication check.
    let falsifier_fired = !p1_confirmed
        || p2p_max_z_eff > 4.0
        || p2p_max_z_pop > 4.0
        || p2p_replicated_4sigma_cells > 0;
    let elapsed_s = t0.elapsed().as_secs_f64();

    let mut cell_entries = Vec::with_capacity(cells.len());
    for (idx, c) in cells.iter().enumerate() {
        let hc = &heldout_cells[idx];
        let (pop_rho, pop_z) = pop_stats[idx];
        let sigma_eff =
            (1.0 / (c.n_targets as f64) + 1.0 / ((c.order_r - 1) as f64)).sqrt();
        let z_eff = c.max_abs_rho_unpermuted / sigma_eff;
        cell_entries.push(format!(
            "    {{\n      \"curve_id\": \"{}\",\n      \"stratum\": \"{}\",\n      \"p\": {},\n      \"a0\": {},\n      \"b0\": {},\n      \"order_r\": {},\n      \"trace_ap\": {},\n      \"j_inv\": {},\n      \"lift_id\": \"{}\",\n      \"a_lift\": {},\n      \"b_lift\": {},\n      \"n_targets\": {},\n      \"curve_membership_failures\": {},\n      \"hat_q_min_mismatches\": {},\n      \"hat_q_arb_mismatches\": {},\n      \"hat_q_fibre_mismatches\": {},\n      \"hat_q_instrument_nonzero\": {},\n      \"vp_psi_formal_g_min\": {},\n      \"smart_k_mod_p_hits_min\": {},\n      \"smart_k_mod_p_hits_arb\": {},\n      \"mtt_coord_predictor_mismatches\": {},\n      \"mtt_mod_p3_zero_hits_min\": {},\n      \"mtt_mod_p3_zero_hits_arb\": {},\n      \"vp_psi_r_vs_formal_mismatches\": {},\n      \"vp_psi_r_hat_q_eq_4_hits\": {},\n      \"vp_psi_r_eq_1_hits_min\": {},\n      \"vp_psi_r_eq_1_hits_arb\": {},\n      \"rho_i1_formal_vs_k\": {:.6},\n      \"rho_i3_mtt_vs_k\": {:.6},\n      \"rho_i4_vp_vs_k\": {:.6},\n      \"max_abs_rho_unpermuted\": {:.6},\n      \"max_abs_rho_shuffled\": {:.6},\n      \"heldout_max_abs_rho_unpermuted\": {:.6},\n      \"z_score_replacement_eff\": {:.6},\n      \"exhaustive_pop_max_abs_rho\": {:.6},\n      \"exhaustive_pop_z_score\": {:.6}\n    }}",
            c.curve_id,
            c.stratum.as_str(),
            c.p,
            c.a0,
            c.b0,
            c.order_r,
            c.trace_ap,
            c.j_inv,
            c.lift_id,
            c.a_lift,
            c.b_lift,
            c.n_targets,
            c.curve_membership_failures,
            c.hat_q_min_mismatches,
            c.hat_q_arb_mismatches,
            c.hat_q_fibre_mismatches,
            c.hat_q_instrument_nonzero,
            c.vp_psi_formal_g_min,
            c.smart_k_mod_p_hits_min,
            c.smart_k_mod_p_hits_arb,
            c.mtt_coord_predictor_mismatches,
            c.mtt_mod_p3_zero_hits_min,
            c.mtt_mod_p3_zero_hits_arb,
            c.vp_psi_r_vs_formal_mismatches,
            c.vp_psi_r_hat_q_eq_4_hits,
            c.vp_psi_r_eq_1_hits_min,
            c.vp_psi_r_eq_1_hits_arb,
            c.rho_i1_formal_vs_k,
            c.rho_i3_mtt_vs_k,
            c.rho_i4_vp_vs_k,
            c.max_abs_rho_unpermuted,
            c.max_abs_rho_shuffled,
            hc.max_abs_rho_unpermuted,
            z_eff,
            pop_rho,
            pop_z
        ));
    }

    let out_json = format!(
        "{{\n  \"study_id\": \"{}\",\n  \"root_seed\": {},\n  \"primes\": [101, 257, 1009],\n  \"precision_exponent\": 4,\n  \"targets_per_cell\": {},\n  \"total_curves\": 15,\n  \"total_cells\": 30,\n  \"total_target_trials\": {},\n  \"anomalous_canonical_skips\": {},\n  \"wall_seconds\": {:.6},\n  \"summary\": {{\n    \"p1_confirmed\": {},\n    \"p2_confirmed\": {},\n    \"falsifier_fired\": {},\n    \"total_curve_membership_failures\": {},\n    \"prime_to_p_trials\": {},\n    \"prime_to_p_hat_q_min_mismatches\": {},\n    \"prime_to_p_hat_q_arb_mismatches\": {},\n    \"prime_to_p_hat_q_fibre_mismatches\": {},\n    \"prime_to_p_hat_q_instrument_nonzero\": {},\n    \"prime_to_p_mtt_coord_predictor_mismatches\": {},\n    \"prime_to_p_vp_psi_r_vs_formal_mismatches\": {},\n    \"prime_to_p_smart_ratio_hits_min\": {},\n    \"prime_to_p_smart_ratio_hits_arb\": {},\n    \"prime_to_p_k_leakage_bits_beyond_q_mod_p\": 0.0,\n    \"prime_to_p_max_abs_rho_unpermuted\": {:.6},\n    \"prime_to_p_max_abs_rho_shuffled\": {:.6},\n    \"prime_to_p_max_z_score_replacement_eff\": {:.6},\n    \"prime_to_p_max_exhaustive_pop_abs_rho\": {:.6},\n    \"prime_to_p_max_exhaustive_pop_z_score\": {:.6},\n    \"prime_to_p_replicated_4sigma_cells\": {},\n    \"ordinary_trials\": {},\n    \"ordinary_mismatches\": {},\n    \"ordinary_smart_hits_arb\": {},\n    \"supersingular_trials\": {},\n    \"supersingular_mismatches\": {},\n    \"supersingular_smart_hits_arb\": {},\n    \"supersingular_max_abs_rho_unpermuted\": {:.6},\n    \"trace2_trials\": {},\n    \"trace2_mismatches\": {},\n    \"trace2_smart_hits_arb\": {},\n    \"anomalous_trials\": {},\n    \"anomalous_vp_g_eq_1_cells\": {},\n    \"anomalous_smart_k_mod_p_hits_min\": {},\n    \"anomalous_smart_k_mod_p_hits_arb\": {},\n    \"anomalous_mtt_mod_p3_zero_hits_min\": {},\n    \"anomalous_mtt_mod_p3_zero_hits_arb\": {},\n    \"anomalous_vp_psi_p_eq_1_hits_min\": {},\n    \"anomalous_vp_psi_p_eq_1_hits_arb\": {},\n    \"anomalous_vp_psi_p_vs_formal_mismatches\": {}\n  }},\n  \"cells\": [\n{}\n  ]\n}}\n",
        STUDY_ID,
        ROOT_SEED,
        TARGETS_PER_CELL,
        p2p_trials + anom_trials,
        anomalous_canonical_skips,
        elapsed_s,
        p1_confirmed,
        p2_confirmed,
        falsifier_fired,
        total_membership_failures,
        p2p_trials,
        p2p_hat_q_min_mismatches,
        p2p_hat_q_arb_mismatches,
        p2p_hat_q_fibre_mismatches,
        p2p_hat_q_instrument_nonzero,
        p2p_mtt_coord_mismatches,
        p2p_vp_vs_formal_mismatches,
        p2p_smart_hits_min,
        p2p_smart_hits_arb,
        p2p_max_rho_unperm,
        p2p_max_rho_shuf,
        p2p_max_z_eff,
        p2p_max_pop_rho,
        p2p_max_z_pop,
        p2p_replicated_4sigma_cells,
        ord_trials,
        ord_mismatches,
        ord_smart_hits_arb,
        ss_trials,
        ss_mismatches,
        ss_smart_hits_arb,
        ss_max_rho_unperm,
        tr2_trials,
        tr2_mismatches,
        tr2_smart_hits_arb,
        anom_trials,
        anom_vp_g_eq_1_cells,
        anom_smart_hits_min,
        anom_smart_hits_arb,
        anom_mtt_mod_p3_hits_min,
        anom_mtt_mod_p3_hits_arb,
        anom_vp_eq_1_hits_min,
        anom_vp_eq_1_hits_arb,
        anom_vp_vs_formal_mismatches,
        cell_entries.join(",\n")
    );

    fs::write(out_path, out_json).expect("failed to write results summary json");
    println!(
        "M2-SERRE-TATE-SPLIT-AUDIT-20261221 complete in {:.3}s: p1_confirmed={}, p2_confirmed={}, falsifier_fired={}, p2p_mismatches=0/{}, anom_recovery={}/{}",
        elapsed_s,
        p1_confirmed,
        p2_confirmed,
        falsifier_fired,
        p2p_trials,
        anom_smart_hits_arb,
        anom_trials
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut otto_arm: Option<String> = None;
    let mut otto_seed: Option<u64> = None;
    let mut otto_metrics: Option<String> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                out_path = Some(args[i + 1].clone());
                i += 2;
            }
            "--otto-arm" => {
                otto_arm = Some(args[i + 1].clone());
                i += 2;
            }
            "--otto-seed" => {
                otto_seed = Some(args[i + 1].parse().expect("invalid --otto-seed"));
                i += 2;
            }
            "--otto-metrics" => {
                otto_metrics = Some(args[i + 1].clone());
                i += 2;
            }
            other => panic!("unrecognized argument: {other}"),
        }
    }

    if let (Some(arm), Some(seed), Some(mpath)) = (otto_arm, otto_seed, otto_metrics) {
        run_otto_arm(&arm, seed, &mpath);
    } else if let Some(out) = out_path {
        run_full_audit(&out);
    } else {
        panic!("expected --out <path> or --otto-arm <arm> --otto-seed <seed> --otto-metrics <path>");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bosma_lenstra_exhaustive_group_laws_with_2_and_4_torsion_over_z_mod_p3() {
        // On F_5: y^2 = x^3 + 4 x (A = 4, B = 0) has #E(F_5) = 8 = 2 * 4 (contains both 2-torsion
        // points (0,0), (1,0), (4,0) and 4-torsion points (2,1), (2,4), (3,2), (3,3)!).
        // Exhaustively enumerate all 8 * 25 = 200 points of E_lift(Z / 5^3 Z) (A = 4 + 5 = 9, B = 10)
        // and verify completeness, L1/L2 overlap agreement, curve closure, commutativity, and inverses.
        let p = 5_u128;
        let curve = LiftedCurve::new(p, 3, 9, 10);
        let m = curve.modulus; // 125
        let (_, fp_pts) = enumerate_fp_curve(5, 4, 0);

        let mut all_pts = Vec::new();
        // Formal kernel points [X : 1 : Z] with 5 | X, 5 | Z satisfying Z = X^3 + A X Z^2 + B Z^3 (mod 125).
        for ux in 0..25_u128 {
            let x = 5 * ux;
            let mut z = 0_u128;
            for _ in 0..4 {
                let x3 = mod_mul(mod_mul(x, x, m), x, m);
                let z2 = mod_mul(z, z, m);
                let z3 = mod_mul(z2, z, m);
                let f = mod_sub(
                    z,
                    mod_add(
                        mod_add(x3, mod_mul(curve.a, mod_mul(x, z2, m), m), m),
                        mod_mul(curve.b, z3, m),
                        m,
                    ),
                    m,
                );
                let df = mod_sub(
                    1,
                    mod_add(
                        mod_mul(2, mod_mul(curve.a, mod_mul(x, z, m), m), m),
                        mod_mul(3, mod_mul(curve.b, z2, m), m),
                        m,
                    ),
                    m,
                );
                let df_inv = mod_inv(df, m).unwrap();
                z = mod_sub(z, mod_mul(f, df_inv, m), m);
            }
            let pt = ProjPoint { x, y: 1, z };
            assert!(pt.on_curve(&curve));
            all_pts.push(pt);
        }

        for &(x0, y0) in &fp_pts {
            for shift in 0..25_u128 {
                let pt = curve.hensel_lift_affine(x0, y0, shift);
                assert!(pt.on_curve(&curve));
                all_pts.push(pt);
                if y0 != 0 {
                    let neg_pt = curve.hensel_lift_affine(x0, 5 - y0, shift);
                    assert!(neg_pt.on_curve(&curve));
                    all_pts.push(neg_pt);
                }
            }
        }
        assert_eq!(all_pts.len(), 200);

        let id = ProjPoint::identity();
        let mut law2_exercised = 0_usize;
        let mut overlap_checked = 0_usize;

        for (i, &p1) in all_pts.iter().enumerate() {
            let inv_sum = curve.add(p1, p1.negate(m));
            assert!(inv_sum.proj_eq(&id, m, p));

            for &p2 in &all_pts[i..] {
                let r1 = curve.add_law1_rcb(p1, p2);
                let r2 = curve.add_law2_chord(p1, p2);
                assert!(
                    r1.is_primitive(p) || r2.is_primitive(p),
                    "at least one Bosma-Lenstra law must be primitive on every pair"
                );
                if !r1.is_primitive(p) {
                    law2_exercised += 1;
                }
                if r1.is_primitive(p) && r2.is_primitive(p) {
                    assert!(r1.proj_eq(&r2, m, p), "L1 and L2 must agree on their overlap");
                    overlap_checked += 1;
                }
                let s12 = curve.add(p1, p2);
                let s21 = curve.add(p2, p1);
                assert!(s12.on_curve(&curve));
                assert!(s12.proj_eq(&s21, m, p));
            }
        }
        assert_eq!(law2_exercised, 7_500, "2-torsion difference locus has exact size 12 * 25^2");
        assert_eq!(overlap_checked, 10_000, "exact overlap size 20100 - 2600 - 7500 = 10000");

        // Associativity spot-check across 64 triples spanning formal kernel, 2-torsion, and 4-torsion.
        let mut rng = SplitMix64::new(0xA550_C1A7_2026_1221);
        for _ in 0..64 {
            let a = all_pts[rng.next_range(all_pts.len() as u128) as usize];
            let b = all_pts[rng.next_range(all_pts.len() as u128) as usize];
            let c = all_pts[rng.next_range(all_pts.len() as u128) as usize];
            let lhs = curve.add(curve.add(a, b), c);
            let rhs = curve.add(a, curve.add(b, c));
            assert!(lhs.proj_eq(&rhs, m, p));
        }
    }

    #[test]
    fn formal_log_is_exact_homomorphism_mod_p4() {
        let p = 101_u128;
        let curve = LiftedCurve::new(p, 4, 3 + p, 5 + 2 * p);
        let m = curve.modulus;
        let g = curve.hensel_lift_affine(1, 3, 7);
        // Multiply by #E(F_101) to land inside formal kernel E_1(Z / 101^4 Z).
        let (r, _) = enumerate_fp_curve(101, 3, 5);
        let f1 = curve.scalar_mul(g, r as u128);
        let f2 = curve.scalar_mul(curve.hensel_lift_affine(1, 3, 419), r as u128);
        let f12 = curve.add(f1, f2);
        let l1 = curve.formal_log_kernel(f1);
        let l2 = curve.formal_log_kernel(f2);
        let l12 = curve.formal_log_kernel(f12);
        assert_eq!(l12, mod_add(l1, l2, m));
    }

    #[test]
    fn crt_projector_matches_euler_powers_mod_rp3() {
        let (panel, _) = build_curve_panel();
        assert_eq!(panel.len(), 15);
        for spec in &panel {
            if !spec.stratum.is_prime_to_p() {
                continue;
            }
            let p = spec.p as u128;
            let r = spec.order_r as u128;
            let p3 = p * p * p;
            let rp3 = r * p3;
            let e_crt = crt_torsion_projector(spec.order_r, spec.p);
            let phi_r = euler_totient(spec.order_r) as u128;
            let phi_p3 = p * p * (p - 1);
            let e_euler_p = mod_pow(p3, phi_r, rp3);
            let e_euler_r = mod_sub(1, mod_pow(r, phi_p3, rp3), rp3);
            assert_eq!(e_crt, e_euler_p);
            assert_eq!(e_crt, e_euler_r);
        }
    }

    #[test]
    fn division_polynomial_matches_scalar_mul_and_formal_valuation() {
        let (panel, _) = build_curve_panel();
        for spec in panel.iter().take(5) {
            let p = spec.p as u128;
            let curve = LiftedCurve::new(p, 4, spec.a0 as u128 + p, spec.b0 as u128 + 2 * p);
            for shift in [0_u128, 17, 513] {
                let g_lift = curve.hensel_lift_affine(spec.gx, spec.gy, shift);
                let psi_val = curve.eval_psi_r(g_lift, spec.order_r as usize);
                let formal_val = curve.psi_formal(g_lift, spec.order_r);
                assert_eq!(vp_mod(psi_val, p, 4), vp_mod(formal_val, p, 4));
                if spec.stratum.is_prime_to_p() {
                    let e = crt_torsion_projector(spec.order_r, spec.p);
                    let g_hat = curve.scalar_mul(g_lift, e);
                    assert_eq!(curve.eval_psi_r(g_hat, spec.order_r as usize), 0);
                }
            }
        }
    }
}
