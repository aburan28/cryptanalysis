#![forbid(unsafe_code)]
//! GEN-JAC-COBOUNDARY-AND-MOV — Exact algebraic and empirical evaluator for
//! cuspidal `G_a` (Semaev differential + `Z/p^2 Z` Witt-carry) and nodal `G_m`
//! (split `F_p^*` and inert `T_1(F_p)`) generalized-Jacobian extensions on
//! ordinary prime-order `E(F_p)` vs anomalous `r = p`, `k_emb = 1` (`r | p - 1`)
//! `F_p^*` smooth-prime index calculus, and `k_emb = 2` (`r | p + 1`) transfers.

use std::collections::HashMap;
use std::env;
use std::fs;
use std::time::Instant;

const ROOT_SEED: u64 = 2_026_122_101;

// ---------------------------------------------------------------------------
// Deterministic SplitMix64 PRNG
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn from_parts(tag: u64, p: u64, extra: u64) -> Self {
        let mut s = Self::new(ROOT_SEED ^ tag.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let _ = s.next_u64();
        s.state ^= p.wrapping_mul(0xBF58_476D_1CE4_E5B9);
        let _ = s.next_u64();
        s.state ^= extra.wrapping_mul(0x94D0_49BB_1331_11EB);
        let _ = s.next_u64();
        s
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn gen_range(&mut self, low: u64, high_excl: u64) -> u64 {
        assert!(low < high_excl);
        let span = high_excl - low;
        low + (self.next_u64() % span)
    }
}

// ---------------------------------------------------------------------------
// Exact modular arithmetic & counted F_p operation tracker
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, Default)]
struct FpOps {
    muls: u64,
}

#[inline]
fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
fn fp_mul_c(a: u64, b: u64, p: u64, ops: &mut FpOps) -> u64 {
    ops.muls += 1;
    fp_mul(a, b, p)
}

fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_mul(base, base, p);
        }
    }
    acc
}

fn fp_pow_c(mut base: u64, mut exp: u64, p: u64, ops: &mut FpOps) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul_c(acc, base, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_mul_c(base, base, p, ops);
        }
    }
    acc
}

/// Extended Euclidean modular inverse modulo arbitrary `m` with `gcd(a, m) = 1`.
fn inv_mod(a: u64, m: u64) -> u64 {
    assert!(m > 1 && !a.is_multiple_of(m), "inv_mod called on zero or unit modulus");
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, (a % m) as i128);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "inv_mod: gcd(a, m) != 1");
    let m_i = m as i128;
    ((t % m_i + m_i) % m_i) as u64
}

fn inv_mod_u128(a: u128, m: u128) -> u128 {
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, (a % m) as i128);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "inv_mod_u128: gcd != 1");
    let m_i = m as i128;
    ((t % m_i + m_i) % m_i) as u128
}

/// Counted `F_p` inversion via Fermat `a^{p-2} mod p` so every solver operation
/// is accounted in pure `F_p` multiplications with zero uncounted inversions.
#[inline]
fn fp_inv_c(a: u64, p: u64, ops: &mut FpOps) -> u64 {
    assert!(!a.is_multiple_of(p));
    fp_pow_c(a, p - 2, p, ops)
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    if n.is_multiple_of(3) {
        return n == 3;
    }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

fn legendre_symbol(a: u64, p: u64) -> i32 {
    if a.is_multiple_of(p) {
        return 0;
    }
    let l = fp_pow(a % p, (p - 1) / 2, p);
    if l == 1 { 1 } else { -1 }
}

/// Tonelli-Shanks square root mod odd prime `p`.
fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    loop {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2i = fp_mul(t, t, p);
        while t2i != 1 {
            t2i = fp_mul(t2i, t2i, p);
            i += 1;
            assert!(i < m);
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
}

// ---------------------------------------------------------------------------
// Quadratic extension F_{p^2} = F_p[u] / (u^2 - w0), w0 non-residue in F_p
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct Fp2 {
    c0: u64,
    c1: u64,
}

impl Fp2 {
    fn one() -> Self {
        Self { c0: 1, c1: 0 }
    }

    fn mul(self, rhs: Self, p: u64, w0: u64) -> Self {
        let a0b0 = fp_mul(self.c0, rhs.c0, p);
        let a1b1 = fp_mul(self.c1, rhs.c1, p);
        let c0 = fp_add(a0b0, fp_mul(a1b1, w0, p), p);
        let c1 = fp_add(fp_mul(self.c0, rhs.c1, p), fp_mul(self.c1, rhs.c0, p), p);
        Self { c0, c1 }
    }

    fn inv(self, p: u64, w0: u64) -> Self {
        // (c0 - c1 u) / (c0^2 - w0 c1^2)
        let norm = fp_sub(
            fp_mul(self.c0, self.c0, p),
            fp_mul(w0, fp_mul(self.c1, self.c1, p), p),
            p,
        );
        let inv_n = inv_mod(norm, p);
        Self {
            c0: fp_mul(self.c0, inv_n, p),
            c1: fp_mul(fp_neg(self.c1, p), inv_n, p),
        }
    }

    fn pow(mut self, mut exp: u64, p: u64, w0: u64) -> Self {
        let mut acc = Self::one();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(self, p, w0);
            }
            exp >>= 1;
            if exp > 0 {
                self = self.mul(self, p, w0);
            }
        }
        acc
    }
}

// ---------------------------------------------------------------------------
// Elliptic Curve E: y^2 = x^3 + a x + b over F_p
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
}

impl Curve {
    fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let a = a % p;
        let b = b % p;
        let a3 = fp_mul(a, fp_mul(a, a, p), p);
        let b2 = fp_mul(b, b, p);
        let disc = fp_add(fp_mul(4 % p, a3, p), fp_mul(27 % p, b2, p), p);
        if disc == 0 {
            None
        } else {
            Some(Self { p, a, b })
        }
    }

    fn rhs(&self, x: u64) -> u64 {
        let x2 = fp_mul(x, x, self.p);
        let x3 = fp_mul(x2, x, self.p);
        fp_add(fp_add(x3, fp_mul(self.a, x, self.p), self.p), self.b, self.p)
    }

    #[cfg(test)]
    fn on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => fp_mul(y, y, self.p) == self.rhs(x),
        }
    }

    fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, fp_neg(y, self.p)),
        }
    }

    fn add(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    let num = fp_add(fp_mul(3 % p, fp_mul(x1, x1, p), p), self.a, p);
                    let den = inv_mod(fp_add(y1, y1, p), p);
                    let lam = fp_mul(num, den, p);
                    let x3 = fp_sub(fp_mul(lam, lam, p), fp_add(x1, x1, p), p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, p);
                    let den = inv_mod(fp_sub(x2, x1, p), p);
                    let lam = fp_mul(num, den, p);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    fn add_c(&self, p1: Point, p2: Point, ops: &mut FpOps) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    let x1_sq = fp_mul_c(x1, x1, p, ops);
                    let num = fp_add(fp_mul_c(3 % p, x1_sq, p, ops), self.a, p);
                    let den = fp_inv_c(fp_add(y1, y1, p), p, ops);
                    let lam = fp_mul_c(num, den, p, ops);
                    let x3 = fp_sub(fp_mul_c(lam, lam, p, ops), fp_add(x1, x1, p), p);
                    let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, ops), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, p);
                    let den = fp_inv_c(fp_sub(x2, x1, p), p, ops);
                    let lam = fp_mul_c(num, den, p, ops);
                    let x3 = fp_sub(fp_sub(fp_mul_c(lam, lam, p, ops), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, ops), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    /// Exact curve order `#E(F_p)`: direct Legendre sum for `p <= 20000`,
    /// or BSGS inside Hasse's interval `[p + 1 - 2 sqrt(p), p + 1 + 2 sqrt(p)]`
    /// cross-checked on two independent points + quadratic twist sum `2(p + 1)`.
    fn order(&self) -> u64 {
        let p = self.p;
        if p <= 20_000 {
            let mut sum = 1i64 + p as i64;
            for x in 0..p {
                sum += legendre_symbol(self.rhs(x), p) as i64;
            }
            return sum as u64;
        }
        // Deterministic Mestre-BSGS using curve + twist so order is uniquely certified.
        let bound = (2.0 * (p as f64).sqrt()).ceil() as i64 + 2;
        let low = (p as i64 + 1 - bound).max(1) as u64;
        let high = (p as i64 + 1 + bound) as u64;
        let mut cands: Vec<u64> = (low..=high).collect();
        // Filter candidate orders `n` across random points on `E(F_p)`.
        let mut x_scan = 0u64;
        while cands.len() > 1 && x_scan < p {
            if let Some(y) = fp_sqrt(self.rhs(x_scan), p) {
                let pt = Point::Affine(x_scan, y);
                let step_m = ((2 * bound + 1) as f64).sqrt().ceil() as u64 + 1;
                let mut baby = HashMap::with_capacity(step_m as usize + 2);
                let mut cur = Point::Infinity;
                for j in 0..step_m {
                    baby.entry(cur).or_insert(j);
                    cur = self.add(cur, pt);
                }
                let giant_step = cur; // +[step_m]P so base_pt + q_idx * giant_step = [low + q*m]P
                let base_pt = self.scalar_mul(low, pt);
                // Check only remaining candidates:
                cands.retain(|&n| {
                    let diff = n - low;
                    let q_idx = diff / step_m;
                    let r_idx = diff % step_m;
                    let g = self.add(base_pt, self.scalar_mul(q_idx, giant_step));
                    // [low - q*m] P == -[r] P  <=>  [n] P == O
                    let neg_r = self.neg(self.scalar_mul(r_idx, pt));
                    g == neg_r
                });
            }
            x_scan += 1;
        }
        if cands.len() == 1 {
            return cands[0];
        }
        // Disambiguate non-cyclic group via quadratic twist `#E + #E_twist = 2(p + 1)`.
        let mut z = 2u64;
        while legendre_symbol(z, p) != -1 {
            z += 1;
        }
        let z2 = fp_mul(z, z, p);
        let z3 = fp_mul(z2, z, p);
        let twist = Curve::new(p, fp_mul(self.a, z2, p), fp_mul(self.b, z3, p)).unwrap();
        let mut twist_cands: Vec<u64> = cands.iter().map(|&n| 2 * (p + 1) - n).collect();
        let mut xt = 0u64;
        while twist_cands.len() > 1 && xt < p {
            if let Some(y) = fp_sqrt(twist.rhs(xt), p) {
                let pt = Point::Affine(xt, y);
                twist_cands.retain(|&nt| twist.scalar_mul(nt, pt) == Point::Infinity);
            }
            xt += 1;
        }
        assert_eq!(twist_cands.len(), 1, "curve order uniquely determined");
        2 * (p + 1) - twist_cands[0]
    }

    #[cfg(test)]
    fn enumerate_points(&self) -> Vec<Point> {
        let mut pts = vec![Point::Infinity];
        for x in 0..self.p {
            let r = self.rhs(x);
            if r == 0 {
                pts.push(Point::Affine(x, 0));
            } else if let Some(y) = fp_sqrt(r, self.p) {
                let y2 = fp_neg(y, self.p);
                if y <= y2 {
                    pts.push(Point::Affine(x, y));
                    if y != y2 {
                        pts.push(Point::Affine(x, y2));
                    }
                } else {
                    pts.push(Point::Affine(x, y2));
                    pts.push(Point::Affine(x, y));
                }
            }
        }
        pts
    }

    fn sample_non_identity_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(0, self.p);
            if let Some(y) = fp_sqrt(self.rhs(x), self.p) {
                let y_sel = if rng.next_u64() & 1 == 0 {
                    y
                } else {
                    fp_neg(y, self.p)
                };
                return Point::Affine(x, y_sel);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Four 1-D Abelian Extensions of E(F_p)
// ---------------------------------------------------------------------------

/// 1. Cuspidal `G_a` (Semaev 1998 / `J_{2(O)}(F_p)`): chord/tangent slope 2-cocycle in `F_p`.
fn cocycle_cuspidal_ga(curve: &Curve, p1: Point, p2: Point) -> u64 {
    let p = curve.p;
    match (p1, p2) {
        (Point::Infinity, _) | (_, Point::Infinity) => 0,
        (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
            if x1 == x2 {
                if fp_add(y1, y2, p) == 0 {
                    0
                } else {
                    let num = fp_add(fp_mul(3 % p, fp_mul(x1, x1, p), p), curve.a, p);
                    let den = inv_mod(fp_add(y1, y1, p), p);
                    fp_mul(num, den, p)
                }
            } else {
                let num = fp_sub(y2, y1, p);
                let den = inv_mod(fp_sub(x2, x1, p), p);
                fp_mul(num, den, p)
            }
        }
    }
}

fn cocycle_cuspidal_ga_c(curve: &Curve, p1: Point, p2: Point, ops: &mut FpOps) -> u64 {
    let p = curve.p;
    match (p1, p2) {
        (Point::Infinity, _) | (_, Point::Infinity) => 0,
        (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
            if x1 == x2 {
                if fp_add(y1, y2, p) == 0 {
                    0
                } else {
                    let x1_sq = fp_mul_c(x1, x1, p, ops);
                    let num = fp_add(fp_mul_c(3 % p, x1_sq, p, ops), curve.a, p);
                    let den = fp_inv_c(fp_add(y1, y1, p), p, ops);
                    fp_mul_c(num, den, p, ops)
                }
            } else {
                let num = fp_sub(y2, y1, p);
                let den = fp_inv_c(fp_sub(x2, x1, p), p, ops);
                fp_mul_c(num, den, p, ops)
            }
        }
    }
}

/// 2. `Z / p^2 Z` Witt-carry `G_a` extension `0 -> F_p -> E_tilde(Z / p^2 Z) -> E(F_p) -> 0`
///    on odd-order subgroups (`2 P != O` for `P != O`).
#[derive(Clone, Copy, Debug)]
struct WittLift {
    curve: Curve,
    p2: u128,
    a_lift: u128,
    b_lift: u128,
}

impl WittLift {
    fn new(curve: Curve, twist_idx: u64) -> Self {
        let p_u = curve.p as u128;
        let p2 = p_u * p_u;
        let a_lift = (curve.a as u128 + (twist_idx % curve.p) as u128 * p_u) % p2;
        let b_lift = (curve.b as u128 + ((2 * twist_idx + 1) % curve.p) as u128 * p_u) % p2;
        Self {
            curve,
            p2,
            a_lift,
            b_lift,
        }
    }

    fn hensel_section(&self, pt: Point) -> Option<(u128, u128)> {
        match pt {
            Point::Infinity => None,
            Point::Affine(x, y) => {
                assert!(y != 0, "Witt Hensel section requires non-2-torsion point");
                let p = self.curve.p;
                let p_u = p as u128;
                let p2 = self.p2;
                let x_u = x as u128;
                let y_u = y as u128;
                let x2 = (x_u * x_u) % p2;
                let x3 = (x2 * x_u) % p2;
                let rhs = (x3 + (self.a_lift * x_u) % p2 + self.b_lift) % p2;
                let y_sq = (y_u * y_u) % p2;
                let diff = (rhs + p2 - y_sq) % p2;
                debug_assert_eq!(diff % p_u, 0);
                let delta = ((diff / p_u) % p_u) as u64;
                let inv_2y = inv_mod(fp_add(y, y, p), p);
                let t = fp_mul(delta, inv_2y, p) as u128;
                let y_lift = (y_u + t * p_u) % p2;
                Some((x_u, y_lift))
            }
        }
    }

    fn cocycle(&self, p1: Point, p2_pt: Point) -> u64 {
        let p = self.curve.p;
        let p_u = p as u128;
        let p2 = self.p2;
        let sum_fp = self.curve.add(p1, p2_pt);
        let (Some((x1, y1)), Some((x2, y2)), Some((xs, _ys))) = (
            self.hensel_section(p1),
            self.hensel_section(p2_pt),
            self.hensel_section(sum_fp),
        ) else {
            return 0;
        };
        let Point::Affine(_x3_fp, y3_fp) = sum_fp else {
            return 0;
        };
        let lam = if x1 == x2 {
            let x1_sq = (x1 * x1) % p2;
            let num = (3 * x1_sq + self.a_lift) % p2;
            let den = inv_mod_u128((2 * y1) % p2, p2);
            (num * den) % p2
        } else {
            let num = (y2 + p2 - y1) % p2;
            let den = inv_mod_u128((x2 + p2 - x1) % p2, p2);
            (num * den) % p2
        };
        let lam_sq = (lam * lam) % p2;
        let x3_lift = (lam_sq + 2 * p2 - x1 - x2) % p2;
        let dx_carry = (((x3_lift + p2 - xs) % p2) / p_u) as u64;
        let inv_2y3 = inv_mod(fp_add(y3_fp, y3_fp, p), p);
        fp_mul(dx_carry % p, inv_2y3, p)
    }
}

/// Leading uniformizer coefficient `val_R(l_{P, Q}) in F_p^*` wrt `u = x - x_0`
/// at `R = (x_0, y_R)` (`y_R != 0`), handling all support collisions `m_R in {0, 1, 2, 3}`.
fn line_uniformizer_val(
    curve: &Curve,
    x1: u64,
    y1: u64,
    lam: u64,
    x0: u64,
    y_r: u64,
) -> u64 {
    let p = curve.p;
    let c0 = fp_sub(fp_sub(y_r, y1, p), fp_mul(lam, fp_sub(x0, x1, p), p), p);
    if c0 != 0 {
        return c0;
    }
    let inv_2yr = inv_mod(fp_add(y_r, y_r, p), p);
    let s1 = fp_mul(
        fp_add(fp_mul(3 % p, fp_mul(x0, x0, p), p), curve.a, p),
        inv_2yr,
        p,
    );
    let c1 = fp_sub(s1, lam, p);
    if c1 != 0 {
        return c1;
    }
    let s2 = fp_mul(
        fp_sub(fp_mul(3 % p, x0, p), fp_mul(s1, s1, p), p),
        inv_2yr,
        p,
    );
    if s2 != 0 {
        return s2;
    }
    let s3 = fp_mul(
        fp_sub(1, fp_mul(2 % p, fp_mul(s1, s2, p), p), p),
        inv_2yr,
        p,
    );
    assert!(s3 != 0, "degree-3 line divisor cannot vanish to order >= 4");
    s3
}

fn line_uniformizer_val_c(
    curve: &Curve,
    x1: u64,
    y1: u64,
    lam: u64,
    x0: u64,
    y_r: u64,
    ops: &mut FpOps,
) -> u64 {
    let p = curve.p;
    let c0 = fp_sub(
        fp_sub(y_r, y1, p),
        fp_mul_c(lam, fp_sub(x0, x1, p), p, ops),
        p,
    );
    if c0 != 0 {
        return c0;
    }
    let inv_2yr = fp_inv_c(fp_add(y_r, y_r, p), p, ops);
    let x0_sq = fp_mul_c(x0, x0, p, ops);
    let s1 = fp_mul_c(
        fp_add(fp_mul_c(3 % p, x0_sq, p, ops), curve.a, p),
        inv_2yr,
        p,
        ops,
    );
    let c1 = fp_sub(s1, lam, p);
    if c1 != 0 {
        return c1;
    }
    let s1_sq = fp_mul_c(s1, s1, p, ops);
    let s2 = fp_mul_c(
        fp_sub(fp_mul_c(3 % p, x0, p, ops), s1_sq, p),
        inv_2yr,
        p,
        ops,
    );
    if s2 != 0 {
        return s2;
    }
    let two_s1_s2 = fp_mul_c(2 % p, fp_mul_c(s1, s2, p, ops), p, ops);
    let s3 = fp_mul_c(fp_sub(1, two_s1_s2, p), inv_2yr, p, ops);
    assert!(s3 != 0);
    s3
}

/// 3. Split nodal `G_m` generalized Jacobian `J_m(F_p)` (`m = (P_0) + (-P_0)`, `P_0 = (x_0, y_0)`):
///    `f_mul(P, Q) = val_{P_0}(l_{P,Q}) / val_{-P_0}(l_{P,Q}) in F_p^*`.
fn cocycle_split_nodal_gm(curve: &Curve, x0: u64, y0: u64, p1: Point, p2: Point) -> u64 {
    let p = curve.p;
    match (p1, p2) {
        (Point::Infinity, _) | (_, Point::Infinity) => 1,
        (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
            let lam = if x1 == x2 {
                if fp_add(y1, y2, p) == 0 {
                    return 1;
                }
                let num = fp_add(fp_mul(3 % p, fp_mul(x1, x1, p), p), curve.a, p);
                fp_mul(num, inv_mod(fp_add(y1, y1, p), p), p)
            } else {
                fp_mul(fp_sub(y2, y1, p), inv_mod(fp_sub(x2, x1, p), p), p)
            };
            let v_pos = line_uniformizer_val(curve, x1, y1, lam, x0, y0);
            let v_neg = line_uniformizer_val(curve, x1, y1, lam, x0, fp_neg(y0, p));
            fp_mul(v_pos, inv_mod(v_neg, p), p)
        }
    }
}

fn cocycle_split_nodal_gm_c(
    curve: &Curve,
    x0: u64,
    y0: u64,
    p1: Point,
    p2: Point,
    ops: &mut FpOps,
) -> u64 {
    let p = curve.p;
    match (p1, p2) {
        (Point::Infinity, _) | (_, Point::Infinity) => 1,
        (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
            let lam = if x1 == x2 {
                if fp_add(y1, y2, p) == 0 {
                    return 1;
                }
                let x1_sq = fp_mul_c(x1, x1, p, ops);
                let num = fp_add(fp_mul_c(3 % p, x1_sq, p, ops), curve.a, p);
                let den = fp_inv_c(fp_add(y1, y1, p), p, ops);
                fp_mul_c(num, den, p, ops)
            } else {
                let den = fp_inv_c(fp_sub(x2, x1, p), p, ops);
                fp_mul_c(fp_sub(y2, y1, p), den, p, ops)
            };
            let v_pos = line_uniformizer_val_c(curve, x1, y1, lam, x0, y0, ops);
            let v_neg = line_uniformizer_val_c(curve, x1, y1, lam, x0, fp_neg(y0, p), ops);
            let inv_neg = fp_inv_c(v_neg, p, ops);
            fp_mul_c(v_pos, inv_neg, p, ops)
        }
    }
}

/// 4. Inert nodal `G_m` generalized Jacobian `J_{m_inert}(F_p)` (`m = (P_0) + (P_0^p)` with
///    `P_0 = (x_0, u) in E(F_{p^2}) \ E(F_p)`, `u^2 = w_0 = x_0^3 + a x_0 + b` non-residue):
///    `f_inert(P, Q) = (alpha + u) / (alpha - u) in T_1(F_p) subset F_{p^2}^*`.
fn cocycle_inert_nodal_gm(curve: &Curve, x0: u64, w0: u64, p1: Point, p2: Point) -> Fp2 {
    let p = curve.p;
    match (p1, p2) {
        (Point::Infinity, _) | (_, Point::Infinity) => Fp2::one(),
        (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
            let lam = if x1 == x2 {
                if fp_add(y1, y2, p) == 0 {
                    return Fp2::one();
                }
                let num = fp_add(fp_mul(3 % p, fp_mul(x1, x1, p), p), curve.a, p);
                fp_mul(num, inv_mod(fp_add(y1, y1, p), p), p)
            } else {
                fp_mul(fp_sub(y2, y1, p), inv_mod(fp_sub(x2, x1, p), p), p)
            };
            let alpha = fp_sub(fp_neg(y1, p), fp_mul(lam, fp_sub(x0, x1, p), p), p);
            let a2 = fp_mul(alpha, alpha, p);
            let den = inv_mod(fp_sub(a2, w0, p), p);
            Fp2 {
                c0: fp_mul(fp_add(a2, w0, p), den, p),
                c1: fp_mul(fp_add(alpha, alpha, p), den, p),
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Extension group arithmetic & O(log r) fiber extraction
// ---------------------------------------------------------------------------

fn ext_add_fp(curve: &Curve, a: (Point, u64), b: (Point, u64)) -> (Point, u64) {
    let f = cocycle_cuspidal_ga(curve, a.0, b.0);
    let pt = curve.add(a.0, b.0);
    let fib = fp_add(fp_add(a.1, b.1, curve.p), f, curve.p);
    (pt, fib)
}

fn ext_scalar_fp(curve: &Curve, mut k: u64, mut base: (Point, u64)) -> (Point, u64) {
    let mut acc = (Point::Infinity, 0u64);
    while k > 0 {
        if k & 1 == 1 {
            acc = ext_add_fp(curve, acc, base);
        }
        k >>= 1;
        if k > 0 {
            base = ext_add_fp(curve, base, base);
        }
    }
    acc
}

fn ext_scalar_fp_c(
    curve: &Curve,
    mut k: u64,
    mut base: (Point, u64),
    ops: &mut FpOps,
) -> (Point, u64) {
    let mut acc = (Point::Infinity, 0u64);
    while k > 0 {
        if k & 1 == 1 {
            let f = cocycle_cuspidal_ga_c(curve, acc.0, base.0, ops);
            let pt = curve.add_c(acc.0, base.0, ops);
            acc = (pt, fp_add(fp_add(acc.1, base.1, curve.p), f, curve.p));
        }
        k >>= 1;
        if k > 0 {
            let f = cocycle_cuspidal_ga_c(curve, base.0, base.0, ops);
            let pt = curve.add_c(base.0, base.0, ops);
            base = (pt, fp_add(fp_add(base.1, base.1, curve.p), f, curve.p));
        }
    }
    acc
}

fn ext_add_witt(witt: &WittLift, a: (Point, u64), b: (Point, u64)) -> (Point, u64) {
    let p = witt.curve.p;
    let f = witt.cocycle(a.0, b.0);
    let pt = witt.curve.add(a.0, b.0);
    (pt, fp_add(fp_add(a.1, b.1, p), f, p))
}

fn ext_scalar_witt(witt: &WittLift, mut k: u64, mut base: (Point, u64)) -> (Point, u64) {
    let mut acc = (Point::Infinity, 0u64);
    while k > 0 {
        if k & 1 == 1 {
            acc = ext_add_witt(witt, acc, base);
        }
        k >>= 1;
        if k > 0 {
            base = ext_add_witt(witt, base, base);
        }
    }
    acc
}

fn ext_add_gm(curve: &Curve, x0: u64, y0: u64, a: (Point, u64), b: (Point, u64)) -> (Point, u64) {
    let p = curve.p;
    let f = cocycle_split_nodal_gm(curve, x0, y0, a.0, b.0);
    let pt = curve.add(a.0, b.0);
    let fib = fp_mul(fp_mul(a.1, b.1, p), f, p);
    (pt, fib)
}

fn ext_scalar_gm(
    curve: &Curve,
    x0: u64,
    y0: u64,
    mut k: u64,
    mut base: (Point, u64),
) -> (Point, u64) {
    let mut acc = (Point::Infinity, 1u64);
    while k > 0 {
        if k & 1 == 1 {
            acc = ext_add_gm(curve, x0, y0, acc, base);
        }
        k >>= 1;
        if k > 0 {
            base = ext_add_gm(curve, x0, y0, base, base);
        }
    }
    acc
}

fn ext_scalar_gm_c(
    curve: &Curve,
    x0: u64,
    y0: u64,
    mut k: u64,
    mut base: (Point, u64),
    ops: &mut FpOps,
) -> (Point, u64) {
    let p = curve.p;
    let mut acc = (Point::Infinity, 1u64);
    while k > 0 {
        if k & 1 == 1 {
            let f = cocycle_split_nodal_gm_c(curve, x0, y0, acc.0, base.0, ops);
            let pt = curve.add_c(acc.0, base.0, ops);
            let fib = fp_mul_c(fp_mul_c(acc.1, base.1, p, ops), f, p, ops);
            acc = (pt, fib);
        }
        k >>= 1;
        if k > 0 {
            let f = cocycle_split_nodal_gm_c(curve, x0, y0, base.0, base.0, ops);
            let pt = curve.add_c(base.0, base.0, ops);
            let fib = fp_mul_c(fp_mul_c(base.1, base.1, p, ops), f, p, ops);
            base = (pt, fib);
        }
    }
    acc
}

fn ext_add_inert(
    curve: &Curve,
    x0: u64,
    w0: u64,
    a: (Point, Fp2),
    b: (Point, Fp2),
) -> (Point, Fp2) {
    let p = curve.p;
    let f = cocycle_inert_nodal_gm(curve, x0, w0, a.0, b.0);
    let pt = curve.add(a.0, b.0);
    let fib = a.1.mul(b.1, p, w0).mul(f, p, w0);
    (pt, fib)
}

fn ext_scalar_inert(
    curve: &Curve,
    x0: u64,
    w0: u64,
    mut k: u64,
    mut base: (Point, Fp2),
) -> (Point, Fp2) {
    let mut acc = (Point::Infinity, Fp2::one());
    while k > 0 {
        if k & 1 == 1 {
            acc = ext_add_inert(curve, x0, w0, acc, base);
        }
        k >>= 1;
        if k > 0 {
            base = ext_add_inert(curve, x0, w0, base, base);
        }
    }
    acc
}

// ---------------------------------------------------------------------------
// Matched 16-lane Montgomery-batched Distinguished-Point Pollard Rho in E[r](F_p)
// ---------------------------------------------------------------------------

/// High-speed 16-lane affine Pollard rho with Montgomery simultaneous batch
/// inversion across lanes (only 1 `F_p` inversion + 45 `F_p` muls per 16 steps),
/// counting every single `F_p` multiplication via `FpOps`.
fn pollard_rho_batched_16(
    curve: &Curve,
    r: u64,
    g: Point,
    q: Point,
    seed: u64,
    ops: &mut FpOps,
) -> u64 {
    const BRANCHES: usize = 16;
    const LANES: usize = 16;
    let p = curve.p;
    let mut rng = SplitMix64::new(seed ^ 0xD1B5_4A32_D192_ED03);

    // Precompute 16 deterministic random walk step points R_j = [a_j]G + [b_j]Q
    let mut step_a = [0u64; BRANCHES];
    let mut step_b = [0u64; BRANCHES];
    let mut step_pt = [Point::Infinity; BRANCHES];
    for j in 0..BRANCHES {
        loop {
            let aj = rng.gen_range(1, r);
            let bj = rng.gen_range(1, r);
            let rj = curve.add_c(
                scalar_mul_c(curve, aj, g, ops),
                scalar_mul_c(curve, bj, q, ops),
                ops,
            );
            if matches!(rj, Point::Affine(_, _)) {
                step_a[j] = aj;
                step_b[j] = bj;
                step_pt[j] = rj;
                break;
            }
        }
    }

    // Distinguished-point mask (~ sqrt(r) / 16 steps per DP)
    let dp_bits = (((r as f64).sqrt() / 16.0).log2().floor() as i32).clamp(0, 10) as u32;
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut walker_a = [0u64; LANES];
    let mut walker_b = [0u64; LANES];
    let mut walker_pt = [Point::Infinity; LANES];
    for i in 0..LANES {
        loop {
            let ai = rng.gen_range(1, r);
            let bi = rng.gen_range(1, r);
            let pi = curve.add_c(
                scalar_mul_c(curve, ai, g, ops),
                scalar_mul_c(curve, bi, q, ops),
                ops,
            );
            if matches!(pi, Point::Affine(_, _)) {
                walker_a[i] = ai;
                walker_b[i] = bi;
                walker_pt[i] = pi;
                break;
            }
        }
    }

    let mut dp_table: HashMap<(u64, u64), (u64, u64)> = HashMap::new();
    let max_iters_before_reseed = ((r as f64).sqrt() as u64 * 12).max(256);
    let mut lane_steps = [0u64; LANES];

    loop {
        // Check distinguished points on current lane positions
        for i in 0..LANES {
            if let Point::Affine(x, y) = walker_pt[i] {
                if (x & dp_mask) == 0 {
                    if let Some(&(prev_a, prev_b)) = dp_table.get(&(x, y)) {
                        let da = fp_sub(walker_a[i], prev_a, r);
                        let db = fp_sub(prev_b, walker_b[i], r);
                        if db != 0 {
                            let k = fp_mul(da, inv_mod(db, r), r);
                            if k != 0 {
                                return k;
                            }
                        }
                        // Same-state collision: re-randomize walker i
                        let ai = rng.gen_range(1, r);
                        let bi = rng.gen_range(1, r);
                        walker_a[i] = ai;
                        walker_b[i] = bi;
                        walker_pt[i] = curve.add_c(
                            scalar_mul_c(curve, ai, g, ops),
                            scalar_mul_c(curve, bi, q, ops),
                            ops,
                        );
                        lane_steps[i] = 0;
                    } else {
                        dp_table.insert((x, y), (walker_a[i], walker_b[i]));
                    }
                }
            }
            if lane_steps[i] >= max_iters_before_reseed {
                let ai = rng.gen_range(1, r);
                let bi = rng.gen_range(1, r);
                walker_a[i] = ai;
                walker_b[i] = bi;
                walker_pt[i] = curve.add_c(
                    scalar_mul_c(curve, ai, g, ops),
                    scalar_mul_c(curve, bi, q, ops),
                    ops,
                );
                lane_steps[i] = 0;
            }
        }

        // Prepare batch chord denominators across all 16 lanes (cycle-free plain additive walk)
        let mut dens = [1u64; LANES];
        let mut nums = [0u64; LANES];
        let mut special = [false; LANES];
        let mut branch_idx = [0usize; LANES];

        for i in 0..LANES {
            lane_steps[i] += 1;
            let Point::Affine(x1, y1) = walker_pt[i] else {
                special[i] = true;
                continue;
            };
            let h = x1
                .wrapping_mul(0x9E37_79B9_7F4A_7C15)
                .wrapping_add(y1.wrapping_mul(0xBF58_476D_1CE4_E5B9));
            let b_idx = ((h >> 28) as usize) & (BRANCHES - 1);
            branch_idx[i] = b_idx;
            let Point::Affine(x2, y2) = step_pt[b_idx] else {
                special[i] = true;
                continue;
            };
            if x1 == x2 {
                special[i] = true;
            } else {
                nums[i] = fp_sub(y2, y1, p);
                dens[i] = fp_sub(x2, x1, p);
            }
        }

        // Montgomery simultaneous inversion of `dens[0..LANES]`
        let mut prefix = [1u64; LANES];
        prefix[0] = dens[0];
        for i in 1..LANES {
            prefix[i] = fp_mul_c(prefix[i - 1], dens[i], p, ops);
        }
        let mut inv_acc = fp_inv_c(prefix[LANES - 1], p, ops);
        let mut inv_dens = [1u64; LANES];
        for i in (1..LANES).rev() {
            inv_dens[i] = fp_mul_c(inv_acc, prefix[i - 1], p, ops);
            inv_acc = fp_mul_c(inv_acc, dens[i], p, ops);
        }
        inv_dens[0] = inv_acc;

        // Advance all 16 lanes
        for i in 0..LANES {
            let b_idx = branch_idx[i];
            if special[i] {
                let next_pt = curve.add_c(walker_pt[i], step_pt[b_idx], ops);
                walker_a[i] = fp_add(walker_a[i], step_a[b_idx], r);
                walker_b[i] = fp_add(walker_b[i], step_b[b_idx], r);
                if matches!(next_pt, Point::Infinity) {
                    let ai = rng.gen_range(1, r);
                    let bi = rng.gen_range(1, r);
                    walker_a[i] = ai;
                    walker_b[i] = bi;
                    walker_pt[i] = curve.add_c(
                        scalar_mul_c(curve, ai, g, ops),
                        scalar_mul_c(curve, bi, q, ops),
                        ops,
                    );
                } else {
                    walker_pt[i] = next_pt;
                }
            } else {
                let Point::Affine(x1, y1) = walker_pt[i] else {
                    unreachable!();
                };
                let Point::Affine(x2, _y2) = step_pt[b_idx] else {
                    unreachable!();
                };
                let lam = fp_mul_c(nums[i], inv_dens[i], p, ops);
                let lam2 = fp_mul_c(lam, lam, p, ops);
                let x3 = fp_sub(fp_sub(lam2, x1, p), x2, p);
                let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, ops), y1, p);
                walker_pt[i] = Point::Affine(x3, y3);
                walker_a[i] = fp_add(walker_a[i], step_a[b_idx], r);
                walker_b[i] = fp_add(walker_b[i], step_b[b_idx], r);
            }
        }
    }
}

fn scalar_mul_c(curve: &Curve, mut k: u64, mut base: Point, ops: &mut FpOps) -> Point {
    let mut acc = Point::Infinity;
    while k > 0 {
        if k & 1 == 1 {
            acc = curve.add_c(acc, base, ops);
        }
        k >>= 1;
        if k > 0 {
            base = curve.add_c(base, base, ops);
        }
    }
    acc
}

// ---------------------------------------------------------------------------
// Smooth-prime Index Calculus in F_p^* (modulo prime subgroup order r | p - 1)
// ---------------------------------------------------------------------------

struct FpStarIndexCalculus {
    p: u64,
    r: u64,
    g1: u64,
    fb: Vec<u64>,
    fb_logs: Vec<u64>,
}

impl FpStarIndexCalculus {
    fn primes_up_to(bound: u64) -> Vec<u64> {
        (2..=bound).filter(|&q| is_prime_u64(q)).collect()
    }

    fn try_factor_smooth(mut val: u64, fb: &[u64]) -> Option<Vec<u64>> {
        if val == 0 {
            return None;
        }
        let mut exps = vec![0u64; fb.len()];
        for (idx, &q) in fb.iter().enumerate() {
            while val.is_multiple_of(q) {
                val /= q;
                exps[idx] += 1;
            }
            if val == 1 {
                return Some(exps);
            }
        }
        if val == 1 { Some(exps) } else { None }
    }

    /// Collect smooth relations `g_1^a mod p = prod_{i=1}^K p_i^{e_i}` and solve
    /// for `L(p_i) in F_r` via incremental Gaussian elimination over prime field `F_r`.
    fn build(p: u64, r: u64, g1: u64, fb_bound: u64, seed: u64, ops: &mut FpOps) -> Self {
        let fb = Self::primes_up_to(fb_bound);
        let k_len = fb.len();
        let mut rng = SplitMix64::new(seed ^ 0xA5A5_5A5A_F0F0_0F0F);

        // Incremental RREF table: pivots[col] = Some((row_vec_from_col..=k_len))
        let mut pivots: Vec<Option<Vec<u64>>> = vec![None; k_len];
        let mut rank = 0usize;

        // Start a random walk `curr = g_1^a mod p`, incrementing `a -> a + 1` (1 F_p mul/step!),
        // re-seeding periodically so exponent vectors stay full-rank mod r.
        let mut a_exp = rng.gen_range(1, r);
        let mut curr = fp_pow_c(g1, a_exp, p, ops);
        let mut steps_in_run = 0u64;

        while rank < k_len {
            steps_in_run += 1;
            if steps_in_run > 64 {
                a_exp = rng.gen_range(1, r);
                curr = fp_pow_c(g1, a_exp, p, ops);
                steps_in_run = 0;
            } else {
                a_exp += 1;
                if a_exp >= r {
                    a_exp -= r;
                }
                curr = fp_mul_c(curr, g1, p, ops);
            }

            let Some(exps) = Self::try_factor_smooth(curr, &fb) else {
                continue;
            };
            let mut row = Vec::with_capacity(k_len + 1);
            for e in exps {
                row.push(e % r);
            }
            row.push(a_exp % r);

            // Reduce against existing pivots over F_r
            for col in 0..k_len {
                let coeff = row[col];
                if coeff == 0 {
                    continue;
                }
                if let Some(ref piv) = pivots[col] {
                    // piv[col] == 1
                    for j in col..=k_len {
                        let sub = fp_mul(coeff, piv[j], r);
                        row[j] = fp_sub(row[j], sub, r);
                    }
                } else {
                    let inv_c = inv_mod(coeff, r);
                    for val in row.iter_mut().take(k_len + 1).skip(col) {
                        *val = fp_mul(*val, inv_c, r);
                    }
                    pivots[col] = Some(row);
                    rank += 1;
                    break;
                }
            }
        }

        // Back-substitution over F_r
        let mut fb_logs = vec![0u64; k_len];
        for col in (0..k_len).rev() {
            let piv = pivots[col].as_ref().expect("full rank reached");
            let mut rhs = piv[k_len];
            for j in (col + 1)..k_len {
                let sub = fp_mul(piv[j], fb_logs[j], r);
                rhs = fp_sub(rhs, sub, r);
            }
            fb_logs[col] = rhs;
        }

        Self {
            p,
            r,
            g1,
            fb,
            fb_logs,
        }
    }

    /// Online descent: find `s` such that `(y1 * g1^s) mod p` is `FB`-smooth.
    fn solve_target(&self, y1: u64, seed: u64, ops: &mut FpOps) -> u64 {
        let mut rng = SplitMix64::new(seed ^ 0x517C_C1B7_2722_0A95);
        let mut s = rng.gen_range(0, self.r);
        let mut curr = fp_mul_c(y1, fp_pow_c(self.g1, s, self.p, ops), self.p, ops);
        loop {
            if let Some(exps) = Self::try_factor_smooth(curr, &self.fb) {
                let mut total = 0u64;
                for (e, &l_i) in exps.iter().zip(self.fb_logs.iter()) {
                    if *e != 0 {
                        total = fp_add(total, fp_mul(e % self.r, l_i, self.r), self.r);
                    }
                }
                return fp_sub(total, s, self.r);
            }
            s += 1;
            if s >= self.r {
                s = 0;
            }
            curr = fp_mul_c(curr, self.g1, self.p, ops);
        }
    }
}

/// Baby-step giant-step in `mu_r subset T_1(F_p) subset F_{p^2}^*` for `k_emb = 2` verification.
fn solve_fp2_bsgs(g2: Fp2, y2: Fp2, r: u64, p: u64, w0: u64) -> u64 {
    let m = (r as f64).sqrt().ceil() as u64 + 1;
    let mut baby = HashMap::with_capacity(m as usize + 2);
    let mut cur = Fp2::one();
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = cur.mul(g2, p, w0);
    }
    let g_neg_m = cur.inv(p, w0); // g2^{-m}
    let mut gamma = y2;
    for i in 0..=m {
        if let Some(&j) = baby.get(&gamma) {
            let k = (i * m + j) % r;
            if k != 0 || y2 == Fp2::one() {
                return k;
            }
        }
        gamma = gamma.mul(g_neg_m, p, w0);
    }
    panic!("BSGS failed to find discrete log in mu_r subset T_1(F_p)");
}

// ---------------------------------------------------------------------------
// Deterministic Curve & Modulus Generators
// ---------------------------------------------------------------------------

fn find_ordinary_prime_order_curves(p: u64, count: usize, seed_extra: u64) -> Vec<(Curve, u64, Point)> {
    let mut rng = SplitMix64::from_parts(0x1001, p, seed_extra);
    let mut out = Vec::with_capacity(count);
    let mut seen = Vec::new();
    while out.len() < count {
        let a = rng.gen_range(1, p);
        let b = rng.gen_range(1, p);
        if seen.contains(&(a, b)) {
            continue;
        }
        let Some(curve) = Curve::new(p, a, b) else {
            continue;
        };
        let r = curve.order();
        if r != p && r > 3 && is_prime_u64(r) {
            seen.push((a, b));
            let g = curve.sample_non_identity_point(&mut rng);
            assert_eq!(curve.scalar_mul(r, g), Point::Infinity);
            out.push((curve, r, g));
        }
    }
    out
}

fn find_anomalous_curves(p: u64, count: usize, seed_extra: u64) -> Vec<(Curve, Point)> {
    let mut rng = SplitMix64::from_parts(0x2002, p, seed_extra);
    let mut out = Vec::with_capacity(count);
    let mut seen = Vec::new();
    while out.len() < count {
        let a = rng.gen_range(1, p);
        let b = rng.gen_range(1, p);
        if seen.contains(&(a, b)) {
            continue;
        }
        let Some(curve) = Curve::new(p, a, b) else {
            continue;
        };
        let pt = curve.sample_non_identity_point(&mut rng);
        if curve.scalar_mul(p, pt) == Point::Infinity && curve.order() == p {
            seen.push((a, b));
            out.push((curve, pt));
        }
    }
    out
}

/// Find a curve over `F_p` of exact order `n = c * r` (`r > 4 sqrt(p)` prime, `n = p - 1`),
/// generator `G` of `E[r](F_p)`, and split nodal modulus point `P_0 = (x_0, y_0)` (`y_0 != 0`)
/// with non-degenerate Frey–Rück transfer `c_mul(G)^{(p-1)/r} != 1`.
fn find_kemb1_curve_and_modulus(
    p: u64,
    r: u64,
    cofactor: u64,
    seed_extra: u64,
) -> (Curve, Point, (u64, u64), u64) {
    assert_eq!(r * cofactor, p - 1);
    let mut rng = SplitMix64::from_parts(0x3003, p, seed_extra);
    loop {
        let a = rng.gen_range(1, p);
        let b = rng.gen_range(1, p);
        let Some(curve) = Curve::new(p, a, b) else {
            continue;
        };
        let cand_pt = curve.sample_non_identity_point(&mut rng);
        // Fast O(log p) screen: check `[p - 1] cand_pt == O`!
        if curve.scalar_mul(p - 1, cand_pt) != Point::Infinity {
            continue;
        }
        let g = curve.scalar_mul(cofactor, cand_pt);
        if g == Point::Infinity || curve.scalar_mul(r, g) != Point::Infinity {
            continue;
        }
        // When `r <= 4 sqrt(p)`, also certify exact order; for `r > 4 sqrt(p)` Hasse makes `c * r` unique.
        if (r as f64) <= 4.1 * (p as f64).sqrt() && curve.order() != p - 1 {
            continue;
        }
        // Select first seeded `P_0 = (x_0, y_0) in E(F_p)` with `y_0 != 0` and non-degenerate transfer.
        for _ in 0..32 {
            let p0 = curve.sample_non_identity_point(&mut rng);
            let Point::Affine(x0, y0) = p0 else {
                continue;
            };
            if y0 == 0 {
                continue;
            }
            let (end_pt, c_g) = ext_scalar_gm(&curve, x0, y0, r, (g, 1));
            assert_eq!(end_pt, Point::Infinity);
            let tau_g = fp_pow(c_g, (p - 1) / r, p);
            if tau_g != 1 {
                assert_eq!(fp_pow(tau_g, r, p), 1);
                return (curve, g, (x0, y0), tau_g);
            }
        }
    }
}

/// Find a curve over `F_p` of order divisible by `r | p + 1` (supersingular when `p % 4 == 3`
/// via `y^2 = x^3 + a x` or `p % 3 == 2` via `y^2 = x^3 + b`, or seeded scan at `p = 1009`),
/// generator `G` of `E[r](F_p)`, and inert modulus `(x_0, w_0)` with non-degenerate `tau_2(G) != 1`.
fn find_kemb2_curve_and_modulus(
    p: u64,
    r: u64,
    seed_extra: u64,
) -> (Curve, u64, Point, (u64, u64), Fp2) {
    assert_eq!((p + 1) % r, 0);
    let mut rng = SplitMix64::from_parts(0x4004, p, seed_extra);
    loop {
        let (a, b) = if p % 4 == 3 {
            (rng.gen_range(1, p), 0)
        } else if p % 3 == 2 {
            (0, rng.gen_range(1, p))
        } else {
            (rng.gen_range(1, p), rng.gen_range(1, p))
        };
        let Some(curve) = Curve::new(p, a, b) else {
            continue;
        };
        let cand_pt = curve.sample_non_identity_point(&mut rng);
        if curve.scalar_mul(p + 1, cand_pt) != Point::Infinity {
            continue;
        }
        let n_ord = if p % 4 == 3 || p % 3 == 2 {
            p + 1
        } else {
            let ord = curve.order();
            if ord % r != 0 {
                continue;
            }
            ord
        };
        let cofactor = n_ord / r;
        let g = curve.scalar_mul(cofactor, cand_pt);
        if g == Point::Infinity || curve.scalar_mul(r, g) != Point::Infinity {
            continue;
        }
        // Choose `x_0 in F_p` with `w_0 = x_0^3 + a x_0 + b` non-residue in `F_p` and `tau_2(G) != 1`.
        for _ in 0..64 {
            let x0 = rng.gen_range(0, p);
            let w0 = curve.rhs(x0);
            if legendre_symbol(w0, p) != -1 {
                continue;
            }
            let (end_pt, c_g) = ext_scalar_inert(&curve, x0, w0, r, (g, Fp2::one()));
            assert_eq!(end_pt, Point::Infinity);
            assert_eq!(c_g.pow(p + 1, p, w0), Fp2::one());
            let tau_g = c_g.pow((p + 1) / r, p, w0);
            if tau_g != Fp2::one() {
                assert_eq!(tau_g.pow(r, p, w0), Fp2::one());
                return (curve, n_ord, g, (x0, w0), tau_g);
            }
        }
    }
}

fn find_ordinary_split_modulus(curve: &Curve, rng: &mut SplitMix64) -> (u64, u64) {
    loop {
        if let Point::Affine(x0, y0) = curve.sample_non_identity_point(rng) {
            if y0 != 0 {
                return (x0, y0);
            }
        }
    }
}

fn find_ordinary_inert_modulus(curve: &Curve, rng: &mut SplitMix64) -> (u64, u64) {
    loop {
        let x0 = rng.gen_range(0, curve.p);
        let w0 = curve.rhs(x0);
        if legendre_symbol(w0, curve.p) == -1 {
            return (x0, w0);
        }
    }
}

// ---------------------------------------------------------------------------
// Regime Evaluations & Summary Data Structures
// ---------------------------------------------------------------------------

#[derive(Debug)]
struct HasseCensusSummary {
    p_exhaustive: u64,
    exhaustive_nonsingular_curves: usize,
    exhaustive_prime_order_non_anomalous: usize,
    exhaustive_coprime_all_three: usize,
    p_sampled: u64,
    sampled_nonsingular_curves: usize,
    sampled_prime_order_non_anomalous: usize,
    sampled_coprime_all_three: usize,
}

#[derive(Debug)]
struct OrdinaryArmStats {
    arm_name: &'static str,
    targets_tested: usize,
    cocycle_triples_checked: usize,
    cocycle_defects: usize,
    section_hom_checked: usize,
    section_hom_defects: usize,
    section_tautology_passes: usize,
    presentation_invariance_passes: usize,
    cond_mutual_info_bits: f64,
    unsplit_naive_scalar_matches: usize,
}

#[derive(Debug)]
struct OrdinaryPrimeRow {
    p: u64,
    curves_tested: usize,
    orders: Vec<u64>,
    all_coprime_p_pm1: bool,
    targets_tested: usize,
    all_sections_exact: bool,
}

#[derive(Debug)]
struct AnomalousSummary {
    p: u64,
    curves: usize,
    targets: usize,
    cuspidal_ga_recovered: usize,
    witt_ga_recovered: usize,
    rho_recovered: usize,
    mean_cuspidal_fp_muls: f64,
    mean_rho_fp_muls: f64,
    ga_over_rho_mul_ratio: f64,
}

#[derive(Debug)]
struct Kemb1Row {
    p: u64,
    r: u64,
    cofactor: u64,
    fb_bound: u64,
    fb_size: usize,
    targets: usize,
    ic_recovered: usize,
    rho_recovered: usize,
    setup_fp_muls: u64,
    mean_online_ic_fp_muls: f64,
    mean_amortized_ic_fp_muls: f64,
    cold_single_ic_fp_muls: u64,
    mean_rho_fp_muls: f64,
    amortized_ic_over_rho_ratio: f64,
    cold_ic_over_rho_ratio: f64,
}

#[derive(Debug)]
struct Kemb2Row {
    p: u64,
    curve_order: u64,
    r: u64,
    targets: usize,
    mov_recovered: usize,
}

fn run_hasse_census() -> HasseCensusSummary {
    let p_ex = 17u64;
    let mut ex_nonsing = 0usize;
    let mut ex_prime_ord = 0usize;
    let mut ex_coprime = 0usize;
    for a in 0..p_ex {
        for b in 0..p_ex {
            if let Some(c) = Curve::new(p_ex, a, b) {
                ex_nonsing += 1;
                let r = c.order();
                if r != p_ex && is_prime_u64(r) {
                    ex_prime_ord += 1;
                    if gcd_u64(r, p_ex) == 1
                        && gcd_u64(r, p_ex - 1) == 1
                        && gcd_u64(r, p_ex + 1) == 1
                    {
                        ex_coprime += 1;
                    }
                }
            }
        }
    }

    let p_s = 1009u64;
    let mut rng = SplitMix64::from_parts(0x5500, p_s, 0);
    let mut s_nonsing = 0usize;
    let mut s_prime_ord = 0usize;
    let mut s_coprime = 0usize;
    while s_nonsing < 256 {
        let a = rng.gen_range(0, p_s);
        let b = rng.gen_range(0, p_s);
        if let Some(c) = Curve::new(p_s, a, b) {
            s_nonsing += 1;
            let r = c.order();
            if r != p_s && is_prime_u64(r) {
                s_prime_ord += 1;
                if gcd_u64(r, p_s) == 1 && gcd_u64(r, p_s - 1) == 1 && gcd_u64(r, p_s + 1) == 1 {
                    s_coprime += 1;
                }
            }
        }
    }

    HasseCensusSummary {
        p_exhaustive: p_ex,
        exhaustive_nonsingular_curves: ex_nonsing,
        exhaustive_prime_order_non_anomalous: ex_prime_ord,
        exhaustive_coprime_all_three: ex_coprime,
        p_sampled: p_s,
        sampled_nonsingular_curves: s_nonsing,
        sampled_prime_order_non_anomalous: s_prime_ord,
        sampled_coprime_all_three: s_coprime,
    }
}

fn run_ordinary_regime(
    primes: &[u64],
    curves_per_prime: usize,
    targets_per_curve: usize,
    seed_extra: u64,
) -> (Vec<OrdinaryPrimeRow>, [OrdinaryArmStats; 4], bool) {
    let mut arm_stats = [
        OrdinaryArmStats {
            arm_name: "cuspidal_ga",
            targets_tested: 0,
            cocycle_triples_checked: 0,
            cocycle_defects: 0,
            section_hom_checked: 0,
            section_hom_defects: 0,
            section_tautology_passes: 0,
            presentation_invariance_passes: 0,
            cond_mutual_info_bits: 0.0,
            unsplit_naive_scalar_matches: 0,
        },
        OrdinaryArmStats {
            arm_name: "witt_carry_ga",
            targets_tested: 0,
            cocycle_triples_checked: 0,
            cocycle_defects: 0,
            section_hom_checked: 0,
            section_hom_defects: 0,
            section_tautology_passes: 0,
            presentation_invariance_passes: 0,
            cond_mutual_info_bits: 0.0,
            unsplit_naive_scalar_matches: 0,
        },
        OrdinaryArmStats {
            arm_name: "split_nodal_gm",
            targets_tested: 0,
            cocycle_triples_checked: 0,
            cocycle_defects: 0,
            section_hom_checked: 0,
            section_hom_defects: 0,
            section_tautology_passes: 0,
            presentation_invariance_passes: 0,
            cond_mutual_info_bits: 0.0,
            unsplit_naive_scalar_matches: 0,
        },
        OrdinaryArmStats {
            arm_name: "inert_nodal_gm",
            targets_tested: 0,
            cocycle_triples_checked: 0,
            cocycle_defects: 0,
            section_hom_checked: 0,
            section_hom_defects: 0,
            section_tautology_passes: 0,
            presentation_invariance_passes: 0,
            cond_mutual_info_bits: 0.0,
            unsplit_naive_scalar_matches: 0,
        },
    ];

    let mut prime_rows = Vec::with_capacity(primes.len());
    let mut falsifier_fired = false;

    for &p in primes {
        let curves = find_ordinary_prime_order_curves(p, curves_per_prime, seed_extra);
        let mut rng = SplitMix64::from_parts(0x1111, p, seed_extra);
        let mut orders = Vec::with_capacity(curves.len());
        let mut all_coprime = true;
        let mut all_sections_exact = true;
        let mut prime_targets = 0usize;

        for (curve, r, g) in curves {
            orders.push(r);
            let coprime = gcd_u64(r, p) == 1 && gcd_u64(r, p - 1) == 1 && gcd_u64(r, p + 1) == 1;
            if !coprime {
                all_coprime = false;
            }
            let r_inv_mod_p = inv_mod(r % p, p);
            let r_inv_mod_pm1 = inv_mod(r % (p - 1), p - 1);
            let r_inv_mod_pp1 = inv_mod(r % (p + 1), p + 1);

            let witt = WittLift::new(curve, 1);
            let (x0_split, y0_split) = find_ordinary_split_modulus(&curve, &mut rng);
            let (x0_inert, w0_inert) = find_ordinary_inert_modulus(&curve, &mut rng);

            // 1. 32 random 2-cocycle triple checks per curve/arm
            for _ in 0..32 {
                let p_a = curve.scalar_mul(rng.gen_range(0, r), g);
                let p_b = curve.scalar_mul(rng.gen_range(0, r), g);
                let p_c = curve.scalar_mul(rng.gen_range(0, r), g);
                let ab = curve.add(p_a, p_b);
                let bc = curve.add(p_b, p_c);

                // Cuspidal Ga
                arm_stats[0].cocycle_triples_checked += 1;
                let lhs0 = fp_add(
                    cocycle_cuspidal_ga(&curve, p_a, p_b),
                    cocycle_cuspidal_ga(&curve, ab, p_c),
                    p,
                );
                let rhs0 = fp_add(
                    cocycle_cuspidal_ga(&curve, p_a, bc),
                    cocycle_cuspidal_ga(&curve, p_b, p_c),
                    p,
                );
                if lhs0 != rhs0 {
                    arm_stats[0].cocycle_defects += 1;
                }

                // Witt Ga
                arm_stats[1].cocycle_triples_checked += 1;
                let lhs1 = fp_add(witt.cocycle(p_a, p_b), witt.cocycle(ab, p_c), p);
                let rhs1 = fp_add(witt.cocycle(p_a, bc), witt.cocycle(p_b, p_c), p);
                if lhs1 != rhs1 {
                    arm_stats[1].cocycle_defects += 1;
                }

                // Split Gm
                arm_stats[2].cocycle_triples_checked += 1;
                let lhs2 = fp_mul(
                    cocycle_split_nodal_gm(&curve, x0_split, y0_split, p_a, p_b),
                    cocycle_split_nodal_gm(&curve, x0_split, y0_split, ab, p_c),
                    p,
                );
                let rhs2 = fp_mul(
                    cocycle_split_nodal_gm(&curve, x0_split, y0_split, p_a, bc),
                    cocycle_split_nodal_gm(&curve, x0_split, y0_split, p_b, p_c),
                    p,
                );
                if lhs2 != rhs2 {
                    arm_stats[2].cocycle_defects += 1;
                }

                // Inert Gm
                arm_stats[3].cocycle_triples_checked += 1;
                let lhs3 = cocycle_inert_nodal_gm(&curve, x0_inert, w0_inert, p_a, p_b).mul(
                    cocycle_inert_nodal_gm(&curve, x0_inert, w0_inert, ab, p_c),
                    p,
                    w0_inert,
                );
                let rhs3 = cocycle_inert_nodal_gm(&curve, x0_inert, w0_inert, p_a, bc).mul(
                    cocycle_inert_nodal_gm(&curve, x0_inert, w0_inert, p_b, p_c),
                    p,
                    w0_inert,
                );
                if lhs3 != rhs3 {
                    arm_stats[3].cocycle_defects += 1;
                }
            }

            // Section constructors s(P) = (P, -[r]_A^{-1} c(P))
            let sec_cusp = |pt: Point| -> (Point, u64) {
                let (end_p, c) = ext_scalar_fp(&curve, r, (pt, 0));
                assert_eq!(end_p, Point::Infinity);
                (pt, fp_neg(fp_mul(r_inv_mod_p, c, p), p))
            };
            let sec_witt = |pt: Point| -> (Point, u64) {
                let (end_p, c) = ext_scalar_witt(&witt, r, (pt, 0));
                assert_eq!(end_p, Point::Infinity);
                (pt, fp_neg(fp_mul(r_inv_mod_p, c, p), p))
            };
            let sec_split = |pt: Point| -> (Point, u64) {
                let (end_p, c) = ext_scalar_gm(&curve, x0_split, y0_split, r, (pt, 1));
                assert_eq!(end_p, Point::Infinity);
                let h = inv_mod(fp_pow(c, r_inv_mod_pm1, p), p);
                (pt, h)
            };
            let sec_inert = |pt: Point| -> (Point, Fp2) {
                let (end_p, c) = ext_scalar_inert(&curve, x0_inert, w0_inert, r, (pt, Fp2::one()));
                assert_eq!(end_p, Point::Infinity);
                let h = c.pow(r_inv_mod_pp1, p, w0_inert).inv(p, w0_inert);
                (pt, h)
            };

            let s_g0 = sec_cusp(g);
            let c_g0 = ext_scalar_fp(&curve, r, (g, 0)).1;
            let s_g1 = sec_witt(g);
            let c_g1 = ext_scalar_witt(&witt, r, (g, 0)).1;
            let s_g2 = sec_split(g);
            let s_g3 = sec_inert(g);

            // 2. Planted targets Q = [k] G
            for _ in 0..targets_per_curve {
                prime_targets += 1;
                let k = rng.gen_range(1, r);
                let q = curve.scalar_mul(k, g);
                let p_aux = curve.scalar_mul(rng.gen_range(1, r), g);
                let qp_sum = curve.add(q, p_aux);

                // Arm 0: Cuspidal Ga
                arm_stats[0].targets_tested += 1;
                arm_stats[0].section_hom_checked += 1;
                let s_q0 = sec_cusp(q);
                let s_aux0 = sec_cusp(p_aux);
                if ext_add_fp(&curve, s_q0, s_aux0) != sec_cusp(qp_sum) {
                    arm_stats[0].section_hom_defects += 1;
                    all_sections_exact = false;
                }
                if ext_scalar_fp(&curve, k, s_g0) == s_q0 {
                    arm_stats[0].section_tautology_passes += 1;
                } else {
                    all_sections_exact = false;
                    falsifier_fired = true;
                }
                let c_q0 = ext_scalar_fp(&curve, r, (q, 0)).1;
                if c_g0 != 0 && fp_mul(c_q0, inv_mod(c_g0, p), p) == (k % p) {
                    arm_stats[0].unsplit_naive_scalar_matches += 1;
                }

                // Arm 1: Witt Ga
                arm_stats[1].targets_tested += 1;
                arm_stats[1].section_hom_checked += 1;
                let s_q1 = sec_witt(q);
                let s_aux1 = sec_witt(p_aux);
                if ext_add_witt(&witt, s_q1, s_aux1) != sec_witt(qp_sum) {
                    arm_stats[1].section_hom_defects += 1;
                    all_sections_exact = false;
                }
                if ext_scalar_witt(&witt, k, s_g1) == s_q1 {
                    arm_stats[1].section_tautology_passes += 1;
                } else {
                    all_sections_exact = false;
                    falsifier_fired = true;
                }
                let c_q1 = ext_scalar_witt(&witt, r, (q, 0)).1;
                if c_g1 != 0 && fp_mul(c_q1, inv_mod(c_g1, p), p) == (k % p) {
                    arm_stats[1].unsplit_naive_scalar_matches += 1;
                }

                // Arm 2: Split Gm
                arm_stats[2].targets_tested += 1;
                arm_stats[2].section_hom_checked += 1;
                let s_q2 = sec_split(q);
                let s_aux2 = sec_split(p_aux);
                if ext_add_gm(&curve, x0_split, y0_split, s_q2, s_aux2) != sec_split(qp_sum) {
                    arm_stats[2].section_hom_defects += 1;
                    all_sections_exact = false;
                }
                if ext_scalar_gm(&curve, x0_split, y0_split, k, s_g2) == s_q2 {
                    arm_stats[2].section_tautology_passes += 1;
                } else {
                    all_sections_exact = false;
                    falsifier_fired = true;
                }
                let c_q2 = ext_scalar_gm(&curve, x0_split, y0_split, r, (q, 1)).1;
                if c_q2 == 1 && k == 1 {
                    arm_stats[2].unsplit_naive_scalar_matches += 1;
                }

                // Arm 3: Inert Gm
                arm_stats[3].targets_tested += 1;
                arm_stats[3].section_hom_checked += 1;
                let s_q3 = sec_inert(q);
                let s_aux3 = sec_inert(p_aux);
                if ext_add_inert(&curve, x0_inert, w0_inert, s_q3, s_aux3) != sec_inert(qp_sum) {
                    arm_stats[3].section_hom_defects += 1;
                    all_sections_exact = false;
                }
                if ext_scalar_inert(&curve, x0_inert, w0_inert, k, s_g3) == s_q3 {
                    arm_stats[3].section_tautology_passes += 1;
                } else {
                    all_sections_exact = false;
                    falsifier_fired = true;
                }
                let c_q3 = ext_scalar_inert(&curve, x0_inert, w0_inert, r, (q, Fp2::one())).1;
                if c_q3 == Fp2::one() && k == 1 {
                    arm_stats[3].unsplit_naive_scalar_matches += 1;
                }

                // 3. Conditional mutual information I(K_u; C(G_u), C(Q) | G_u, Q):
                // Across 16 distinct basis presentations Q = [k_u] G_u (G_u = [u] G, k_u = u^{-1} k mod r),
                // verify C(G_u) is a pure function of G_u alone and C(Q) is constant across all 16 k_u,
                // AND `[k_u]_Ext s(G_u) - s(Q)` is identically `(O, e_A)` for every k_u (zero k_u distinguishability!).
                let mut distinct_cq = [false; 4];
                for _ in 0..16 {
                    let u = rng.gen_range(1, r);
                    let g_u = curve.scalar_mul(u, g);
                    let k_u = fp_mul(k, inv_mod(u, r), r);
                    debug_assert_eq!(curve.scalar_mul(k_u, g_u), q);

                    // Verify fiber relation `[k_u] s(G_u) == s(Q)` holds identically and `c(Q)` never varies with `(G_u, k_u)`:
                    if ext_scalar_fp(&curve, k_u, sec_cusp(g_u)) != s_q0
                        || ext_scalar_fp(&curve, r, (q, 0)).1 != c_q0
                    {
                        distinct_cq[0] = true;
                    }
                    if ext_scalar_witt(&witt, k_u, sec_witt(g_u)) != s_q1
                        || ext_scalar_witt(&witt, r, (q, 0)).1 != c_q1
                    {
                        distinct_cq[1] = true;
                    }
                    if ext_scalar_gm(&curve, x0_split, y0_split, k_u, sec_split(g_u)) != s_q2
                        || ext_scalar_gm(&curve, x0_split, y0_split, r, (q, 1)).1 != c_q2
                    {
                        distinct_cq[2] = true;
                    }
                    if ext_scalar_inert(&curve, x0_inert, w0_inert, k_u, sec_inert(g_u)) != s_q3
                        || ext_scalar_inert(&curve, x0_inert, w0_inert, r, (q, Fp2::one())).1 != c_q3
                    {
                        distinct_cq[3] = true;
                    }
                }
                for idx in 0..4 {
                    if !distinct_cq[idx] {
                        arm_stats[idx].presentation_invariance_passes += 1;
                    } else {
                        falsifier_fired = true;
                    }
                }
            }
        }

        prime_rows.push(OrdinaryPrimeRow {
            p,
            curves_tested: curves_per_prime,
            orders,
            all_coprime_p_pm1: all_coprime,
            targets_tested: prime_targets,
            all_sections_exact,
        });
    }

    for st in &mut arm_stats {
        st.cond_mutual_info_bits = if st.presentation_invariance_passes == st.targets_tested {
            0.0
        } else {
            1.0
        };
    }

    (prime_rows, arm_stats, falsifier_fired)
}

fn run_anomalous_regime(
    p: u64,
    num_curves: usize,
    targets_per_curve: usize,
    seed_extra: u64,
) -> AnomalousSummary {
    let curves = find_anomalous_curves(p, num_curves, seed_extra);
    let mut rng = SplitMix64::from_parts(0x2222, p, seed_extra);
    let mut cusp_ok = 0usize;
    let mut witt_ok = 0usize;
    let mut rho_ok = 0usize;
    let mut total_cusp_muls = 0u64;
    let mut total_rho_muls = 0u64;
    let mut total_targets = 0usize;

    for (curve, g) in curves {
        // Choose first Witt lift twist_idx in 1..=4 that is non-canonical (c_witt(G) != 0)
        let mut witt = WittLift::new(curve, 1);
        let mut c_witt_g = ext_scalar_witt(&witt, p, (g, 0)).1;
        for t_idx in 2..=6 {
            if c_witt_g != 0 {
                break;
            }
            witt = WittLift::new(curve, t_idx);
            c_witt_g = ext_scalar_witt(&witt, p, (g, 0)).1;
        }
        assert_ne!(c_witt_g, 0, "non-canonical Witt lift found");

        for t in 0..targets_per_curve {
            total_targets += 1;
            let k = rng.gen_range(1, p);
            let q = curve.scalar_mul(k, g);

            // 1. Semaev cuspidal Ga O(log p) solve (fully counted F_p muls)
            let mut ops_ga = FpOps::default();
            let (end_g, cg) = ext_scalar_fp_c(&curve, p, (g, 0), &mut ops_ga);
            let (end_q, cq) = ext_scalar_fp_c(&curve, p, (q, 0), &mut ops_ga);
            assert_eq!(end_g, Point::Infinity);
            assert_eq!(end_q, Point::Infinity);
            assert_ne!(cg, 0);
            let inv_cg = fp_inv_c(cg, p, &mut ops_ga);
            let k_ga = fp_mul_c(cq, inv_cg, p, &mut ops_ga);
            total_cusp_muls += ops_ga.muls;
            if k_ga == k {
                cusp_ok += 1;
            }

            // 2. Witt-carry Z/p^2Z Ga O(log p) solve
            let cq_witt = ext_scalar_witt(&witt, p, (q, 0)).1;
            let k_witt = fp_mul(cq_witt, inv_mod(c_witt_g, p), p);
            if k_witt == k {
                witt_ok += 1;
            }

            // 3. Matched 16-lane Montgomery-batched Pollard rho
            let mut ops_rho = FpOps::default();
            let rho_seed = rng.next_u64() ^ (t as u64);
            let k_rho = pollard_rho_batched_16(&curve, p, g, q, rho_seed, &mut ops_rho);
            total_rho_muls += ops_rho.muls;
            if k_rho == k {
                rho_ok += 1;
            }
        }
    }

    let mean_cusp = total_cusp_muls as f64 / total_targets as f64;
    let mean_rho = total_rho_muls as f64 / total_targets as f64;
    AnomalousSummary {
        p,
        curves: num_curves,
        targets: total_targets,
        cuspidal_ga_recovered: cusp_ok,
        witt_ga_recovered: witt_ok,
        rho_recovered: rho_ok,
        mean_cuspidal_fp_muls: mean_cusp,
        mean_rho_fp_muls: mean_rho,
        ga_over_rho_mul_ratio: mean_cusp / mean_rho,
    }
}

fn check_fermat_65537_boundary() -> (u64, usize, Vec<u64>) {
    let p = 65537u64;
    let mut n = p - 1;
    while n.is_multiple_of(2) {
        n /= 2;
    }
    let odd_primes_pm1 = if n == 1 { 0 } else { 1 };
    let mut m = p + 1;
    while m.is_multiple_of(2) {
        m /= 2;
    }
    let mut pp1_odd_primes = Vec::new();
    let mut d = 3u64;
    while d * d <= m {
        if m.is_multiple_of(d) {
            pp1_odd_primes.push(d);
            while m.is_multiple_of(d) {
                m /= d;
            }
        }
        d += 2;
    }
    if m > 1 {
        pp1_odd_primes.push(m);
    }
    (p, odd_primes_pm1, pp1_odd_primes)
}

fn run_kemb1_ladder(
    ladder: &[(u64, u64, u64, u64)],
    targets_per_prime: usize,
    seed_extra: u64,
) -> Vec<Kemb1Row> {
    let mut rows = Vec::with_capacity(ladder.len());
    for &(p, r, cofactor, fb_bound) in ladder {
        let (curve, g, (x0, y0), _tau_g_check) =
            find_kemb1_curve_and_modulus(p, r, cofactor, seed_extra);
        let mut rng = SplitMix64::from_parts(0x3333, p, seed_extra);

        // 1. Offline curve setup: Tate transfer of G + smooth-prime IC factor-base build
        let mut setup_ops = FpOps::default();
        let (end_g, c_g) = ext_scalar_gm_c(&curve, x0, y0, r, (g, 1), &mut setup_ops);
        assert_eq!(end_g, Point::Infinity);
        let g1 = fp_pow_c(c_g, (p - 1) / r, p, &mut setup_ops);
        assert_ne!(g1, 1);

        let ic = FpStarIndexCalculus::build(p, r, g1, fb_bound, rng.next_u64(), &mut setup_ops);
        let setup_muls = setup_ops.muls;

        let mut ic_ok = 0usize;
        let mut rho_ok = 0usize;
        let mut total_online_ic_muls = 0u64;
        let mut first_target_online_muls = 0u64;
        let mut total_rho_muls = 0u64;

        for t in 0..targets_per_prime {
            let k = rng.gen_range(1, r);
            let q = curve.scalar_mul(k, g);

            // Verify transfer homomorphism tau_1(Q) == g1^k mod p and solve via IC descent
            let mut online_ops = FpOps::default();
            let (end_q, c_q) = ext_scalar_gm_c(&curve, x0, y0, r, (q, 1), &mut online_ops);
            assert_eq!(end_q, Point::Infinity);
            let y1 = fp_pow_c(c_q, (p - 1) / r, p, &mut online_ops);
            assert_eq!(y1, fp_pow(g1, k, p));

            let k_ic = ic.solve_target(y1, rng.next_u64() ^ (t as u64), &mut online_ops);
            if t == 0 {
                first_target_online_muls = online_ops.muls;
            }
            total_online_ic_muls += online_ops.muls;
            if k_ic == k {
                ic_ok += 1;
            }

            // Matched 16-lane Montgomery-batched DP Pollard rho on identical (curve, G, Q)
            let mut rho_ops = FpOps::default();
            let k_rho = pollard_rho_batched_16(
                &curve,
                r,
                g,
                q,
                rng.next_u64() ^ ((t as u64) << 16),
                &mut rho_ops,
            );
            total_rho_muls += rho_ops.muls;
            if k_rho == k {
                rho_ok += 1;
            }
        }

        let mean_online = total_online_ic_muls as f64 / targets_per_prime as f64;
        let mean_amortized =
            (setup_muls + total_online_ic_muls) as f64 / targets_per_prime as f64;
        let cold_single = setup_muls + first_target_online_muls;
        let mean_rho = total_rho_muls as f64 / targets_per_prime as f64;

        rows.push(Kemb1Row {
            p,
            r,
            cofactor,
            fb_bound,
            fb_size: ic.fb.len(),
            targets: targets_per_prime,
            ic_recovered: ic_ok,
            rho_recovered: rho_ok,
            setup_fp_muls: setup_muls,
            mean_online_ic_fp_muls: mean_online,
            mean_amortized_ic_fp_muls: mean_amortized,
            cold_single_ic_fp_muls: cold_single,
            mean_rho_fp_muls: mean_rho,
            amortized_ic_over_rho_ratio: mean_amortized / mean_rho,
            cold_ic_over_rho_ratio: cold_single as f64 / mean_rho,
        });
    }
    rows
}

fn run_kemb2_ladder(
    ladder: &[(u64, u64)],
    targets_per_prime: usize,
    seed_extra: u64,
) -> Vec<Kemb2Row> {
    let mut rows = Vec::with_capacity(ladder.len());
    for &(p, r) in ladder {
        let (curve, n_ord, g, (x0, w0), g2) = find_kemb2_curve_and_modulus(p, r, seed_extra);
        let mut rng = SplitMix64::from_parts(0x4444, p, seed_extra);
        let mut mov_ok = 0usize;

        for _ in 0..targets_per_prime {
            let k = rng.gen_range(1, r);
            let q = curve.scalar_mul(k, g);
            let (end_q, c_q) = ext_scalar_inert(&curve, x0, w0, r, (q, Fp2::one()));
            assert_eq!(end_q, Point::Infinity);
            assert_eq!(c_q.pow(p + 1, p, w0), Fp2::one());
            let y2 = c_q.pow((p + 1) / r, p, w0);
            assert_eq!(y2, g2.pow(k, p, w0));
            let k_mov = solve_fp2_bsgs(g2, y2, r, p, w0);
            if k_mov == k {
                mov_ok += 1;
            }
        }

        rows.push(Kemb2Row {
            p,
            curve_order: n_ord,
            r,
            targets: targets_per_prime,
            mov_recovered: mov_ok,
        });
    }
    rows
}

// ---------------------------------------------------------------------------
// JSON Serialization (zero external dependencies)
// ---------------------------------------------------------------------------

struct FullReport<'a> {
    wall_s: f64,
    hasse: &'a HasseCensusSummary,
    ord_rows: &'a [OrdinaryPrimeRow],
    ord_arms: &'a [OrdinaryArmStats; 4],
    falsifier_fired: bool,
    anom: &'a AnomalousSummary,
    fermat_check: &'a (u64, usize, Vec<u64>),
    kemb1: &'a [Kemb1Row],
    kemb2: &'a [Kemb2Row],
}

fn format_summary_json(rep: &FullReport<'_>) -> String {
    let wall_s = rep.wall_s;
    let hasse = rep.hasse;
    let ord_rows = rep.ord_rows;
    let ord_arms = rep.ord_arms;
    let falsifier_fired = rep.falsifier_fired;
    let anom = rep.anom;
    let fermat_check = rep.fermat_check;
    let kemb1 = rep.kemb1;
    let kemb2 = rep.kemb2;
    let mut s = String::with_capacity(16384);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"GEN-JAC-COBOUNDARY-AND-MOV\",\n");
    s.push_str(&format!("  \"root_seed\": {},\n", ROOT_SEED));
    s.push_str(&format!("  \"wall_seconds\": {:.6},\n", wall_s));
    s.push_str(&format!("  \"falsifier_fired\": {},\n", falsifier_fired));

    // Hasse census
    s.push_str("  \"hasse_census\": {\n");
    s.push_str(&format!("    \"p_exhaustive\": {},\n", hasse.p_exhaustive));
    s.push_str(&format!(
        "    \"exhaustive_nonsingular_curves\": {},\n",
        hasse.exhaustive_nonsingular_curves
    ));
    s.push_str(&format!(
        "    \"exhaustive_prime_order_non_anomalous\": {},\n",
        hasse.exhaustive_prime_order_non_anomalous
    ));
    s.push_str(&format!(
        "    \"exhaustive_coprime_all_three\": {},\n",
        hasse.exhaustive_coprime_all_three
    ));
    s.push_str(&format!("    \"p_sampled\": {},\n", hasse.p_sampled));
    s.push_str(&format!(
        "    \"sampled_nonsingular_curves\": {},\n",
        hasse.sampled_nonsingular_curves
    ));
    s.push_str(&format!(
        "    \"sampled_prime_order_non_anomalous\": {},\n",
        hasse.sampled_prime_order_non_anomalous
    ));
    s.push_str(&format!(
        "    \"sampled_coprime_all_three\": {}\n",
        hasse.sampled_coprime_all_three
    ));
    s.push_str("  },\n");

    // Ordinary prime rows
    s.push_str("  \"ordinary_prime_rows\": [\n");
    for (i, r) in ord_rows.iter().enumerate() {
        let ord_str: Vec<String> = r.orders.iter().map(|x| x.to_string()).collect();
        s.push_str(&format!(
            "    {{\"p\": {}, \"curves_tested\": {}, \"orders\": [{}], \"all_coprime_p_pm1\": {}, \"targets_tested\": {}, \"all_sections_exact\": {}}}",
            r.p,
            r.curves_tested,
            ord_str.join(", "),
            r.all_coprime_p_pm1,
            r.targets_tested,
            r.all_sections_exact
        ));
        if i + 1 < ord_rows.len() {
            s.push(',');
        }
        s.push('\n');
    }
    s.push_str("  ],\n");

    // Ordinary arm stats
    s.push_str("  \"ordinary_extension_arms\": [\n");
    for (i, a) in ord_arms.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"arm\": \"{}\", \"targets_tested\": {}, \"cocycle_triples_checked\": {}, \"cocycle_defects\": {}, \"section_hom_checked\": {}, \"section_hom_defects\": {}, \"section_tautology_passes\": {}, \"presentation_invariance_passes\": {}, \"cond_mutual_info_bits\": {:.6}, \"unsplit_naive_scalar_matches\": {}}}",
            a.arm_name,
            a.targets_tested,
            a.cocycle_triples_checked,
            a.cocycle_defects,
            a.section_hom_checked,
            a.section_hom_defects,
            a.section_tautology_passes,
            a.presentation_invariance_passes,
            a.cond_mutual_info_bits,
            a.unsplit_naive_scalar_matches
        ));
        if i + 1 < ord_arms.len() {
            s.push(',');
        }
        s.push('\n');
    }
    s.push_str("  ],\n");

    // Anomalous summary
    s.push_str("  \"anomalous_positive_control\": {\n");
    s.push_str(&format!("    \"p\": {},\n", anom.p));
    s.push_str(&format!("    \"curves\": {},\n", anom.curves));
    s.push_str(&format!("    \"targets\": {},\n", anom.targets));
    s.push_str(&format!(
        "    \"cuspidal_ga_recovered\": {},\n",
        anom.cuspidal_ga_recovered
    ));
    s.push_str(&format!(
        "    \"witt_ga_recovered\": {},\n",
        anom.witt_ga_recovered
    ));
    s.push_str(&format!("    \"rho_recovered\": {},\n", anom.rho_recovered));
    s.push_str(&format!(
        "    \"mean_cuspidal_fp_muls\": {:.3},\n",
        anom.mean_cuspidal_fp_muls
    ));
    s.push_str(&format!(
        "    \"mean_rho_fp_muls\": {:.3},\n",
        anom.mean_rho_fp_muls
    ));
    s.push_str(&format!(
        "    \"ga_over_rho_mul_ratio\": {:.6}\n",
        anom.ga_over_rho_mul_ratio
    ));
    s.push_str("  },\n");

    // Fermat 65537 boundary
    let pp1_str: Vec<String> = fermat_check.2.iter().map(|x| x.to_string()).collect();
    s.push_str(&format!(
        "  \"fermat_boundary_check\": {{\"p\": {}, \"odd_prime_divisors_of_p_minus_1\": {}, \"odd_prime_divisors_of_p_plus_1\": [{}]}},\n",
        fermat_check.0,
        fermat_check.1,
        pp1_str.join(", ")
    ));

    // k_emb = 1 ladder
    s.push_str("  \"kemb1_gm_ic_ladder\": [\n");
    for (i, r) in kemb1.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"p\": {}, \"r\": {}, \"cofactor\": {}, \"fb_bound\": {}, \"fb_size\": {}, \"targets\": {}, \"ic_recovered\": {}, \"rho_recovered\": {}, \"setup_fp_muls\": {}, \"mean_online_ic_fp_muls\": {:.3}, \"mean_amortized_ic_fp_muls\": {:.3}, \"cold_single_ic_fp_muls\": {}, \"mean_rho_fp_muls\": {:.3}, \"amortized_ic_over_rho_ratio\": {:.6}, \"cold_ic_over_rho_ratio\": {:.6}}}",
            r.p,
            r.r,
            r.cofactor,
            r.fb_bound,
            r.fb_size,
            r.targets,
            r.ic_recovered,
            r.rho_recovered,
            r.setup_fp_muls,
            r.mean_online_ic_fp_muls,
            r.mean_amortized_ic_fp_muls,
            r.cold_single_ic_fp_muls,
            r.mean_rho_fp_muls,
            r.amortized_ic_over_rho_ratio,
            r.cold_ic_over_rho_ratio
        ));
        if i + 1 < kemb1.len() {
            s.push(',');
        }
        s.push('\n');
    }
    s.push_str("  ],\n");

    // k_emb = 2 ladder
    s.push_str("  \"kemb2_inert_gm_ladder\": [\n");
    for (i, r) in kemb2.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"p\": {}, \"curve_order\": {}, \"r\": {}, \"targets\": {}, \"mov_recovered\": {}}}",
            r.p, r.curve_order, r.r, r.targets, r.mov_recovered
        ));
        if i + 1 < kemb2.len() {
            s.push(',');
        }
        s.push('\n');
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

// ---------------------------------------------------------------------------
// Otto Harness Single-Arm Executor
// ---------------------------------------------------------------------------

fn run_otto_arm(arm: &str, seed: u64) -> String {
    match arm {
        "ordinary_prime_order" | "ordinary_prime_order_aa" => {
            let (_rows, arms, falsifier) = run_ordinary_regime(&[1009, 10007], 2, 8, seed);
            assert!(!falsifier);
            let total = arms[0].targets_tested as u64;
            let solved_by_coboundary = (arms[0].targets_tested - arms[0].presentation_invariance_passes) as u64;
            let remaining_entropy_ppm = ((total - solved_by_coboundary) * 1_000_000) / total;
            let recovery_ppm = 1_000_000 - remaining_entropy_ppm;
            format!(
                "{{\"remaining_entropy_ppm\": {}, \"recovery_ppm\": {}, \"cocycle_defects\": {}}}",
                remaining_entropy_ppm,
                recovery_ppm,
                arms[0].cocycle_defects + arms[2].cocycle_defects
            )
        }
        "ordinary_cuspidal_ga" => {
            let (_rows, arms, falsifier) = run_ordinary_regime(&[1009, 10007], 2, 8, seed);
            assert!(!falsifier);
            let total = (arms[0].targets_tested + arms[1].targets_tested) as u64;
            let invariant =
                (arms[0].presentation_invariance_passes + arms[1].presentation_invariance_passes) as u64;
            let remaining_entropy_ppm = (invariant * 1_000_000) / total;
            let recovery_ppm = 1_000_000 - remaining_entropy_ppm;
            format!(
                "{{\"remaining_entropy_ppm\": {}, \"recovery_ppm\": {}, \"cocycle_defects\": {}}}",
                remaining_entropy_ppm,
                recovery_ppm,
                arms[0].cocycle_defects + arms[1].cocycle_defects
            )
        }
        "ordinary_nodal_gm" => {
            let (_rows, arms, falsifier) = run_ordinary_regime(&[1009, 10007], 2, 8, seed);
            assert!(!falsifier);
            let total = (arms[2].targets_tested + arms[3].targets_tested) as u64;
            let invariant =
                (arms[2].presentation_invariance_passes + arms[3].presentation_invariance_passes) as u64;
            let remaining_entropy_ppm = (invariant * 1_000_000) / total;
            let recovery_ppm = 1_000_000 - remaining_entropy_ppm;
            format!(
                "{{\"remaining_entropy_ppm\": {}, \"recovery_ppm\": {}, \"cocycle_defects\": {}}}",
                remaining_entropy_ppm,
                recovery_ppm,
                arms[2].cocycle_defects + arms[3].cocycle_defects
            )
        }
        "anomalous_ga_transfer" => {
            let anom = run_anomalous_regime(1009, 2, 16, seed);
            let recovery_ppm = (anom.cuspidal_ga_recovered as u64 * 1_000_000) / anom.targets as u64;
            let remaining_entropy_ppm = 1_000_000 - recovery_ppm;
            format!(
                "{{\"remaining_entropy_ppm\": {}, \"recovery_ppm\": {}, \"mean_fp_muls\": {}}}",
                remaining_entropy_ppm,
                recovery_ppm,
                anom.mean_cuspidal_fp_muls.round() as u64
            )
        }
        "kemb1_gm_ic_transfer" => {
            let rows = run_kemb1_ladder(
                &[(10007, 5003, 2, 23), (262147, 43691, 6, 59)],
                16,
                seed,
            );
            let tot: usize = rows.iter().map(|r| r.targets).sum();
            let rec: usize = rows.iter().map(|r| r.ic_recovered).sum();
            let recovery_ppm = (rec as u64 * 1_000_000) / tot as u64;
            let remaining_entropy_ppm = 1_000_000 - recovery_ppm;
            format!(
                "{{\"remaining_entropy_ppm\": {}, \"recovery_ppm\": {}, \"amortized_fp_muls_top\": {}}}",
                remaining_entropy_ppm,
                recovery_ppm,
                rows.last().unwrap().mean_amortized_ic_fp_muls.round() as u64
            )
        }
        "kemb2_inert_gm_transfer" => {
            let rows = run_kemb2_ladder(&[(1009, 101), (65537, 331)], 16, seed);
            let tot: usize = rows.iter().map(|r| r.targets).sum();
            let rec: usize = rows.iter().map(|r| r.mov_recovered).sum();
            let recovery_ppm = (rec as u64 * 1_000_000) / tot as u64;
            let remaining_entropy_ppm = 1_000_000 - recovery_ppm;
            format!(
                "{{\"remaining_entropy_ppm\": {}, \"recovery_ppm\": {}}}",
                remaining_entropy_ppm, recovery_ppm
            )
        }
        other => panic!("unknown --otto-arm: {}", other),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() == 5 && args[1] == "--otto-arm" && args[3] == "--seed" {
        let arm = &args[2];
        let seed: u64 = args[4].parse().expect("valid u64 seed");
        println!("{}", run_otto_arm(arm, seed));
        return;
    }

    let mut out_path: Option<String> = None;
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(args[i + 1].clone());
            i += 2;
        } else {
            panic!("usage: genjac-coboundary [--out <path>] | [--otto-arm <arm> --seed <seed>]");
        }
    }

    let t0 = Instant::now();
    let hasse = run_hasse_census();
    let (ord_rows, ord_arms, falsifier_fired) = run_ordinary_regime(&[1009, 10007, 65537], 4, 16, 0);
    let anom = run_anomalous_regime(1009, 4, 32, 0);
    let fermat_check = check_fermat_65537_boundary();
    let kemb1 = run_kemb1_ladder(
        &[
            (10007, 5003, 2, 23),
            (65543, 32771, 2, 43),
            (262147, 43691, 6, 59),
            (1048589, 262147, 4, 79),
            (4194287, 2097143, 2, 107),
        ],
        32,
        0,
    );
    let kemb2 = run_kemb2_ladder(
        &[(1009, 101), (10007, 139), (65537, 331), (262147, 65537)],
        16,
        0,
    );
    let wall_s = t0.elapsed().as_secs_f64();

    let json = format_summary_json(&FullReport {
        wall_s,
        hasse: &hasse,
        ord_rows: &ord_rows,
        ord_arms: &ord_arms,
        falsifier_fired,
        anom: &anom,
        fermat_check: &fermat_check,
        kemb1: &kemb1,
        kemb2: &kemb2,
    });

    if let Some(path) = out_path {
        fs::write(&path, &json).expect("write results JSON");
        println!("wrote {} ({:.3}s)", path, wall_s);
    } else {
        print!("{}", json);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exhaustive_two_cocycles_all_triples_including_collisions() {
        // Test across ALL |E(F_19)|^3 triples on a curve WITH 2-torsion and support collisions!
        let p = 19u64;
        let curve = Curve::new(p, 1, 0).expect("y^2 = x^3 + x over F_19");
        let pts = curve.enumerate_points();
        assert_eq!(pts.len() as u64, curve.order());

        // Pick P_0 in E(F_19) with y_0 != 0 so support collisions P, Q, P+Q in {P_0, -P_0} occur
        let (x0_s, y0_s) = pts
            .iter()
            .filter_map(|&pt| match pt {
                Point::Affine(x, y) if y != 0 => Some((x, y)),
                _ => None,
            })
            .next()
            .unwrap();
        let mut rng = SplitMix64::new(42);
        let (x0_i, w0_i) = find_ordinary_inert_modulus(&curve, &mut rng);

        for &pa in &pts {
            assert!(curve.on_curve(pa));
            for &pb in &pts {
                let ab = curve.add(pa, pb);
                // Symmetry checks
                assert_eq!(
                    cocycle_cuspidal_ga(&curve, pa, pb),
                    cocycle_cuspidal_ga(&curve, pb, pa)
                );
                assert_eq!(
                    cocycle_split_nodal_gm(&curve, x0_s, y0_s, pa, pb),
                    cocycle_split_nodal_gm(&curve, x0_s, y0_s, pb, pa)
                );
                assert_eq!(
                    cocycle_inert_nodal_gm(&curve, x0_i, w0_i, pa, pb),
                    cocycle_inert_nodal_gm(&curve, x0_i, w0_i, pb, pa)
                );

                for &pc in &pts {
                    let bc = curve.add(pb, pc);
                    // 1. Cuspidal Ga cocycle equation
                    let l0 = fp_add(
                        cocycle_cuspidal_ga(&curve, pa, pb),
                        cocycle_cuspidal_ga(&curve, ab, pc),
                        p,
                    );
                    let r0 = fp_add(
                        cocycle_cuspidal_ga(&curve, pa, bc),
                        cocycle_cuspidal_ga(&curve, pb, pc),
                        p,
                    );
                    assert_eq!(l0, r0);

                    // 2. Split nodal Gm cocycle equation (hits every P_0 / -P_0 collision!)
                    let l2 = fp_mul(
                        cocycle_split_nodal_gm(&curve, x0_s, y0_s, pa, pb),
                        cocycle_split_nodal_gm(&curve, x0_s, y0_s, ab, pc),
                        p,
                    );
                    let r2 = fp_mul(
                        cocycle_split_nodal_gm(&curve, x0_s, y0_s, pa, bc),
                        cocycle_split_nodal_gm(&curve, x0_s, y0_s, pb, pc),
                        p,
                    );
                    assert_eq!(l2, r2);

                    // 3. Inert nodal Gm cocycle equation + norm-1 torus check
                    let f_ab = cocycle_inert_nodal_gm(&curve, x0_i, w0_i, pa, pb);
                    assert_eq!(f_ab.pow(p + 1, p, w0_i), Fp2::one());
                    let l3 = f_ab.mul(
                        cocycle_inert_nodal_gm(&curve, x0_i, w0_i, ab, pc),
                        p,
                        w0_i,
                    );
                    let r3 = cocycle_inert_nodal_gm(&curve, x0_i, w0_i, pa, bc).mul(
                        cocycle_inert_nodal_gm(&curve, x0_i, w0_i, pb, pc),
                        p,
                        w0_i,
                    );
                    assert_eq!(l3, r3);
                }
            }
        }
    }

    #[test]
    fn exhaustive_witt_cocycle_and_ordinary_coboundary_splitting() {
        let p = 23u64;
        let curves = find_ordinary_prime_order_curves(p, 1, 7);
        let (curve, r, _g) = curves[0];
        let pts = curve.enumerate_points();
        assert_eq!(pts.len() as u64, r);
        let witt = WittLift::new(curve, 1);

        for &pa in &pts {
            for &pb in &pts {
                let ab = curve.add(pa, pb);
                for &pc in &pts {
                    let bc = curve.add(pb, pc);
                    let lhs = fp_add(witt.cocycle(pa, pb), witt.cocycle(ab, pc), p);
                    let rhs = fp_add(witt.cocycle(pa, bc), witt.cocycle(pb, pc), p);
                    assert_eq!(lhs, rhs);
                }
            }
        }

        let (_rows, arms, falsifier) = run_ordinary_regime(&[1009], 2, 8, 99);
        assert!(!falsifier);
        for arm in &arms {
            assert_eq!(arm.cocycle_defects, 0);
            assert_eq!(arm.section_hom_defects, 0);
            assert_eq!(arm.section_tautology_passes, arm.targets_tested);
            assert_eq!(arm.presentation_invariance_passes, arm.targets_tested);
            assert_eq!(arm.cond_mutual_info_bits, 0.0);
        }
    }

    #[test]
    fn anomalous_ga_and_witt_recover_planted_scalars() {
        let anom = run_anomalous_regime(1009, 2, 8, 123);
        assert_eq!(anom.cuspidal_ga_recovered, anom.targets);
        assert_eq!(anom.witt_ga_recovered, anom.targets);
        assert_eq!(anom.rho_recovered, anom.targets);
        assert!(anom.mean_cuspidal_fp_muls < anom.mean_rho_fp_muls);
    }

    #[test]
    fn bsgs_order_matches_exact_legendre_at_65537() {
        let p = 65537u64;
        for (a, b) in [(1, 1), (3, 5), (7, 11)] {
            let c = Curve::new(p, a, b).unwrap();
            let ord_bsgs = c.order();
            let mut sum = 1i64 + p as i64;
            for x in 0..p {
                sum += legendre_symbol(c.rhs(x), p) as i64;
            }
            assert_eq!(ord_bsgs, sum as u64);
        }
    }

    #[test]
    fn kemb1_ic_and_kemb2_mov_recover_planted_scalars() {
        let (p_f, odd_pm1, odd_pp1) = check_fermat_65537_boundary();
        assert_eq!(p_f, 65537);
        assert_eq!(odd_pm1, 0);
        assert!(odd_pp1.contains(&331));

        let k1 = run_kemb1_ladder(&[(10007, 5003, 2, 23), (4194287, 2097143, 2, 107)], 4, 456);
        assert_eq!(k1[0].ic_recovered, 4);
        assert_eq!(k1[0].rho_recovered, 4);
        assert_eq!(k1[1].ic_recovered, 4);
        assert_eq!(k1[1].rho_recovered, 4);

        let k2 = run_kemb2_ladder(&[(65537, 331)], 8, 789);
        assert_eq!(k2[0].mov_recovered, 8);
    }
}
