#![forbid(unsafe_code)]

use std::cmp::Ordering;
use std::collections::HashMap;
use std::f64::consts::PI;
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn next_f64(&mut self) -> f64 {
        let bits = self.next_u64() >> 11;
        (bits as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        if n <= 1 {
            return;
        }
        for i in (1..n).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

// ============================================================================
// 2. Complex64, Gauss AGM & Carlson Symmetric Elliptic Integral R_F
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct Complex64 {
    pub re: f64,
    pub im: f64,
}

impl Complex64 {
    pub fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    /// Principal square root with Re(sqrt(z)) >= 0.
    pub fn sqrt(self) -> Self {
        let r = self.abs();
        if r == 0.0 {
            return Self::new(0.0, 0.0);
        }
        if self.re >= 0.0 {
            let u = ((r + self.re) * 0.5).sqrt();
            let v = if u > 0.0 { self.im / (2.0 * u) } else { 0.0 };
            Self::new(u, v)
        } else {
            let v_mag = ((r - self.re) * 0.5).sqrt();
            let v = if self.im < 0.0 { -v_mag } else { v_mag };
            let u = if v_mag > 0.0 {
                self.im.abs() / (2.0 * v_mag)
            } else {
                0.0
            };
            Self::new(u, v)
        }
    }
}

/// Gauss Arithmetic-Geometric Mean AGM(a, b) for a, b > 0.
pub fn gauss_agm(mut a: f64, mut b: f64) -> f64 {
    for _ in 0..32 {
        let next_a = 0.5 * (a + b);
        let next_b = (a * b).sqrt();
        if (next_a - next_b).abs() <= 1e-15 * next_a {
            return 0.5 * (next_a + next_b);
        }
        a = next_a;
        b = next_b;
    }
    0.5 * (a + b)
}

/// Carlson symmetric elliptic integral R_F(x, y, z) for real x, y, z >= 0 (at most one zero).
pub fn carlson_rf_real(mut x: f64, mut y: f64, mut z: f64) -> f64 {
    x = x.max(0.0);
    y = y.max(0.0);
    z = z.max(0.0);
    for _ in 0..40 {
        let a = (x + y + z) / 3.0;
        let dx = (1.0 - x / a).abs();
        let dy = (1.0 - y / a).abs();
        let dz = (1.0 - z / a).abs();
        if dx.max(dy).max(dz) < 1e-3 {
            let ex = 1.0 - x / a;
            let ey = 1.0 - y / a;
            let ez = -ex - ey;
            let e2 = ex * ey - ez * ez;
            let e3 = ex * ey * ez;
            let series = 1.0
                - e2 / 10.0
                + e3 / 14.0
                + (e2 * e2) / 24.0
                - (3.0 * e2 * e3) / 44.0
                - (5.0 * e2 * e2 * e2) / 208.0
                + (3.0 * e3 * e3) / 104.0
                + (e2 * e2 * e3) / 16.0;
            return series / a.sqrt();
        }
        let sx = x.sqrt();
        let sy = y.sqrt();
        let sz = z.sqrt();
        let lam = sx * sy + sy * sz + sz * sx;
        x = 0.25 * (x + lam);
        y = 0.25 * (y + lam);
        z = 0.25 * (z + lam);
    }
    let a = (x + y + z) / 3.0;
    1.0 / a.sqrt()
}

/// Carlson symmetric elliptic integral R_F(x, y, conj(y)) for real x >= 0 and complex conjugate pair y, conj(y).
/// Every duplication parameter lambda = 2*sqrt(x)*Re(sqrt(y)) + |y| is strictly real and positive.
pub fn carlson_rf_conj(mut x: f64, mut y: Complex64) -> f64 {
    x = x.max(0.0);
    for _ in 0..40 {
        let a = (x + 2.0 * y.re) / 3.0;
        let dx = (1.0 - x / a).abs();
        let dy_re = 1.0 - y.re / a;
        let dy_im = -y.im / a;
        let dy = dy_re.hypot(dy_im);
        if dx.max(dy) < 1e-3 && a > 0.0 {
            let ex = 1.0 - x / a;
            let ey_abs2 = dy_re * dy_re + dy_im * dy_im;
            let e2 = ey_abs2 - ex * ex;
            let e3 = ex * ey_abs2;
            let series = 1.0
                - e2 / 10.0
                + e3 / 14.0
                + (e2 * e2) / 24.0
                - (3.0 * e2 * e3) / 44.0
                - (5.0 * e2 * e2 * e2) / 208.0
                + (3.0 * e3 * e3) / 104.0
                + (e2 * e2 * e3) / 16.0;
            return series / a.sqrt();
        }
        let sx = x.sqrt();
        let sy = y.sqrt();
        let lam = 2.0 * sx * sy.re + y.abs();
        x = 0.25 * (x + lam);
        y = Complex64::new(0.25 * (y.re + lam), 0.25 * y.im);
    }
    let a = (x + 2.0 * y.re) / 3.0;
    1.0 / a.sqrt()
}

// ============================================================================
// 3. Real & Complex Elliptic Curve E_R: y^2 = x^3 + A x + B
// ============================================================================

#[derive(Clone, Debug)]
pub enum RootConfig {
    /// Delta > 0: three distinct real roots e1 > e2 > e3.
    ThreeReal { e1: f64, e2: f64, e3: f64 },
    /// Delta < 0: one real root e1 and complex conjugate pair alpha +/- i*beta (beta > 0).
    OneReal { e1: f64, alpha: f64, beta: f64 },
}

#[derive(Clone, Debug)]
pub struct RealCurve {
    pub a: f64,
    pub b: f64,
    pub roots: RootConfig,
    /// Real fundamental period omega_1 computed via Gauss AGM.
    pub omega1: f64,
    /// Real period cross-check via 2 * Carlson R_F(0, e1-e2, e1-e3).
    pub omega1_rf: f64,
    /// Imaginary period component tau_2 = Im(omega_2) > 0 via Gauss AGM.
    pub tau2: f64,
}

fn newton_polish_cubic(a: f64, b: f64, mut r: f64) -> f64 {
    for _ in 0..8 {
        let f = (r * r + a) * r + b;
        let df = 3.0 * r * r + a;
        if df.abs() < 1e-30 {
            break;
        }
        let step = f / df;
        r -= step;
        if step.abs() <= 1e-15 * (1.0 + r.abs()) {
            break;
        }
    }
    r
}

impl RealCurve {
    pub fn new(a: f64, b: f64) -> Self {
        let d3 = -(4.0 * a * a * a + 27.0 * b * b);
        if d3 > 0.0 {
            let p3 = -a / 3.0;
            let rad = 2.0 * p3.sqrt();
            let cos3 = (-b / (2.0 * p3 * p3.sqrt())).clamp(-1.0, 1.0);
            let phi = cos3.acos() / 3.0;
            let mut rs = [
                rad * phi.cos(),
                rad * (phi - 2.0 * PI / 3.0).cos(),
                rad * (phi + 2.0 * PI / 3.0).cos(),
            ];
            for r in &mut rs {
                *r = newton_polish_cubic(a, b, *r);
            }
            rs.sort_by(|u, v| v.partial_cmp(u).unwrap_or(Ordering::Equal));
            let [e1, e2, e3] = rs;
            let omega1 = PI / gauss_agm((e1 - e3).sqrt(), (e1 - e2).sqrt());
            let omega1_rf = 2.0 * carlson_rf_real(0.0, e1 - e2, e1 - e3);
            let tau2 = PI / gauss_agm((e1 - e3).sqrt(), (e2 - e3).sqrt());
            Self {
                a,
                b,
                roots: RootConfig::ThreeReal { e1, e2, e3 },
                omega1,
                omega1_rf,
                tau2,
            }
        } else {
            let q = a / 3.0;
            let r = -0.5 * b;
            let s = (r * r + q * q * q).max(0.0).sqrt();
            let e1_init = (r + s).cbrt() + (r - s).cbrt();
            let e1 = newton_polish_cubic(a, b, e1_init);
            let alpha = -0.5 * e1;
            let beta = (0.75 * e1 * e1 + a).max(0.0).sqrt();
            let rad = (3.0 * e1 * e1 + a).sqrt();
            let omega1 = PI / gauss_agm(rad.sqrt(), ((2.0 * rad + 3.0 * e1) * 0.25).max(1e-30).sqrt());
            let omega1_rf = 2.0 * carlson_rf_conj(0.0, Complex64::new(e1 - alpha, -beta));
            let tau2 = 0.5 * PI
                / gauss_agm(rad.sqrt(), ((2.0 * rad - 3.0 * e1) * 0.25).max(1e-30).sqrt());
            Self {
                a,
                b,
                roots: RootConfig::OneReal { e1, alpha, beta },
                omega1,
                omega1_rf,
                tau2,
            }
        }
    }

    pub fn eval_rhs(&self, x: f64) -> f64 {
        (x * x + self.a) * x + self.b
    }

    pub fn e_max(&self) -> f64 {
        match self.roots {
            RootConfig::ThreeReal { e1, .. } => e1,
            RootConfig::OneReal { e1, .. } => e1,
        }
    }

    pub fn has_three_real_roots(&self) -> bool {
        matches!(self.roots, RootConfig::ThreeReal { .. })
    }

    /// Exact normalized elliptic logarithm u(P) = z_R(P) / omega_1 in [0, 1) for real points P = (x, y) on E(R)
    /// (both E(R)^0 and E(R)^1), extended by exact complex-torus character Phi(P) = (u_1 + u_2) mod 1 when f(x) < 0.
    pub fn torus_u(&self, x: f64, y_nonneg: bool) -> f64 {
        match self.roots {
            RootConfig::ThreeReal { e1, e2, e3 } => {
                if x >= e1 - 1e-13 {
                    let i = carlson_rf_real((x - e1).max(0.0), (x - e2).max(0.0), (x - e3).max(0.0));
                    let z = if y_nonneg { i } else { self.omega1 - i };
                    (z / self.omega1).rem_euclid(1.0)
                } else if x >= e3 - 1e-13 && x <= e2 + 1e-13 {
                    // Compact egg component E(R)^1: translate by 2-torsion point (e3, 0) onto E(R)^0.
                    if (x - e3).abs() <= 1e-13 {
                        return 0.0;
                    }
                    let xp = e1 + ((e2 - x).max(0.0) * (e1 - e3)) / (x - e3);
                    // Sign of y' for P + (e3, 0) is opposite to sign of y.
                    let yp_nonneg = !y_nonneg;
                    let i = carlson_rf_real(
                        (xp - e1).max(0.0),
                        (xp - e2).max(0.0),
                        (xp - e3).max(0.0),
                    );
                    let z = if yp_nonneg { i } else { self.omega1 - i };
                    (z / self.omega1).rem_euclid(1.0)
                } else if x > e2 && x < e1 {
                    // Off-real interval (e2, e1): use quadratic twist E^{(-1)} egg component.
                    let tx = -x;
                    let te1 = -e3;
                    let te2 = -e2;
                    let te3 = -e1;
                    let txp = te1 + ((te2 - tx).max(0.0) * (te1 - te3)) / (tx - te3).max(1e-30);
                    let i_tw = carlson_rf_real(
                        (txp - te1).max(0.0),
                        (txp - te2).max(0.0),
                        (txp - te3).max(0.0),
                    );
                    let sgn = if y_nonneg { 1.0 } else { -1.0 };
                    let u2 = (sgn * i_tw) / self.tau2;
                    (0.5 + u2).rem_euclid(1.0)
                } else {
                    // x < e3: on quadratic twist E^{(-1)} identity component (-x > -e3).
                    let tx = -x;
                    let i_tw = carlson_rf_real(
                        (tx + e3).max(0.0),
                        (tx + e2).max(0.0),
                        (tx + e1).max(0.0),
                    );
                    let sgn = if y_nonneg { 1.0 } else { -1.0 };
                    ((sgn * i_tw) / self.tau2).rem_euclid(1.0)
                }
            }
            RootConfig::OneReal { e1, alpha, beta } => {
                if x >= e1 - 1e-13 {
                    let i = carlson_rf_conj((x - e1).max(0.0), Complex64::new(x - alpha, -beta));
                    let z = if y_nonneg { i } else { self.omega1 - i };
                    (z / self.omega1).rem_euclid(1.0)
                } else {
                    // x < e1: off-real lift, evaluate exact imaginary coordinate via twist E^{(-1)}
                    // and project with the rhombic lattice character Phi = (u_1 + u_2) mod 1.
                    let tx = -x;
                    let te1 = -e1;
                    let talpha = -alpha;
                    let i_tw = carlson_rf_conj((tx - te1).max(0.0), Complex64::new(tx - talpha, -beta));
                    let sgn = if y_nonneg { 1.0 } else { -1.0 };
                    let im_z = sgn * (self.tau2 - i_tw);
                    let u2 = im_z / self.tau2;
                    (0.5 + 0.5 * u2).rem_euclid(1.0)
                }
            }
        }
    }

    pub fn add_real(&self, p: Option<(f64, f64)>, q: Option<(f64, f64)>) -> Option<(f64, f64)> {
        match (p, q) {
            (None, other) | (other, None) => other,
            (Some((x1, y1)), Some((x2, y2))) => {
                if (x1 - x2).abs() < 1e-14 {
                    if (y1 + y2).abs() < 1e-12 {
                        return None;
                    }
                    let lam = (3.0 * x1 * x1 + self.a) / (2.0 * y1);
                    let x3 = lam * lam - 2.0 * x1;
                    let y3 = lam * (x1 - x3) - y1;
                    Some((x3, y3))
                } else {
                    let lam = (y2 - y1) / (x2 - x1);
                    let x3 = lam * lam - x1 - x2;
                    let y3 = lam * (x1 - x3) - y1;
                    Some((x3, y3))
                }
            }
        }
    }
}

/// Shortest circular distance on R / Z in [0, 0.5].
pub fn circle_dist(u: f64, v: f64) -> f64 {
    let d = (u - v).rem_euclid(1.0);
    d.min(1.0 - d)
}

// ============================================================================
// 4. Zero-Dependency Exact BigInt & BigRat for E(Q) (37a1, 43a1, 53a1)
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigUint {
    /// Base 2^32 limbs, little-endian, no trailing zero limbs.
    limbs: Vec<u32>,
}

impl BigUint {
    pub fn zero() -> Self {
        Self { limbs: Vec::new() }
    }

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            Self::zero()
        } else if v <= u32::MAX as u64 {
            Self {
                limbs: vec![v as u32],
            }
        } else {
            Self {
                limbs: vec![v as u32, (v >> 32) as u32],
            }
        }
    }

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn is_one(&self) -> bool {
        self.limbs.len() == 1 && self.limbs[0] == 1
    }

    pub fn bit_len(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 32 + (32 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    pub fn get_bit(&self, idx: usize) -> bool {
        let w = idx / 32;
        if w >= self.limbs.len() {
            false
        } else {
            ((self.limbs[w] >> (idx % 32)) & 1) != 0
        }
    }

    pub fn set_bit(&mut self, idx: usize) {
        let w = idx / 32;
        if w >= self.limbs.len() {
            self.limbs.resize(w + 1, 0);
        }
        self.limbs[w] |= 1u32 << (idx % 32);
    }

    pub fn shl1(&mut self) {
        let mut carry = 0u32;
        for limb in &mut self.limbs {
            let next_carry = *limb >> 31;
            *limb = (*limb << 1) | carry;
            carry = next_carry;
        }
        if carry != 0 {
            self.limbs.push(carry);
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.limbs.len().max(other.limbs.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u64;
        for i in 0..n {
            let a = *self.limbs.get(i).unwrap_or(&0) as u64;
            let b = *other.limbs.get(i).unwrap_or(&0) as u64;
            let s = a + b + carry;
            out.push(s as u32);
            carry = s >> 32;
        }
        if carry != 0 {
            out.push(carry as u32);
        }
        let mut r = Self { limbs: out };
        r.normalize();
        r
    }

    /// Requires self >= other.
    pub fn sub(&self, other: &Self) -> Self {
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow = 0i64;
        for i in 0..self.limbs.len() {
            let a = self.limbs[i] as i64;
            let b = *other.limbs.get(i).unwrap_or(&0) as i64;
            let mut d = a - b - borrow;
            if d < 0 {
                d += 1i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(d as u32);
        }
        let mut r = Self { limbs: out };
        r.normalize();
        r
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u32; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0u64;
            for (j, &b) in other.limbs.iter().enumerate() {
                let prod = (a as u64) * (b as u64) + (out[i + j] as u64) + carry;
                out[i + j] = prod as u32;
                carry = prod >> 32;
            }
            out[i + other.limbs.len()] = carry as u32;
        }
        let mut r = Self { limbs: out };
        r.normalize();
        r
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero());
        if self < divisor {
            return (Self::zero(), self.clone());
        }
        let mut q = Self::zero();
        let mut r = Self::zero();
        for bit in (0..self.bit_len()).rev() {
            r.shl1();
            if self.get_bit(bit) {
                if r.limbs.is_empty() {
                    r.limbs.push(1);
                } else {
                    r.limbs[0] |= 1;
                }
            }
            if &r >= divisor {
                r = r.sub(divisor);
                q.set_bit(bit);
            }
        }
        q.normalize();
        r.normalize();
        (q, r)
    }

    pub fn gcd(mut a: Self, mut b: Self) -> Self {
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        a
    }

    pub fn rem_u64(&self, m: u64) -> u64 {
        let mut acc = 0u128;
        let m128 = m as u128;
        for &limb in self.limbs.iter().rev() {
            acc = ((acc << 32) | (limb as u128)) % m128;
        }
        acc as u64
    }

    pub fn to_f64(&self) -> f64 {
        let mut acc = 0.0f64;
        for &limb in self.limbs.iter().rev() {
            acc = acc * 4_294_967_296.0 + (limb as f64);
        }
        acc
    }

    /// Integer square root floor(sqrt(self)).
    pub fn isqrt(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let bits = self.bit_len();
        let mut x = Self::zero();
        x.set_bit(bits.div_ceil(2));
        loop {
            let (q, _) = self.div_rem(&x);
            let sum = x.add(&q);
            // divide by 2
            let mut next = Self::zero();
            let mut carry = 0u32;
            let mut limbs = vec![0u32; sum.limbs.len()];
            for i in (0..sum.limbs.len()).rev() {
                let v = sum.limbs[i];
                limbs[i] = (v >> 1) | (carry << 31);
                carry = v & 1;
            }
            next.limbs = limbs;
            next.normalize();
            if next >= x {
                return x;
            }
            x = next;
        }
    }

    pub fn to_decimal_string(&self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut cur = self.clone();
        let ten = Self::from_u64(1_000_000_000);
        let mut chunks = Vec::new();
        while !cur.is_zero() {
            let (q, r) = cur.div_rem(&ten);
            let val = if r.limbs.is_empty() { 0 } else { r.limbs[0] };
            chunks.push(val);
            cur = q;
        }
        let mut out = String::new();
        for (i, &c) in chunks.iter().rev().enumerate() {
            if i == 0 {
                out.push_str(&c.to_string());
            } else {
                out.push_str(&format!("{c:09}"));
            }
        }
        out
    }
}

impl Ord for BigUint {
    fn cmp(&self, other: &Self) -> Ordering {
        match self.limbs.len().cmp(&other.limbs.len()) {
            Ordering::Equal => {
                for i in (0..self.limbs.len()).rev() {
                    match self.limbs[i].cmp(&other.limbs[i]) {
                        Ordering::Equal => {}
                        ord => return ord,
                    }
                }
                Ordering::Equal
            }
            ord => ord,
        }
    }
}

impl PartialOrd for BigUint {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    pub neg: bool,
    pub mag: BigUint,
}

impl BigInt {
    pub fn from_i64(v: i64) -> Self {
        if v < 0 {
            Self {
                neg: true,
                mag: BigUint::from_u64(v.unsigned_abs()),
            }
        } else {
            Self {
                neg: false,
                mag: BigUint::from_u64(v as u64),
            }
        }
    }

    pub fn zero() -> Self {
        Self {
            neg: false,
            mag: BigUint::zero(),
        }
    }

    pub fn is_zero(&self) -> bool {
        self.mag.is_zero()
    }

    pub fn neg(&self) -> Self {
        if self.is_zero() {
            Self::zero()
        } else {
            Self {
                neg: !self.neg,
                mag: self.mag.clone(),
            }
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        if self.neg == other.neg {
            let mag = self.mag.add(&other.mag);
            Self {
                neg: !mag.is_zero() && self.neg,
                mag,
            }
        } else {
            match self.mag.cmp(&other.mag) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => Self {
                    neg: self.neg,
                    mag: self.mag.sub(&other.mag),
                },
                Ordering::Less => Self {
                    neg: other.neg,
                    mag: other.mag.sub(&self.mag),
                },
            }
        }
    }

    pub fn sub(&self, other: &Self) -> Self {
        self.add(&other.neg())
    }

    pub fn mul(&self, other: &Self) -> Self {
        let mag = self.mag.mul(&other.mag);
        Self {
            neg: !mag.is_zero() && (self.neg != other.neg),
            mag,
        }
    }

    pub fn rem_mod_u64(&self, p: u64) -> u64 {
        let r = self.mag.rem_u64(p);
        if self.neg && r != 0 {
            p - r
        } else {
            r
        }
    }

    pub fn to_f64(&self) -> f64 {
        let v = self.mag.to_f64();
        if self.neg { -v } else { v }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigRat {
    pub num: BigInt,
    pub den: BigUint,
}

impl BigRat {
    pub fn from_i64(v: i64) -> Self {
        Self {
            num: BigInt::from_i64(v),
            den: BigUint::from_u64(1),
        }
    }

    pub fn new(mut num: BigInt, mut den: BigUint) -> Self {
        assert!(!den.is_zero());
        if num.is_zero() {
            return Self::from_i64(0);
        }
        let g = BigUint::gcd(num.mag.clone(), den.clone());
        if !g.is_one() {
            let (nq, _) = num.mag.div_rem(&g);
            let (dq, _) = den.div_rem(&g);
            num.mag = nq;
            den = dq;
        }
        Self { num, den }
    }

    pub fn add(&self, other: &Self) -> Self {
        let n1 = self.num.mul(&BigInt {
            neg: false,
            mag: other.den.clone(),
        });
        let n2 = other.num.mul(&BigInt {
            neg: false,
            mag: self.den.clone(),
        });
        Self::new(n1.add(&n2), self.den.mul(&other.den))
    }

    pub fn sub(&self, other: &Self) -> Self {
        let n1 = self.num.mul(&BigInt {
            neg: false,
            mag: other.den.clone(),
        });
        let n2 = other.num.mul(&BigInt {
            neg: false,
            mag: self.den.clone(),
        });
        Self::new(n1.sub(&n2), self.den.mul(&other.den))
    }

    pub fn mul(&self, other: &Self) -> Self {
        Self::new(self.num.mul(&other.num), self.den.mul(&other.den))
    }

    pub fn div(&self, other: &Self) -> Self {
        assert!(!other.num.is_zero());
        let mut num = self.num.mul(&BigInt {
            neg: false,
            mag: other.den.clone(),
        });
        if other.num.neg {
            num = num.neg();
        }
        let den = self.den.mul(&other.num.mag);
        Self::new(num, den)
    }

    pub fn to_f64(&self) -> f64 {
        // Scale down by bit-shift if numbers exceed f64 exponent range.
        let nb = self.num.mag.bit_len();
        let db = self.den.bit_len();
        let max_b = nb.max(db);
        if max_b <= 900 {
            self.num.to_f64() / self.den.to_f64()
        } else {
            let shift = (max_b - 500) / 32;
            let trim = |u: &BigUint, s: usize| -> f64 {
                if s >= u.limbs.len() {
                    return 0.0;
                }
                let mut acc = 0.0f64;
                for &limb in u.limbs[s..].iter().rev() {
                    acc = acc * 4_294_967_296.0 + (limb as f64);
                }
                acc
            };
            let v = trim(&self.num.mag, shift) / trim(&self.den, shift);
            if self.num.neg { -v } else { v }
        }
    }

    pub fn mod_prime(&self, p: u64) -> Option<u64> {
        let d = self.den.rem_u64(p);
        if d == 0 {
            return None;
        }
        let n = self.num.rem_mod_u64(p);
        let inv = mod_inv(d, p)?;
        Some(mul_mod(n, inv, p))
    }
}

pub fn eq_add_rat(
    a_coef: &BigRat,
    p: Option<&(BigRat, BigRat)>,
    q: Option<&(BigRat, BigRat)>,
) -> Option<(BigRat, BigRat)> {
    match (p, q) {
        (None, None) => None,
        (None, Some(pt)) | (Some(pt), None) => Some(pt.clone()),
        (Some((x1, y1)), Some((x2, y2))) => {
            if x1 == x2 {
                if y1.add(y2).num.is_zero() {
                    return None;
                }
                let three = BigRat::from_i64(3);
                let two = BigRat::from_i64(2);
                let lam = three.mul(x1).mul(x1).add(a_coef).div(&two.mul(y1));
                let x3 = lam.mul(&lam).sub(x1).sub(x2);
                let y3 = lam.mul(&x1.sub(&x3)).sub(y1);
                Some((x3, y3))
            } else {
                let lam = y2.sub(y1).div(&x2.sub(x1));
                let x3 = lam.mul(&lam).sub(x1).sub(x2);
                let y3 = lam.mul(&x1.sub(&x3)).sub(y1);
                Some((x3, y3))
            }
        }
    }
}

// ============================================================================
// 5. Prime-Field Arithmetic & Elliptic Curve E(F_p)
// ============================================================================

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) != 0 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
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

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if pow_mod(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mul_mod(t, t, p);
        while tmp != 1 {
            tmp = mul_mod(tmp, tmp, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FpPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[derive(Clone, Debug)]
pub struct FpCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: FpPoint,
    pub bits: u32,
}

impl FpCurve {
    pub fn is_on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Inf => true,
            FpPoint::Aff(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let rhs = add_mod(
                    add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Aff(x, y) => FpPoint::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add_counted(&self, p1: FpPoint, p2: FpPoint, ops: &mut OpCounter) -> FpPoint {
        match (p1, p2) {
            (FpPoint::Inf, q) | (q, FpPoint::Inf) => q,
            (FpPoint::Aff(x1, y1), FpPoint::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return FpPoint::Inf;
                    }
                    let x1sq = mul_mod(x1, x1, p);
                    let num = add_mod(add_mod(x1sq, add_mod(x1sq, x1sq, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let inv = mod_inv(den, p).unwrap();
                    let lam = mul_mod(num, inv, p);
                    let lam2 = mul_mod(lam, lam, p);
                    let x3 = sub_mod(lam2, add_mod(x1, x1, p), p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    ops.fmul += 4;
                    ops.finv += 1;
                    FpPoint::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let inv = mod_inv(den, p).unwrap();
                    let lam = mul_mod(num, inv, p);
                    let lam2 = mul_mod(lam, lam, p);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    ops.fmul += 3;
                    ops.finv += 1;
                    FpPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: FpPoint, p2: FpPoint) -> FpPoint {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: FpPoint) -> FpPoint {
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

    pub fn scalar_mul_counted(&self, mut k: u64, mut base: FpPoint, ops: &mut OpCounter) -> FpPoint {
        let mut acc = FpPoint::Inf;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add_counted(acc, base, ops);
            }
            if k > 1 {
                base = self.add_counted(base, base, ops);
            }
            k >>= 1;
        }
        acc
    }
}

fn count_curve_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, FpPoint)> {
    let tmp = FpCurve {
        p,
        a,
        b,
        order: 0,
        gen: FpPoint::Inf,
        bits: 64 - p.leading_zeros(),
    };
    let h_rad = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let lo = (p + 1).saturating_sub(h_rad);
    let hi = p + 1 + h_rad;

    // Sample a random point on E(F_p)
    let mut pt = FpPoint::Inf;
    for _ in 0..200 {
        let x = rng.gen_range(p);
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = tonelli_shanks(rhs, p) {
            if y != 0 {
                pt = FpPoint::Aff(x, y);
                break;
            }
        }
    }
    if pt == FpPoint::Inf {
        return None;
    }

    // BSGS for scalar m in [lo, hi] such that [m]pt = O
    let span = hi - lo + 1;
    let m_step = ((span as f64).sqrt().ceil() as u64).max(2);
    let mut baby: HashMap<u64, u64> = HashMap::with_capacity(m_step as usize + 2);
    let mut cur = FpPoint::Inf;
    for j in 0..=m_step {
        match cur {
            FpPoint::Inf => {
                baby.entry(u64::MAX).or_insert(j);
            }
            FpPoint::Aff(x, _) => {
                baby.entry(x).or_insert(j);
            }
        }
        cur = tmp.add(cur, pt);
    }
    let giant_step = tmp.scalar_mul(m_step, pt);
    let base_pt = tmp.scalar_mul(lo, pt);
    let mut g = base_pt;
    let mut candidates = Vec::new();
    let max_i = span / m_step + 2;
    for i in 0..=max_i {
        let key = match g {
            FpPoint::Inf => u64::MAX,
            FpPoint::Aff(x, _) => x,
        };
        if let Some(&j) = baby.get(&key) {
            let base_m = lo + i * m_step;
            for cand in [base_m.wrapping_add(j), base_m.wrapping_sub(j)] {
                if cand >= lo && cand <= hi && tmp.scalar_mul(cand, pt) == FpPoint::Inf {
                    candidates.push(cand);
                }
            }
        }
        g = tmp.add(g, giant_step);
    }
    candidates.sort_unstable();
    candidates.dedup();
    // If there is a unique prime candidate in [lo, hi], verify it on 3 independent points!
    for &cand in &candidates {
        if cand != p && is_prime_u64(cand) {
            let mut ok = true;
            for _ in 0..4 {
                let mut qpt = FpPoint::Inf;
                for _ in 0..100 {
                    let x = rng.gen_range(p);
                    let rhs = add_mod(
                        add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
                        b,
                        p,
                    );
                    if let Some(y) = tonelli_shanks(rhs, p) {
                        qpt = FpPoint::Aff(x, y);
                        break;
                    }
                }
                if tmp.scalar_mul(cand, qpt) != FpPoint::Inf {
                    ok = false;
                    break;
                }
            }
            if ok {
                return Some((cand, pt));
            }
        }
    }
    None
}

pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> FpCurve {
    let low = (1u64 << (bits - 1)) + 1;
    let span = 1u64 << (bits - 1);
    loop {
        let p = (low + (rng.gen_range(span) & !1)) | 1;
        if p < 17 || !is_prime_u64(p) {
            continue;
        }
        for _ in 0..16 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            if let Some((order, gen)) = count_curve_order_bsgs(p, a, b, rng) {
                let curve = FpCurve {
                    p,
                    a,
                    b,
                    order,
                    gen,
                    bits,
                };
                assert!(curve.is_on_curve(gen));
                assert_eq!(curve.scalar_mul(order, gen), FpPoint::Inf);
                return curve;
            }
        }
    }
}

// ============================================================================
// 6. Real Lift Schemes for E(F_p)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LiftScheme {
    Centered,
    Positive,
    Normalized,
}

impl LiftScheme {
    pub fn name(self) -> &'static str {
        match self {
            LiftScheme::Centered => "centered",
            LiftScheme::Positive => "positive",
            LiftScheme::Normalized => "normalized",
        }
    }
}

pub fn center_i64(v: u64, p: u64) -> i64 {
    if v <= p / 2 {
        v as i64
    } else {
        (v as i64) - (p as i64)
    }
}

pub fn lift_curve(curve: &FpCurve, scheme: LiftScheme) -> RealCurve {
    let pf = curve.p as f64;
    match scheme {
        LiftScheme::Centered => RealCurve::new(
            center_i64(curve.a, curve.p) as f64,
            center_i64(curve.b, curve.p) as f64,
        ),
        LiftScheme::Positive => RealCurve::new(curve.a as f64, curve.b as f64),
        LiftScheme::Normalized => RealCurve::new((curve.a as f64) / pf, (curve.b as f64) / pf),
    }
}

pub fn lift_point_u(curve: &FpCurve, real_curve: &RealCurve, scheme: LiftScheme, pt: FpPoint) -> f64 {
    match pt {
        FpPoint::Inf => 0.0,
        FpPoint::Aff(x, y) => {
            let y_nonneg = y <= curve.p / 2;
            let xr = match scheme {
                LiftScheme::Centered => center_i64(x, curve.p) as f64,
                LiftScheme::Positive => x as f64,
                LiftScheme::Normalized => (x as f64) / (curve.p as f64),
            };
            real_curve.torus_u(xr, y_nonneg)
        }
    }
}

// ============================================================================
// 7. Statistical Metrics (Circular Correlation, Rayleigh, Chi2, MI, FWHT, OLS)
// ============================================================================

/// Jammalamadaka-Sarma circular correlation r_circ between angles in [0, 1) (scaled by 2*pi).
pub fn circular_correlation(u: &[f64], v: &[f64]) -> f64 {
    let n = u.len();
    assert_eq!(n, v.len());
    if n < 2 {
        return 0.0;
    }
    let (mut su, mut cu, mut sv, mut cv) = (0.0, 0.0, 0.0, 0.0);
    for i in 0..n {
        let au = 2.0 * PI * u[i];
        let av = 2.0 * PI * v[i];
        su += au.sin();
        cu += au.cos();
        sv += av.sin();
        cv += av.cos();
    }
    let mu = su.atan2(cu);
    let mv = sv.atan2(cv);
    let (mut num, mut d1, mut d2) = (0.0, 0.0, 0.0);
    for i in 0..n {
        let a = (2.0 * PI * u[i] - mu).sin();
        let b = (2.0 * PI * v[i] - mv).sin();
        num += a * b;
        d1 += a * a;
        d2 += b * b;
    }
    let denom = (d1 * d2).sqrt();
    if denom < 1e-30 { 0.0 } else { num / denom }
}

/// Rayleigh resultant length R = |mean e^{2 pi i theta}|.
pub fn rayleigh_r(angles: &[f64]) -> f64 {
    if angles.is_empty() {
        return 0.0;
    }
    let (mut s, mut c) = (0.0, 0.0);
    for &u in angles {
        let a = 2.0 * PI * u;
        s += a.sin();
        c += a.cos();
    }
    s.hypot(c) / (angles.len() as f64)
}

/// Uniformity chi-squared statistic over `bins` equal bins on [0, 1).
pub fn chi2_uniform(vals: &[f64], bins: usize) -> f64 {
    let mut counts = vec![0usize; bins];
    for &v in vals {
        let b = ((v.rem_euclid(1.0) * (bins as f64)).floor() as usize).min(bins - 1);
        counts[b] += 1;
    }
    let expected = (vals.len() as f64) / (bins as f64);
    counts
        .iter()
        .map(|&c| {
            let diff = (c as f64) - expected;
            diff * diff / expected
        })
        .sum()
}

/// Rank-uniformized (empirical CDF) values in [0, 1).
pub fn rank_uniformize(vals: &[f64]) -> Vec<f64> {
    let n = vals.len();
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| vals[i].partial_cmp(&vals[j]).unwrap_or(Ordering::Equal));
    let mut out = vec![0.0; n];
    for (rank, &i) in idx.iter().enumerate() {
        out[i] = (rank as f64 + 0.5) / (n as f64);
    }
    out
}

/// Quantile-binned mutual information MI(u, k) in bits (bins x bins).
pub fn mutual_information_quantile(u_rank: &[f64], k_rank: &[f64], bins: usize) -> f64 {
    let n = u_rank.len();
    let mut joint = vec![0usize; bins * bins];
    let mut marg_u = vec![0usize; bins];
    let mut marg_k = vec![0usize; bins];
    for i in 0..n {
        let bu = ((u_rank[i] * (bins as f64)).floor() as usize).min(bins - 1);
        let bk = ((k_rank[i] * (bins as f64)).floor() as usize).min(bins - 1);
        joint[bu * bins + bk] += 1;
        marg_u[bu] += 1;
        marg_k[bk] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0;
    for bu in 0..bins {
        for bk in 0..bins {
            let c = joint[bu * bins + bk];
            if c > 0 {
                let pxy = (c as f64) / nf;
                let px = (marg_u[bu] as f64) / nf;
                let py = (marg_k[bk] as f64) / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    mi.max(0.0)
}

/// Standardized 512-pt FWHT peak magnitude (excluding DC term w = 0).
pub fn fwht_peak_normalized(vals: &[f64]) -> f64 {
    let n = vals.len();
    assert!(n.is_power_of_two() && n >= 2);
    let mean = vals.iter().sum::<f64>() / (n as f64);
    let mut a: Vec<f64> = vals.iter().map(|&v| v - mean).collect();
    let norm = a.iter().map(|&v| v * v).sum::<f64>().sqrt();
    if norm < 1e-30 {
        return 0.0;
    }
    for v in &mut a {
        *v /= norm;
    }
    let mut h = 1usize;
    while h < n {
        let mut i = 0;
        while i < n {
            for j in i..(i + h) {
                let x = a[j];
                let y = a[j + h];
                a[j] = x + y;
                a[j + h] = x - y;
            }
            i += h * 2;
        }
        h *= 2;
    }
    let inv_sqrt = 1.0 / (n as f64).sqrt();
    a.iter()
        .skip(1)
        .map(|&v| (v * inv_sqrt).abs())
        .fold(0.0f64, f64::max)
}

pub fn perm_z_score(obs: f64, null_vals: &[f64]) -> (f64, f64, f64) {
    let m = null_vals.len() as f64;
    let mean = null_vals.iter().sum::<f64>() / m;
    let var = null_vals
        .iter()
        .map(|&v| (v - mean) * (v - mean))
        .sum::<f64>()
        / (m - 1.0).max(1.0);
    let sd = var.sqrt();
    let z = if sd < 1e-15 { 0.0 } else { (obs - mean) / sd };
    (z, mean, sd)
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64], t_crit: f64) -> OlsFit {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let sxx: f64 = xs.iter().map(|&x| (x - mx) * (x - mx)).sum();
    let sxy: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| (x - mx) * (y - my))
        .sum();
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let ss_tot: f64 = ys.iter().map(|&y| (y - my) * (y - my)).sum();
    let ss_res: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| {
            let e = y - (slope * x + intercept);
            e * e
        })
        .sum();
    let r2 = if ss_tot > 0.0 { 1.0 - ss_res / ss_tot } else { 1.0 };
    let se_slope = (ss_res / ((n - 2.0).max(1.0) * sxx)).sqrt();
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
    }
}

// ============================================================================
// 8. Panel 3 Solvers: Cold AGM Small-Arc m=2 IC vs Matched W=16 Pollard Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct SolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
    pub steps_or_trials: u64,
}

/// Matched Teske W=16 cycle-free Pollard rho with Nivasch O(log N)-stack cycle detection (< 1.5 KiB RAM).
pub fn pollard_rho_w16(curve: &FpCurve, target_q: FpPoint, seed: u64) -> SolveResult {
    const W: usize = 16;
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(seed);
    let n = curve.order;

    // Build W=16 strictly diverse (a_w, b_w) adding table in O(W) EC additions.
    let mut add_a = [0u64; W];
    let mut add_b = [0u64; W];
    let mut add_pts = [FpPoint::Inf; W];
    add_a[0] = 1;
    add_b[0] = 0;
    add_pts[0] = curve.gen;
    add_a[1] = 0;
    add_b[1] = 1;
    add_pts[1] = target_q;
    for w in 2..W {
        // Fibonacci-like doubling recurrence with random branch guarantees distinct (a_w, b_w)
        let prev = w - 1;
        let alt = (rng.next_u64() as usize) % prev;
        add_a[w] = add_mod(add_a[prev], add_a[alt], n);
        add_b[w] = add_mod(add_b[prev], add_b[alt], n);
        add_pts[w] = curve.add_counted(add_pts[prev], add_pts[alt], &mut ops);
        if add_pts[w] == FpPoint::Inf {
            add_a[w] = add_mod(add_a[w], 1, n);
            add_pts[w] = curve.add_counted(add_pts[w], curve.gen, &mut ops);
        }
    }

    let mut total_steps = 0u64;
    let mut max_stack_len = 0usize;

    loop {
        let i0 = rng.gen_range(W as u64) as usize;
        let j0 = rng.gen_range(W as u64) as usize;
        let mut cur_a = add_mod(add_a[i0], add_a[j0], n);
        let mut cur_b = add_mod(add_b[i0], add_b[j0], n);
        let mut cur_p = curve.add_counted(add_pts[i0], add_pts[j0], &mut ops);

        // Nivasch monotone stack storing (hashed_key, pt, a, b)
        let mut stack: Vec<(u64, FpPoint, u64, u64)> = Vec::with_capacity(32);

        loop {
            let idx = match cur_p {
                FpPoint::Inf => 0,
                FpPoint::Aff(x, _) => (x as usize) & (W - 1),
            };
            cur_p = curve.add_counted(cur_p, add_pts[idx], &mut ops);
            cur_a = add_mod(cur_a, add_a[idx], n);
            cur_b = add_mod(cur_b, add_b[idx], n);
            total_steps += 1;

            let key = match cur_p {
                FpPoint::Inf => 0u64,
                FpPoint::Aff(x, y) => {
                    // Mix (x, y) via splitmix finalizer for uniform stack-minimum distribution
                    let mut z = x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ y;
                    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
                    z ^ (z >> 27)
                }
            };

            while let Some(&(top_k, _, _, _)) = stack.last() {
                if top_k > key {
                    stack.pop();
                } else {
                    break;
                }
            }
            if let Some(&(top_k, top_p, top_a, top_b)) = stack.last() {
                if top_k == key && top_p == cur_p {
                    let db = sub_mod(cur_b, top_b, n);
                    if db != 0 {
                        let da = sub_mod(top_a, cur_a, n);
                        let inv = mod_inv(db, n).unwrap();
                        let k_rec = mul_mod(da, inv, n);
                        let verified = curve.scalar_mul(k_rec, curve.gen) == target_q;
                        let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
                        let peak_bytes = W * (std::mem::size_of::<FpPoint>() + 16)
                            + max_stack_len.max(stack.len()) * 40
                            + 64;
                        return SolveResult {
                            k_rec,
                            verified,
                            fmul: ops.fmul,
                            finv: ops.finv,
                            ops30: ops.ops30(),
                            wall_ms,
                            peak_bytes,
                            steps_or_trials: total_steps,
                        };
                    } else {
                        break;
                    }
                }
            }
            stack.push((key, cur_p, cur_a, cur_b));
            if stack.len() > max_stack_len {
                max_stack_len = stack.len();
            }
        }
    }
}

/// Cold-start Archimedean small-arc factor-base m=2 index calculus solver.
/// Builds B_agm = { smallest B = ceil(sqrt(N)) points by Carlson R_F u(P) < tau } from a cold pseudorandom
/// pool of 4*B known-log points (1 EC add/point via an O(W) step table, avoiding arithmetic-progression
/// sumset collapse), then searches randomized shifts Q + [t]G = +/- P_i +/- P_j until exact discrete-log recovery.
pub fn agm_arc_m2_ic(
    curve: &FpCurve,
    target_q: FpPoint,
    pool_mult: usize,
    seed: u64,
) -> SolveResult {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(seed);
    let n = curve.order;
    let b_size = (n as f64).sqrt().ceil() as usize;
    let pool_size = (b_size * pool_mult).min((n - 2) as usize);

    let real_curve = lift_curve(curve, LiftScheme::Normalized);

    // Step 1: Cold generation of pseudorandom known-log pool in O(W + pool_size) EC adds
    const SW: usize = 16;
    let mut step_s = [0u64; SW];
    let mut step_pts = [FpPoint::Inf; SW];
    step_s[0] = 1 + rng.gen_range(n - 1);
    step_pts[0] = curve.scalar_mul_counted(step_s[0], curve.gen, &mut ops);
    step_s[1] = 1 + rng.gen_range(n - 1);
    step_pts[1] = curve.scalar_mul_counted(step_s[1], curve.gen, &mut ops);
    for w in 2..SW {
        let prev = w - 1;
        let alt = (rng.next_u64() as usize) % prev;
        step_s[w] = add_mod(step_s[prev], step_s[alt], n);
        step_pts[w] = curve.add_counted(step_pts[prev], step_pts[alt], &mut ops);
    }
    let mut cur_s = step_s[0];
    let mut cur_p = step_pts[0];
    let mut candidates: Vec<(f64, u64, FpPoint)> = Vec::with_capacity(pool_size);
    for _ in 0..pool_size {
        if let FpPoint::Aff(_, _) = cur_p {
            let u = lift_point_u(curve, &real_curve, LiftScheme::Normalized, cur_p);
            candidates.push((u, cur_s, cur_p));
        }
        let idx = (rng.next_u64() as usize) & (SW - 1);
        cur_p = curve.add_counted(cur_p, step_pts[idx], &mut ops);
        cur_s = add_mod(cur_s, step_s[idx], n);
    }

    // Select smallest-arc B distinct-abscissa points u(P) < tau
    candidates.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(Ordering::Equal));
    let mut fb_pts: Vec<(u64, FpPoint)> = Vec::with_capacity(b_size);
    let mut fb_map: HashMap<u64, (u64, u64)> = HashMap::with_capacity(b_size * 2);
    for &(_, s, pt) in &candidates {
        if let FpPoint::Aff(x, y) = pt {
            if let std::collections::hash_map::Entry::Vacant(e) = fb_map.entry(x) {
                e.insert((s, y));
                fb_pts.push((s, pt));
                if fb_pts.len() >= b_size {
                    break;
                }
            }
        }
    }

    let peak_bytes = candidates.len() * std::mem::size_of::<(f64, u64, FpPoint)>()
        + fb_pts.len() * std::mem::size_of::<(u64, FpPoint)>()
        + fb_map.capacity() * 32;

    // Step 2: Randomized shift m=2 relation search Q_t = Q + [t]G = +/- P_i +/- P_j
    let mut t_shift = 0u64;
    let mut q_t = target_q;
    let mut trials = 0u64;
    loop {
        trials += 1;
        // Direct hit check
        if let FpPoint::Aff(xq, yq) = q_t {
            if let Some(&(s, yfb)) = fb_map.get(&xq) {
                let k_q_t = if yq == yfb { s } else { sub_mod(0, s, n) };
                let k_rec = sub_mod(k_q_t, t_shift, n);
                let verified = curve.scalar_mul(k_rec, curve.gen) == target_q;
                let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
                return SolveResult {
                    k_rec,
                    verified,
                    fmul: ops.fmul,
                    finv: ops.finv,
                    ops30: ops.ops30(),
                    wall_ms,
                    peak_bytes,
                    steps_or_trials: trials,
                };
            }
        }
        // Pairwise check: Q_t - P_i in B_agm (or Q_t + P_i in B_agm)
        for &(si, pi) in &fb_pts {
            let neg_pi = curve.neg(pi);
            let diff = curve.add_counted(q_t, neg_pi, &mut ops);
            if let FpPoint::Aff(xd, yd) = diff {
                if let Some(&(sj, yj)) = fb_map.get(&xd) {
                    let s2 = if yd == yj { sj } else { sub_mod(0, sj, n) };
                    let k_q_t = add_mod(si, s2, n);
                    let k_rec = sub_mod(k_q_t, t_shift, n);
                    let verified = curve.scalar_mul(k_rec, curve.gen) == target_q;
                    if verified {
                        let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
                        return SolveResult {
                            k_rec,
                            verified,
                            fmul: ops.fmul,
                            finv: ops.finv,
                            ops30: ops.ops30(),
                            wall_ms,
                            peak_bytes,
                            steps_or_trials: trials,
                        };
                    }
                }
            }
            let sum = curve.add_counted(q_t, pi, &mut ops);
            if let FpPoint::Aff(xs, ys) = sum {
                if let Some(&(sj, yj)) = fb_map.get(&xs) {
                    let s2 = if ys == yj { sj } else { sub_mod(0, sj, n) };
                    let k_q_t = sub_mod(s2, si, n);
                    let k_rec = sub_mod(k_q_t, t_shift, n);
                    let verified = curve.scalar_mul(k_rec, curve.gen) == target_q;
                    if verified {
                        let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
                        return SolveResult {
                            k_rec,
                            verified,
                            fmul: ops.fmul,
                            finv: ops.finv,
                            ops30: ops.ops30(),
                            wall_ms,
                            peak_bytes,
                            steps_or_trials: trials,
                        };
                    }
                }
            }
        }
        let step_t = 1 + rng.gen_range(n - 1);
        t_shift = add_mod(t_shift, step_t, n);
        let delta_p = curve.scalar_mul_counted(step_t, curve.gen, &mut ops);
        q_t = curve.add_counted(q_t, delta_p, &mut ops);
    }
}

// ============================================================================
// 9. Unit Tests (Zero-Dependency Verification of All Core Engines)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_agm_and_carlson_rf_period_parity() {
        // Test both Delta < 0 (1 real root) and Delta > 0 (3 real roots)
        let curves = [
            (0.0, -1.0),      // y^2 = x^3 - 1, equianharmonic
            (-1.0, 0.0),      // y^2 = x^3 - x, lemniscate (3 real roots)
            (-16.0, 16.0),    // 37a1 short Weierstrass (Delta > 0)
            (-432.0, 15120.0),// 43a1 short Weierstrass (Delta < 0)
            (5.0, 22.0),      // 53a1 short Weierstrass (Delta < 0)
            (-7.0, 6.0),      // 3 real roots: 1, 2, -3
        ];
        for (a, b) in curves {
            let c = RealCurve::new(a, b);
            let rel_err = (c.omega1 - c.omega1_rf).abs() / c.omega1;
            assert!(
                rel_err < 1e-13,
                "AGM vs Carlson R_F period mismatch for ({a}, {b}): {} vs {}",
                c.omega1,
                c.omega1_rf
            );
        }
        // Known exact value for y^2 = x^3 - 1: Gamma(1/3)^3 / (2^(4/3) * pi) = 2.4286506478875816
        let equi = RealCurve::new(0.0, -1.0);
        assert!((equi.omega1 - 2.4286506478875816).abs() < 1e-13);
    }

    #[test]
    fn test_real_group_law_homomorphism_both_components() {
        let mut rng = SplitMix64::new(42);
        let test_curves = [
            (-16.0, 16.0), // Delta > 0 (two components)
            (-7.0, 6.0),   // Delta > 0 (two components)
            (5.0, 22.0),   // Delta < 0 (one component)
            (-432.0, 15120.0),
        ];
        for (a, b) in test_curves {
            let c = RealCurve::new(a, b);
            for _ in 0..100 {
                let sample_pt = |rng: &mut SplitMix64| -> (f64, f64) {
                    match c.roots {
                        RootConfig::ThreeReal { e1: _, e2, e3 } if (rng.next_u64() & 1) == 0 => {
                            let x = e3 + (0.05 + 0.9 * rng.next_f64()) * (e2 - e3);
                            let y = c.eval_rhs(x).max(0.0).sqrt();
                            let sgn = if (rng.next_u64() & 1) == 0 { 1.0 } else { -1.0 };
                            (x, sgn * y)
                        }
                        _ => {
                            let x = c.e_max() + 0.1 + 10.0 * rng.next_f64();
                            let y = c.eval_rhs(x).max(0.0).sqrt();
                            let sgn = if (rng.next_u64() & 1) == 0 { 1.0 } else { -1.0 };
                            (x, sgn * y)
                        }
                    }
                };
                let p = sample_pt(&mut rng);
                let q = sample_pt(&mut rng);
                if let Some(r) = c.add_real(Some(p), Some(q)) {
                    let up = c.torus_u(p.0, p.1 >= 0.0);
                    let uq = c.torus_u(q.0, q.1 >= 0.0);
                    let ur = c.torus_u(r.0, r.1 >= 0.0);
                    let err = circle_dist(ur, (up + uq).rem_euclid(1.0));
                    assert!(err < 1e-11, "Homomorphism error {err} on ({a},{b})");
                }
            }
        }
    }

    #[test]
    fn test_eq_exact_multiples_37a1_43a1_53a1() {
        let specs: [(&str, i64, i64, i64, i64); 3] = [
            ("37a1", -16, 16, 0, 4),
            ("43a1", -432, 15120, 12, 108),
            ("53a1", 5, 22, -1, 4),
        ];
        for (name, a, b, x0, y0) in specs {
            let rc = RealCurve::new(a as f64, b as f64);
            let a_rat = BigRat::from_i64(a);
            let p0 = (BigRat::from_i64(x0), BigRat::from_i64(y0));
            let theta1 = rc.torus_u(x0 as f64, y0 >= 0);
            let mut cur = p0.clone();
            for m in 1..=20u64 {
                if m > 1 {
                    cur = eq_add_rat(&a_rat, Some(&cur), Some(&p0)).unwrap();
                }
                let xf = cur.0.to_f64();
                let yf = cur.1.to_f64();
                let theta_m = rc.torus_u(xf, yf >= 0.0);
                let expected = ((m as f64) * theta1).rem_euclid(1.0);
                let err = circle_dist(theta_m, expected);
                assert!(err < 1e-11, "{name} m={m} err={err}");
                // Check denominator of x is a perfect square d^2
                let d = cur.0.den.isqrt();
                assert_eq!(d.mul(&d), cur.0.den, "{name} m={m} x-denom not square");
            }
        }
    }

    #[test]
    fn test_fp_curve_gen_and_solvers() {
        let mut rng = SplitMix64::new(123456);
        let curve = generate_prime_order_curve(13, &mut rng);
        assert!(is_prime_u64(curve.order));
        assert_eq!(curve.scalar_mul(curve.order, curve.gen), FpPoint::Inf);
        let k_secret = 1 + rng.gen_range(curve.order - 2);
        let q = curve.scalar_mul(k_secret, curve.gen);
        let r_rho = pollard_rho_w16(&curve, q, 777);
        assert!(r_rho.verified && r_rho.k_rec == k_secret);
        let r_ic = agm_arc_m2_ic(&curve, q, 4, 888);
        assert!(r_ic.verified && r_ic.k_rec == k_secret);
    }
}
