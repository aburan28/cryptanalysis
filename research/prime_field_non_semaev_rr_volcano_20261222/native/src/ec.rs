//! Counted prime-field (`F_p`) and scalar-field (`F_r`) arithmetic, Montgomery batch
//! inversion, SplitMix64 PRNG, ordinary short-Weierstrass elliptic curves, explicit
//! Vélu + volcano crater rational CM endomorphisms (`|D| in {7, 8, 11, 19}`), and
//! Gauss-Lagrange 2D `Z[lambda]` lattice scalar decomposition.

use std::fs;

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        self.next_u64() % bound
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounters {
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
    pub fr_mul: u64,
    pub fr_inv: u64,
    pub table_ops: u64,
}

impl OpCounters {
    #[inline]
    pub const fn fp_ops(&self, inv_w: u64) -> u64 {
        self.fp_mul + self.fp_sqr + inv_w * self.fp_inv
    }

    #[inline]
    pub const fn fr_ops(&self, inv_w: u64) -> u64 {
        self.fr_mul + inv_w * self.fr_inv
    }

    #[inline]
    pub const fn total_ops(&self, inv_w: u64) -> u64 {
        self.fp_ops(inv_w) + self.fr_ops(inv_w) + self.table_ops
    }

    pub fn add_assign(&mut self, rhs: OpCounters) {
        self.fp_mul += rhs.fp_mul;
        self.fp_sqr += rhs.fp_sqr;
        self.fp_inv += rhs.fp_inv;
        self.fr_mul += rhs.fr_mul;
        self.fr_inv += rhs.fr_inv;
        self.table_ops += rhs.table_ops;
    }
}

#[inline]
pub const fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    let m128 = m as u128;
    if s >= m128 {
        (s - m128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub const fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline]
pub const fn mod_neg(a: u64, m: u64) -> u64 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Barrett64 {
    pub p: u64,
    pub mu: u64,
}

impl Barrett64 {
    #[inline]
    pub const fn new(p: u64) -> Self {
        let mu = if p <= 0xFFFF_FFFF {
            ((1u128 << 64) / (p as u128)) as u64
        } else {
            0
        };
        Self { p, mu }
    }

    #[inline(always)]
    pub const fn mul(&self, a: u64, b: u64) -> u64 {
        if self.mu != 0 {
            let prod = a * b;
            let q = (((prod as u128) * (self.mu as u128)) >> 64) as u64;
            let r = prod - q * self.p;
            if r >= self.p {
                r - self.p
            } else {
                r
            }
        } else {
            (((a as u128) * (b as u128)) % (self.p as u128)) as u64
        }
    }
}

#[inline(always)]
pub const fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    if m <= 0xFFFF_FFFF {
        (a * b) % m
    } else {
        (((a as u128) * (b as u128)) % (m as u128)) as u64
    }
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> u64 {
    assert!(!a.is_multiple_of(m), "modular inverse of zero mod {m}");
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert!(r == 1, "non-invertible element {a} mod {m}");
    if t < 0 {
        (t + m as i128) as u64
    } else {
        t as u64
    }
}

#[inline]
pub fn fp_mul_c(a: u64, b: u64, p: u64, c: &mut OpCounters) -> u64 {
    c.fp_mul += 1;
    mod_mul(a, b, p)
}

#[inline]
pub fn fp_sqr_c(a: u64, p: u64, c: &mut OpCounters) -> u64 {
    c.fp_sqr += 1;
    mod_mul(a, a, p)
}

#[inline]
pub fn fp_inv_c(a: u64, p: u64, c: &mut OpCounters) -> u64 {
    c.fp_inv += 1;
    mod_inv(a, p)
}

/// Montgomery batch inversion over `F_p`. Zero entries map to `0`.
pub fn batch_inv_fp(
    inputs: &[u64],
    prefix: &mut [u64],
    outputs: &mut [u64],
    p: u64,
    c: &mut OpCounters,
) {
    let n = inputs.len();
    debug_assert_eq!(prefix.len(), n);
    debug_assert_eq!(outputs.len(), n);

    let mut acc = 1u64;
    let mut nonzero = 0usize;
    for i in 0..n {
        let v = inputs[i];
        if v == 0 {
            prefix[i] = 0;
        } else {
            prefix[i] = acc;
            acc = if nonzero == 0 {
                v
            } else {
                fp_mul_c(acc, v, p, c)
            };
            nonzero += 1;
        }
    }
    if nonzero == 0 {
        outputs.fill(0);
        return;
    }
    let mut inv_acc = fp_inv_c(acc, p, c);
    let mut remaining = nonzero;
    for i in (0..n).rev() {
        let v = inputs[i];
        if v == 0 {
            outputs[i] = 0;
        } else if remaining == 1 {
            outputs[i] = inv_acc;
            remaining = 0;
        } else {
            outputs[i] = fp_mul_c(inv_acc, prefix[i], p, c);
            inv_acc = fp_mul_c(inv_acc, v, p, c);
            remaining -= 1;
        }
    }
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if (n & 1) == 0 || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d.saturating_mul(d) <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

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
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    loop {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
}

pub fn peak_rss_kb() -> u64 {
    if let Ok(status) = fs::read_to_string("/proc/self/status") {
        for line in status.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                if let Some(num) = rest.split_whitespace().next() {
                    if let Ok(v) = num.parse::<u64>() {
                        return v;
                    }
                }
            }
        }
    }
    0
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub id: &'static str,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub cofactor: u64,
    pub r: u64,
    pub g: Point,
    pub dp_bits: u32,
}

impl Curve {
    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = mod_mul(mod_mul(self.a, self.a, p), self.a, p);
        let b2 = mod_mul(self.b, self.b, p);
        let num = mod_mul(1728 % p, mod_mul(4 % p, a3, p), p);
        let den = mod_add(mod_mul(4 % p, a3, p), mod_mul(27 % p, b2, p), p);
        mod_mul(num, mod_inv(den, p), p)
    }

    pub fn validate(&self) {
        assert!(is_prime(self.p), "{}: p is not prime", self.id);
        assert!(is_prime(self.r), "{}: r is not prime", self.id);
        assert_ne!(self.p, self.r, "{}: curve is anomalous", self.id);
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        assert_ne!(disc, 0, "{}: singular curve", self.id);
        assert_ne!(self.a % self.p, 0, "{}: j == 0", self.id);
        assert_ne!(self.b % self.p, 0, "{}: j == 1728", self.id);
        let j = self.j_invariant();
        assert_ne!(j, 0, "{}: j_inv == 0", self.id);
        assert_ne!(j, 1728 % self.p, "{}: j_inv == 1728", self.id);
        assert!(self.is_on_curve(self.g), "{}: G not on curve", self.id);
        assert_ne!(self.g, Point::Infinity, "{}: G is infinity", self.id);
        assert_eq!(
            self.scalar_mul_raw(self.r, self.g),
            Point::Infinity,
            "{}: [r]G != O",
            self.id
        );
    }

    #[inline]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine { x, y } => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => Point::Affine {
                x,
                y: mod_neg(y, self.p),
            },
        }
    }

    pub fn add_raw(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_inv(mod_add(y1, y1, p), p);
                    let lam = mod_mul(num, den, p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine { x: x3, y: y3 }
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_inv(mod_sub(x2, x1, p), p);
                    let lam = mod_mul(num, den, p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn scalar_mul_raw(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_raw(acc, base);
            }
            base = self.add_raw(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn add_counted(&self, p1: Point, p2: Point, c: &mut OpCounters) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    let x1_sq = fp_sqr_c(x1, p, c);
                    let three_x1_sq = mod_add(mod_add(x1_sq, x1_sq, p), x1_sq, p);
                    let num = mod_add(three_x1_sq, self.a, p);
                    let den = fp_inv_c(mod_add(y1, y1, p), p, c);
                    let lam = fp_mul_c(num, den, p, c);
                    let x3 = mod_sub(mod_sub(fp_sqr_c(lam, p, c), x1, p), x2, p);
                    let y3 = mod_sub(fp_mul_c(lam, mod_sub(x1, x3, p), p, c), y1, p);
                    Point::Affine { x: x3, y: y3 }
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = fp_inv_c(mod_sub(x2, x1, p), p, c);
                    let lam = fp_mul_c(num, den, p, c);
                    let x3 = mod_sub(mod_sub(fp_sqr_c(lam, p, c), x1, p), x2, p);
                    let y3 = mod_sub(fp_mul_c(lam, mod_sub(x1, x3, p), p, c), y1, p);
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn scalar_mul_counted(&self, mut k: u64, mut base: Point, c: &mut OpCounters) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, c);
            }
            base = self.add_counted(base, base, c);
            k >>= 1;
        }
        acc
    }

    /// Deterministic coordinate-only factor base of size `target_b` in `<G>` (smallest `x >= 1`).
    pub fn coordinate_factor_base(&self, target_b: usize, c: &mut OpCounters) -> Vec<(u64, u64)> {
        let mut fb: Vec<(u64, u64)> = Vec::with_capacity(target_b);
        let p = self.p;
        for x in 1..p {
            if fb.len() >= target_b {
                break;
            }
            let x2 = fp_sqr_c(x, p, c);
            let x3 = fp_mul_c(x2, x, p, c);
            let ax = fp_mul_c(self.a, x, p, c);
            let rhs = mod_add(mod_add(x3, ax, p), self.b, p);
            if let Some(y) = mod_sqrt(rhs, p) {
                if y == 0 {
                    continue;
                }
                let pt = if self.cofactor == 1 {
                    Point::Affine { x, y }
                } else {
                    self.scalar_mul_counted(self.cofactor, Point::Affine { x, y }, c)
                };
                if let Point::Affine { x: px, y: py } = pt {
                    if py != 0 && !fb.iter().any(|&(bx, _)| bx == px) {
                        fb.push((px, py));
                    }
                }
            }
        }
        assert_eq!(fb.len(), target_b, "{}: insufficient factor base points", self.id);
        fb
    }
}

#[derive(Clone, Copy, Debug)]
pub enum VolcanoMap {
    Deg2 {
        x0: u64,
        v: u64,
        inv_u2: u64,
        inv_u3: u64,
    },
    Deg3 {
        x0: u64,
        v_t: u64,
        u_t: u64,
        inv_u2: u64,
        inv_u3: u64,
    },
    Deg5 {
        c1: u64,
        c0: u64,
        v1: u64,
        v0: u64,
        a2: u64,
        two_a1: u64,
        a0: u64,
        two_a2: u64,
        inv_u2: u64,
        inv_u3: u64,
    },
}

#[derive(Clone, Copy, Debug)]
pub struct VolcanoCurve {
    pub curve: Curve,
    pub cm_d: u32,
    pub deg_phi: u32,
    pub gamma: u64,
    pub lambda: u64,
    pub trace_phi: i64,
    pub crater_u: u64,
    pub map: VolcanoMap,
}

impl VolcanoCurve {
    #[allow(clippy::too_many_arguments)]
    pub fn build(
        id: &'static str,
        cm_d: u32,
        deg_phi: u32,
        bits: u32,
        p: u64,
        a: u64,
        b: u64,
        gamma: u64,
        cofactor: u64,
        r: u64,
        gx: u64,
        gy: u64,
        lambda: u64,
        trace_phi: i64,
        crater_u: u64,
        dp_bits: u32,
    ) -> Self {
        let curve = Curve {
            id,
            bits,
            p,
            a,
            b,
            cofactor,
            r,
            g: Point::Affine { x: gx, y: gy },
            dp_bits,
        };
        let u2 = mod_mul(crater_u, crater_u, p);
        let u3 = mod_mul(u2, crater_u, p);
        let inv_u2 = mod_inv(u2, p);
        let inv_u3 = mod_inv(u3, p);

        let map = match cm_d {
            7 => {
                let s = mod_sqrt(mod_neg(7 % p, p), p).expect("sqrt(-7)");
                let x0_a = mod_mul(
                    mod_mul(gamma, mod_sub(s, 7 % p, p), p),
                    mod_inv(2, p),
                    p,
                );
                let x0_b = mod_mul(
                    mod_mul(gamma, mod_sub(mod_neg(s, p), 7 % p, p), p),
                    mod_inv(2, p),
                    p,
                );
                let cand_a = Self::try_deg2(p, a, b, u2, u3, inv_u2, inv_u3, x0_a, &curve, lambda);
                cand_a.unwrap_or_else(|| {
                    Self::try_deg2(p, a, b, u2, u3, inv_u2, inv_u3, x0_b, &curve, lambda)
                        .expect("valid D=7 crater root")
                })
            }
            8 => {
                let x0 = mod_mul(4 % p, gamma, p);
                Self::try_deg2(p, a, b, u2, u3, inv_u2, inv_u3, x0, &curve, lambda)
                    .expect("valid D=8 crater root")
            }
            11 => {
                let s = mod_sqrt(mod_neg(11 % p, p), p).expect("sqrt(-11)");
                let x0_a = mod_mul(gamma, mod_sub(s, 11 % p, p), p);
                let x0_b = mod_mul(gamma, mod_sub(mod_neg(s, p), 11 % p, p), p);
                Self::try_deg3(p, a, b, u2, u3, inv_u2, inv_u3, x0_a, &curve, lambda)
                    .unwrap_or_else(|| {
                        Self::try_deg3(p, a, b, u2, u3, inv_u2, inv_u3, x0_b, &curve, lambda)
                            .expect("valid D=11 crater root")
                    })
            }
            19 => {
                let s = mod_sqrt(mod_neg(19 % p, p), p).expect("sqrt(-19)");
                Self::try_deg5(p, a, b, gamma, s, u2, u3, inv_u2, inv_u3, &curve, lambda)
                    .unwrap_or_else(|| {
                        Self::try_deg5(
                            p,
                            a,
                            b,
                            gamma,
                            mod_neg(s, p),
                            u2,
                            u3,
                            inv_u2,
                            inv_u3,
                            &curve,
                            lambda,
                        )
                        .expect("valid D=19 crater poly")
                    })
            }
            _ => panic!("unsupported CM discriminant {cm_d}"),
        };

        Self {
            curve,
            cm_d,
            deg_phi,
            gamma,
            lambda,
            trace_phi,
            crater_u,
            map,
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn try_deg2(
        p: u64,
        a: u64,
        b: u64,
        u2: u64,
        u3: u64,
        inv_u2: u64,
        inv_u3: u64,
        x0: u64,
        curve: &Curve,
        lambda: u64,
    ) -> Option<VolcanoMap> {
        let v = mod_add(mod_mul(3, mod_mul(x0, x0, p), p), a, p);
        let a_hat = mod_sub(a, mod_mul(5, v, p), p);
        let b_hat = mod_sub(b, mod_mul(7, mod_mul(x0, v, p), p), p);
        let u4 = mod_mul(u2, u2, p);
        let u6 = mod_mul(u3, u3, p);
        if mod_mul(u4, a, p) != a_hat || mod_mul(u6, b, p) != b_hat {
            return None;
        }
        let m = VolcanoMap::Deg2 {
            x0,
            v,
            inv_u2,
            inv_u3,
        };
        let mut dummy = OpCounters::default();
        if Self::eval_map(m, p, curve.g, &mut dummy) == curve.scalar_mul_raw(lambda, curve.g) {
            Some(m)
        } else {
            None
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn try_deg3(
        p: u64,
        a: u64,
        b: u64,
        u2: u64,
        u3: u64,
        inv_u2: u64,
        inv_u3: u64,
        x0: u64,
        curve: &Curve,
        lambda: u64,
    ) -> Option<VolcanoMap> {
        let x0_2 = mod_mul(x0, x0, p);
        let gx = mod_add(mod_mul(3, x0_2, p), a, p);
        let gy2 = mod_add(mod_add(mod_mul(x0_2, x0, p), mod_mul(a, x0, p), p), b, p);
        let v_t = mod_add(gx, gx, p);
        let u_t = mod_mul(4, gy2, p);
        let a_hat = mod_sub(a, mod_mul(5, v_t, p), p);
        let b_hat = mod_sub(b, mod_mul(7, mod_add(u_t, mod_mul(x0, v_t, p), p), p), p);
        let u4 = mod_mul(u2, u2, p);
        let u6 = mod_mul(u3, u3, p);
        if mod_mul(u4, a, p) != a_hat || mod_mul(u6, b, p) != b_hat {
            return None;
        }
        let m = VolcanoMap::Deg3 {
            x0,
            v_t,
            u_t,
            inv_u2,
            inv_u3,
        };
        let mut dummy = OpCounters::default();
        if Self::eval_map(m, p, curve.g, &mut dummy) == curve.scalar_mul_raw(lambda, curve.g) {
            Some(m)
        } else {
            None
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn try_deg5(
        p: u64,
        a: u64,
        b: u64,
        gamma: u64,
        s: u64,
        u2: u64,
        u3: u64,
        inv_u2: u64,
        inv_u3: u64,
        curve: &Curve,
        lambda: u64,
    ) -> Option<VolcanoMap> {
        let c1 = mod_mul(gamma, mod_add(19 % p, s, p), p);
        let g2 = mod_mul(gamma, gamma, p);
        let num_c0 = mod_add(418 % p, mod_mul(38 % p, s, p), p);
        let c0 = mod_mul(mod_mul(g2, num_c0, p), mod_inv(5, p), p);
        let s1 = mod_neg(c1, p);
        let s2 = c0;
        let s1_2 = mod_mul(s1, s1, p);
        let sum_x2 = mod_sub(s1_2, mod_add(s2, s2, p), p);
        let sum_x3 = mod_sub(mod_mul(s1_2, s1, p), mod_mul(3, mod_mul(s1, s2, p), p), p);
        let v_sum = mod_mul(2, mod_add(mod_mul(3, sum_x2, p), mod_add(a, a, p), p), p);
        let w_sum = mod_add(
            mod_add(mod_mul(10 % p, sum_x3, p), mod_mul(6 % p, mod_mul(a, s1, p), p), p),
            mod_mul(8 % p, b, p),
            p,
        );
        let a_hat = mod_sub(a, mod_mul(5, v_sum, p), p);
        let b_hat = mod_sub(b, mod_mul(7, w_sum, p), p);
        let u4 = mod_mul(u2, u2, p);
        let u6 = mod_mul(u3, u3, p);
        if mod_mul(u4, a, p) != a_hat || mod_mul(u6, b, p) != b_hat {
            return None;
        }
        let v1 = v_sum;
        let v0 = mod_mul(
            mod_add(s1, s1, p),
            mod_add(mod_mul(3, s2, p), a, p),
            p,
        );
        let a2 = mod_mul(
            4,
            mod_add(mod_add(sum_x3, mod_mul(a, s1, p), p), mod_add(b, b, p), p),
            p,
        );
        let a1 = mod_mul(
            4,
            mod_add(
                mod_add(mod_mul(s2, sum_x2, p), mod_mul(mod_add(a, a, p), s2, p), p),
                mod_mul(b, s1, p),
                p,
            ),
            p,
        );
        let a0 = mod_mul(
            4,
            mod_add(
                mod_add(
                    mod_mul(mod_mul(s2, s2, p), s1, p),
                    mod_mul(a, mod_mul(s2, s1, p), p),
                    p,
                ),
                mod_mul(b, sum_x2, p),
                p,
            ),
            p,
        );
        let m = VolcanoMap::Deg5 {
            c1,
            c0,
            v1,
            v0,
            a2,
            two_a1: mod_add(a1, a1, p),
            a0,
            two_a2: mod_add(a2, a2, p),
            inv_u2,
            inv_u3,
        };
        let mut dummy = OpCounters::default();
        if Self::eval_map(m, p, curve.g, &mut dummy) == curve.scalar_mul_raw(lambda, curve.g) {
            Some(m)
        } else {
            None
        }
    }

    pub fn eval_map(map: VolcanoMap, p: u64, pt: Point, c: &mut OpCounters) -> Point {
        let Point::Affine { x, y } = pt else {
            return Point::Infinity;
        };
        match map {
            VolcanoMap::Deg2 {
                x0,
                v,
                inv_u2,
                inv_u3,
            } => {
                let dx = mod_sub(x, x0, p);
                if dx == 0 {
                    return Point::Infinity;
                }
                let inv_dx = fp_inv_c(dx, p, c);
                Self::finish_deg2(p, x, y, v, inv_u2, inv_u3, inv_dx, c)
            }
            VolcanoMap::Deg3 {
                x0,
                v_t,
                u_t,
                inv_u2,
                inv_u3,
            } => {
                let dx = mod_sub(x, x0, p);
                if dx == 0 {
                    return Point::Infinity;
                }
                let inv_dx = fp_inv_c(dx, p, c);
                Self::finish_deg3(p, x, y, v_t, u_t, inv_u2, inv_u3, inv_dx, c)
            }
            VolcanoMap::Deg5 {
                c1,
                c0,
                v1,
                v0,
                a2,
                two_a1,
                a0,
                two_a2,
                inv_u2,
                inv_u3,
            } => {
                let x2 = fp_sqr_c(x, p, c);
                let kx = mod_add(mod_add(x2, fp_mul_c(c1, x, p, c), p), c0, p);
                if kx == 0 {
                    return Point::Infinity;
                }
                let inv_k = fp_inv_c(kx, p, c);
                Self::finish_deg5(
                    p, x, y, x2, kx, c1, v1, v0, a2, two_a1, a0, two_a2, inv_u2, inv_u3, inv_k, c,
                )
            }
        }
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn finish_deg2(
        p: u64,
        x: u64,
        y: u64,
        v: u64,
        inv_u2: u64,
        inv_u3: u64,
        inv_dx: u64,
        c: &mut OpCounters,
    ) -> Point {
        let inv_dx2 = fp_sqr_c(inv_dx, p, c);
        let v_inv = fp_mul_c(v, inv_dx, p, c);
        let v_inv2 = fp_mul_c(v, inv_dx2, p, c);
        let xh = mod_add(x, v_inv, p);
        let yh = fp_mul_c(y, mod_sub(1, v_inv2, p), p, c);
        Point::Affine {
            x: fp_mul_c(xh, inv_u2, p, c),
            y: fp_mul_c(yh, inv_u3, p, c),
        }
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn finish_deg3(
        p: u64,
        x: u64,
        y: u64,
        v_t: u64,
        u_t: u64,
        inv_u2: u64,
        inv_u3: u64,
        inv_dx: u64,
        c: &mut OpCounters,
    ) -> Point {
        let inv_dx2 = fp_sqr_c(inv_dx, p, c);
        let inv_dx3 = fp_mul_c(inv_dx2, inv_dx, p, c);
        let vt_d1 = fp_mul_c(v_t, inv_dx, p, c);
        let ut_d2 = fp_mul_c(u_t, inv_dx2, p, c);
        let vt_d2 = fp_mul_c(v_t, inv_dx2, p, c);
        let two_ut_d3 = mod_add(
            fp_mul_c(u_t, inv_dx3, p, c),
            mod_mul(u_t, inv_dx3, p),
            p,
        );
        let xh = mod_add(mod_add(x, vt_d1, p), ut_d2, p);
        let y_fac = mod_sub(mod_sub(1, vt_d2, p), two_ut_d3, p);
        let yh = fp_mul_c(y, y_fac, p, c);
        Point::Affine {
            x: fp_mul_c(xh, inv_u2, p, c),
            y: fp_mul_c(yh, inv_u3, p, c),
        }
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn finish_deg5(
        p: u64,
        x: u64,
        y: u64,
        x2: u64,
        kx: u64,
        c1: u64,
        v1: u64,
        v0: u64,
        a2: u64,
        two_a1: u64,
        a0: u64,
        two_a2: u64,
        inv_u2: u64,
        inv_u3: u64,
        inv_k: u64,
        c: &mut OpCounters,
    ) -> Point {
        let kpx = mod_add(mod_add(x, x, p), c1, p);
        let inv_k2 = fp_sqr_c(inv_k, p, c);
        let inv_k3 = fp_mul_c(inv_k2, inv_k, p, c);
        let nv = mod_sub(fp_mul_c(v1, x, p, c), v0, p);
        let nu = mod_add(
            mod_sub(fp_mul_c(a2, x2, p, c), fp_mul_c(two_a1, x, p, c), p),
            a0,
            p,
        );
        let nup = mod_sub(fp_mul_c(two_a2, x, p, c), two_a1, p);
        let xh = mod_add(
            mod_add(x, fp_mul_c(nv, inv_k, p, c), p),
            fp_mul_c(nu, inv_k2, p, c),
            p,
        );
        let dv_num = mod_sub(fp_mul_c(v1, kx, p, c), fp_mul_c(nv, kpx, p, c), p);
        let du_num = mod_sub(
            fp_mul_c(nup, kx, p, c),
            fp_mul_c(mod_add(nu, nu, p), kpx, p, c),
            p,
        );
        let dv = fp_mul_c(dv_num, inv_k2, p, c);
        let du = fp_mul_c(du_num, inv_k3, p, c);
        let yh = fp_mul_c(y, mod_add(1, mod_add(dv, du, p), p), p, c);
        Point::Affine {
            x: fp_mul_c(xh, inv_u2, p, c),
            y: fp_mul_c(yh, inv_u3, p, c),
        }
    }

    pub fn eval_phi(&self, pt: Point, c: &mut OpCounters) -> Point {
        Self::eval_map(self.map, self.curve.p, pt, c)
    }

    /// Evaluate `phi_D` on `w` affine points in lockstep using one `batch_inv_fp`.
    #[allow(clippy::too_many_arguments)]
    pub fn eval_phi_batch(
        &self,
        xs: &[u64],
        ys: &[u64],
        out: &mut [Point],
        dens: &mut [u64],
        prefix: &mut [u64],
        invs: &mut [u64],
        x2_buf: &mut [u64],
        c: &mut OpCounters,
    ) {
        let w = xs.len();
        let p = self.curve.p;
        match self.map {
            VolcanoMap::Deg2 { x0, .. } | VolcanoMap::Deg3 { x0, .. } => {
                for j in 0..w {
                    dens[j] = mod_sub(xs[j], x0, p);
                }
            }
            VolcanoMap::Deg5 { c1, c0, .. } => {
                for j in 0..w {
                    let x2 = fp_sqr_c(xs[j], p, c);
                    x2_buf[j] = x2;
                    dens[j] = mod_add(mod_add(x2, fp_mul_c(c1, xs[j], p, c), p), c0, p);
                }
            }
        }
        batch_inv_fp(dens, prefix, invs, p, c);
        for j in 0..w {
            if dens[j] == 0 {
                out[j] = Point::Infinity;
                continue;
            }
            out[j] = match self.map {
                VolcanoMap::Deg2 {
                    v, inv_u2, inv_u3, ..
                } => Self::finish_deg2(p, xs[j], ys[j], v, inv_u2, inv_u3, invs[j], c),
                VolcanoMap::Deg3 {
                    v_t,
                    u_t,
                    inv_u2,
                    inv_u3,
                    ..
                } => Self::finish_deg3(p, xs[j], ys[j], v_t, u_t, inv_u2, inv_u3, invs[j], c),
                VolcanoMap::Deg5 {
                    c1,
                    v1,
                    v0,
                    a2,
                    two_a1,
                    a0,
                    two_a2,
                    inv_u2,
                    inv_u3,
                    ..
                } => Self::finish_deg5(
                    p, xs[j], ys[j], x2_buf[j], dens[j], c1, v1, v0, a2, two_a1, a0, two_a2,
                    inv_u2, inv_u3, invs[j], c,
                ),
            };
        }
    }

    pub fn validate(&self) {
        self.curve.validate();
        let expected_j = match self.cm_d {
            7 => mod_neg(3375 % self.curve.p, self.curve.p),
            8 => 8000 % self.curve.p,
            11 => mod_neg(32768 % self.curve.p, self.curve.p),
            19 => mod_neg(884736 % self.curve.p, self.curve.p),
            _ => panic!("unknown D"),
        };
        assert_eq!(
            self.curve.j_invariant(),
            expected_j,
            "{}: j-invariant mismatch",
            self.curve.id
        );
        // Verify characteristic polynomial lambda^2 - trace_phi * lambda + deg_phi == 0 mod r.
        let r = self.curve.r;
        let lam2 = mod_mul(self.lambda, self.lambda, r);
        let t_mod = if self.trace_phi >= 0 {
            (self.trace_phi as u64) % r
        } else {
            mod_neg(((-self.trace_phi) as u64) % r, r)
        };
        let t_lam = mod_mul(t_mod, self.lambda, r);
        let lhs = mod_add(mod_sub(lam2, t_lam, r), (self.deg_phi as u64) % r, r);
        assert_eq!(lhs, 0, "{}: charpoly != 0 mod r", self.curve.id);

        // Verify [lambda]P == phi_D(P) on G and [7]G.
        let mut dummy = OpCounters::default();
        for mult in [1u64, 2, 7, 19] {
            let pt = self.curve.scalar_mul_raw(mult, self.curve.g);
            let phi_pt = self.eval_phi(pt, &mut dummy);
            let lam_pt = self.curve.scalar_mul_raw(self.lambda, pt);
            assert_eq!(
                phi_pt, lam_pt,
                "{}: [lambda]P != phi_D(P) at mult={mult}",
                self.curve.id
            );
        }
    }

    /// Build a `phi_D`-invariant factor base `{P_0, phi_D(P_0), ..., P_{m-1}, phi_D(P_{m-1})}`
    /// of total size `2 * half_b` using coordinate-only base points `P_i in <G>`.
    pub fn folded_factor_base(
        &self,
        half_b: usize,
        c: &mut OpCounters,
    ) -> Vec<(u64, u64)> {
        let mut fb: Vec<(u64, u64)> = Vec::with_capacity(2 * half_b);
        let p = self.curve.p;
        for x in 1..p {
            if fb.len() >= 2 * half_b {
                break;
            }
            let x2 = fp_sqr_c(x, p, c);
            let x3 = fp_mul_c(x2, x, p, c);
            let ax = fp_mul_c(self.curve.a, x, p, c);
            let rhs = mod_add(mod_add(x3, ax, p), self.curve.b, p);
            let Some(y) = mod_sqrt(rhs, p) else {
                continue;
            };
            if y == 0 {
                continue;
            }
            let pt = if self.curve.cofactor == 1 {
                Point::Affine { x, y }
            } else {
                self.curve
                    .scalar_mul_counted(self.curve.cofactor, Point::Affine { x, y }, c)
            };
            let Point::Affine { x: px, y: py } = pt else {
                continue;
            };
            if py == 0 || fb.iter().any(|&(bx, _)| bx == px) {
                continue;
            }
            let img = self.eval_phi(pt, c);
            let Point::Affine { x: qx, y: qy } = img else {
                continue;
            };
            if qy == 0 || qx == px || fb.iter().any(|&(bx, _)| bx == qx) {
                continue;
            }
            fb.push((px, py));
            fb.push((qx, qy));
        }
        assert_eq!(
            fb.len(),
            2 * half_b,
            "{}: could not build folded factor base",
            self.curve.id
        );
        fb
    }
}

/// Gauss-Lagrange 2D reduced basis of `L_lambda = {(a, b) in Z^2 : a + b*lambda == 0 mod r}`.
#[derive(Clone, Copy, Debug)]
pub struct Glv2dBasis {
    pub r: u64,
    pub lambda: u64,
    pub v1: (i64, i64),
    pub v2: (i64, i64),
    pub det: i128,
    pub bound_u0: i64,
    pub bound_u1: i64,
}

impl Glv2dBasis {
    pub fn new(r: u64, lambda: u64) -> Self {
        let mut a = (r as i128, 0i128);
        let mut b = (-(lambda as i128), 1i128);
        loop {
            let na = a.0 * a.0 + a.1 * a.1;
            let nb = b.0 * b.0 + b.1 * b.1;
            if nb < na {
                std::mem::swap(&mut a, &mut b);
                continue;
            }
            let dot = a.0 * b.0 + a.1 * b.1;
            let na_curr = a.0 * a.0 + a.1 * a.1;
            let q = Self::div_round(dot, na_curr);
            if q == 0 {
                break;
            }
            b = (b.0 - q * a.0, b.1 - q * a.1);
        }
        let v1 = (a.0 as i64, a.1 as i64);
        let v2 = (b.0 as i64, b.1 as i64);
        let det = (v1.0 as i128) * (v2.1 as i128) - (v1.1 as i128) * (v2.0 as i128);
        assert_eq!(det.unsigned_abs() as u64, r, "GLV basis determinant != +-r");
        let bound_u0 = (v1.0.abs() + v2.0.abs()) / 2 + 1;
        let bound_u1 = (v1.1.abs() + v2.1.abs()) / 2 + 1;
        Self {
            r,
            lambda,
            v1,
            v2,
            det,
            bound_u0,
            bound_u1,
        }
    }

    #[inline]
    fn div_round(num: i128, den: i128) -> i128 {
        if den < 0 {
            return Self::div_round(-num, -den);
        }
        if num >= 0 {
            (num + den / 2) / den
        } else {
            (num - den / 2) / den
        }
    }

    /// Decompose `k in [0, r)` as `(u0, u1)` with `u0 + u1*lambda == k mod r` and
    /// `|u0| <= bound_u0`, `|u1| <= bound_u1`.
    pub fn decompose(&self, k: u64) -> (i64, i64) {
        let k128 = (k % self.r) as i128;
        let n1 = Self::div_round(k128 * (self.v2.1 as i128), self.det);
        let n2 = Self::div_round(-k128 * (self.v1.1 as i128), self.det);
        let u0 = k128 - n1 * (self.v1.0 as i128) - n2 * (self.v2.0 as i128);
        let u1 = -n1 * (self.v1.1 as i128) - n2 * (self.v2.1 as i128);
        (u0 as i64, u1 as i64)
    }

    #[inline]
    pub fn recompose_mod_r(&self, u0: i64, u1: i64) -> u64 {
        let r = self.r;
        let s0 = if u0 >= 0 {
            (u0 as u64) % r
        } else {
            mod_neg(((-u0) as u64) % r, r)
        };
        let s1 = if u1 >= 0 {
            (u1 as u64) % r
        } else {
            mod_neg(((-u1) as u64) % r, r)
        };
        mod_add(s0, mod_mul(s1, self.lambda, r), r)
    }
}

pub fn frozen_generic_curves() -> Vec<Curve> {
    vec![
        Curve {
            id: "gen_b16",
            bits: 16,
            p: 32_771,
            a: 1,
            b: 26,
            cofactor: 1,
            r: 32_831,
            g: Point::Affine { x: 2, y: 32_765 },
            dp_bits: 4,
        },
        Curve {
            id: "gen_b18",
            bits: 18,
            p: 131_101,
            a: 1,
            b: 27,
            cofactor: 1,
            r: 131_113,
            g: Point::Affine { x: 2, y: 18_908 },
            dp_bits: 5,
        },
        Curve {
            id: "gen_b20",
            bits: 20,
            p: 524_309,
            a: 1,
            b: 73,
            cofactor: 1,
            r: 524_053,
            g: Point::Affine { x: 2, y: 335_714 },
            dp_bits: 6,
        },
        Curve {
            id: "gen_b22",
            bits: 22,
            p: 2_097_169,
            a: 1,
            b: 1,
            cofactor: 1,
            r: 2_098_321,
            g: Point::Affine { x: 1, y: 1_275_790 },
            dp_bits: 7,
        },
    ]
}

pub fn frozen_volcano_curves() -> Vec<VolcanoCurve> {
    vec![
        VolcanoCurve::build("cmD7_b16", 7, 2, 16, 32_957, 32_817, 32_173, 2, 4, 8_191, 24_381, 9_256, 7_767, 1, 852, 4),
        VolcanoCurve::build("cmD7_b18", 7, 2, 18, 131_293, 131_153, 130_509, 2, 4, 32_999, 81_052, 114_019, 2_907, 1, 125_496, 5),
        VolcanoCurve::build("cmD7_b20", 7, 2, 20, 524_521, 524_486, 524_423, 1, 4, 130_769, 232_491, 346_058, 8_151, 1, 180_282, 6),
        VolcanoCurve::build("cmD7_b22", 7, 2, 22, 2_097_593, 2_097_278, 2_094_947, 3, 4, 524_189, 61_925, 905_206, 435_157, 1, 1_038_789, 7),
        VolcanoCurve::build("cmD8_b16", 8, 2, 16, 33_211, 33_181, 56, 1, 2, 16_787, 8_319, 12_392, 15_680, 0, 31_009, 4),
        VolcanoCurve::build("cmD8_b18", 8, 2, 18, 131_203, 131_083, 448, 2, 2, 65_963, 65_611, 52_265, 40_817, 0, 99_947, 5),
        VolcanoCurve::build("cmD8_b20", 8, 2, 20, 524_683, 524_563, 448, 2, 2, 261_641, 59_414, 285_500, 247_438, 0, 215_562, 6),
        VolcanoCurve::build("cmD8_b22", 8, 2, 22, 2_097_259, 2_097_139, 448, 2, 2, 1_047_833, 1_048_639, 1_112_426, 71_082, 0, 1_120_992, 7),
        VolcanoCurve::build("cmD11_b16", 11, 3, 16, 32_803, 32_539, 31_109, 1, 1, 32_443, 2, 4_920, 7_230, 1, 25_534, 4),
        VolcanoCurve::build("cmD11_b18", 11, 3, 18, 131_101, 130_837, 129_407, 1, 1, 131_497, 2, 119_634, 46_706, 1, 13_611, 5),
        VolcanoCurve::build("cmD11_b20", 11, 3, 20, 524_353, 517_753, 312_603, 5, 1, 525_583, 1, 316_107, 179_748, 1, 467_608, 6),
        VolcanoCurve::build("cmD11_b22", 11, 3, 22, 2_097_517, 2_097_253, 2_095_823, 1, 1, 2_098_801, 3, 1_613_046, 769_292, 1, 444_684, 7),
        VolcanoCurve::build("cmD19_b16", 19, 5, 16, 32_803, 32_195, 27_027, 2, 1, 33_083, 4, 7_049, 20_602, 1, 9_287, 4),
        VolcanoCurve::build("cmD19_b18", 19, 5, 18, 131_111, 123_663, 14_576, 7, 1, 131_687, 1, 16_735, 113_431, 1, 33_749, 5),
        VolcanoCurve::build("cmD19_b20", 19, 5, 20, 524_309, 524_157, 523_587, 1, 1, 525_541, 1, 79_009, 132_133, 1, 350_535, 6),
        VolcanoCurve::build("cmD19_b22", 19, 5, 22, 2_097_421, 2_097_269, 2_096_699, 1, 1, 2_098_519, 2, 1_619_811, 945_188, 1, 252_374, 7),
    ]
}
