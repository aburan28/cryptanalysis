//! Exact counted prime-field (`F_p`) and scalar-field (`F_r`) arithmetic,
//! Montgomery batch inversion, deterministic SplitMix64 PRNG, and short-Weierstrass
//! ordinary elliptic curve `E(F_p) : y^2 = x^3 + a*x + b` arithmetic.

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

#[inline]
pub const fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub id: &'static str,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub g: Point,
    pub dp_bits: u32,
}

impl Curve {
    pub fn validate(&self) {
        assert!(is_prime(self.p), "{}: p is not prime", self.id);
        assert!(is_prime(self.r), "{}: r is not prime", self.id);
        assert_ne!(self.p, self.r, "{}: curve is anomalous", self.id);
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        assert_ne!(disc, 0, "{}: curve is singular", self.id);
        // Ordinary: j != 0 (a != 0) and j != 1728 (b != 0)
        assert_ne!(self.a % self.p, 0, "{}: j == 0", self.id);
        assert_ne!(self.b % self.p, 0, "{}: j == 1728", self.id);
        assert!(self.is_on_curve(self.g), "{}: G not on curve", self.id);
        assert_eq!(
            self.scalar_mul_raw(self.r, self.g),
            Point::Infinity,
            "{}: rG != O",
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
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn add_raw(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine { x: x3, y: y3 }
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = mod_mul(num, mod_inv(den, p), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    #[inline]
    pub fn add_counted(&self, p1: Point, p2: Point, c: &mut OpCounters) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    let x1_sq = fp_sqr_c(x1, p, c);
                    let num = mod_add(mod_add(mod_add(x1_sq, x1_sq, p), x1_sq, p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let lam = fp_mul_c(num, fp_inv_c(den, p, c), p, c);
                    let x3 = mod_sub(mod_sub(fp_sqr_c(lam, p, c), x1, p), x2, p);
                    let y3 = mod_sub(fp_mul_c(lam, mod_sub(x1, x3, p), p, c), y1, p);
                    Point::Affine { x: x3, y: y3 }
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = fp_mul_c(num, fp_inv_c(den, p, c), p, c);
                    let x3 = mod_sub(mod_sub(fp_sqr_c(lam, p, c), x1, p), x2, p);
                    let y3 = mod_sub(fp_mul_c(lam, mod_sub(x1, x3, p), p, c), y1, p);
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
            k >>= 1;
            if k > 0 {
                base = self.add_raw(base, base);
            }
        }
        acc
    }

    pub fn scalar_mul_counted(&self, mut k: u64, mut base: Point, c: &mut OpCounters) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, c);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, c);
            }
        }
        acc
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => Point::Affine {
                x,
                y: mod_neg(y, self.p),
            },
        }
    }

    /// Generate canonical curve points `(x, min(y, p - y))` with `x >= 1`.
    pub fn canonical_points(&self, count: usize) -> Vec<(u64, u64)> {
        let p = self.p;
        let mut out = Vec::with_capacity(count);
        let mut x = 1u64;
        while out.len() < count && x < p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = mod_sqrt(rhs, p) {
                let y_canon = y.min(mod_neg(y, p));
                out.push((x, y_canon));
            }
            x += 1;
        }
        assert_eq!(out.len(), count, "{}: insufficient canonical points", self.id);
        out
    }
}

pub fn frozen_curves() -> Vec<Curve> {
    vec![
        Curve {
            id: "p65537",
            p: 65537,
            a: 2,
            b: 25,
            r: 65371,
            g: Point::Affine { x: 2, y: 13243 },
            dp_bits: 4,
        },
        Curve {
            id: "p262147",
            p: 262147,
            a: 1,
            b: 6,
            r: 262111,
            g: Point::Affine { x: 2, y: 4 },
            dp_bits: 5,
        },
        Curve {
            id: "p1048583",
            p: 1048583,
            a: 1,
            b: 104,
            r: 1048601,
            g: Point::Affine { x: 4, y: 49280 },
            dp_bits: 6,
        },
        Curve {
            id: "p4194319",
            p: 4194319,
            a: 1,
            b: 57,
            r: 4194389,
            g: Point::Affine { x: 2, y: 1628463 },
            dp_bits: 7,
        },
        Curve {
            id: "p16777259",
            p: 16777259,
            a: 1,
            b: 17,
            r: 16781879,
            g: Point::Affine { x: 1, y: 7999105 },
            dp_bits: 8,
        },
    ]
}

/// Read peak resident set size (`VmHWM` in KiB) from `/proc/self/status` on Linux.
pub fn peak_rss_kb() -> u64 {
    let Ok(txt) = std::fs::read_to_string("/proc/self/status") else {
        return 0;
    };
    for line in txt.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(v) = tok.parse::<u64>() {
                    return v;
                }
            }
        }
    }
    0
}
