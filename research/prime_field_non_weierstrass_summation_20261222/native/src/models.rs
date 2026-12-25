//! Curve models (`Twisted Edwards`, `Montgomery`, `Short Weierstrass`, `Jacobi Quartic`,
//! `Hesse Cubic`), exact birational maps `E_Ed <-> E_Mont <-> E_W`, and counted `F_p` / `F_r`
//! operation counters (`ops30`).

#![forbid(unsafe_code)]

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounters {
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
    pub fr_mul: u64,
    pub fr_inv: u64,
    pub table_ops: u64,
    pub lll_ops: u64,
}

impl OpCounters {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fp_mul
            + self.fp_sqr
            + self.fr_mul
            + 30 * (self.fp_inv + self.fr_inv)
            + self.table_ops
            + self.lll_ops
    }
}

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, n: u64) -> u64 {
        assert!(n > 0);
        self.next_u64() % n
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    let am = a % m;
    let bm = b % m;
    if am >= bm {
        am - bm
    } else {
        m - (bm - am)
    }
}

#[inline]
pub fn mod_neg(a: u64, m: u64) -> u64 {
    let am = a % m;
    if am == 0 {
        0
    } else {
        m - am
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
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

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    base %= m;
    let mut acc = 1u64 % m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, m);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul(base, base, m);
        }
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> u64 {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    assert!(new_r != 0, "mod_inv of zero mod {m}");
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert!(r == 1, "not invertible: gcd={r}");
    if t < 0 {
        (t + (m as i128)) as u64
    } else {
        t as u64
    }
}

/// Exact square root modulo odd prime `p` (Tonelli-Shanks + fast `p = 3 mod 4` path).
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
    while q.is_multiple_of(2) {
        q /= 2;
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
    Some(r)
}

/// Montgomery batch inversion over `F_p`, skipping zero slots cleanly.
pub fn batch_inv_fp(
    vals: &[u64],
    prefix: &mut [u64],
    out: &mut [u64],
    p: u64,
    counters: &mut OpCounters,
) {
    let n = vals.len();
    let mut acc = 1u64;
    let mut any_nonzero = false;
    for i in 0..n {
        prefix[i] = acc;
        let v = vals[i] % p;
        if v != 0 {
            acc = fp_mul_c(acc, v, p, counters);
            any_nonzero = true;
        }
    }
    if !any_nonzero {
        out[..n].fill(0);
        return;
    }
    counters.fp_inv += 1;
    let mut inv_acc = mod_inv(acc, p);
    for i in (0..n).rev() {
        let v = vals[i] % p;
        if v == 0 {
            out[i] = 0;
        } else {
            out[i] = fp_mul_c(inv_acc, prefix[i], p, counters);
            inv_acc = fp_mul_c(inv_acc, v, p, counters);
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct EdPoint {
    pub x: u64,
    pub y: u64,
}

impl EdPoint {
    pub const IDENTITY: Self = Self { x: 0, y: 1 };
}

#[derive(Clone, Debug)]
pub struct EdCurve {
    pub p: u64,
    pub a: u64,
    pub d: u64,
    pub r: u64,
    pub cofactor: u64,
    pub dp_bits: u32,
}

impl EdCurve {
    pub fn new(p: u64, a: u64, d: u64, r: u64, dp_bits: u32) -> Self {
        Self {
            p,
            a: a % p,
            d: d % p,
            r,
            cofactor: 4,
            dp_bits,
        }
    }

    pub fn on_curve(&self, pt: EdPoint) -> bool {
        let x2 = mod_mul(pt.x, pt.x, self.p);
        let y2 = mod_mul(pt.y, pt.y, self.p);
        let lhs = mod_add(mod_mul(self.a, x2, self.p), y2, self.p);
        let rhs = mod_add(1, mod_mul(self.d, mod_mul(x2, y2, self.p), self.p), self.p);
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, pt: EdPoint) -> EdPoint {
        EdPoint {
            x: mod_neg(pt.x, self.p),
            y: pt.y,
        }
    }

    pub fn add_raw(&self, p1: EdPoint, p2: EdPoint) -> EdPoint {
        let p = self.p;
        let x1y2 = mod_mul(p1.x, p2.y, p);
        let y1x2 = mod_mul(p1.y, p2.x, p);
        let y1y2 = mod_mul(p1.y, p2.y, p);
        let x1x2 = mod_mul(p1.x, p2.x, p);
        let t = mod_mul(self.d, mod_mul(x1x2, y1y2, p), p);
        let nx = mod_add(x1y2, y1x2, p);
        let ny = mod_sub(y1y2, mod_mul(self.a, x1x2, p), p);
        let dx = mod_add(1, t, p);
        let dy = mod_sub(1, t, p);
        EdPoint {
            x: mod_mul(nx, mod_inv(dx, p), p),
            y: mod_mul(ny, mod_inv(dy, p), p),
        }
    }

    pub fn add_counted(&self, p1: EdPoint, p2: EdPoint, c: &mut OpCounters) -> EdPoint {
        let p = self.p;
        let x1y2 = fp_mul_c(p1.x, p2.y, p, c);
        let y1x2 = fp_mul_c(p1.y, p2.x, p, c);
        let y1y2 = fp_mul_c(p1.y, p2.y, p, c);
        let x1x2 = fp_mul_c(p1.x, p2.x, p, c);
        let t = fp_mul_c(self.d, fp_mul_c(x1x2, y1y2, p, c), p, c);
        let nx = mod_add(x1y2, y1x2, p);
        let ny = if self.a == 1 {
            mod_sub(y1y2, x1x2, p)
        } else {
            mod_sub(y1y2, fp_mul_c(self.a, x1x2, p, c), p)
        };
        let dx = mod_add(1, t, p);
        let dy = mod_sub(1, t, p);
        // Combine 2 inversions into 1 inversion + 3 muls:
        let prod_d = fp_mul_c(dx, dy, p, c);
        c.fp_inv += 1;
        let inv_prod = mod_inv(prod_d, p);
        let inv_dx = fp_mul_c(inv_prod, dy, p, c);
        let inv_dy = fp_mul_c(inv_prod, dx, p, c);
        EdPoint {
            x: fp_mul_c(nx, inv_dx, p, c),
            y: fp_mul_c(ny, inv_dy, p, c),
        }
    }

    pub fn scalar_mul_raw(&self, mut k: u64, mut base: EdPoint) -> EdPoint {
        let mut acc = EdPoint::IDENTITY;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_raw(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_raw(base, base);
            }
        }
        acc
    }

    pub fn scalar_mul_counted(&self, mut k: u64, mut base: EdPoint, c: &mut OpCounters) -> EdPoint {
        let mut acc = EdPoint::IDENTITY;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, base, c);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, c);
            }
        }
        acc
    }

    /// Deterministic prime-order generator `G = [4]P_0` of exact order `r`.
    pub fn find_prime_order_generator(&self) -> EdPoint {
        for y in 2..self.p {
            let y2 = mod_mul(y, y, self.p);
            let num = mod_sub(1, y2, self.p);
            let den = mod_sub(self.a, mod_mul(self.d, y2, self.p), self.p);
            if den == 0 {
                continue;
            }
            let rhs = mod_mul(num, mod_inv(den, self.p), self.p);
            if let Some(x) = mod_sqrt(rhs, self.p) {
                let p0 = EdPoint { x, y };
                let g = self.scalar_mul_raw(self.cofactor, p0);
                if g != EdPoint::IDENTITY && self.scalar_mul_raw(self.r, g) == EdPoint::IDENTITY {
                    return g;
                }
            }
        }
        panic!("no prime-order generator found on EdCurve");
    }

    /// Evaluate `S_3^{Ed}(y_1, y_2, y_3) mod p`.
    pub fn eval_s3_ed(&self, y1: u64, y2: u64, y3: u64) -> u64 {
        let p = self.p;
        let y1s = mod_mul(y1, y1, p);
        let y2s = mod_mul(y2, y2, p);
        let y3s = mod_mul(y3, y3, p);
        let c2 = mod_add(
            mod_sub(
                mod_mul(self.d, mod_mul(y1s, y2s, p), p),
                mod_mul(self.d, mod_add(y1s, y2s, p), p),
                p,
            ),
            self.a,
            p,
        );
        let c1 = mod_mul(
            mod_mul(2, mod_sub(self.d, self.a, p), p),
            mod_mul(y1, y2, p),
            p,
        );
        let c0 = mod_sub(
            mod_mul(self.a, mod_add(y1s, y2s, p), p),
            mod_add(mod_mul(self.d, mod_mul(y1s, y2s, p), p), self.a, p),
            p,
        );
        mod_add(
            mod_mul(c2, y3s, p),
            mod_add(mod_mul(c1, y3, p), c0, p),
            p,
        )
    }

    /// Monic quadratic `(u1, u0)` for `S_3^{Ed}(y_1, y_2, y_0 + t) = c2*(t^2 + u1*t + u0) mod p`.
    pub fn s3_ed_monic_quad_in_t(&self, y1: u64, y2: u64, y0: u64) -> Option<(u64, u64)> {
        let p = self.p;
        let y1s = mod_mul(y1, y1, p);
        let y2s = mod_mul(y2, y2, p);
        let y12s = mod_mul(y1s, y2s, p);
        let sum_s = mod_add(y1s, y2s, p);
        let c2 = mod_add(
            mod_sub(mod_mul(self.d, y12s, p), mod_mul(self.d, sum_s, p), p),
            self.a,
            p,
        );
        if c2 == 0 {
            return None;
        }
        let c1 = mod_mul(
            mod_mul(2, mod_sub(self.d, self.a, p), p),
            mod_mul(y1, y2, p),
            p,
        );
        let c0 = mod_sub(
            mod_mul(self.a, sum_s, p),
            mod_add(mod_mul(self.d, y12s, p), self.a, p),
            p,
        );
        // c2*(y0 + t)^2 + c1*(y0 + t) + c0 = c2*t^2 + (2*c2*y0 + c1)*t + (c2*y0^2 + c1*y0 + c0)
        let inv_c2 = mod_inv(c2, p);
        let lin = mod_add(mod_mul(2, mod_mul(c2, y0, p), p), c1, p);
        let cst = mod_add(
            mod_mul(c2, mod_mul(y0, y0, p), p),
            mod_add(mod_mul(c1, y0, p), c0, p),
            p,
        );
        Some((mod_mul(lin, inv_c2, p), mod_mul(cst, inv_c2, p)))
    }
}

#[derive(Clone, Debug)]
pub struct MontCurve {
    pub p: u64,
    pub a: u64, // A
    pub b: u64, // B
    pub r: u64,
}

impl MontCurve {
    pub fn from_edwards(ed: &EdCurve) -> Self {
        let p = ed.p;
        let inv_amd = mod_inv(mod_sub(ed.a, ed.d, p), p);
        let a = mod_mul(mod_mul(2, mod_add(ed.a, ed.d, p), p), inv_amd, p);
        let b = mod_mul(4 % p, inv_amd, p);
        Self { p, a, b, r: ed.r }
    }

    pub fn on_curve(&self, pt: Option<(u64, u64)>) -> bool {
        let Some((u, v)) = pt else {
            return true;
        };
        let p = self.p;
        let lhs = mod_mul(self.b, mod_mul(v, v, p), p);
        let u2 = mod_mul(u, u, p);
        let u3 = mod_mul(u2, u, p);
        let rhs = mod_add(u3, mod_add(mod_mul(self.a, u2, p), u, p), p);
        lhs == rhs
    }

    pub fn map_edwards_pt(&self, pt: EdPoint) -> Option<(u64, u64)> {
        let p = self.p;
        if pt == EdPoint::IDENTITY {
            return None;
        }
        if pt.x == 0 && pt.y == p - 1 {
            return Some((0, 0));
        }
        let num = mod_add(1, pt.y, p);
        let den_u = mod_sub(1, pt.y, p);
        let den_v = mod_mul(den_u, pt.x, p);
        let u = mod_mul(num, mod_inv(den_u, p), p);
        let v = mod_mul(num, mod_inv(den_v, p), p);
        Some((u, v))
    }

    pub fn to_edwards_pt(&self, pt: Option<(u64, u64)>) -> EdPoint {
        let p = self.p;
        let Some((u, v)) = pt else {
            return EdPoint::IDENTITY;
        };
        if u == 0 && v == 0 {
            return EdPoint { x: 0, y: p - 1 };
        }
        let x = mod_mul(u, mod_inv(v, p), p);
        let y = mod_mul(mod_sub(u, 1, p), mod_inv(mod_add(u, 1, p), p), p);
        EdPoint { x, y }
    }

    #[inline]
    pub fn neg(&self, pt: Option<(u64, u64)>) -> Option<(u64, u64)> {
        pt.map(|(u, v)| (u, mod_neg(v, self.p)))
    }

    pub fn add_raw(&self, p1: Option<(u64, u64)>, p2: Option<(u64, u64)>) -> Option<(u64, u64)> {
        let mut dummy = OpCounters::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn add_counted(
        &self,
        p1: Option<(u64, u64)>,
        p2: Option<(u64, u64)>,
        c: &mut OpCounters,
    ) -> Option<(u64, u64)> {
        let Some((u1, v1)) = p1 else {
            return p2;
        };
        let Some((u2, v2)) = p2 else {
            return p1;
        };
        let p = self.p;
        if u1 == u2 {
            if mod_add(v1, v2, p) == 0 {
                return None;
            }
            // Doubling: lam = (3*u1^2 + 2*A*u1 + 1) / (2*B*v1)
            let u1s = fp_sqr_c(u1, p, c);
            let num = mod_add(
                mod_mul(3, u1s, p),
                mod_add(mod_mul(2, fp_mul_c(self.a, u1, p, c), p), 1, p),
                p,
            );
            let den = mod_mul(2, fp_mul_c(self.b, v1, p, c), p);
            c.fp_inv += 1;
            let lam = fp_mul_c(num, mod_inv(den, p), p, c);
            let lam2 = fp_sqr_c(lam, p, c);
            let blam2 = fp_mul_c(self.b, lam2, p, c);
            let u3 = mod_sub(mod_sub(mod_sub(blam2, self.a, p), u1, p), u2, p);
            let v3 = mod_sub(fp_mul_c(lam, mod_sub(u1, u3, p), p, c), v1, p);
            Some((u3, v3))
        } else {
            let num = mod_sub(v2, v1, p);
            let den = mod_sub(u2, u1, p);
            c.fp_inv += 1;
            let lam = fp_mul_c(num, mod_inv(den, p), p, c);
            let lam2 = fp_sqr_c(lam, p, c);
            let blam2 = fp_mul_c(self.b, lam2, p, c);
            let u3 = mod_sub(mod_sub(mod_sub(blam2, self.a, p), u1, p), u2, p);
            let v3 = mod_sub(fp_mul_c(lam, mod_sub(u1, u3, p), p, c), v1, p);
            Some((u3, v3))
        }
    }

    pub fn scalar_mul_raw(&self, mut k: u64, mut base: Option<(u64, u64)>) -> Option<(u64, u64)> {
        let mut acc = None;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_raw(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_raw(base, base);
            }
        }
        acc
    }

    pub fn eval_s3_mont(&self, u1: u64, u2: u64, u3: u64) -> u64 {
        let p = self.p;
        let diff = mod_sub(u1, u2, p);
        let c2 = mod_mul(diff, diff, p);
        let u12 = mod_mul(u1, u2, p);
        let sum = mod_add(u1, u2, p);
        let inner = mod_add(
            mod_mul(mod_add(u12, 1, p), sum, p),
            mod_mul(mod_mul(2, self.a, p), u12, p),
            p,
        );
        let c1 = mod_neg(mod_mul(2, inner, p), p);
        let m1 = mod_sub(u12, 1, p);
        let c0 = mod_mul(m1, m1, p);
        mod_add(
            mod_mul(c2, mod_mul(u3, u3, p), p),
            mod_add(mod_mul(c1, u3, p), c0, p),
            p,
        )
    }

    pub fn s3_mont_monic_quad_in_t(&self, u1: u64, u2: u64, u0: u64) -> Option<(u64, u64)> {
        let p = self.p;
        let diff = mod_sub(u1, u2, p);
        let c2 = mod_mul(diff, diff, p);
        if c2 == 0 {
            return None;
        }
        let u12 = mod_mul(u1, u2, p);
        let sum = mod_add(u1, u2, p);
        let inner = mod_add(
            mod_mul(mod_add(u12, 1, p), sum, p),
            mod_mul(mod_mul(2, self.a, p), u12, p),
            p,
        );
        let c1 = mod_neg(mod_mul(2, inner, p), p);
        let m1 = mod_sub(u12, 1, p);
        let c0 = mod_mul(m1, m1, p);
        let inv_c2 = mod_inv(c2, p);
        let lin = mod_add(mod_mul(2, mod_mul(c2, u0, p), p), c1, p);
        let cst = mod_add(
            mod_mul(c2, mod_mul(u0, u0, p), p),
            mod_add(mod_mul(c1, u0, p), c0, p),
            p,
        );
        Some((mod_mul(lin, inv_c2, p), mod_mul(cst, inv_c2, p)))
    }
}

#[derive(Clone, Debug)]
pub struct WeierCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
}

impl WeierCurve {
    pub fn from_montgomery(m: &MontCurve) -> Self {
        let p = m.p;
        let a2 = mod_mul(m.a, m.a, p);
        let a3 = mod_mul(a2, m.a, p);
        let b2 = mod_mul(m.b, m.b, p);
        let b3 = mod_mul(b2, m.b, p);
        let a_w = mod_mul(mod_sub(3 % p, a2, p), mod_inv(mod_mul(3 % p, b2, p), p), p);
        let b_w = mod_mul(
            mod_sub(mod_mul(2, a3, p), mod_mul(9 % p, m.a, p), p),
            mod_inv(mod_mul(27 % p, b3, p), p),
            p,
        );
        Self {
            p,
            a: a_w,
            b: b_w,
            r: m.r,
        }
    }

    pub fn map_montgomery_pt(&self, pt: Option<(u64, u64)>, mont: &MontCurve) -> Option<(u64, u64)> {
        let p = self.p;
        let (u, v) = pt?;
        let inv_3b = mod_inv(mod_mul(3 % p, mont.b, p), p);
        let inv_b = mod_inv(mont.b, p);
        let x = mod_mul(mod_add(mod_mul(3 % p, u, p), mont.a, p), inv_3b, p);
        let y = mod_mul(v, inv_b, p);
        Some((x, y))
    }

    pub fn to_montgomery_pt(&self, pt: Option<(u64, u64)>, mont: &MontCurve) -> Option<(u64, u64)> {
        let p = self.p;
        let (x, y) = pt?;
        let three_bx = mod_mul(3 % p, mod_mul(mont.b, x, p), p);
        let u = mod_mul(mod_sub(three_bx, mont.a, p), mod_inv(3 % p, p), p);
        let v = mod_mul(mont.b, y, p);
        Some((u, v))
    }

    pub fn on_curve(&self, pt: Option<(u64, u64)>) -> bool {
        let Some((x, y)) = pt else {
            return true;
        };
        let p = self.p;
        let lhs = mod_mul(y, y, p);
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(x3, mod_add(mod_mul(self.a, x, p), self.b, p), p);
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, pt: Option<(u64, u64)>) -> Option<(u64, u64)> {
        pt.map(|(x, y)| (x, mod_neg(y, self.p)))
    }

    pub fn add_raw(&self, p1: Option<(u64, u64)>, p2: Option<(u64, u64)>) -> Option<(u64, u64)> {
        let mut dummy = OpCounters::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn add_counted(
        &self,
        p1: Option<(u64, u64)>,
        p2: Option<(u64, u64)>,
        c: &mut OpCounters,
    ) -> Option<(u64, u64)> {
        let Some((x1, y1)) = p1 else {
            return p2;
        };
        let Some((x2, y2)) = p2 else {
            return p1;
        };
        let p = self.p;
        if x1 == x2 {
            if mod_add(y1, y2, p) == 0 {
                return None;
            }
            let x1s = fp_sqr_c(x1, p, c);
            let num = mod_add(mod_mul(3, x1s, p), self.a, p);
            let den = mod_mul(2, y1, p);
            c.fp_inv += 1;
            let lam = fp_mul_c(num, mod_inv(den, p), p, c);
            let lam2 = fp_sqr_c(lam, p, c);
            let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
            let y3 = mod_sub(fp_mul_c(lam, mod_sub(x1, x3, p), p, c), y1, p);
            Some((x3, y3))
        } else {
            let num = mod_sub(y2, y1, p);
            let den = mod_sub(x2, x1, p);
            c.fp_inv += 1;
            let lam = fp_mul_c(num, mod_inv(den, p), p, c);
            let lam2 = fp_sqr_c(lam, p, c);
            let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
            let y3 = mod_sub(fp_mul_c(lam, mod_sub(x1, x3, p), p, c), y1, p);
            Some((x3, y3))
        }
    }

    pub fn scalar_mul_raw(&self, mut k: u64, mut base: Option<(u64, u64)>) -> Option<(u64, u64)> {
        let mut acc = None;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_raw(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_raw(base, base);
            }
        }
        acc
    }

    pub fn eval_s3_weier(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let diff = mod_sub(x1, x2, p);
        let c2 = mod_mul(diff, diff, p);
        let x12 = mod_mul(x1, x2, p);
        let sum = mod_add(x1, x2, p);
        let inner = mod_add(
            mod_mul(sum, mod_add(x12, self.a, p), p),
            mod_mul(2, self.b, p),
            p,
        );
        let c1 = mod_neg(mod_mul(2, inner, p), p);
        let m_a = mod_sub(x12, self.a, p);
        let c0 = mod_sub(
            mod_mul(m_a, m_a, p),
            mod_mul(mod_mul(4, self.b, p), sum, p),
            p,
        );
        mod_add(
            mod_mul(c2, mod_mul(x3, x3, p), p),
            mod_add(mod_mul(c1, x3, p), c0, p),
            p,
        )
    }

    pub fn s3_weier_monic_quad_in_t(&self, x1: u64, x2: u64, x0: u64) -> Option<(u64, u64)> {
        let p = self.p;
        let diff = mod_sub(x1, x2, p);
        let c2 = mod_mul(diff, diff, p);
        if c2 == 0 {
            return None;
        }
        let x12 = mod_mul(x1, x2, p);
        let sum = mod_add(x1, x2, p);
        let inner = mod_add(
            mod_mul(sum, mod_add(x12, self.a, p), p),
            mod_mul(2, self.b, p),
            p,
        );
        let c1 = mod_neg(mod_mul(2, inner, p), p);
        let m_a = mod_sub(x12, self.a, p);
        let c0 = mod_sub(
            mod_mul(m_a, m_a, p),
            mod_mul(mod_mul(4, self.b, p), sum, p),
            p,
        );
        let inv_c2 = mod_inv(c2, p);
        let lin = mod_add(mod_mul(2, mod_mul(c2, x0, p), p), c1, p);
        let cst = mod_add(
            mod_mul(c2, mod_mul(x0, x0, p), p),
            mod_add(mod_mul(c1, x0, p), c0, p),
            p,
        );
        Some((mod_mul(lin, inv_c2, p), mod_mul(cst, inv_c2, p)))
    }
}

#[derive(Clone, Debug)]
pub struct JacobiQuarticCurve {
    pub p: u64,
    pub e: u64,
    pub d: u64,
}

impl JacobiQuarticCurve {
    pub fn on_curve(&self, pt: (u64, u64)) -> bool {
        let (u, v) = pt;
        let p = self.p;
        let u2 = mod_mul(u, u, p);
        let u4 = mod_mul(u2, u2, p);
        let rhs = mod_add(
            mod_sub(
                mod_mul(self.e, u4, p),
                mod_mul(mod_mul(2, self.d, p), u2, p),
                p,
            ),
            1,
            p,
        );
        mod_mul(v, v, p) == rhs
    }

    pub fn neg(&self, pt: (u64, u64)) -> (u64, u64) {
        (mod_neg(pt.0, self.p), pt.1)
    }

    pub fn add(&self, p1: (u64, u64), p2: (u64, u64)) -> Option<(u64, u64)> {
        let p = self.p;
        let (u1, v1) = p1;
        let (u2, v2) = p2;
        let u1s = mod_mul(u1, u1, p);
        let u2s = mod_mul(u2, u2, p);
        let eu12 = mod_mul(self.e, mod_mul(u1s, u2s, p), p);
        let den = mod_sub(1, eu12, p);
        if den == 0 {
            return None;
        }
        let inv_den = mod_inv(den, p);
        let u3 = mod_mul(mod_add(mod_mul(u1, v2, p), mod_mul(u2, v1, p), p), inv_den, p);
        let u1u2 = mod_mul(u1, u2, p);
        let term1 = mod_mul(
            mod_add(1, eu12, p),
            mod_sub(
                mod_mul(v1, v2, p),
                mod_mul(mod_mul(2, self.d, p), u1u2, p),
                p,
            ),
            p,
        );
        let term2 = mod_mul(
            mod_mul(2, mod_mul(self.e, u1u2, p), p),
            mod_add(u1s, u2s, p),
            p,
        );
        let v3 = mod_mul(mod_add(term1, term2, p), mod_mul(inv_den, inv_den, p), p);
        Some((u3, v3))
    }

    pub fn sample_points(&self, count: usize) -> Vec<(u64, u64)> {
        let mut pts = Vec::with_capacity(count);
        let mut u = 1u64;
        while pts.len() < count && u < self.p {
            let u2 = mod_mul(u, u, self.p);
            let u4 = mod_mul(u2, u2, self.p);
            let rhs = mod_add(
                mod_sub(
                    mod_mul(self.e, u4, self.p),
                    mod_mul(mod_mul(2, self.d, self.p), u2, self.p),
                    self.p,
                ),
                1,
                self.p,
            );
            if let Some(v) = mod_sqrt(rhs, self.p) {
                assert!(self.on_curve((u, v)));
                pts.push((u, v));
            }
            u += 1;
        }
        pts
    }

    /// Monic quartic `[c0, c1, c2, c3, 1]` for `S_3^{JQ,u}(u_1, u_2, u_0 + t) mod p`.
    pub fn s3_jqu_monic_quartic_in_t(&self, u1: u64, u2: u64, u0: u64) -> Option<[u64; 5]> {
        let p = self.p;
        let u1s = mod_mul(u1, u1, p);
        let u2s = mod_mul(u2, u2, p);
        let p12 = mod_mul(u1s, u2s, p);
        let s12 = mod_add(u1s, u2s, p);
        // Coeffs of u3^4, u3^2, u3^0 in S3_JQu:
        // A4 = e^2 * u1^4 * u2^4 - 2*e*u1^2*u2^2 + 1 = (e*u1^2*u2^2 - 1)^2
        let em1 = mod_sub(mod_mul(self.e, p12, p), 1, p);
        let a4 = mod_mul(em1, em1, p);
        if a4 == 0 {
            return None;
        }
        // A2 = -2*e*p12*s12 + 8*d*p12 - 2*s12
        let a2 = mod_sub(
            mod_mul(mod_mul(8 % p, self.d, p), p12, p),
            mod_add(
                mod_mul(mod_mul(2, self.e, p), mod_mul(p12, s12, p), p),
                mod_mul(2, s12, p),
                p,
            ),
            p,
        );
        // A0 = (u1^2 - u2^2)^2
        let diff_s = mod_sub(u1s, u2s, p);
        let a0 = mod_mul(diff_s, diff_s, p);

        // Expand A4*(u0 + t)^4 + A2*(u0 + t)^2 + A0 in t:
        let u0_2 = mod_mul(u0, u0, p);
        let u0_3 = mod_mul(u0_2, u0, p);
        let u0_4 = mod_mul(u0_2, u0_2, p);
        let inv_a4 = mod_inv(a4, p);

        let raw0 = mod_add(mod_mul(a4, u0_4, p), mod_add(mod_mul(a2, u0_2, p), a0, p), p);
        let raw1 = mod_add(
            mod_mul(4 % p, mod_mul(a4, u0_3, p), p),
            mod_mul(2, mod_mul(a2, u0, p), p),
            p,
        );
        let raw2 = mod_add(mod_mul(6 % p, mod_mul(a4, u0_2, p), p), a2, p);
        let raw3 = mod_mul(4 % p, mod_mul(a4, u0, p), p);

        Some([
            mod_mul(raw0, inv_a4, p),
            mod_mul(raw1, inv_a4, p),
            mod_mul(raw2, inv_a4, p),
            mod_mul(raw3, inv_a4, p),
            1,
        ])
    }
}

#[derive(Clone, Debug)]
pub struct HesseCurve {
    pub p: u64,
    pub c: u64,
}

impl HesseCurve {
    pub fn on_curve(&self, u: u64, w: u64) -> bool {
        let p = self.p;
        let u3 = mod_pow(u, 3, p);
        let w3 = mod_pow(w, 3, p);
        let lhs = mod_add(u3, mod_add(w3, 1, p), p);
        let rhs = mod_mul(3 % p, mod_mul(self.c, mod_mul(u, w, p), p), p);
        lhs == rhs
    }

    /// Generate `count` exact zero-sum triples `(u_1, u_2, u_3)` on `u^3 + w^3 + 1 = 3*c*u*w`.
    pub fn sample_collinear_u_triples(&self, count: usize) -> Vec<(u64, u64, u64)> {
        let p = self.p;
        // Find initial pool of points on u^3 + w^3 + 1 = 3*c*u*w by scanning small (u, w) or depressed cubic:
        //Even faster: scan u = 1..80 and w = 1..p? No, p = 65521 = 1 mod 3, cube roots take O(1)!
        // Or substitute w = t * u: u^3*(1 + t^3) - 3*c*t*u^2 + 1 = 0? No!
        // Look: rewrite u^3 + w^3 + 1 - 3*c*u*w = 0 by fixing s = u + w, q = u * w!
        // u^3 + w^3 = s^3 - 3*s*q!
        // So s^3 - 3*s*q + 1 - 3*c*q = 0  ==>  3*(s + c)*q = s^3 + 1  ==>  q = (s^3 + 1) / (3*(s + c))!!
        // THEN u, w ARE JUST THE ROOTS OF Z^2 - s*Z + q = 0 (SOLVED BY A SINGLE SQUARE ROOT disc = s^2 - 4*q)!!
        let mut pts = Vec::new();
        let mut s = 1u64;
        while pts.len() < 40 && s < p {
            let denom = mod_mul(3 % p, mod_add(s, self.c, p), p);
            if denom != 0 {
                let s3_p1 = mod_add(mod_pow(s, 3, p), 1, p);
                let q = mod_mul(s3_p1, mod_inv(denom, p), p);
                let disc = mod_sub(mod_mul(s, s, p), mod_mul(4 % p, q, p), p);
                if let Some(sd) = mod_sqrt(disc, p) {
                    let inv2 = mod_inv(2, p);
                    let u = mod_mul(mod_add(s, sd, p), inv2, p);
                    let w = mod_sub(s, u, p);
                    assert!(self.on_curve(u, w));
                    pts.push((u, w));
                }
            }
            s += 1;
        }
        let mut triples = Vec::with_capacity(count);
        let mut idx = 0usize;
        while triples.len() < count {
            let (u1, w1) = pts[idx % pts.len()];
            let (u2, w2) = pts[(idx * 7 + 3) % pts.len()];
            idx += 1;
            if u1 == u2 {
                continue;
            }
            let m = mod_mul(mod_sub(w2, w1, p), mod_inv(mod_sub(u2, u1, p), p), p);
            let k = mod_sub(w1, mod_mul(m, u1, p), p);
            let one_p_m3 = mod_add(1, mod_pow(m, 3, p), p);
            if one_p_m3 == 0 {
                continue;
            }
            // Vieta sum of u-roots of u^3 + (m*u + k)^3 + 1 - 3*c*u*(m*u + k) = 0:
            // coeff of u^3 is (1 + m^3); coeff of u^2 is 3*m^2*k - 3*c*m = 3*m*(m*k - c).
            let c_u2 = mod_mul(
                mod_mul(3 % p, m, p),
                mod_sub(mod_mul(m, k, p), self.c, p),
                p,
            );
            let sum_roots = mod_neg(mod_mul(c_u2, mod_inv(one_p_m3, p), p), p);
            let u3 = mod_sub(sum_roots, mod_add(u1, u2, p), p);
            let w3 = mod_add(mod_mul(m, u3, p), k, p);
            assert!(self.on_curve(u3, w3));
            if u3 != u1 && u3 != u2 {
                triples.push((u1, u2, u3));
            }
        }
        triples
    }
}

#[derive(Clone, Debug)]
pub struct BirationalCellCheck {
    pub bits: u32,
    pub p: u64,
    pub r: u64,
    pub roundtrip_tested: usize,
    pub roundtrip_passed: usize,
    pub hom_tested: usize,
    pub hom_passed: usize,
    pub dlp_tested: usize,
    pub dlp_passed: usize,
}

pub fn run_panel2_birational_checks(
    curves: &[EdCurve],
    seed: u64,
) -> (Vec<BirationalCellCheck>, bool) {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(curves.len());
    let mut all_ok = true;

    for ed in curves {
        let mont = MontCurve::from_edwards(ed);
        let weier = WeierCurve::from_montgomery(&mont);
        let g_ed = ed.find_prime_order_generator();
        let g_m = mont.map_edwards_pt(g_ed);
        let g_w = weier.map_montgomery_pt(g_m, &mont);

        let mut rt_ok = 0usize;
        let rt_n = 66usize;
        // Include identity and 2-torsion (0, p-1) explicitly!
        for special in [
            EdPoint::IDENTITY,
            EdPoint {
                x: 0,
                y: ed.p - 1,
            },
        ] {
            let m_pt = mont.map_edwards_pt(special);
            let w_pt = weier.map_montgomery_pt(m_pt, &mont);
            let back_m = weier.to_montgomery_pt(w_pt, &mont);
            let back_ed = mont.to_edwards_pt(back_m);
            if mont.on_curve(m_pt) && weier.on_curve(w_pt) && back_ed == special {
                rt_ok += 1;
            }
        }
        for _ in 0..64 {
            let k = rng.next_range(ed.r - 1) + 1;
            let pt = ed.scalar_mul_raw(k, g_ed);
            let m_pt = mont.map_edwards_pt(pt);
            let w_pt = weier.map_montgomery_pt(m_pt, &mont);
            let back_m = weier.to_montgomery_pt(w_pt, &mont);
            let back_ed = mont.to_edwards_pt(back_m);
            if ed.on_curve(pt)
                && mont.on_curve(m_pt)
                && weier.on_curve(w_pt)
                && back_ed == pt
            {
                rt_ok += 1;
            }
        }

        let hom_n = 64usize;
        let mut hom_ok = 0usize;
        for _ in 0..hom_n {
            let k1 = rng.next_range(ed.r);
            let k2 = rng.next_range(ed.r);
            let p1_ed = ed.scalar_mul_raw(k1, g_ed);
            let p2_ed = ed.scalar_mul_raw(k2, g_ed);
            let sum_ed = ed.add_raw(p1_ed, p2_ed);

            let p1_m = mont.map_edwards_pt(p1_ed);
            let p2_m = mont.map_edwards_pt(p2_ed);
            let sum_m = mont.add_raw(p1_m, p2_m);

            let p1_w = weier.map_montgomery_pt(p1_m, &mont);
            let p2_w = weier.map_montgomery_pt(p2_m, &mont);
            let sum_w = weier.add_raw(p1_w, p2_w);

            if mont.map_edwards_pt(sum_ed) == sum_m
                && weier.map_montgomery_pt(sum_m, &mont) == sum_w
            {
                hom_ok += 1;
            }
        }

        let dlp_n = 32usize;
        let mut dlp_ok = 0usize;
        for _ in 0..dlp_n {
            let x_sec = rng.next_range(ed.r - 1) + 1;
            let q_ed = ed.scalar_mul_raw(x_sec, g_ed);
            let q_m = mont.map_edwards_pt(q_ed);
            let q_w = weier.map_montgomery_pt(q_m, &mont);
            if ed.scalar_mul_raw(x_sec, g_ed) == q_ed
                && mont.scalar_mul_raw(x_sec, g_m) == q_m
                && weier.scalar_mul_raw(x_sec, g_w) == q_w
            {
                dlp_ok += 1;
            }
        }

        if rt_ok != rt_n || hom_ok != hom_n || dlp_ok != dlp_n {
            all_ok = false;
        }
        out.push(BirationalCellCheck {
            bits: 64 - ed.p.leading_zeros(),
            p: ed.p,
            r: ed.r,
            roundtrip_tested: rt_n,
            roundtrip_passed: rt_ok,
            hom_tested: hom_n,
            hom_passed: hom_ok,
            dlp_tested: dlp_n,
            dlp_passed: dlp_ok,
        });
    }
    (out, all_ok)
}
