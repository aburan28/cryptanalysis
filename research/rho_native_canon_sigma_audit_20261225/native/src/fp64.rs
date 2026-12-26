//! Prime-field `Fp64` Montgomery arithmetic and short-Weierstrass `E(F_p): y^2 = x^3 + ax + b`
//! comparing idiomatic branching (`if`-reductions) vs true arithmetic-mask branch-free
//! Montgomery kernels (`100%` bit-identical).

/// Montgomery context for an odd prime `p < 2^{62}` with radix `R = 2^{64}`.
#[derive(Clone, Copy, Debug)]
pub struct MontFp64 {
    pub p: u64,
    pub half_p: u64,
    pub p_inv: u64, // -p^{-1} mod 2^64
    pub r1: u64,    // 2^64 mod p (Montgomery representation of 1)
    pub r2: u64,    // 2^128 mod p (for to_mont)
}

impl MontFp64 {
    pub fn new(p: u64) -> Self {
        assert!(p > 2 && (p & 1) == 1 && p < (1u64 << 62));
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(inv)));
        }
        let p_inv = inv.wrapping_neg();
        let r1 = ((1u128 << 64) % p as u128) as u64;
        let r2 = ((r1 as u128 * r1 as u128) % p as u128) as u64;
        Self {
            p,
            half_p: (p - 1) >> 1,
            p_inv,
            r1,
            r2,
        }
    }

    #[inline(always)]
    pub fn to_mont(self, x: u64) -> u64 {
        self.mul_bf(x % self.p, self.r2)
    }

    // ---- True arithmetic-mask branch-free Montgomery primitives (sign-extension mask `sar 63`, ZERO jumps) ----

    #[inline(always)]
    pub fn add_bf(self, a: u64, b: u64) -> u64 {
        // Since a, b < p < 2^62, d = a + b - p is in [-p, p); bit 63 is 1 iff a + b < p.
        let d = a.wrapping_add(b).wrapping_sub(self.p);
        let mask = ((d as i64) >> 63) as u64;
        d.wrapping_add(self.p & mask)
    }

    #[inline(always)]
    pub fn sub_bf(self, a: u64, b: u64) -> u64 {
        // Since a, b < p < 2^62, d = a - b is in (-p, p); bit 63 is 1 iff a < b.
        let d = a.wrapping_sub(b);
        let mask = ((d as i64) >> 63) as u64;
        d.wrapping_add(self.p & mask)
    }

    #[inline(always)]
    pub fn redc_bf(self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.p_inv);
        let u = ((t + (m as u128) * (self.p as u128)) >> 64) as u64;
        // Since u < 2p < 2^63, d = u - p is in [-p, p); bit 63 is 1 iff u < p.
        let d = u.wrapping_sub(self.p);
        let mask = ((d as i64) >> 63) as u64;
        d.wrapping_add(self.p & mask)
    }

    #[inline(always)]
    pub fn mul_bf(self, a: u64, b: u64) -> u64 {
        self.redc_bf((a as u128) * (b as u128))
    }

    #[inline(always)]
    pub fn sqr_bf(self, a: u64) -> u64 {
        self.redc_bf((a as u128) * (a as u128))
    }

    #[inline(always)]
    pub fn neg_canon_bf(self, y: u64) -> (u64, u64) {
        // diff = half_p - y has bit 63 == 1 iff y > half_p.
        let diff = self.half_p.wrapping_sub(y);
        let mask = ((diff as i64) >> 63) as u64;
        let ny = self.p.wrapping_sub(y);
        ((ny & mask) | (y & !mask), mask & 1)
    }

    // ---- Idiomatic inlined branching primitives (`if` comparisons lowered to branches by LLVM in hot loops) ----

    #[inline(always)]
    pub fn sub_br(self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline(always)]
    pub fn mul_br(self, a: u64, b: u64) -> u64 {
        let t = (a as u128) * (b as u128);
        let m = (t as u64).wrapping_mul(self.p_inv);
        let u = ((t + (m as u128) * (self.p as u128)) >> 64) as u64;
        if u >= self.p {
            u - self.p
        } else {
            u
        }
    }

    #[inline(always)]
    pub fn neg_canon_br(self, y: u64) -> (u64, bool) {
        if y > self.half_p {
            (self.p - y, true)
        } else {
            (y, false)
        }
    }

    /// Modular inverse in Montgomery domain (`a^{p-2}` via binary exponentiation).
    pub fn inv_mont(self, a: u64) -> u64 {
        if a == 0 {
            return 0;
        }
        let mut e = self.p - 2;
        let mut base = a;
        let mut acc = self.r1;
        while e != 0 {
            if (e & 1) != 0 {
                acc = self.mul_bf(acc, base);
            }
            base = self.sqr_bf(base);
            e >>= 1;
        }
        acc
    }

    /// Branch-free `W`-lane Montgomery simultaneous inversion over a compact slice.
    #[inline]
    pub fn batch_inv_bf_slice(self, vals: &mut [u64], prefix: &mut [u64]) {
        let len = vals.len();
        if len == 0 {
            return;
        }
        let mut acc = self.r1;
        for i in 0..len {
            prefix[i] = acc;
            let v = vals[i];
            let zmask = ((v == 0) as u64).wrapping_neg();
            let safe = (self.r1 & zmask) | (v & !zmask);
            acc = self.mul_bf(acc, safe);
        }
        let mut inv_acc = self.inv_mont(acc);
        for i in (0..len).rev() {
            let orig = vals[i];
            let zmask = ((orig == 0) as u64).wrapping_neg();
            let safe = (self.r1 & zmask) | (orig & !zmask);
            let res = self.mul_bf(inv_acc, prefix[i]);
            vals[i] = res & !zmask;
            inv_acc = self.mul_bf(inv_acc, safe);
        }
    }

    /// Branching `W`-lane Montgomery simultaneous inversion over a compact slice.
    #[inline]
    pub fn batch_inv_br_slice(self, vals: &mut [u64], prefix: &mut [u64]) {
        let len = vals.len();
        if len == 0 {
            return;
        }
        let mut acc = self.r1;
        for i in 0..len {
            prefix[i] = acc;
            if vals[i] != 0 {
                acc = self.mul_br(acc, vals[i]);
            }
        }
        let mut inv_acc = self.inv_mont(acc);
        for i in (0..len).rev() {
            let orig = vals[i];
            if orig != 0 {
                vals[i] = self.mul_br(inv_acc, prefix[i]);
                inv_acc = self.mul_br(inv_acc, orig);
            } else {
                vals[i] = 0;
            }
        }
    }
}

/// Affine point on `E(F_p): y^2 = x^3 + ax + b` stored in Montgomery coordinates.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct PtFp {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl PtFp {
    pub const INF: PtFp = PtFp {
        x: 0,
        y: 0,
        inf: true,
    };

    #[inline]
    pub fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp64 {
    pub f: MontFp64,
    pub a_m: u64,
    pub b_m: u64,
    pub order: u64,
    pub gen: PtFp,
}

impl CurveFp64 {
    pub fn new(p: u64, a: u64, b: u64, order: u64, gx: u64, gy: u64) -> Self {
        let f = MontFp64::new(p);
        let c = Self {
            f,
            a_m: f.to_mont(a),
            b_m: f.to_mont(b),
            order,
            gen: PtFp::new(f.to_mont(gx), f.to_mont(gy)),
        };
        assert!(c.on_curve(c.gen), "generator not on prime curve p={p}");
        assert!(c.scalar_mul(c.gen, order).inf, "prime order mismatch p={p}");
        c
    }

    #[inline]
    pub fn on_curve(self, pt: PtFp) -> bool {
        if pt.inf {
            return true;
        }
        let y2 = self.f.sqr_bf(pt.y);
        let x2 = self.f.sqr_bf(pt.x);
        let x3 = self.f.mul_bf(x2, pt.x);
        let ax = self.f.mul_bf(self.a_m, pt.x);
        let rhs = self.f.add_bf(self.f.add_bf(x3, ax), self.b_m);
        y2 == rhs
    }

    pub fn add(self, p: PtFp, q: PtFp) -> PtFp {
        if p.inf {
            return q;
        }
        if q.inf {
            return p;
        }
        if p.x == q.x {
            if p.y != q.y || p.y == 0 {
                return PtFp::INF;
            }
            let x2 = self.f.sqr_bf(p.x);
            let num = self.f.add_bf(self.f.add_bf(self.f.add_bf(x2, x2), x2), self.a_m);
            let den = self.f.add_bf(p.y, p.y);
            let lam = self.f.mul_bf(num, self.f.inv_mont(den));
            let x3 = self.f.sub_bf(self.f.sub_bf(self.f.sqr_bf(lam), p.x), p.x);
            let y3 = self.f.sub_bf(self.f.mul_bf(lam, self.f.sub_bf(p.x, x3)), p.y);
            return PtFp::new(x3, y3);
        }
        let dx = self.f.sub_bf(q.x, p.x);
        let dy = self.f.sub_bf(q.y, p.y);
        let lam = self.f.mul_bf(dy, self.f.inv_mont(dx));
        let x3 = self.f.sub_bf(self.f.sub_bf(self.f.sqr_bf(lam), p.x), q.x);
        let y3 = self.f.sub_bf(self.f.mul_bf(lam, self.f.sub_bf(p.x, x3)), p.y);
        PtFp::new(x3, y3)
    }

    pub fn scalar_mul(self, mut base: PtFp, mut k: u64) -> PtFp {
        let mut acc = PtFp::INF;
        while k != 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }
}
