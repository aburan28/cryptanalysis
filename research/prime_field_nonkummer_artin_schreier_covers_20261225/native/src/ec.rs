#![forbid(unsafe_code)]

//! General odd-characteristic elliptic curve arithmetic `y^2 = x^3 + a2*x^2 + a4*x + a6`
//! over both prime fields `F_p` and finite extension fields `F_q = F_{p^n}`,
//! including exact operation accounting (`OpCounter`), `W = 16` batched Montgomery
//! inversion, `2`-torsion & `3`-torsion (`E[3]` flex-point) finders, and curve generation.

use crate::field::{
    factor_u64, fp_add, fp_inv, fp_mul, fp_neg, fp_pow, fp_sqr, fp_sqrt, fp_sub, is_prime_u64,
    FqCtx, FqElem, SplitMix64,
};

pub const INV_WEIGHT_OPS30: u64 = 30;

#[derive(Clone, Copy, Default, Debug)]
pub struct OpCounter {
    pub group_ops: u64,
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fp_mul + self.fp_sqr + INV_WEIGHT_OPS30 * self.fp_inv
    }
}

// ============================================================================
// Fast Prime-Field Short Weierstrass Curve E(F_p): y^2 = x^3 + a*x + b (p > 3)
// ============================================================================

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum FpPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct FpCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: FpPoint,
}

impl FpCurve {
    pub fn is_on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Inf => true,
            FpPoint::Aff(x, y) => {
                let lhs = fp_sqr(y, self.p);
                let rhs = fp_add(
                    fp_add(fp_mul(fp_sqr(x, self.p), x, self.p), fp_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Aff(x, y) => FpPoint::Aff(x, fp_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: FpPoint, p2: FpPoint, ops: &mut OpCounter) -> FpPoint {
        ops.group_ops += 1;
        match (p1, p2) {
            (FpPoint::Inf, q) | (q, FpPoint::Inf) => q,
            (FpPoint::Aff(x1, y1), FpPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == fp_neg(y2, self.p) {
                        return FpPoint::Inf;
                    }
                    let num = fp_add(fp_mul(3, fp_sqr(x1, self.p), self.p), self.a, self.p);
                    let den = fp_add(y1, y1, self.p);
                    ops.fp_sqr += 1;
                    ops.fp_mul += 1;
                    ops.fp_inv += 1;
                    let lam = fp_mul(num, fp_inv(den, self.p), self.p);
                    ops.fp_mul += 1;
                    let x3 = fp_sub(fp_sub(fp_sqr(lam, self.p), x1, self.p), x2, self.p);
                    ops.fp_sqr += 1;
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p), y1, self.p);
                    ops.fp_mul += 1;
                    FpPoint::Aff(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, self.p);
                    let den = fp_sub(x2, x1, self.p);
                    ops.fp_inv += 1;
                    let lam = fp_mul(num, fp_inv(den, self.p), self.p);
                    ops.fp_mul += 1;
                    let x3 = fp_sub(fp_sub(fp_sqr(lam, self.p), x1, self.p), x2, self.p);
                    ops.fp_sqr += 1;
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p), y1, self.p);
                    ops.fp_mul += 1;
                    FpPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: FpPoint, ops: &mut OpCounter) -> FpPoint {
        let mut acc = FpPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }

    /// Batched Montgomery-inversion addition for `W` parallel lanes.
    pub fn batch_add(&self, pts: &mut [FpPoint], steps: &[FpPoint], ops: &mut OpCounter) {
        let w = pts.len();
        debug_assert_eq!(w, steps.len());
        let mut dens = Vec::with_capacity(w);
        let mut lanes = Vec::with_capacity(w);
        for i in 0..w {
            match (pts[i], steps[i]) {
                (FpPoint::Inf, q) => {
                    pts[i] = q;
                    ops.group_ops += 1;
                }
                (_, FpPoint::Inf) => {
                    ops.group_ops += 1;
                }
                (FpPoint::Aff(x1, _), FpPoint::Aff(x2, _)) => {
                    if x1 == x2 {
                        pts[i] = self.add(pts[i], steps[i], ops);
                    } else {
                        dens.push(fp_sub(x2, x1, self.p));
                        lanes.push(i);
                    }
                }
            }
        }
        if lanes.is_empty() {
            return;
        }
        let m = lanes.len();
        let mut prefix = vec![0u64; m];
        prefix[0] = dens[0];
        for j in 1..m {
            prefix[j] = fp_mul(prefix[j - 1], dens[j], self.p);
            ops.fp_mul += 1;
        }
        let mut inv_all = fp_inv(prefix[m - 1], self.p);
        ops.fp_inv += 1;
        let mut invs = vec![0u64; m];
        for j in (1..m).rev() {
            invs[j] = fp_mul(inv_all, prefix[j - 1], self.p);
            inv_all = fp_mul(inv_all, dens[j], self.p);
            ops.fp_mul += 2;
        }
        invs[0] = inv_all;
        for (j, &lane) in lanes.iter().enumerate() {
            if let (FpPoint::Aff(x1, y1), FpPoint::Aff(x2, y2)) = (pts[lane], steps[lane]) {
                let lam = fp_mul(fp_sub(y2, y1, self.p), invs[j], self.p);
                let x3 = fp_sub(fp_sub(fp_sqr(lam, self.p), x1, self.p), x2, self.p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p), y1, self.p);
                ops.fp_mul += 2;
                ops.fp_sqr += 1;
                ops.group_ops += 1;
                pts[lane] = FpPoint::Aff(x3, y3);
            }
        }
    }

    /// Count `#E(F_p)` using a precomputed quadratic-character table `leg_tbl[v]` in `{-1, 0, 1}`
    /// (`O(p)` table lookups, zero modular exponentiations!).
    pub fn count_points_fp_with_table(p: u64, a: u64, b: u64, leg_tbl: &[i8]) -> u64 {
        let mut count = 1u64; // O
        for x in 0..p {
            let rhs = fp_add(
                fp_add(fp_mul(fp_sqr(x, p), x, p), fp_mul(a, x, p), p),
                b,
                p,
            );
            let leg = leg_tbl[rhs as usize];
            if leg == 0 {
                count += 1;
            } else if leg == 1 {
                count += 2;
            }
        }
        count
    }

    pub fn build_legendre_table(p: u64) -> Vec<i8> {
        let mut tbl = vec![-1i8; p as usize];
        tbl[0] = 0;
        for y in 1..=((p - 1) / 2) {
            let sq = ((y as u128 * y as u128) % p as u128) as usize;
            tbl[sq] = 1;
        }
        tbl
    }

    pub fn j_invariant(p: u64, a: u64, b: u64) -> Option<u64> {
        let a3 = fp_mul(fp_sqr(a, p), a, p);
        let b2 = fp_sqr(b, p);
        let disc = fp_add(fp_mul(4, a3, p), fp_mul(27, b2, p), p);
        if disc == 0 {
            return None;
        }
        let num = fp_mul(1728 % p, fp_mul(4, a3, p), p);
        Some(fp_mul(num, fp_inv(disc, p), p))
    }

    /// Deterministically generate an ordinary prime-order curve with `p == 1 (mod 3)`
    /// and `2^{bits - 1} < order < 2^{bits}` (excluding `j = 0, 1728`).
    pub fn generate_prime_order_mod3(bits: u32, rng: &mut SplitMix64) -> Self {
        let lo = (1u64 << (bits - 1)) + 1;
        let hi = (1u64 << bits) - 1;
        let mut ops = OpCounter::default();
        for _ in 0..500_000 {
            let cand_p = lo + (rng.next_u64() % (hi - lo));
            let p = cand_p | 1;
            if p % 3 != 1 || p <= 7 || !is_prime_u64(p) {
                continue;
            }
            let leg_tbl = Self::build_legendre_table(p);
            for _ in 0..24 {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                let Some(j) = Self::j_invariant(p, a, b) else {
                    continue;
                };
                if j == 0 || j == 1728 % p {
                    continue;
                }
                let order = Self::count_points_fp_with_table(p, a, b, &leg_tbl);
                if order <= lo || order >= hi || order == p || !is_prime_u64(order) {
                    continue;
                }
                // Find generator
                let tmp = Self {
                    p,
                    a,
                    b,
                    order,
                    gen: FpPoint::Inf,
                };
                for x in 0..p {
                    let rhs = fp_add(fp_add(fp_mul(fp_sqr(x, p), x, p), fp_mul(a, x, p), p), b, p);
                    if let Some(y) = fp_sqrt(rhs, p) {
                        if y != 0 {
                            let pt = FpPoint::Aff(x, y);
                            if tmp.scalar_mul(order, pt, &mut ops) == FpPoint::Inf {
                                return Self {
                                    p,
                                    a,
                                    b,
                                    order,
                                    gen: pt,
                                };
                            }
                        }
                    }
                }
            }
        }
        panic!("failed to generate prime-order curve with p == 1 mod 3 at {bits} bits");
    }

    /// Find an ordinary non-flex tangent point `P0 = (x0, y0)` (`y0 != 0`, `3 P0 != O`)
    /// so `f(x, y) = y - y0 - m*(x - x0) in L(3O)` has `div(f) = 2 P0 + P2 - 3 O` (`R = 2`, `g = 3`).
    pub fn find_ordinary_tangent_line(&self) -> (u64, u64, u64, u64) {
        let mut ops = OpCounter::default();
        for x0 in 1..self.p {
            let rhs = fp_add(
                fp_add(fp_mul(fp_sqr(x0, self.p), x0, self.p), fp_mul(self.a, x0, self.p), self.p),
                self.b,
                self.p,
            );
            let Some(y0) = fp_sqrt(rhs, self.p) else {
                continue;
            };
            if y0 == 0 {
                continue;
            }
            let p0 = FpPoint::Aff(x0, y0);
            let p3 = self.scalar_mul(3, p0, &mut ops);
            if p3 == FpPoint::Inf {
                continue;
            }
            let m = fp_mul(
                fp_add(fp_mul(3, fp_sqr(x0, self.p), self.p), self.a, self.p),
                fp_inv(fp_add(y0, y0, self.p), self.p),
                self.p,
            );
            // Line f(x, y) = y + c1*x + c0 where c1 = -m, c0 = m*x0 - y0
            let c1 = fp_neg(m, self.p);
            let c0 = fp_sub(fp_mul(m, x0, self.p), y0, self.p);
            return (x0, y0, c1, c0);
        }
        panic!("no ordinary tangent point found on curve");
    }

    /// Cube roots of unity in F_p (`p == 1 mod 3`).
    pub fn cube_root_of_unity(&self) -> u64 {
        assert_eq!(self.p % 3, 1);
        for g in 2..self.p {
            let z = fp_pow(g, (self.p - 1) / 3, self.p);
            if z != 1 {
                return z;
            }
        }
        panic!("no cube root of unity in F_p");
    }

    /// Find all cube roots of `v` in `F_p` (`p == 1 mod 3`, `v != 0`) if `v` is a cube.
    pub fn cube_roots(&self, v: u64) -> Vec<u64> {
        let v = v % self.p;
        if v == 0 {
            return vec![0];
        }
        if fp_pow(v, (self.p - 1) / 3, self.p) != 1 {
            return Vec::new();
        }
        // Adleman-Manders-Miller / Tonelli-Shanks for r = 3
        let mut s = 0u32;
        let mut t = self.p - 1;
        while t.is_multiple_of(3) {
            t /= 3;
            s += 1;
        }
        let zeta = self.cube_root_of_unity();
        let mut r = if t % 3 == 1 {
            fp_pow(v, (2 * t + 1) / 3, self.p)
        } else {
            fp_pow(v, (t + 1) / 3, self.p)
        };
        // Invariant: r^3 * cur_h == v (mod p), and cur_h^{3^{s-1}} == 1.
        let mut cur_h = fp_mul(v, fp_inv(fp_pow(r, 3, self.p), self.p), self.p);
        if cur_h != 1 {
            let mut non_res = 2u64;
            for cand in 2..self.p {
                if fp_pow(cand, (self.p - 1) / 3, self.p) != 1 {
                    non_res = cand;
                    break;
                }
            }
            let mut cur_c = fp_pow(non_res, t, self.p);
            let mut cur_s = s;
            for _ in 0..64 {
                if cur_h == 1 {
                    break;
                }
                let mut j = 1u32;
                let mut tmp = fp_pow(cur_h, 3, self.p);
                while j < cur_s && tmp != 1 {
                    tmp = fp_pow(tmp, 3, self.p);
                    j += 1;
                }
                let shift = cur_s - j;
                let b = fp_pow(cur_c, 3u64.pow(shift - 1), self.p);
                let b3 = fp_pow(b, 3, self.p);
                let cand1 = fp_mul(cur_h, fp_inv(b3, self.p), self.p);
                if fp_pow(cand1, 3u64.pow(j - 1), self.p) == 1 {
                    r = fp_mul(r, b, self.p);
                    cur_h = cand1;
                } else {
                    let b2 = fp_sqr(b, self.p);
                    let b6 = fp_sqr(b3, self.p);
                    r = fp_mul(r, b2, self.p);
                    cur_h = fp_mul(cur_h, fp_inv(b6, self.p), self.p);
                }
                cur_c = b3;
                cur_s = j;
            }
        }
        debug_assert_eq!(fp_pow(r, 3, self.p), v, "cube_roots verification failed");
        vec![r, fp_mul(r, zeta, self.p), fp_mul(r, fp_sqr(zeta, self.p), self.p)]
    }
}

// ============================================================================
// General Odd-Characteristic Elliptic Curve E(F_q):
//   y^2 = x^3 + a2*x^2 + a4*x + a6   (valid for ALL odd p >= 3, including p = 3!)
// ============================================================================

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum FqPoint {
    Inf,
    Aff(FqElem, FqElem),
}

#[derive(Clone, Debug)]
pub struct FqCurve {
    pub ctx: FqCtx,
    pub a2: FqElem,
    pub a4: FqElem,
    pub a6: FqElem,
}

impl FqCurve {
    pub fn new(ctx: FqCtx, a2: FqElem, a4: FqElem, a6: FqElem) -> Self {
        Self { ctx, a2, a4, a6 }
    }

    pub fn rhs(&self, x: &FqElem) -> FqElem {
        let x2 = self.ctx.sqr(x);
        let x3 = self.ctx.mul(&x2, x);
        let t2 = self.ctx.mul(&self.a2, &x2);
        let t4 = self.ctx.mul(&self.a4, x);
        self.ctx
            .add(&self.ctx.add(&self.ctx.add(&x3, &t2), &t4), &self.a6)
    }

    pub fn is_smooth(&self) -> bool {
        // b2 = 4*a2, b4 = 2*a4, b6 = 4*a6, b8 = 4*a2*a6 - a4^2
        // Delta = -b2^2*b8 - 8*b4^3 - 27*b6^2 + 9*b2*b4*b6
        let c = &self.ctx;
        let b2 = c.mul(&c.from_fp(4), &self.a2);
        let b4 = c.mul(&c.from_fp(2), &self.a4);
        let b6 = c.mul(&c.from_fp(4), &self.a6);
        let b8 = c.sub(
            &c.mul(&c.from_fp(4), &c.mul(&self.a2, &self.a6)),
            &c.sqr(&self.a4),
        );
        let t1 = c.neg(&c.mul(&c.sqr(&b2), &b8));
        let t2 = c.neg(&c.mul(&c.from_fp(8), &c.mul(&c.sqr(&b4), &b4)));
        let t3 = c.neg(&c.mul(&c.from_fp(27 % c.p), &c.sqr(&b6)));
        let t4 = c.mul(&c.from_fp(9 % c.p), &c.mul(&b2, &c.mul(&b4, &b6)));
        let disc = c.add(&c.add(&t1, &t2), &c.add(&t3, &t4));
        !disc.is_zero()
    }

    pub fn j_invariant(&self) -> Option<FqElem> {
        let c = &self.ctx;
        let b2 = c.mul(&c.from_fp(4), &self.a2);
        let b4 = c.mul(&c.from_fp(2), &self.a4);
        let b6 = c.mul(&c.from_fp(4), &self.a6);
        let b8 = c.sub(
            &c.mul(&c.from_fp(4), &c.mul(&self.a2, &self.a6)),
            &c.sqr(&self.a4),
        );
        let t1 = c.neg(&c.mul(&c.sqr(&b2), &b8));
        let t2 = c.neg(&c.mul(&c.from_fp(8), &c.mul(&c.sqr(&b4), &b4)));
        let t3 = c.neg(&c.mul(&c.from_fp(27 % c.p), &c.sqr(&b6)));
        let t4 = c.mul(&c.from_fp(9 % c.p), &c.mul(&b2, &c.mul(&b4, &b6)));
        let disc = c.add(&c.add(&t1, &t2), &c.add(&t3, &t4));
        if disc.is_zero() {
            return None;
        }
        let c4 = c.sub(&c.sqr(&b2), &c.mul(&c.from_fp(24 % c.p), &b4));
        let c4_3 = c.mul(&c.sqr(&c4), &c4);
        Some(c.mul(&c4_3, &c.inv(&disc)))
    }

    pub fn is_on_curve(&self, pt: FqPoint) -> bool {
        match pt {
            FqPoint::Inf => true,
            FqPoint::Aff(x, y) => self.ctx.sqr(&y) == self.rhs(&x),
        }
    }

    pub fn neg(&self, pt: FqPoint) -> FqPoint {
        match pt {
            FqPoint::Inf => FqPoint::Inf,
            FqPoint::Aff(x, y) => FqPoint::Aff(x, self.ctx.neg(&y)),
        }
    }

    pub fn add(&self, p1: FqPoint, p2: FqPoint, ops: &mut OpCounter) -> FqPoint {
        ops.group_ops += 1;
        let c = &self.ctx;
        match (p1, p2) {
            (FqPoint::Inf, q) | (q, FqPoint::Inf) => q,
            (FqPoint::Aff(x1, y1), FqPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == c.neg(&y2) {
                        return FqPoint::Inf;
                    }
                    // lam = (3 x1^2 + 2 a2 x1 + a4) / (2 y1)
                    let x1_2 = c.sqr(&x1);
                    let t1 = c.mul(&c.from_fp(3 % c.p), &x1_2);
                    let t2 = c.mul(&c.from_fp(2), &c.mul(&self.a2, &x1));
                    let num = c.add(&c.add(&t1, &t2), &self.a4);
                    let den = c.add(&y1, &y1);
                    ops.fp_sqr += 1;
                    ops.fp_mul += 2;
                    ops.fp_inv += 1;
                    let lam = c.mul(&num, &c.inv(&den));
                    ops.fp_mul += 1;
                    let x3 = c.sub(&c.sub(&c.sub(&c.sqr(&lam), &self.a2), &x1), &x2);
                    ops.fp_sqr += 1;
                    let y3 = c.sub(&c.mul(&lam, &c.sub(&x1, &x3)), &y1);
                    ops.fp_mul += 1;
                    FqPoint::Aff(x3, y3)
                } else {
                    let num = c.sub(&y2, &y1);
                    let den = c.sub(&x2, &x1);
                    ops.fp_inv += 1;
                    let lam = c.mul(&num, &c.inv(&den));
                    ops.fp_mul += 1;
                    let x3 = c.sub(&c.sub(&c.sub(&c.sqr(&lam), &self.a2), &x1), &x2);
                    ops.fp_sqr += 1;
                    let y3 = c.sub(&c.mul(&lam, &c.sub(&x1, &x3)), &y1);
                    ops.fp_mul += 1;
                    FqPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: FqPoint, ops: &mut OpCounter) -> FqPoint {
        let mut acc = FqPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }

    pub fn batch_add(&self, pts: &mut [FqPoint], steps: &[FqPoint], ops: &mut OpCounter) {
        let w = pts.len();
        let c = &self.ctx;
        let mut dens = Vec::with_capacity(w);
        let mut lanes = Vec::with_capacity(w);
        for i in 0..w {
            match (pts[i], steps[i]) {
                (FqPoint::Inf, q) => {
                    pts[i] = q;
                    ops.group_ops += 1;
                }
                (_, FqPoint::Inf) => {
                    ops.group_ops += 1;
                }
                (FqPoint::Aff(x1, _), FqPoint::Aff(x2, _)) => {
                    if x1 == x2 {
                        pts[i] = self.add(pts[i], steps[i], ops);
                    } else {
                        dens.push(c.sub(&x2, &x1));
                        lanes.push(i);
                    }
                }
            }
        }
        if lanes.is_empty() {
            return;
        }
        let m = lanes.len();
        let mut prefix = vec![c.zero(); m];
        prefix[0] = dens[0];
        for j in 1..m {
            prefix[j] = c.mul(&prefix[j - 1], &dens[j]);
            ops.fp_mul += 1;
        }
        let mut inv_all = c.inv(&prefix[m - 1]);
        ops.fp_inv += 1;
        let mut invs = vec![c.zero(); m];
        for j in (1..m).rev() {
            invs[j] = c.mul(&inv_all, &prefix[j - 1]);
            inv_all = c.mul(&inv_all, &dens[j]);
            ops.fp_mul += 2;
        }
        invs[0] = inv_all;
        for (j, &lane) in lanes.iter().enumerate() {
            if let (FqPoint::Aff(x1, y1), FqPoint::Aff(x2, y2)) = (pts[lane], steps[lane]) {
                let lam = c.mul(&c.sub(&y2, &y1), &invs[j]);
                let x3 = c.sub(&c.sub(&c.sub(&c.sqr(&lam), &self.a2), &x1), &x2);
                let y3 = c.sub(&c.mul(&lam, &c.sub(&x1, &x3)), &y1);
                ops.fp_mul += 2;
                ops.fp_sqr += 1;
                ops.group_ops += 1;
                pts[lane] = FqPoint::Aff(x3, y3);
            }
        }
    }

    pub fn enumerate_points(&self) -> Vec<FqPoint> {
        let q = self.ctx.q as usize;
        let mut sq_map: Vec<Vec<FqElem>> = vec![Vec::new(); q];
        for idx in 0..self.ctx.q {
            let y = self.ctx.from_index(idx);
            let y2 = self.ctx.sqr(&y);
            sq_map[self.ctx.to_index(&y2)].push(y);
        }
        let mut pts = Vec::with_capacity(q + 32);
        pts.push(FqPoint::Inf);
        for idx in 0..self.ctx.q {
            let x = self.ctx.from_index(idx);
            let rhs = self.rhs(&x);
            for &y in &sq_map[self.ctx.to_index(&rhs)] {
                pts.push(FqPoint::Aff(x, y));
            }
        }
        pts
    }

    pub fn order(&self) -> u64 {
        self.enumerate_points().len() as u64
    }

    pub fn trace(&self) -> i128 {
        self.ctx.q as i128 + 1 - self.order() as i128
    }

    pub fn l_poly(&self) -> Vec<i128> {
        vec![1, -self.trace(), self.ctx.q as i128]
    }

    /// Find a rational 2-torsion point `(x0, 0)` on `E(F_q)`, if one exists.
    pub fn find_two_torsion(&self) -> Option<FqElem> {
        for idx in 0..self.ctx.q {
            let x = self.ctx.from_index(idx);
            if self.rhs(&x).is_zero() {
                return Some(x);
            }
        }
        None
    }

    /// Find a rational 3-torsion flex point `(x0, y0)` (`3*P = O`, `P != O`) on `E(F_q)`, if one exists.
    pub fn find_three_torsion(&self) -> Option<(FqElem, FqElem)> {
        let mut ops = OpCounter::default();
        for pt in self.enumerate_points() {
            if let FqPoint::Aff(x, y) = pt {
                if !y.is_zero() && self.scalar_mul(3, pt, &mut ops) == FqPoint::Inf {
                    return Some((x, y));
                }
            }
        }
        None
    }

    /// Find an ordinary tangent point `(x0, y0)` (`2*P != O`, `3*P != O`).
    pub fn find_ordinary_tangent(&self) -> Option<(FqElem, FqElem)> {
        let mut ops = OpCounter::default();
        for pt in self.enumerate_points() {
            if let FqPoint::Aff(x, y) = pt {
                if !y.is_zero() && self.scalar_mul(3, pt, &mut ops) != FqPoint::Inf {
                    return Some((x, y));
                }
            }
        }
        None
    }

    /// Tangent line coefficients `(c1, c0)` for `f(x, y) = y + c1*x + c0` tangent to `E` at `(x0, y0)`.
    pub fn tangent_line(&self, x0: &FqElem, y0: &FqElem) -> (FqElem, FqElem) {
        let c = &self.ctx;
        let num = c.add(
            &c.add(
                &c.mul(&c.from_fp(3 % c.p), &c.sqr(x0)),
                &c.mul(&c.from_fp(2), &c.mul(&self.a2, x0)),
            ),
            &self.a4,
        );
        let den = c.add(y0, y0);
        let m = c.mul(&num, &c.inv(&den));
        let c1 = c.neg(&m);
        let c0 = c.sub(&c.mul(&m, x0), y0);
        (c1, c0)
    }

    /// Find largest prime subgroup `(r, generator)` of `E(F_q)` (handles non-cyclic `r`-Sylow!).
    pub fn largest_prime_subgroup(&self) -> (u64, FqPoint) {
        let pts = self.enumerate_points();
        let ord = pts.len() as u64;
        let facs = factor_u64(ord);
        let r = facs.iter().map(|&(pr, _)| pr).max().unwrap_or(1);
        let mut cof = ord;
        while cof.is_multiple_of(r) {
            cof /= r;
        }
        let mut ops = OpCounter::default();
        for &pt in &pts {
            if pt == FqPoint::Inf {
                continue;
            }
            let mut g = self.scalar_mul(cof, pt, &mut ops);
            if g == FqPoint::Inf {
                continue;
            }
            for _ in 0..32 {
                let next = self.scalar_mul(r, g, &mut ops);
                if next == FqPoint::Inf {
                    return (r, g);
                }
                g = next;
            }
        }
        panic!("no generator found for largest prime subgroup of order {r}");
    }
}
