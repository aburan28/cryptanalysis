//! Panel 2: Live Positive Control B — Exact ell-Adic Tate Curve Uniformization E_q(Z/ell^k Z)
//! and O(1) Tropical Valuation / Neron Component-Group Homomorphism v_ell: E_q -> Z / n Z.
//!
//! Uses Silverman ATAEC Ch. V, Thm 3.1:
//!   E_q : Y^2 + X Y = X^3 + a_4(q) X + a_6(q),  q = c * ell^n,  ell >= 5 prime,  k = 2n + 4.
//!   s_1(q) = sum_{m>=1} m q^m / (1 - q^m)
//!   s_3(q) = sum_{m>=1} m^3 q^m / (1 - q^m)
//!   s_5(q) = sum_{m>=1} m^5 q^m / (1 - q^m)
//!   a_4(q) = -5 s_3(q),   a_6(q) = -(5 s_3(q) + 7 s_5(q)) / 12.
//!   X(u, q) = sum_{m in Z} q^m u / (1 - q^m u)^2 - 2 s_1(q)
//!   Y(u, q) = sum_{m in Z} (q^m u)^2 / (1 - q^m u)^3 + s_1(q).

use crate::field::{mod_add, mod_inv, mod_mul, mod_neg, mod_sub, Rng};

/// Ring arithmetic modulo ell^k (for ell in {5, 7, 11, 13}, k <= 14 -> ell^k < 2^52).
#[derive(Clone, Copy, Debug)]
pub struct PadicCtx {
    pub ell: u64,
    pub k: u32,
    pub modulus: u64,
}

impl PadicCtx {
    pub fn new(ell: u64, k: u32) -> Self {
        let mut modulus = 1u64;
        for _ in 0..k {
            modulus = modulus.checked_mul(ell).expect("ell^k fits in u64");
        }
        Self { ell, k, modulus }
    }

    pub fn pow_ell(&self, e: u32) -> u64 {
        let mut r = 1u64;
        for _ in 0..e {
            r *= self.ell;
        }
        r
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        mod_add(a, b, self.modulus)
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        mod_sub(a, b, self.modulus)
    }

    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        mod_neg(a, self.modulus)
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        mod_mul(a, b, self.modulus)
    }

    pub fn inv(&self, a: u64) -> Option<u64> {
        mod_inv(a, self.modulus)
    }

    pub fn val(&self, mut a: u64) -> u32 {
        a %= self.modulus;
        if a == 0 {
            return self.k;
        }
        let mut v = 0u32;
        while a.is_multiple_of(self.ell) {
            a /= self.ell;
            v += 1;
        }
        v
    }
}

/// Element of Q_ell represented as ell^val * unit (with gcd(unit, ell) == 1) mod ell^k.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Qp {
    Zero,
    NonZero { val: i32, unit: u64 },
}

impl Qp {
    pub fn from_z(ctx: &PadicCtx, mut x: u64) -> Self {
        x %= ctx.modulus;
        if x == 0 {
            return Qp::Zero;
        }
        let mut v = 0i32;
        while x.is_multiple_of(ctx.ell) {
            x /= ctx.ell;
            v += 1;
        }
        Qp::NonZero { val: v, unit: x }
    }

    pub fn from_i64(ctx: &PadicCtx, x: i64) -> Self {
        let m = ctx.modulus as i128;
        let r = (((x as i128) % m) + m) % m;
        Self::from_z(ctx, r as u64)
    }

    pub fn from_val_unit(ctx: &PadicCtx, val: i32, unit: u64) -> Self {
        let u = unit % ctx.modulus;
        assert!(!u.is_multiple_of(ctx.ell), "unit must be coprime to ell");
        Qp::NonZero { val, unit: u }
    }

    pub fn val(&self, ctx: &PadicCtx) -> i32 {
        match *self {
            Qp::Zero => ctx.k as i32,
            Qp::NonZero { val, .. } => val,
        }
    }

    pub fn neg(&self, ctx: &PadicCtx) -> Self {
        match *self {
            Qp::Zero => Qp::Zero,
            Qp::NonZero { val, unit } => Qp::NonZero {
                val,
                unit: ctx.neg(unit),
            },
        }
    }

    pub fn mul(&self, other: Self, ctx: &PadicCtx) -> Self {
        match (*self, other) {
            (Qp::Zero, _) | (_, Qp::Zero) => Qp::Zero,
            (Qp::NonZero { val: v1, unit: u1 }, Qp::NonZero { val: v2, unit: u2 }) => {
                Qp::NonZero {
                    val: v1 + v2,
                    unit: ctx.mul(u1, u2),
                }
            }
        }
    }

    pub fn inv(&self, ctx: &PadicCtx) -> Self {
        match *self {
            Qp::Zero => panic!("division by zero in Q_ell"),
            Qp::NonZero { val, unit } => Qp::NonZero {
                val: -val,
                unit: ctx.inv(unit).expect("unit is invertible mod ell^k"),
            },
        }
    }

    pub fn div(&self, other: Self, ctx: &PadicCtx) -> Self {
        self.mul(other.inv(ctx), ctx)
    }

    pub fn add(&self, other: Self, ctx: &PadicCtx) -> Self {
        match (*self, other) {
            (Qp::Zero, b) => b,
            (a, Qp::Zero) => a,
            (Qp::NonZero { val: v1, unit: u1 }, Qp::NonZero { val: v2, unit: u2 }) => {
                if v1 < v2 {
                    let diff = (v2 - v1) as u32;
                    if diff >= ctx.k {
                        return Qp::NonZero { val: v1, unit: u1 };
                    }
                    let shift = ctx.pow_ell(diff);
                    let sum = ctx.add(u1, ctx.mul(u2, shift));
                    if sum == 0 {
                        Qp::Zero
                    } else {
                        Qp::NonZero { val: v1, unit: sum }
                    }
                } else if v2 < v1 {
                    other.add(*self, ctx)
                } else {
                    let sum = ctx.add(u1, u2);
                    if sum == 0 {
                        return Qp::Zero;
                    }
                    let mut v = v1;
                    let mut u = sum;
                    while u.is_multiple_of(ctx.ell) {
                        u /= ctx.ell;
                        v += 1;
                    }
                    Qp::NonZero { val: v, unit: u }
                }
            }
        }
    }

    pub fn sub(&self, other: Self, ctx: &PadicCtx) -> Self {
        self.add(other.neg(ctx), ctx)
    }

    /// Convert integral Q_ell element (val >= 0) to residue mod ell^k.
    pub fn to_mod_ell_k(&self, ctx: &PadicCtx) -> Option<u64> {
        match *self {
            Qp::Zero => Some(0),
            Qp::NonZero { val, unit } => {
                if val < 0 {
                    None
                } else if (val as u32) >= ctx.k {
                    Some(0)
                } else {
                    Some(ctx.mul(unit, ctx.pow_ell(val as u32)))
                }
            }
        }
    }

    /// Check equality modulo ell^prec_digits (i.e. v_ell(self - other) >= prec_digits).
    pub fn eq_mod_pow(&self, other: Self, ctx: &PadicCtx, prec_digits: i32) -> bool {
        let diff = self.sub(other, ctx);
        match diff {
            Qp::Zero => true,
            Qp::NonZero { val, .. } => val >= prec_digits,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub enum TatePoint {
    Inf,
    Affine(Qp, Qp),
}

#[derive(Clone, Copy, Debug)]
pub struct TateCurve {
    pub ctx: PadicCtx,
    pub n: u32,
    pub c: u64,
    pub q: u64,
    pub s1: u64,
    pub s3: u64,
    pub s5: u64,
    pub a4: u64,
    pub a6: u64,
    pub delta_weierstrass: u64,
    pub delta_product: u64,
}

impl TateCurve {
    pub fn new(ell: u64, n: u32, c: u64) -> Self {
        assert!(ell >= 5 && n >= 2 && !c.is_multiple_of(ell));
        let k = 2 * n + 4;
        let ctx = PadicCtx::new(ell, k);
        let q = ctx.mul(c % ctx.modulus, ctx.pow_ell(n));

        let mut s1 = 0u64;
        let mut s3 = 0u64;
        let mut s5 = 0u64;
        let mut qm = q;
        let mut m = 1u64;
        while qm != 0 {
            let denom = ctx.sub(1, qm);
            let inv_d = ctx.inv(denom).expect("1 - q^m is a unit");
            let frac = ctx.mul(qm, inv_d);
            let m1 = m % ctx.modulus;
            let m2 = ctx.mul(m1, m1);
            let m3 = ctx.mul(m2, m1);
            let m5 = ctx.mul(m3, m2);
            s1 = ctx.add(s1, ctx.mul(m1, frac));
            s3 = ctx.add(s3, ctx.mul(m3, frac));
            s5 = ctx.add(s5, ctx.mul(m5, frac));
            qm = ctx.mul(qm, q);
            m += 1;
        }

        // a4 = -5 s3, a6 = -(5 s3 + 7 s5) / 12
        let five_s3 = ctx.mul(5, s3);
        let seven_s5 = ctx.mul(7, s5);
        let a4 = ctx.neg(five_s3);
        let inv12 = ctx.inv(12).expect("ell >= 5 => 12 invertible");
        let a6 = ctx.neg(ctx.mul(ctx.add(five_s3, seven_s5), inv12));

        // Weierstrass discriminant for a1=1, a2=0, a3=0:
        // b2 = 1, b4 = 2 a4, b6 = 4 a6, b8 = a6 - a4^2
        // Delta = -b2^2 b8 - 8 b4^3 - 27 b6^2 + 9 b2 b4 b6
        let b4 = ctx.mul(2, a4);
        let b6 = ctx.mul(4, a6);
        let b8 = ctx.sub(a6, ctx.mul(a4, a4));
        let b4_3 = ctx.mul(ctx.mul(b4, b4), b4);
        let b6_2 = ctx.mul(b6, b6);
        let term1 = ctx.neg(b8);
        let term2 = ctx.neg(ctx.mul(8, b4_3));
        let term3 = ctx.neg(ctx.mul(27, b6_2));
        let term4 = ctx.mul(9, ctx.mul(b4, b6));
        let delta_weierstrass = ctx.add(ctx.add(term1, term2), ctx.add(term3, term4));

        // Product formula Delta = q * prod_{m >= 1} (1 - q^m)^24
        let mut delta_product = q;
        let mut qm2 = q;
        while qm2 != 0 {
            let f = ctx.sub(1, qm2);
            let f2 = ctx.mul(f, f);
            let f4 = ctx.mul(f2, f2);
            let f8 = ctx.mul(f4, f4);
            let f24 = ctx.mul(ctx.mul(f8, f8), f8);
            delta_product = ctx.mul(delta_product, f24);
            qm2 = ctx.mul(qm2, q);
        }

        Self {
            ctx,
            n,
            c,
            q,
            s1,
            s3,
            s5,
            a4,
            a6,
            delta_weierstrass,
            delta_product,
        }
    }

    pub fn q_qp(&self) -> Qp {
        Qp::from_val_unit(&self.ctx, self.n as i32, self.c % self.ctx.modulus)
    }

    /// Normalize u in Q_ell^* into fundamental domain 0 <= v_ell(u) < n using q^Z.
    pub fn normalize_u(&self, u: Qp) -> Qp {
        let Qp::NonZero { mut val, mut unit } = u else {
            panic!("u must be in Q_ell^*");
        };
        let n = self.n as i32;
        let c_inv = self.ctx.inv(self.c % self.ctx.modulus).expect("c unit");
        while val >= n {
            val -= n;
            unit = self.ctx.mul(unit, c_inv);
        }
        while val < 0 {
            val += n;
            unit = self.ctx.mul(unit, self.c % self.ctx.modulus);
        }
        Qp::NonZero { val, unit }
    }

    /// Exact Tate uniformization Phi(u) = (X(u, q), Y(u, q)) in E_q(Q_ell).
    /// Requires u not in q^Z; returns Inf if u == 1 mod ell^k after normalization.
    pub fn uniformize(&self, u_raw: Qp) -> TatePoint {
        let u = self.normalize_u(u_raw);
        let ctx = &self.ctx;
        let one = Qp::from_z(ctx, 1);
        if u.eq_mod_pow(one, ctx, ctx.k as i32) {
            return TatePoint::Inf;
        }
        let q = self.q_qp();

        // m = 0 term: X_0 = u / (1 - u)^2, Y_0 = u^2 / (1 - u)^3
        let d0 = one.sub(u, ctx);
        let d0_2 = d0.mul(d0, ctx);
        let d0_3 = d0_2.mul(d0, ctx);
        let mut x_sum = u.div(d0_2, ctx);
        let mut y_sum = u.mul(u, ctx).div(d0_3, ctx);

        // Positive m >= 1: t = q^m * u, X += t/(1-t)^2, Y += t^2/(1-t)^3
        let mut t_pos = q.mul(u, ctx);
        while t_pos.val(ctx) < (ctx.k as i32) {
            let d = one.sub(t_pos, ctx);
            let d2 = d.mul(d, ctx);
            let d3 = d2.mul(d, ctx);
            x_sum = x_sum.add(t_pos.div(d2, ctx), ctx);
            y_sum = y_sum.add(t_pos.mul(t_pos, ctx).div(d3, ctx), ctx);
            t_pos = t_pos.mul(q, ctx);
        }

        // Negative m = -r <= -1: t = q^r / u, X += t/(1-t)^2, Y -= t/(1-t)^3
        let mut t_neg = q.div(u, ctx);
        while t_neg.val(ctx) < (ctx.k as i32) {
            let d = one.sub(t_neg, ctx);
            let d2 = d.mul(d, ctx);
            let d3 = d2.mul(d, ctx);
            x_sum = x_sum.add(t_neg.div(d2, ctx), ctx);
            y_sum = y_sum.sub(t_neg.div(d3, ctx), ctx);
            t_neg = t_neg.mul(q, ctx);
        }

        let s1_qp = Qp::from_z(ctx, self.s1);
        let two_s1 = s1_qp.add(s1_qp, ctx);
        let x_out = x_sum.sub(two_s1, ctx);
        let y_out = y_sum.add(s1_qp, ctx);
        TatePoint::Affine(x_out, y_out)
    }

    /// Check exact curve equation Y^2 + X Y == X^3 + a4 X + a6 mod ell^prec.
    pub fn satisfies_curve_eq(&self, pt: TatePoint, prec: i32) -> bool {
        let TatePoint::Affine(x, y) = pt else {
            return true;
        };
        let ctx = &self.ctx;
        let a4 = Qp::from_z(ctx, self.a4);
        let a6 = Qp::from_z(ctx, self.a6);
        let lhs = y.mul(y, ctx).add(x.mul(y, ctx), ctx);
        let x2 = x.mul(x, ctx);
        let rhs = x2.mul(x, ctx).add(a4.mul(x, ctx), ctx).add(a6, ctx);
        lhs.eq_mod_pow(rhs, ctx, prec)
    }

    /// Exact chord-and-tangent addition on E_q : Y^2 + X Y = X^3 + a4 X + a6 over Q_ell.
    pub fn add(&self, p1: TatePoint, p2: TatePoint) -> TatePoint {
        let ctx = &self.ctx;
        match (p1, p2) {
            (TatePoint::Inf, q) => q,
            (p, TatePoint::Inf) => p,
            (TatePoint::Affine(x1, y1), TatePoint::Affine(x2, y2)) => {
                let a4 = Qp::from_z(ctx, self.a4);
                let two = Qp::from_z(ctx, 2);
                let three = Qp::from_z(ctx, 3);
                let lam = if x1.eq_mod_pow(x2, ctx, ctx.k as i32 - 2) {
                    // Check P2 == -P1 = (X1, -Y1 - X1)
                    let neg_y1 = y1.neg(ctx).sub(x1, ctx);
                    if y2.eq_mod_pow(neg_y1, ctx, ctx.k as i32 - 2) {
                        return TatePoint::Inf;
                    }
                    let num = three.mul(x1.mul(x1, ctx), ctx).add(a4, ctx).sub(y1, ctx);
                    let den = two.mul(y1, ctx).add(x1, ctx);
                    num.div(den, ctx)
                } else {
                    y2.sub(y1, ctx).div(x2.sub(x1, ctx), ctx)
                };
                let x3 = lam.mul(lam, ctx).add(lam, ctx).sub(x1, ctx).sub(x2, ctx);
                let y3 = lam.mul(x1.sub(x3, ctx), ctx).sub(y1, ctx).sub(x3, ctx);
                TatePoint::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut pt: TatePoint, mut k: u64) -> TatePoint {
        let mut acc = TatePoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    /// Exact O(1) Neron component-group / tropical valuation homomorphism v_ell: E_q -> Z / n Z
    /// computed strictly from (X, Y) coordinates alone (without knowing u)!
    pub fn neron_component(&self, pt: TatePoint) -> u32 {
        let TatePoint::Affine(x, y) = pt else {
            return 0;
        };
        let ctx = &self.ctx;
        let vx = x.val(ctx);
        if vx <= 0 {
            return 0;
        }
        let vy = y.val(ctx);
        let vxy = x.add(y, ctx).val(ctx);
        if vxy <= vy {
            (vxy as u32) % self.n
        } else {
            (self.n - ((vy as u32) % self.n)) % self.n
        }
    }

    pub fn points_eq(&self, p1: TatePoint, p2: TatePoint, prec: i32) -> bool {
        match (p1, p2) {
            (TatePoint::Inf, TatePoint::Inf) => true,
            (TatePoint::Affine(x1, y1), TatePoint::Affine(x2, y2)) => {
                x1.eq_mod_pow(x2, &self.ctx, prec) && y1.eq_mod_pow(y2, &self.ctx, prec)
            }
            _ => false,
        }
    }
}

#[derive(Clone, Debug)]
pub struct TateCurveRow {
    pub ell: u64,
    pub n: u32,
    pub k: u32,
    pub c: u64,
    pub delta_exact: bool,
    pub delta_val: u32,
    pub eq_checked: usize,
    pub eq_exact: usize,
    pub hom_checked: usize,
    pub hom_exact: usize,
    pub trop_hom_exact: usize,
    pub dlp_checked: usize,
    pub dlp_mod_n_exact: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub rows: Vec<TateCurveRow>,
    pub total_curves: usize,
    pub delta_exact_count: usize,
    pub total_eq_checked: usize,
    pub total_eq_exact: usize,
    pub total_hom_checked: usize,
    pub total_hom_exact: usize,
    pub total_trop_hom_exact: usize,
    pub total_dlp_checked: usize,
    pub total_dlp_mod_n_exact: usize,
}

fn rand_unit_not_one_mod_ell(rng: &mut Rng, ctx: &PadicCtx, allow_one_mod_ell: bool) -> u64 {
    loop {
        let u = 1 + rng.gen_range(ctx.modulus - 1);
        if u.is_multiple_of(ctx.ell) {
            continue;
        }
        if !allow_one_mod_ell && u % ctx.ell == 1 {
            continue;
        }
        return u;
    }
}

pub fn run_panel2(
    seed: u64,
    primes_ell: &[u64],
    valuations_n: &[u32],
    curve_eq_points_per_curve: usize,
    hom_pairs_per_curve: usize,
    dlp_targets_per_curve: usize,
) -> Panel2Summary {
    let mut rng = Rng::new(seed);
    let mut rows = Vec::new();

    for &ell in primes_ell {
        for &n in valuations_n {
            let c = 1 + rng.gen_range(ell - 1);
            let tc = TateCurve::new(ell, n, c);
            let ctx = &tc.ctx;
            let delta_exact = tc.delta_weierstrass == tc.delta_product;
            let delta_val = ctx.val(tc.delta_weierstrass);
            assert!(delta_exact && delta_val == n);

            // 1. Curve equation & neron_component == v_ell(u) mod n across integral points
            let mut eq_exact = 0usize;
            for i in 0..curve_eq_points_per_curve {
                let v = (i as u32) % n;
                let unit = rand_unit_not_one_mod_ell(&mut rng, ctx, v != 0);
                let u = Qp::from_val_unit(ctx, v as i32, unit);
                let pt = tc.uniformize(u);
                let comp = tc.neron_component(pt);
                if tc.satisfies_curve_eq(pt, ctx.k as i32) && comp == v {
                    eq_exact += 1;
                }
            }

            // 2. Exact multiplication-to-addition homomorphism Phi(u1 * u2) == Phi(u1) + Phi(u2)
            //    AND tropical component homomorphism comp(P1 + P2) == (comp(P1) + comp(P2)) mod n
            let mut hom_exact = 0usize;
            let mut trop_hom_exact = 0usize;
            for i in 0..hom_pairs_per_curve {
                // Keep all three points integral (not == 1 mod ell when v == 0) so precision stays maximal
                let (u1, u2) = loop {
                    let v1 = ((i as u32) + rng.gen_range(n as u64) as u32) % n;
                    let v2 = ((i as u32 + 1) + rng.gen_range(n as u64) as u32) % n;
                    let unit1 = rand_unit_not_one_mod_ell(&mut rng, ctx, v1 != 0);
                    let unit2 = rand_unit_not_one_mod_ell(&mut rng, ctx, v2 != 0);
                    let a = Qp::from_val_unit(ctx, v1 as i32, unit1);
                    let b = Qp::from_val_unit(ctx, v2 as i32, unit2);
                    let prod = tc.normalize_u(a.mul(b, ctx));
                    if let Qp::NonZero { val: vp, unit: up } = prod {
                        if vp == 0 && up % ell == 1 {
                            continue;
                        }
                        // Avoid x1 == x2 mod ell (u1 == u2 or u1 == u2^-1 mod ell) for clean precision
                        let diff_a = a.sub(b, ctx).val(ctx);
                        let sum_inv = prod.val(ctx);
                        if diff_a > 0 || (sum_inv == 0 && up % ell == 1) {
                            continue;
                        }
                        break (a, b);
                    }
                };
                let p1 = tc.uniformize(u1);
                let p2 = tc.uniformize(u2);
                let p_sum = tc.add(p1, p2);
                let p_prod = tc.uniformize(u1.mul(u2, ctx));
                // Require agreement to at least k - 2 = 2n + 2 ell-adic digits!
                if tc.points_eq(p_sum, p_prod, (ctx.k as i32) - 2) {
                    hom_exact += 1;
                }
                let c1 = tc.neron_component(p1);
                let c2 = tc.neron_component(p2);
                let c_sum = tc.neron_component(p_sum);
                let c_prod = tc.neron_component(p_prod);
                if c_sum == (c1 + c2) % n && c_prod == (c1 + c2) % n {
                    trop_hom_exact += 1;
                }
            }

            // 3. Exact O(1) recovery of k mod n from Q = [k]P via comp(Q)
            let mut dlp_exact = 0usize;
            let gen_unit = rand_unit_not_one_mod_ell(&mut rng, ctx, true);
            // Generator u_G has valuation 1 (coprime to n), so comp([k]P) == k mod n!
            let u_g = Qp::from_val_unit(ctx, 1, gen_unit);
            let g_pt = tc.uniformize(u_g);
            assert_eq!(tc.neron_component(g_pt), 1 % n);
            for ti in 0..dlp_targets_per_curve {
                let k_scalar = 1 + (ti as u64) + rng.gen_range(25);
                // Ensure [k]G != Inf mod ell by checking u_G^k normalized != 1 mod ell
                let mut u_q = Qp::from_z(ctx, 1);
                for _ in 0..k_scalar {
                    u_q = tc.normalize_u(u_q.mul(u_g, ctx));
                }
                if let Qp::NonZero { val: 0, unit } = u_q {
                    if unit % ell == 1 {
                        // Use k_scalar + 1 if it hits formal group E_1
                        let k2 = k_scalar + 1;
                        let q_pt = tc.uniformize(tc.normalize_u(u_q.mul(u_g, ctx)));
                        let recovered_mod_n = tc.neron_component(q_pt);
                        if recovered_mod_n == (k2 as u32) % n {
                            dlp_exact += 1;
                        }
                        continue;
                    }
                }
                let q_pt = tc.uniformize(u_q);
                // Cross-check scalar_mul matches uniformize(u_g^k) for small k
                if k_scalar <= 6 {
                    let q_sm = tc.scalar_mul(g_pt, k_scalar);
                    assert!(tc.points_eq(q_sm, q_pt, (ctx.k as i32) - 3));
                }
                let recovered_mod_n = tc.neron_component(q_pt);
                if recovered_mod_n == (k_scalar as u32) % n {
                    dlp_exact += 1;
                }
            }

            rows.push(TateCurveRow {
                ell,
                n,
                k: ctx.k,
                c,
                delta_exact,
                delta_val,
                eq_checked: curve_eq_points_per_curve,
                eq_exact,
                hom_checked: hom_pairs_per_curve,
                hom_exact,
                trop_hom_exact,
                dlp_checked: dlp_targets_per_curve,
                dlp_mod_n_exact: dlp_exact,
            });
        }
    }

    Panel2Summary {
        total_curves: rows.len(),
        delta_exact_count: rows.iter().filter(|r| r.delta_exact).count(),
        total_eq_checked: rows.iter().map(|r| r.eq_checked).sum(),
        total_eq_exact: rows.iter().map(|r| r.eq_exact).sum(),
        total_hom_checked: rows.iter().map(|r| r.hom_checked).sum(),
        total_hom_exact: rows.iter().map(|r| r.hom_exact).sum(),
        total_trop_hom_exact: rows.iter().map(|r| r.trop_hom_exact).sum(),
        total_dlp_checked: rows.iter().map(|r| r.dlp_checked).sum(),
        total_dlp_mod_n_exact: rows.iter().map(|r| r.dlp_mod_n_exact).sum(),
        rows,
    }
}
