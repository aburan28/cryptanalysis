//! Panel 1B: Positive Control — Berkovich Skeleton Tropicalization of Split
//! Multiplicative-Reduction Tate Curves `E_q(Q_p)` (`v_p(q) = n in {5, 7, 11, 13}`).
//!
//! Performs exact p-adic arithmetic over `Q_p` (precision `p^M`, `M = 4n + 8`),
//! evaluates Tate series `a_4(q), a_6(q)` and uniformization `Phi(u) = (X(u), Y(u))`,
//! adds points via the PURE ALGEBRAIC chord-and-tangent Weierstrass group law on
//! `y^2 + x*y = x^3 + a_4*x + a_6`, and verifies the exact O(1) valuation
//! homomorphism `trop(P + Q) == trop(P) + trop(Q) (mod n)` and O(1) mod-n DLP.

use crate::bigint::BigInt;
use crate::ecc::SplitMix64;

/// Exact p-adic number `p^val * unit` modulo `p^(val + prec)` (or exact zero if `val >= prec`).
#[derive(Clone, Debug)]
pub struct Qp {
    pub p: u32,
    pub prec: i32,
    /// Valuation `v` (if `is_zero`, `val == prec` and `unit == 0`).
    pub val: i32,
    /// Unit modulo `p^(prec - val)`, coprime to `p` whenever `!is_zero`.
    pub unit: BigInt,
    pub is_zero: bool,
}

#[derive(Clone, Debug)]
pub struct QpCtx {
    pub p: u32,
    pub prec: i32,
    /// Precomputed powers `p^k` for `0 <= k <= prec + 8`.
    pub p_pow: Vec<BigInt>,
}

impl QpCtx {
    pub fn new(p: u32, prec: i32) -> Self {
        let max_k = (2 * prec + 16).max(2) as usize;
        let mut p_pow = Vec::with_capacity(max_k + 1);
        let mut cur = BigInt::one();
        for _ in 0..=max_k {
            p_pow.push(cur.clone());
            cur = cur.mul_u32(p);
        }
        Self { p, prec, p_pow }
    }

    pub fn zero(&self) -> Qp {
        Qp {
            p: self.p,
            prec: self.prec,
            val: self.prec,
            unit: BigInt::zero(),
            is_zero: true,
        }
    }

    pub fn from_i64(&self, x: i64) -> Qp {
        self.from_big(BigInt::from_i64(x), 0)
    }

    /// Construct `p^shift * raw` normalized to precision `self.prec`.
    pub fn from_big(&self, raw: BigInt, shift: i32) -> Qp {
        if raw.is_zero() {
            return self.zero();
        }
        let mut val = shift;
        let mut cur = raw;
        while !cur.is_zero() {
            let (q, r) = cur.div_rem_u32(self.p);
            if r == 0 {
                val += 1;
                cur = q;
            } else {
                break;
            }
        }
        if val >= self.prec {
            return self.zero();
        }
        let rem_prec = (self.prec - val) as usize;
        let unit = cur.rem_euclid(&self.p_pow[rem_prec]);
        if unit.is_zero() {
            return self.zero();
        }
        Qp {
            p: self.p,
            prec: self.prec,
            val,
            unit,
            is_zero: false,
        }
    }

    pub fn neg(&self, a: &Qp) -> Qp {
        if a.is_zero {
            return self.zero();
        }
        let rem_prec = (self.prec - a.val) as usize;
        Qp {
            p: self.p,
            prec: self.prec,
            val: a.val,
            unit: self.p_pow[rem_prec].sub(&a.unit),
            is_zero: false,
        }
    }

    pub fn add(&self, a: &Qp, b: &Qp) -> Qp {
        if a.is_zero {
            return b.clone();
        }
        if b.is_zero {
            return a.clone();
        }
        let min_v = a.val.min(b.val);
        let da = (a.val - min_v) as usize;
        let db = (b.val - min_v) as usize;
        let sum = a
            .unit
            .mul(&self.p_pow[da])
            .add(&b.unit.mul(&self.p_pow[db]));
        self.from_big(sum, min_v)
    }

    pub fn sub(&self, a: &Qp, b: &Qp) -> Qp {
        self.add(a, &self.neg(b))
    }

    pub fn mul(&self, a: &Qp, b: &Qp) -> Qp {
        if a.is_zero || b.is_zero {
            return self.zero();
        }
        let v = a.val + b.val;
        if v >= self.prec {
            return self.zero();
        }
        let rem_prec = (self.prec - v) as usize;
        let prod = a.unit.mul(&b.unit).rem_euclid(&self.p_pow[rem_prec]);
        Qp {
            p: self.p,
            prec: self.prec,
            val: v,
            unit: prod,
            is_zero: false,
        }
    }

    pub fn inv(&self, a: &Qp) -> Qp {
        assert!(!a.is_zero, "Qp division by zero");
        let new_v = -a.val;
        let rem_prec = (self.prec - new_v).clamp(1, (self.p_pow.len() - 1) as i32) as usize;
        let m = &self.p_pow[rem_prec];
        let u_inv = a.unit.mod_inv(m).expect("unit must be invertible mod p^k");
        Qp {
            p: self.p,
            prec: self.prec,
            val: new_v,
            unit: u_inv.rem_euclid(m),
            is_zero: false,
        }
    }

    pub fn div(&self, a: &Qp, b: &Qp) -> Qp {
        if a.is_zero {
            return self.zero();
        }
        let new_v = a.val - b.val;
        if new_v >= self.prec {
            return self.zero();
        }
        let rem_prec = (self.prec - new_v).clamp(1, (self.p_pow.len() - 1) as i32) as usize;
        let m = &self.p_pow[rem_prec];
        let b_inv = b.unit.mod_inv(m).expect("unit invertible");
        let u = a.unit.mul(&b_inv).rem_euclid(m);
        Qp {
            p: self.p,
            prec: self.prec,
            val: new_v,
            unit: u,
            is_zero: false,
        }
    }

    pub fn pow_u32(&self, a: &Qp, mut e: u32) -> Qp {
        let mut acc = self.from_i64(1);
        let mut base = a.clone();
        while e > 0 {
            if e & 1 == 1 {
                acc = self.mul(&acc, &base);
            }
            e >>= 1;
            if e > 0 {
                base = self.mul(&base, &base);
            }
        }
        acc
    }

    pub fn is_zero_mod(&self, a: &Qp, min_val: i32) -> bool {
        a.is_zero || a.val >= min_val
    }
}

#[derive(Clone, Debug)]
pub struct TateCurve {
    pub ctx: QpCtx,
    pub n: u32,
    pub q: Qp,
    pub s1: Qp,
    pub a4: Qp,
    pub a6: Qp,
    pub vp_delta: i32,
    pub vp_j: i32,
}

#[derive(Clone, Debug)]
pub enum TatePoint {
    Inf,
    Aff(Qp, Qp),
}

impl TateCurve {
    pub fn new(p: u32, n: u32, u_q: u64) -> Self {
        let prec = (4 * n + 10) as i32;
        let ctx = QpCtx::new(p, prec);
        let q = ctx.from_big(BigInt::from_u64(u_q), n as i32);

        let s_k = |k: u32| -> Qp {
            let mut acc = ctx.zero();
            let mut qj = q.clone();
            let mut j = 1u64;
            while !qj.is_zero {
                let one_minus_qj = ctx.sub(&ctx.from_i64(1), &qj);
                let jk = BigInt::from_u64(j).pow_u32(k);
                let num = ctx.mul(&ctx.from_big(jk, 0), &qj);
                let term = ctx.div(&num, &one_minus_qj);
                acc = ctx.add(&acc, &term);
                qj = ctx.mul(&qj, &q);
                j += 1;
            }
            acc
        };

        let s1 = s_k(1);
        let s3 = s_k(3);
        let s5 = s_k(5);
        let a4 = ctx.mul(&ctx.from_i64(-5), &s3);
        let num6 = ctx.add(
            &ctx.mul(&ctx.from_i64(5), &s3),
            &ctx.mul(&ctx.from_i64(7), &s5),
        );
        let a6 = ctx.neg(&ctx.div(&num6, &ctx.from_i64(12)));

        // Compute exact discriminant Delta and j-invariant for y^2 + xy = x^3 + a4 x + a6
        // Standard formulas with a1=1, a2=0, a3=0:
        // b2 = 1, b4 = 2*a4, b6 = 4*a6, b8 = a6 - a4^2
        // c4 = b2^2 - 24*b4 = 1 - 48*a4
        // Delta = -b2^2*b8 - 8*b4^3 - 27*b6^2 + 9*b2*b4*b6
        let b2 = ctx.from_i64(1);
        let b4 = ctx.mul(&ctx.from_i64(2), &a4);
        let b6 = ctx.mul(&ctx.from_i64(4), &a6);
        let b8 = ctx.sub(&a6, &ctx.mul(&a4, &a4));
        let c4 = ctx.sub(&ctx.from_i64(1), &ctx.mul(&ctx.from_i64(48), &a4));
        let t1 = ctx.neg(&ctx.mul(&ctx.mul(&b2, &b2), &b8));
        let t2 = ctx.neg(&ctx.mul(&ctx.from_i64(8), &ctx.pow_u32(&b4, 3)));
        let t3 = ctx.neg(&ctx.mul(&ctx.from_i64(27), &ctx.pow_u32(&b6, 2)));
        let t4 = ctx.mul(&ctx.from_i64(9), &ctx.mul(&b2, &ctx.mul(&b4, &b6)));
        let delta = ctx.add(&ctx.add(&t1, &t2), &ctx.add(&t3, &t4));
        let j_inv = ctx.div(&ctx.pow_u32(&c4, 3), &delta);
        assert_eq!(delta.val, n as i32, "Tate curve must have v_p(Delta) == n");
        assert_eq!(j_inv.val, -(n as i32), "Tate curve must have v_p(j) == -n");

        Self {
            ctx,
            n,
            q,
            s1,
            a4,
            a6,
            vp_delta: delta.val,
            vp_j: j_inv.val,
        }
    }

    /// Evaluate Tate uniformization `Phi(u) = (X(u), Y(u))` for `0 <= v_p(u) < n` (`u != 1 mod p^prec`).
    pub fn phi(&self, u: &Qp) -> TatePoint {
        let c = &self.ctx;
        let one = c.from_i64(1);
        if u.val == 0 && c.is_zero_mod(&c.sub(u, &one), self.n as i32 * 2) {
            return TatePoint::Inf;
        }
        let mut x_acc = c.mul(&c.from_i64(-2), &self.s1);
        let mut y_acc = self.s1.clone();

        // j = 0 term: u / (1 - u)^2, u^2 / (1 - u)^3
        let d0 = c.sub(&one, u);
        let d0_2 = c.mul(&d0, &d0);
        let d0_3 = c.mul(&d0_2, &d0);
        x_acc = c.add(&x_acc, &c.div(u, &d0_2));
        y_acc = c.add(&y_acc, &c.div(&c.mul(u, u), &d0_3));

        // j >= 1 terms: q^j u / (1 - q^j u)^2 and (q^j u)^2 / (1 - q^j u)^3
        let mut qj = self.q.clone();
        while !qj.is_zero {
            let z = c.mul(&qj, u);
            if z.is_zero {
                break;
            }
            let d = c.sub(&one, &z);
            let d2 = c.mul(&d, &d);
            let d3 = c.mul(&d2, &d);
            x_acc = c.add(&x_acc, &c.div(&z, &d2));
            y_acc = c.add(&y_acc, &c.div(&c.mul(&z, &z), &d3));
            qj = c.mul(&qj, &self.q);
        }

        // j <= -1 terms: set w = q^m / u for m = -j >= 1.
        // Using identity: z / (1 - z)^2 = w / (1 - w)^2 where z = 1/w,
        // and z^2 / (1 - z)^3 = - w / (1 - w)^3 where z = 1/w!
        let u_inv = c.inv(u);
        let mut qm = self.q.clone();
        while !qm.is_zero {
            let w = c.mul(&qm, &u_inv);
            if w.is_zero {
                break;
            }
            let d = c.sub(&one, &w);
            let d2 = c.mul(&d, &d);
            let d3 = c.mul(&d2, &d);
            x_acc = c.add(&x_acc, &c.div(&w, &d2));
            y_acc = c.sub(&y_acc, &c.div(&w, &d3));
            qm = c.mul(&qm, &self.q);
        }

        TatePoint::Aff(x_acc, y_acc)
    }

    /// Verify exact Weierstrass equation `y^2 + x*y == x^3 + a4*x + a6` modulo `p^check_prec`.
    pub fn check_on_curve(&self, pt: &TatePoint, check_prec: i32) -> bool {
        let c = &self.ctx;
        match pt {
            TatePoint::Inf => true,
            TatePoint::Aff(x, y) => {
                let lhs = c.add(&c.mul(y, y), &c.mul(x, y));
                let rhs = c.add(
                    &c.add(&c.pow_u32(x, 3), &c.mul(&self.a4, x)),
                    &self.a6,
                );
                c.is_zero_mod(&c.sub(&lhs, &rhs), check_prec)
            }
        }
    }

    /// Pure algebraic chord-and-tangent Weierstrass group law on `y^2 + x*y = x^3 + a4*x + a6` over `Q_p`.
    pub fn add(&self, p1: &TatePoint, p2: &TatePoint) -> TatePoint {
        let c = &self.ctx;
        let check_p = (2 * self.n + 4) as i32;
        match (p1, p2) {
            (TatePoint::Inf, q) | (q, TatePoint::Inf) => q.clone(),
            (TatePoint::Aff(x1, y1), TatePoint::Aff(x2, y2)) => {
                let dx = c.sub(x2, x1);
                let lam = if c.is_zero_mod(&dx, check_p) {
                    // Check if P2 == -P1 (i.e. y2 == -y1 - x1)
                    let neg_y1 = c.neg(&c.add(y1, x1));
                    if c.is_zero_mod(&c.sub(y2, &neg_y1), check_p) {
                        return TatePoint::Inf;
                    }
                    // Tangent slope: (3*x1^2 + a4 - y1) / (2*y1 + x1)
                    let num = c.sub(
                        &c.add(&c.mul(&c.from_i64(3), &c.mul(x1, x1)), &self.a4),
                        y1,
                    );
                    let den = c.add(&c.mul(&c.from_i64(2), y1), x1);
                    c.div(&num, &den)
                } else {
                    c.div(&c.sub(y2, y1), &dx)
                };
                // x3 = lam^2 + lam - x1 - x2
                let x3 = c.sub(&c.sub(&c.add(&c.mul(&lam, &lam), &lam), x1), x2);
                // y3 = -(lam + 1)*x3 - (y1 - lam*x1) = lam*(x1 - x3) - y1 - x3
                let y3 = c.sub(&c.sub(&c.mul(&lam, &c.sub(x1, &x3)), y1), &x3);
                TatePoint::Aff(x3, y3)
            }
        }
    }

    pub fn mul(&self, pt: &TatePoint, mut k: u64) -> TatePoint {
        let mut acc = TatePoint::Inf;
        let mut base = pt.clone();
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(&acc, &base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(&base, &base);
            }
        }
        acc
    }

    /// O(1) Berkovich skeleton valuation map `trop: E_q(Q_p) -> Z/nZ` read STRICTLY
    /// from the algebraic Weierstrass coordinates `(x, y)` (requires odd `n`).
    pub fn trop(&self, pt: &TatePoint) -> u32 {
        match pt {
            TatePoint::Inf => 0,
            TatePoint::Aff(x, y) => {
                if x.val <= 0 || y.val <= 0 {
                    return 0;
                }
                let vx = x.val as u32;
                let vy = y.val as u32;
                let x_plus_y = self.ctx.add(x, y);
                let vxy = x_plus_y.val as u32;
                if vy > vx {
                    vx % self.n
                } else {
                    assert!(
                        vxy > vx,
                        "unexpected Tate node branch valuations vx={vx}, vy={vy}, vxy={vxy}"
                    );
                    (self.n - (vx % self.n)) % self.n
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct TateCurveResult {
    pub p: u32,
    pub n: u32,
    pub vp_delta: i32,
    pub vp_j: i32,
    pub pairs_tested: usize,
    pub weierstrass_verified: usize,
    pub hom_verified: usize,
    pub dlp_targets: usize,
    pub dlp_verified: usize,
}

pub fn run_panel1b(
    stream_seed: u64,
    pairs_per_curve: usize,
    dlp_targets_per_curve: usize,
) -> Vec<TateCurveResult> {
    let specs: [(u32, u32, u64); 4] = [(5, 5, 2), (7, 7, 3), (11, 11, 2), (13, 13, 5)];
    let mut rng = SplitMix64::new(stream_seed);
    let mut out = Vec::new();

    for (p, n, u_q) in specs {
        let curve = TateCurve::new(p, n, u_q);
        let check_prec = (2 * n + 2) as i32;

        // Pre-sample a pool of 64 points spanning all n component classes r in [0..n-1]
        let mut pool = Vec::with_capacity(64);
        for i in 0..64usize {
            let r = (i as u32) % n;
            // Pick a random p-adic unit u0 not congruent to 1 mod p when r == 0
            let mut u0_mod_p = 1 + (rng.gen_range((p - 1) as u64) as u32);
            if r == 0 && u0_mod_p == 1 {
                u0_mod_p = 2;
            }
            let hi_noise = rng.gen_range((p as u64).pow(4));
            let u_raw = BigInt::from_u64(u0_mod_p as u64)
                .add(&BigInt::from_u64(hi_noise).mul_u32(p));
            let u = curve.ctx.from_big(u_raw, r as i32);
            let pt = curve.phi(&u);
            assert!(
                curve.check_on_curve(&pt, check_prec),
                "Tate point failed Weierstrass check for p={p}, n={n}, r={r}"
            );
            assert_eq!(
                curve.trop(&pt),
                r,
                "trop(Phi(u)) != v_p(u) mod n for p={p}, n={n}, r={r}"
            );
            pool.push((r, pt));
        }

        let mut weierstrass_ok = 0usize;
        let mut hom_ok = 0usize;
        for _ in 0..pairs_per_curve {
            let i1 = rng.gen_range(pool.len() as u64) as usize;
            let i2 = rng.gen_range(pool.len() as u64) as usize;
            let (r1, ref p1) = pool[i1];
            let (r2, ref p2) = pool[i2];
            let p3 = curve.add(p1, p2);
            if curve.check_on_curve(&p3, check_prec - 2) {
                weierstrass_ok += 1;
            }
            let t1 = curve.trop(p1);
            let t2 = curve.trop(p2);
            let t3 = curve.trop(&p3);
            if t1 == r1 && t2 == r2 && t3 == (t1 + t2) % n {
                hom_ok += 1;
            }
        }
        assert_eq!(weierstrass_ok, pairs_per_curve);
        assert_eq!(hom_ok, pairs_per_curve);

        // O(1) valuation DLP recovery of k mod n from Q = [k] P
        let mut dlp_ok = 0usize;
        // Find a generator point with trop(G) == 1 (coprime to prime n)
        let gen_pt = &pool.iter().find(|(r, _)| *r == 1).unwrap().1;
        let tg = curve.trop(gen_pt);
        assert_eq!(tg, 1);
        for _ in 0..dlp_targets_per_curve {
            let secret_k = 1 + rng.gen_range(50);
            let q_pt = curve.mul(gen_pt, secret_k);
            // O(1) valuation recovery: k mod n = trop(Q) * trop(G)^{-1} mod n
            let rec_mod_n = curve.trop(&q_pt);
            if rec_mod_n == (secret_k as u32) % n {
                dlp_ok += 1;
            }
        }
        assert_eq!(dlp_ok, dlp_targets_per_curve);

        out.push(TateCurveResult {
            p,
            n,
            vp_delta: curve.vp_delta,
            vp_j: curve.vp_j,
            pairs_tested: pairs_per_curve,
            weierstrass_verified: weierstrass_ok,
            hom_verified: hom_ok,
            dlp_targets: dlp_targets_per_curve,
            dlp_verified: dlp_ok,
        });
    }

    out
}
