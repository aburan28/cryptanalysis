//! Elliptic curves E(F_p) and E(F_{p^3}), matched cold <-1>-rho (W=16) with
//! Brent cycle detection, Semaev S_3 & S_4 summation polynomials (raw & symmetric),
//! Vieta factor-base ideals, and F_{p^2}/F_{p^3} Weil-descent polynomial constructors.

use std::collections::HashMap;

use crate::field::{
    add_mod, find_non_residue, inv_mod, is_prime_u64, mul_mod, neg_mod, sqrt_mod, sub_mod, Fp2,
    Fp3, Fp3Ctx, OpCounter, SplitMix64,
};
use crate::poly::{Mon, MonomialOrder, Poly};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: PointFp,
}

impl CurveFp {
    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Inf => true,
            PointFp::Aff(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Aff(x, y) => PointFp::Aff(x, neg_mod(y, self.p)),
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp, ops: &mut OpCounter) -> PointFp {
        match (p1, p2) {
            (PointFp::Inf, q) | (q, PointFp::Inf) => q,
            (PointFp::Aff(x1, y1), PointFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return PointFp::Inf;
                    }
                    // Double
                    let x1_sq = mul_mod(x1, x1, self.p);
                    let num = add_mod(mul_mod(3, x1_sq, self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let inv = inv_mod(den, self.p).expect("nonzero 2y");
                    let lam = mul_mod(num, inv, self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    ops.add_inv(1);
                    ops.add_mul(5);
                    PointFp::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = inv_mod(den, self.p).expect("nonzero dx");
                    let lam = mul_mod(num, inv, self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    ops.add_inv(1);
                    ops.add_mul(3);
                    PointFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_scalar(&self, mut pt: PointFp, mut k: u64, ops: &mut OpCounter) -> PointFp {
        let mut acc = PointFp::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt, ops);
            }
            pt = self.add(pt, pt, ops);
            k >>= 1;
        }
        acc
    }

    pub fn lift_x(&self, x: u64) -> Option<PointFp> {
        let x = x % self.p;
        let x2 = mul_mod(x, x, self.p);
        let rhs = add_mod(
            add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
            self.b,
            self.p,
        );
        sqrt_mod(rhs, self.p).map(|y| {
            let y_min = y.min(neg_mod(y, self.p));
            PointFp::Aff(x, y_min)
        })
    }
}

/// Fast exact point counting #E(F_p) using Legendre sum for small p (<= 4096) or
/// Hasse-interval BSGS for 12..22b curves.
pub fn count_curve_order_fp(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> u64 {
    if p <= 2048 {
        let mut count = 1u64; // infinity
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
            if rhs == 0 {
                count += 1;
            } else if crate::field::legendre(rhs, p) == 1 {
                count += 2;
            }
        }
        return count;
    }
    let tmp = CurveFp {
        p,
        a,
        b,
        order: 0,
        gen: PointFp::Inf,
    };
    let mut ops = OpCounter::default();
    let h = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let lo = (p + 1).saturating_sub(h);
    let hi = p + 1 + h;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(2);

    // Intersect candidate orders across several random points
    let mut cands: Vec<u64> = Vec::new();
    for trial in 0..8 {
        let pt = loop {
            let x = rng.gen_range(p);
            if let Some(q) = tmp.lift_x(x) {
                break q;
            }
        };
        if trial == 0 {
            let mut baby: HashMap<PointFp, Vec<u64>> = HashMap::with_capacity(m as usize * 2);
            let mut cur = PointFp::Inf;
            for j in 0..m {
                baby.entry(cur).or_default().push(j);
                cur = tmp.add(cur, pt, &mut ops);
            }
            let step = tmp.mul_scalar(pt, m, &mut ops);
            let mut giant = tmp.mul_scalar(pt, lo, &mut ops);
            let num_steps = (hi - lo) / m + 2;
            for i in 0..=num_steps {
                let neg_g = tmp.neg(giant);
                if let Some(js) = baby.get(&neg_g) {
                    for &j in js {
                        let ord = lo + i * m + j;
                        if ord >= lo && ord <= hi {
                            cands.push(ord);
                        }
                    }
                }
                giant = tmp.add(giant, step, &mut ops);
            }
            cands.sort_unstable();
            cands.dedup();
        } else {
            cands.retain(|&ord| tmp.mul_scalar(pt, ord, &mut ops) == PointFp::Inf);
        }
        if cands.len() == 1 {
            return cands[0];
        }
    }
    // Fallback exact Legendre count if multiple candidates remain (rare, e.g. small exponent)
    let mut count = 1u64;
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
        if rhs == 0 {
            count += 1;
        } else if crate::field::legendre(rhs, p) == 1 {
            count += 2;
        }
    }
    count
}

/// Deterministically generate a cold prime-order non-anomalous E(F_p) curve of `bits` bit-length.
pub fn gen_prime_order_curve_fp(bits: u32, rng: &mut SplitMix64) -> CurveFp {
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << bits) - 1;
    loop {
        let cand_p = ((rng.next_u64() & mask) | lo | 1) | 3; // p == 3 mod 4 for fast sqrt
        if !is_prime_u64(cand_p) {
            continue;
        }
        for _ in 0..16 {
            let a = 1 + rng.gen_range(cand_p - 1);
            let b = 1 + rng.gen_range(cand_p - 1);
            // Non-singular: 4 a^3 + 27 b^2 != 0 mod p
            let disc = add_mod(
                mul_mod(4, mul_mod(a, mul_mod(a, a, cand_p), cand_p), cand_p),
                mul_mod(27, mul_mod(b, b, cand_p), cand_p),
                cand_p,
            );
            if disc == 0 {
                continue;
            }
            let ord = count_curve_order_fp(cand_p, a, b, rng);
            if ord != cand_p && is_prime_u64(ord) && (ord >= lo) {
                let mut c = CurveFp {
                    p: cand_p,
                    a,
                    b,
                    order: ord,
                    gen: PointFp::Inf,
                };
                let g = loop {
                    let x = rng.gen_range(cand_p);
                    if let Some(pt) = c.lift_x(x) {
                        if pt != PointFp::Inf {
                            break pt;
                        }
                    }
                };
                c.gen = g;
                return c;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub ops: OpCounter,
    pub wall_ns: u64,
}

/// Matched cold <-1>-rho (W = 16 negation-class r-adding walk with Brent cycle detection).
pub fn pollard_rho_neg_w16_fp(
    curve: &CurveFp,
    target: PointFp,
    seed: u64,
) -> RhoResult {
    let t0 = std::time::Instant::now();
    let mut ops = OpCounter::default();
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);

    let canonical = |pt: PointFp| -> (PointFp, bool) {
        match pt {
            PointFp::Inf => (PointFp::Inf, false),
            PointFp::Aff(x, y) => {
                let ny = neg_mod(y, curve.p);
                if ny < y {
                    (PointFp::Aff(x, ny), true)
                } else {
                    (PointFp::Aff(x, y), false)
                }
            }
        }
    };

    // Build W=16 Fibonacci walk table in just 14 curve additions (zero O(W log N) setup bias;
    // exponentially growing coprime (a_i, b_i) avoid small-scalar 4-cycles).
    let mut r_a = [0u64; 16];
    let mut r_b = [0u64; 16];
    let mut r_pt = [PointFp::Inf; 16];
    r_a[0] = 1;
    r_b[0] = 0;
    r_pt[0] = curve.gen;
    r_a[1] = 0;
    r_b[1] = 1;
    r_pt[1] = target;
    for i in 2..16 {
        r_a[i] = add_mod(r_a[i - 1], r_a[i - 2], n);
        r_b[i] = add_mod(r_b[i - 1], r_b[i - 2], n);
        r_pt[i] = curve.add(r_pt[i - 1], r_pt[i - 2], &mut ops);
    }

    let mut total_steps = 0u64;
    for restart in 0..64u64 {
        let hash_salt = rng.next_u64() | 1;
        let hash_x = |pt: PointFp| -> usize {
            match pt {
                PointFp::Inf => 0usize,
                PointFp::Aff(x, _) => ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ hash_salt) >> 60) as usize,
            }
        };

        let step_fn = |pt: PointFp, a: u64, b: u64, ops: &mut OpCounter| -> (PointFp, u64, u64) {
            let (cpt, flipped) = canonical(pt);
            let (ca, cb) = if flipped {
                (neg_mod(a, n), neg_mod(b, n))
            } else {
                (a, b)
            };
            let mut idx = hash_x(cpt);
            // Teske mixed W=16 <-1>-rho: 2 doubling slots break fruitless 2/4-cycles;
            // 14 adding slots use memoryless Wiener-Zuccherato 2-cycle escape.
            if idx >= 14 {
                let npt = curve.add(cpt, cpt, ops);
                return (npt, add_mod(ca, ca, n), add_mod(cb, cb, n));
            }
            for _ in 0..14 {
                let npt = curve.add(cpt, r_pt[idx], ops);
                let (cnpt, flip_next) = canonical(npt);
                if flip_next && hash_x(cnpt) == idx {
                    idx = (idx + 1) % 14;
                    continue;
                }
                let na = add_mod(ca, r_a[idx], n);
                let nb = add_mod(cb, r_b[idx], n);
                return (npt, na, nb);
            }
            let npt = curve.add(cpt, cpt, ops);
            (npt, add_mod(ca, ca, n), add_mod(cb, cb, n))
        };

        let s0 = (rng.next_u64() & 15) as usize;
        let s1 = (rng.next_u64() & 15) as usize;
        let mut a0 = add_mod(r_a[s0], r_a[s1], n);
        let mut b0 = add_mod(r_b[s0], r_b[s1], n);
        let mut x_pt = curve.add(r_pt[s0], r_pt[s1], &mut ops);

        // Brent cycle detection on equivalence class x-coordinate
        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tort_pt, mut tort_a, mut tort_b) = (x_pt, a0, b0);
        let (mut hare_pt, mut hare_a, mut hare_b) = step_fn(x_pt, a0, b0, &mut ops);
        total_steps += 1;

        let same_class = |p: PointFp, q: PointFp| -> bool {
            canonical(p).0 == canonical(q).0
        };

        let max_steps = 40 * ((n as f64).sqrt() as u64 + 16);
        let mut found = false;
        while total_steps < max_steps * (restart + 1) {
            if same_class(tort_pt, hare_pt) {
                found = true;
                break;
            }
            if power == lam {
                tort_pt = hare_pt;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let nxt = step_fn(hare_pt, hare_a, hare_b, &mut ops);
            hare_pt = nxt.0;
            hare_a = nxt.1;
            hare_b = nxt.2;
            lam += 1;
            total_steps += 1;
        }
        if !found {
            continue;
        }
        let (_, flip_t) = canonical(tort_pt);
        let (ta, tb) = if flip_t {
            (neg_mod(tort_a, n), neg_mod(tort_b, n))
        } else {
            (tort_a, tort_b)
        };
        let (_, flip_h) = canonical(hare_pt);
        let (ha, hb) = if flip_h {
            (neg_mod(hare_a, n), neg_mod(hare_b, n))
        } else {
            (hare_a, hare_b)
        };
        // ta*G + tb*Q == ha*G + hb*Q  =>  (tb - hb)*k == (ha - ta) mod n
        let db = sub_mod(tb, hb, n);
        if db != 0 {
            if let Some(inv_db) = inv_mod(db, n) {
                let da = sub_mod(ha, ta, n);
                let k = mul_mod(da, inv_db, n);
                let check = curve.mul_scalar(curve.gen, k, &mut ops);
                if check == target {
                    return RhoResult {
                        recovered_k: k,
                        verified: true,
                        steps: total_steps,
                        ops,
                        wall_ns: t0.elapsed().as_nanos() as u64,
                    };
                }
            }
        }
        a0 = add_mod(a0, 1, n);
        b0 = add_mod(b0, 1, n);
        x_pt = curve.add(x_pt, curve.gen, &mut ops);
        let _ = (a0, b0, x_pt);
    }
    RhoResult {
        recovered_k: 0,
        verified: false,
        steps: total_steps,
        ops,
        wall_ns: t0.elapsed().as_nanos() as u64,
    }
}

// ---------- Elliptic Curves over F_{p^3} + Subfield Factor Base + Matched <-1>-Rho ----------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp3 {
    Inf,
    Aff(Fp3, Fp3),
}

#[derive(Clone, Debug)]
pub struct CurveFp3 {
    pub ctx: Fp3Ctx,
    pub a: Fp3,
    pub b: Fp3,
    pub full_order: u64,
    pub sub_order: u64,
    pub gen: PointFp3,
}

impl CurveFp3 {
    pub fn is_on_curve(&self, pt: PointFp3) -> bool {
        let mut dummy = OpCounter::default();
        match pt {
            PointFp3::Inf => true,
            PointFp3::Aff(x, y) => {
                let lhs = self.ctx.mul(y, y, &mut dummy);
                let x2 = self.ctx.mul(x, x, &mut dummy);
                let x3 = self.ctx.mul(x2, x, &mut dummy);
                let ax = self.ctx.mul(self.a, x, &mut dummy);
                let rhs = self.ctx.add(self.ctx.add(x3, ax), self.b);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PointFp3) -> PointFp3 {
        match pt {
            PointFp3::Inf => PointFp3::Inf,
            PointFp3::Aff(x, y) => PointFp3::Aff(x, self.ctx.neg(y)),
        }
    }

    pub fn add(&self, p1: PointFp3, p2: PointFp3, ops: &mut OpCounter) -> PointFp3 {
        match (p1, p2) {
            (PointFp3::Inf, q) | (q, PointFp3::Inf) => q,
            (PointFp3::Aff(x1, y1), PointFp3::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.ctx.add(y1, y2).is_zero() {
                        return PointFp3::Inf;
                    }
                    let x1_sq = self.ctx.mul(x1, x1, ops);
                    let num = self.ctx.add(self.ctx.scale(x1_sq, 3 % self.ctx.p), self.a);
                    let den = self.ctx.add(y1, y1);
                    let inv = self.ctx.inv(den, ops).expect("nonzero 2y");
                    let lam = self.ctx.mul(num, inv, ops);
                    let lam2 = self.ctx.mul(lam, lam, ops);
                    let x3 = self.ctx.sub(self.ctx.sub(lam2, x1), x2);
                    let y3 = self.ctx.sub(self.ctx.mul(lam, self.ctx.sub(x1, x3), ops), y1);
                    PointFp3::Aff(x3, y3)
                } else {
                    let num = self.ctx.sub(y2, y1);
                    let den = self.ctx.sub(x2, x1);
                    let inv = self.ctx.inv(den, ops).expect("nonzero dx");
                    let lam = self.ctx.mul(num, inv, ops);
                    let lam2 = self.ctx.mul(lam, lam, ops);
                    let x3 = self.ctx.sub(self.ctx.sub(lam2, x1), x2);
                    let y3 = self.ctx.sub(self.ctx.mul(lam, self.ctx.sub(x1, x3), ops), y1);
                    PointFp3::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_scalar(&self, mut pt: PointFp3, mut k: u64, ops: &mut OpCounter) -> PointFp3 {
        let mut acc = PointFp3::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt, ops);
            }
            pt = self.add(pt, pt, ops);
            k >>= 1;
        }
        acc
    }

    pub fn lift_x(&self, x: Fp3, ops: &mut OpCounter) -> Option<PointFp3> {
        let x2 = self.ctx.mul(x, x, ops);
        let x3 = self.ctx.mul(x2, x, ops);
        let ax = self.ctx.mul(self.a, x, ops);
        let rhs = self.ctx.add(self.ctx.add(x3, ax), self.b);
        self.ctx.sqrt(rhs, ops).map(|y| {
            let ny = self.ctx.neg(y);
            let yc = if ny < y { ny } else { y };
            PointFp3::Aff(x, yc)
        })
    }

    /// Build the subfield factor base FB = { P in E(F_{p^3}) : x(P) in F_p }.
    pub fn subfield_factor_base(&self, ops: &mut OpCounter) -> Vec<(u64, PointFp3)> {
        let mut fb = Vec::new();
        for x0 in 0..self.ctx.p {
            let x = Fp3::from_fp(x0, self.ctx.p);
            if let Some(pt) = self.lift_x(x, ops) {
                fb.push((x0, pt));
            }
        }
        fb
    }
}

/// Exact point count of E/F_{p^3} when E is defined over F_p (Weil-Frobenius formula):
/// t_1 = p + 1 - #E(F_p) => #E(F_{p^3}) = p^3 + 1 - (t_1^3 - 3 p t_1).
/// Also works for general curves over F_{p^3} via Hasse-interval BSGS!
pub fn count_curve_order_fp3(ctx: &Fp3Ctx, a: Fp3, b: Fp3, rng: &mut SplitMix64) -> u64 {
    let q = ctx.p * ctx.p * ctx.p;
    if a.c1 == 0 && a.c2 == 0 && b.c1 == 0 && b.c2 == 0 {
        let n1 = count_curve_order_fp(ctx.p, a.c0, b.c0, rng) as i128;
        let t1 = (ctx.p as i128) + 1 - n1;
        let t3 = t1 * t1 * t1 - 3 * (ctx.p as i128) * t1;
        return ((q as i128) + 1 - t3) as u64;
    }
    let tmp = CurveFp3 {
        ctx: *ctx,
        a,
        b,
        full_order: 0,
        sub_order: 0,
        gen: PointFp3::Inf,
    };
    let mut ops = OpCounter::default();
    let h = (2.0 * (q as f64).sqrt()).ceil() as u64 + 2;
    let lo = (q + 1).saturating_sub(h);
    let hi = q + 1 + h;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(2);

    let mut cands: Vec<u64> = Vec::new();
    for trial in 0..6 {
        let pt = loop {
            let x = Fp3 {
                c0: rng.gen_range(ctx.p),
                c1: rng.gen_range(ctx.p),
                c2: rng.gen_range(ctx.p),
            };
            if let Some(qpt) = tmp.lift_x(x, &mut ops) {
                break qpt;
            }
        };
        if trial == 0 {
            let mut baby: HashMap<PointFp3, Vec<u64>> = HashMap::with_capacity(m as usize * 2);
            let mut cur = PointFp3::Inf;
            for j in 0..m {
                baby.entry(cur).or_default().push(j);
                cur = tmp.add(cur, pt, &mut ops);
            }
            let step = tmp.mul_scalar(pt, m, &mut ops);
            let mut giant = tmp.mul_scalar(pt, lo, &mut ops);
            let num_steps = (hi - lo) / m + 2;
            for i in 0..=num_steps {
                let ng = tmp.neg(giant);
                if let Some(js) = baby.get(&ng) {
                    for &j in js {
                        let ord = lo + i * m + j;
                        if ord >= lo && ord <= hi {
                            cands.push(ord);
                        }
                    }
                }
                giant = tmp.add(giant, step, &mut ops);
            }
            cands.sort_unstable();
            cands.dedup();
        } else {
            cands.retain(|&ord| tmp.mul_scalar(pt, ord, &mut ops) == PointFp3::Inf);
        }
        if cands.len() == 1 {
            return cands[0];
        }
    }
    cands.first().copied().unwrap_or(q + 1)
}

pub fn largest_prime_factor(mut n: u64) -> u64 {
    let mut best = 1u64;
    let mut d = 2u64;
    while d * d <= n {
        while n.is_multiple_of(d) {
            best = d;
            n /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        best = n;
    }
    best
}

/// Generate a genuine elliptic curve E/F_{p^3} with non-subfield coefficients A, B in F_{p^3}
/// and prime order (or small cofactor <= 6) so E(F_{p^3}) has a prime subgroup of order ~ p^3.
pub fn gen_curve_fp3(p: u64, rng: &mut SplitMix64) -> CurveFp3 {
    let ctx = Fp3Ctx::new(p);
    let q = p * p * p;
    let mut ops = OpCounter::default();
    loop {
        let a = Fp3 {
            c0: 1 + rng.gen_range(p - 1),
            c1: 1 + rng.gen_range(p - 1),
            c2: 1 + rng.gen_range(p - 1),
        };
        let b = Fp3 {
            c0: 1 + rng.gen_range(p - 1),
            c1: 1 + rng.gen_range(p - 1),
            c2: 1 + rng.gen_range(p - 1),
        };
        let a3 = ctx.mul(a, ctx.mul(a, a, &mut ops), &mut ops);
        let b2 = ctx.mul(b, b, &mut ops);
        let disc = ctx.add(ctx.scale(a3, 4 % p), ctx.scale(b2, 27 % p));
        if disc.is_zero() {
            continue;
        }
        let ord = count_curve_order_fp3(&ctx, a, b, rng);
        // Require prime order and typical Hasse-balanced subfield factor-base density |FB| ~ p/2
        if is_prime_u64(ord) && ord > q / 2 {
            let mut c = CurveFp3 {
                ctx,
                a,
                b,
                full_order: ord,
                sub_order: ord,
                gen: PointFp3::Inf,
            };
            let fb_cnt = c.subfield_factor_base(&mut ops).len();
            let lo_fb = (p as f64 * 0.44).floor() as usize;
            let hi_fb = (p as f64 * 0.58).ceil() as usize;
            if fb_cnt < lo_fb || fb_cnt > hi_fb {
                continue;
            }
            let g = loop {
                let x = Fp3 {
                    c0: rng.gen_range(p),
                    c1: rng.gen_range(p),
                    c2: rng.gen_range(p),
                };
                if let Some(pt) = c.lift_x(x, &mut ops) {
                    if pt != PointFp3::Inf {
                        break pt;
                    }
                }
            };
            c.gen = g;
            return c;
        }
    }
}

/// Matched cold <-1>-rho (W = 16) on E(F_{p^3}).
pub fn pollard_rho_neg_w16_fp3(
    curve: &CurveFp3,
    target: PointFp3,
    seed: u64,
) -> RhoResult {
    let t0 = std::time::Instant::now();
    let mut ops = OpCounter::default();
    let n = curve.sub_order;
    let mut rng = SplitMix64::new(seed);

    let canonical = |pt: PointFp3| -> (PointFp3, bool) {
        match pt {
            PointFp3::Inf => (PointFp3::Inf, false),
            PointFp3::Aff(x, y) => {
                let ny = curve.ctx.neg(y);
                if ny < y {
                    (PointFp3::Aff(x, ny), true)
                } else {
                    (PointFp3::Aff(x, y), false)
                }
            }
        }
    };

    // Build W=16 Fibonacci walk table in just 14 curve additions
    let mut r_a = [0u64; 16];
    let mut r_b = [0u64; 16];
    let mut r_pt = [PointFp3::Inf; 16];
    r_a[0] = 1;
    r_b[0] = 0;
    r_pt[0] = curve.gen;
    r_a[1] = 0;
    r_b[1] = 1;
    r_pt[1] = target;
    for i in 2..16 {
        r_a[i] = add_mod(r_a[i - 1], r_a[i - 2], n);
        r_b[i] = add_mod(r_b[i - 1], r_b[i - 2], n);
        r_pt[i] = curve.add(r_pt[i - 1], r_pt[i - 2], &mut ops);
    }

    let mut total_steps = 0u64;
    for restart in 0..64u64 {
        let hash_salt = rng.next_u64() | 1;
        let hash_x3 = |pt: PointFp3| -> usize {
            match pt {
                PointFp3::Inf => 0usize,
                PointFp3::Aff(x, _) => {
                    let h = x
                        .c0
                        .wrapping_mul(0x9e37_79b9_7f4a_7c15)
                        ^ x.c1.wrapping_mul(0xbf58_476d_1ce4_e5b9)
                        ^ x.c2.wrapping_mul(0x94d0_49bb_1331_11eb)
                        ^ hash_salt;
                    (h >> 60) as usize
                }
            }
        };

        let step_fn = |pt: PointFp3, a: u64, b: u64, ops: &mut OpCounter| -> (PointFp3, u64, u64) {
            let (cpt, flipped) = canonical(pt);
            let (ca, cb) = if flipped {
                (neg_mod(a, n), neg_mod(b, n))
            } else {
                (a, b)
            };
            let mut idx = hash_x3(cpt);
            if idx >= 14 {
                let npt = curve.add(cpt, cpt, ops);
                return (npt, add_mod(ca, ca, n), add_mod(cb, cb, n));
            }
            for _ in 0..14 {
                let npt = curve.add(cpt, r_pt[idx], ops);
                let (cnpt, flip_next) = canonical(npt);
                if flip_next && hash_x3(cnpt) == idx {
                    idx = (idx + 1) % 14;
                    continue;
                }
                let na = add_mod(ca, r_a[idx], n);
                let nb = add_mod(cb, r_b[idx], n);
                return (npt, na, nb);
            }
            let npt = curve.add(cpt, cpt, ops);
            (npt, add_mod(ca, ca, n), add_mod(cb, cb, n))
        };

        let s0 = (rng.next_u64() & 15) as usize;
        let s1 = (rng.next_u64() & 15) as usize;
        let a0 = add_mod(r_a[s0], r_a[s1], n);
        let b0 = add_mod(r_b[s0], r_b[s1], n);
        let x_pt = curve.add(r_pt[s0], r_pt[s1], &mut ops);

        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tort_pt, mut tort_a, mut tort_b) = (x_pt, a0, b0);
        let (mut hare_pt, mut hare_a, mut hare_b) = step_fn(x_pt, a0, b0, &mut ops);
        total_steps += 1;

        let max_steps = 40 * ((n as f64).sqrt() as u64 + 16);
        let mut found = false;
        while total_steps < max_steps * (restart + 1) {
            if canonical(tort_pt).0 == canonical(hare_pt).0 {
                found = true;
                break;
            }
            if power == lam {
                tort_pt = hare_pt;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let nxt = step_fn(hare_pt, hare_a, hare_b, &mut ops);
            hare_pt = nxt.0;
            hare_a = nxt.1;
            hare_b = nxt.2;
            lam += 1;
            total_steps += 1;
        }
        if !found {
            continue;
        }
        let (_, flip_t) = canonical(tort_pt);
        let (ta, tb) = if flip_t {
            (neg_mod(tort_a, n), neg_mod(tort_b, n))
        } else {
            (tort_a, tort_b)
        };
        let (_, flip_h) = canonical(hare_pt);
        let (ha, hb) = if flip_h {
            (neg_mod(hare_a, n), neg_mod(hare_b, n))
        } else {
            (hare_a, hare_b)
        };
        let db = sub_mod(tb, hb, n);
        if db != 0 {
            if let Some(inv_db) = inv_mod(db, n) {
                let da = sub_mod(ha, ta, n);
                let k = mul_mod(da, inv_db, n);
                if curve.mul_scalar(curve.gen, k, &mut ops) == target {
                    return RhoResult {
                        recovered_k: k,
                        verified: true,
                        steps: total_steps,
                        ops,
                        wall_ns: t0.elapsed().as_nanos() as u64,
                    };
                }
            }
        }
    }
    RhoResult {
        recovered_k: 0,
        verified: false,
        steps: total_steps,
        ops,
        wall_ns: t0.elapsed().as_nanos() as u64,
    }
}

// ---------- Semaev Polynomial & Factor-Base Ideal Constructors ----------

/// S_3(x_0, x_1, x_q) = (x_0 - x_1)^2 x_q^2 - 2((x_0+x_1)(x_0 x_1 + A) + 2B) x_q
///                      + (x_0 x_1 - A)^2 - 4 B (x_0 + x_1)
/// in F_p[x_0, x_1] (total degree 4).
pub fn semaev_s3_2var(a: u64, b: u64, x_q: u64, p: u64, order: MonomialOrder) -> Poly {
    let xq2 = mul_mod(x_q, x_q, p);
    let m = |e0: u16, e1: u16| Mon { e: [e0, e1, 0, 0] };
    let two = 2 % p;
    let four = 4 % p;
    let mut terms = Vec::new();
    // (x0^2 - 2 x0 x1 + x1^2) * xq^2
    terms.push((m(2, 0), xq2));
    terms.push((m(1, 1), neg_mod(mul_mod(two, xq2, p), p)));
    terms.push((m(0, 2), xq2));
    // -2 x_q (x0^2 x1 + x0 x1^2 + A x0 + A x1 + 2 B)
    let m2xq = neg_mod(mul_mod(two, x_q, p), p);
    terms.push((m(2, 1), m2xq));
    terms.push((m(1, 2), m2xq));
    terms.push((m(1, 0), mul_mod(m2xq, a, p)));
    terms.push((m(0, 1), mul_mod(m2xq, a, p)));
    terms.push((m(0, 0), mul_mod(m2xq, mul_mod(two, b, p), p)));
    // x0^2 x1^2 - 2 A x0 x1 + A^2 - 4 B x0 - 4 B x1
    terms.push((m(2, 2), 1));
    terms.push((m(1, 1), neg_mod(mul_mod(two, a, p), p)));
    terms.push((m(0, 0), mul_mod(a, a, p)));
    let m4b = neg_mod(mul_mod(four, b, p), p);
    terms.push((m(1, 0), m4b));
    terms.push((m(0, 1), m4b));
    Poly::from_terms(terms, p, order)
}

/// Elementary symmetric S_3^sym(e_1, e_2; x_q) where e_1 = x_0 + x_1, e_2 = x_0 x_1:
/// (e_1^2 - 4 e_2) x_q^2 - 2 (e_1 (e_2 + A) + 2 B) x_q + (e_2 - A)^2 - 4 B e_1
/// Total degree 2 in (e_1, e_2)!
pub fn semaev_s3_sym_2var(a: u64, b: u64, x_q: u64, p: u64, order: MonomialOrder) -> Poly {
    let xq2 = mul_mod(x_q, x_q, p);
    let m = |e0: u16, e1: u16| Mon { e: [e0, e1, 0, 0] };
    let two = 2 % p;
    let four = 4 % p;
    let m2xq = neg_mod(mul_mod(two, x_q, p), p);
    let m4b = neg_mod(mul_mod(four, b, p), p);
    let terms = vec![
        (m(2, 0), xq2),
        (m(0, 1), neg_mod(mul_mod(four, xq2, p), p)),
        (m(1, 1), m2xq),
        (m(1, 0), mul_mod(m2xq, a, p)),
        (m(0, 0), mul_mod(m2xq, mul_mod(two, b, p), p)),
        (m(0, 2), 1),
        (m(0, 1), neg_mod(mul_mod(two, a, p), p)),
        (m(0, 0), mul_mod(a, a, p)),
        (m(1, 0), m4b),
    ];
    Poly::from_terms(terms, p, order)
}

/// Trivariate S_3(x_0, x_1, x_2) = (e_2 - A)^2 - 4 e_1 (e_3 + B) in F_p[x_0, x_1, x_2] (deg 4).
pub fn semaev_s3_3var(a: u64, b: u64, p: u64, order: MonomialOrder) -> Poly {
    let m = |e0: u16, e1: u16, e2: u16| Mon { e: [e0, e1, e2, 0] };
    let two = 2 % p;
    let four = 4 % p;
    let m2 = neg_mod(two, p);
    let m2a = neg_mod(mul_mod(two, a, p), p);
    let m4b = neg_mod(mul_mod(four, b, p), p);
    let terms = vec![
        // x0^2 x1^2 + x0^2 x2^2 + x1^2 x2^2
        (m(2, 2, 0), 1),
        (m(2, 0, 2), 1),
        (m(0, 2, 2), 1),
        // -2 (x0^2 x1 x2 + x0 x1^2 x2 + x0 x1 x2^2)
        (m(2, 1, 1), m2),
        (m(1, 2, 1), m2),
        (m(1, 1, 2), m2),
        // -2 A (x0 x1 + x0 x2 + x1 x2)
        (m(1, 1, 0), m2a),
        (m(1, 0, 1), m2a),
        (m(0, 1, 1), m2a),
        // -4 B (x0 + x1 + x2) + A^2
        (m(1, 0, 0), m4b),
        (m(0, 1, 0), m4b),
        (m(0, 0, 1), m4b),
        (m(0, 0, 0), mul_mod(a, a, p)),
    ];
    Poly::from_terms(terms, p, order)
}

/// Trivariate symmetric S_3^sym(e_1, e_2, e_3) = (e_2 - A)^2 - 4 e_1 (e_3 + B) (deg 2!).
pub fn semaev_s3_sym_3var(a: u64, b: u64, p: u64, order: MonomialOrder) -> Poly {
    let m = |e0: u16, e1: u16, e2: u16| Mon { e: [e0, e1, e2, 0] };
    let terms = vec![
        (m(0, 2, 0), 1),
        (m(0, 1, 0), neg_mod(mul_mod(2 % p, a, p), p)),
        (m(0, 0, 0), mul_mod(a, a, p)),
        (m(1, 0, 1), neg_mod(4 % p, p)),
        (m(1, 0, 0), neg_mod(mul_mod(4 % p, b, p), p)),
    ];
    Poly::from_terms(terms, p, order)
}

/// Exact univariate factor-base vanishing polynomial P_B(x_{var_idx}) = prod_{b in xs} (x - b).
pub fn factor_base_vanishing(
    xs: &[u64],
    var_idx: usize,
    p: u64,
    order: MonomialOrder,
) -> Poly {
    let mut coeffs = vec![1u64];
    for &b in xs {
        let mut next = vec![0u64; coeffs.len() + 1];
        let nb = neg_mod(b % p, p);
        for (i, &c) in coeffs.iter().enumerate() {
            next[i] = add_mod(next[i], mul_mod(c, nb, p), p);
            next[i + 1] = add_mod(next[i + 1], c, p);
        }
        coeffs = next;
    }
    let mut terms = Vec::with_capacity(coeffs.len());
    for (deg, &c) in coeffs.iter().enumerate() {
        if c != 0 {
            let mut e = [0u16; 4];
            e[var_idx] = deg as u16;
            terms.push((Mon { e }, c));
        }
    }
    Poly::from_terms(terms, p, order)
}

/// Exact Vieta remainder of P_B(t) modulo (t^2 - e_1 t + e_2) in F_p[e_1, e_2]:
/// P_B(t) = Q(t)(t^2 - e_1 t + e_2) + R_1(e_1, e_2) t + R_0(e_1, e_2).
/// Returns (R_1, R_0), both of total degree |B| - 1!
pub fn vieta_fb_ideal_2var(xs: &[u64], p: u64, order: MonomialOrder) -> (Poly, Poly) {
    let mut ops = OpCounter::default();
    // Compute P_B(t) coefficients
    let mut coeffs = vec![1u64];
    for &b in xs {
        let mut next = vec![0u64; coeffs.len() + 1];
        let nb = neg_mod(b % p, p);
        for (i, &c) in coeffs.iter().enumerate() {
            next[i] = add_mod(next[i], mul_mod(c, nb, p), p);
            next[i + 1] = add_mod(next[i + 1], c, p);
        }
        coeffs = next;
    }
    let d = coeffs.len() - 1;
    // Compute t^k mod (t^2 - e_1 t + e_2) = A_k(e_1, e_2) * t + B_k(e_1, e_2)
    // Recurrence: A_0 = 0, B_0 = 1; A_1 = 1, B_1 = 0;
    // A_{k+1} = e_1 * A_k + B_k, B_{k+1} = -e_2 * A_k
    let e1_m = Mon::var(0);
    let e2_m = Mon::var(1);
    let mut ak = Poly::zero();
    let mut bk = Poly::constant(1, p);
    let mut r1 = Poly::zero();
    let mut r0 = Poly::zero();
    for &c in &coeffs {
        if c != 0 {
            r1 = r1.add(&ak.mul_term(c, Mon::ONE, p, &mut ops), p, order);
            r0 = r0.add(&bk.mul_term(c, Mon::ONE, p, &mut ops), p, order);
        }
        let next_a = ak.mul_term(1, e1_m, p, &mut ops).add(&bk, p, order);
        let next_b = ak.mul_term(neg_mod(1, p), e2_m, p, &mut ops);
        ak = next_a;
        bk = next_b;
    }
    let _ = d;
    (r1, r0)
}

/// Exact Vieta remainder of P_B(t) modulo (t^3 - e_1 t^2 + e_2 t - e_3) in F_p[e_1, e_2, e_3]:
/// returns (R_2, R_1, R_0), all of total degree |B| - 2.
pub fn vieta_fb_ideal_3var(xs: &[u64], p: u64, order: MonomialOrder) -> (Poly, Poly, Poly) {
    let mut ops = OpCounter::default();
    let mut coeffs = vec![1u64];
    for &b in xs {
        let mut next = vec![0u64; coeffs.len() + 1];
        let nb = neg_mod(b % p, p);
        for (i, &c) in coeffs.iter().enumerate() {
            next[i] = add_mod(next[i], mul_mod(c, nb, p), p);
            next[i + 1] = add_mod(next[i + 1], c, p);
        }
        coeffs = next;
    }
    // t^k mod (t^3 - e_1 t^2 + e_2 t - e_3) = A_k t^2 + B_k t + C_k
    let e1_m = Mon::var(0);
    let e2_m = Mon::var(1);
    let e3_m = Mon::var(2);
    let mut ak = Poly::zero();
    let mut bk = Poly::zero();
    let mut ck = Poly::constant(1, p);
    let (mut r2, mut r1, mut r0) = (Poly::zero(), Poly::zero(), Poly::zero());
    for &c in &coeffs {
        if c != 0 {
            r2 = r2.add(&ak.mul_term(c, Mon::ONE, p, &mut ops), p, order);
            r1 = r1.add(&bk.mul_term(c, Mon::ONE, p, &mut ops), p, order);
            r0 = r0.add(&ck.mul_term(c, Mon::ONE, p, &mut ops), p, order);
        }
        // t * (A t^2 + B t + C) = A (e_1 t^2 - e_2 t + e_3) + B t^2 + C t
        let next_a = ak.mul_term(1, e1_m, p, &mut ops).add(&bk, p, order);
        let next_b = ak
            .mul_term(neg_mod(1, p), e2_m, p, &mut ops)
            .add(&ck, p, order);
        let next_c = ak.mul_term(1, e3_m, p, &mut ops);
        ak = next_a;
        bk = next_b;
        ck = next_c;
    }
    (r2, r1, r0)
}

/// Expand S_3^sym(e_1, e_2; x_q) = 0 over F_{p^2} = F_p[u]/(u^2 - nr) into
/// 2 quadratic equations in F_p[e_1, e_2].
pub fn weil_descent_s3_sym_fp2(
    a: Fp2,
    b: Fp2,
    x_q: Fp2,
    p: u64,
    order: MonomialOrder,
) -> (Vec<Poly>, u64) {
    let nr = find_non_residue(p);
    let xq2 = x_q.mul(x_q, nr, p);
    let a2 = a.mul(a, nr, p);
    let axq = a.mul(x_q, nr, p);
    let bxq = b.mul(x_q, nr, p);
    let m = |e0: u16, e1: u16| Mon { e: [e0, e1, 0, 0] };

    // (e1^2 - 4 e2)*xq2 - 2*(e1*e2 + A*e1 + 2B)*x_q + e2^2 - 2A*e2 + A^2 - 4B*e1
    let mut t0 = Vec::new();
    let mut t1 = Vec::new();
    let mut push_fp2 = |mon: Mon, v: Fp2| {
        if v.c0 != 0 {
            t0.push((mon, v.c0));
        }
        if v.c1 != 0 {
            t1.push((mon, v.c1));
        }
    };
    push_fp2(m(2, 0), xq2);
    push_fp2(m(0, 1), Fp2::ZERO.sub(xq2.scale(4 % p, p), p));
    push_fp2(m(1, 1), Fp2::ZERO.sub(x_q.scale(2 % p, p), p));
    push_fp2(m(1, 0), Fp2::ZERO.sub(axq.scale(2 % p, p), p));
    push_fp2(m(0, 0), Fp2::ZERO.sub(bxq.scale(4 % p, p), p));
    push_fp2(m(0, 2), Fp2::ONE);
    push_fp2(m(0, 1), Fp2::ZERO.sub(a.scale(2 % p, p), p));
    push_fp2(m(0, 0), a2);
    push_fp2(m(1, 0), Fp2::ZERO.sub(b.scale(4 % p, p), p));

    (
        vec![Poly::from_terms(t0, p, order), Poly::from_terms(t1, p, order)],
        nr,
    )
}

/// Expand S_3^sym(e_1, e_2; x_q) = 0 over F_{p^3} into 3 quadratic equations in F_p[e_1, e_2].
pub fn weil_descent_s3_sym_fp3_2var(
    ctx: &Fp3Ctx,
    a: Fp3,
    b: Fp3,
    x_q: Fp3,
    order: MonomialOrder,
) -> Vec<Poly> {
    let mut dummy = OpCounter::default();
    let p = ctx.p;
    let xq2 = ctx.mul(x_q, x_q, &mut dummy);
    let a2 = ctx.mul(a, a, &mut dummy);
    let axq = ctx.mul(a, x_q, &mut dummy);
    let bxq = ctx.mul(b, x_q, &mut dummy);
    let m = |e0: u16, e1: u16| Mon { e: [e0, e1, 0, 0] };

    let mut ts = [Vec::new(), Vec::new(), Vec::new()];
    let mut push_fp3 = |mon: Mon, v: Fp3| {
        if v.c0 != 0 {
            ts[0].push((mon, v.c0));
        }
        if v.c1 != 0 {
            ts[1].push((mon, v.c1));
        }
        if v.c2 != 0 {
            ts[2].push((mon, v.c2));
        }
    };
    push_fp3(m(2, 0), xq2);
    push_fp3(m(0, 1), ctx.neg(ctx.scale(xq2, 4 % p)));
    push_fp3(m(1, 1), ctx.neg(ctx.scale(x_q, 2 % p)));
    push_fp3(m(1, 0), ctx.neg(ctx.scale(axq, 2 % p)));
    push_fp3(m(0, 0), ctx.neg(ctx.scale(bxq, 4 % p)));
    push_fp3(m(0, 2), Fp3::ONE);
    push_fp3(m(0, 1), ctx.neg(ctx.scale(a, 2 % p)));
    push_fp3(m(0, 0), a2);
    push_fp3(m(1, 0), ctx.neg(ctx.scale(b, 4 % p)));

    ts.into_iter()
        .map(|t| Poly::from_terms(t, p, order))
        .collect()
}

/// Expand S_3^sym(e_1, e_2, e_3) = (e_2 - A)^2 - 4 e_1 (e_3 + B) = 0 over F_{p^3}
/// into 3 equations (1 quadratic + 2 linear) in F_p[e_1, e_2, e_3].
pub fn weil_descent_s3_sym_fp3_3var(
    ctx: &Fp3Ctx,
    a: Fp3,
    b: Fp3,
    order: MonomialOrder,
) -> Vec<Poly> {
    let mut dummy = OpCounter::default();
    let p = ctx.p;
    let a2 = ctx.mul(a, a, &mut dummy);
    let m = |e0: u16, e1: u16, e2: u16| Mon { e: [e0, e1, e2, 0] };
    let mut ts = [Vec::new(), Vec::new(), Vec::new()];
    let mut push_fp3 = |mon: Mon, v: Fp3| {
        if v.c0 != 0 {
            ts[0].push((mon, v.c0));
        }
        if v.c1 != 0 {
            ts[1].push((mon, v.c1));
        }
        if v.c2 != 0 {
            ts[2].push((mon, v.c2));
        }
    };
    push_fp3(m(0, 2, 0), Fp3::ONE);
    push_fp3(m(0, 1, 0), ctx.neg(ctx.scale(a, 2 % p)));
    push_fp3(m(0, 0, 0), a2);
    push_fp3(m(1, 0, 1), ctx.neg(Fp3::from_fp(4 % p, p)));
    push_fp3(m(1, 0, 0), ctx.neg(ctx.scale(b, 4 % p)));

    ts.into_iter()
        .map(|t| Poly::from_terms(t, p, order))
        .collect()
}

/// Exact S_4(x_1, x_2, x_3, x_4) = Res_z(S_3(x_1, x_2, z), S_3(x_3, x_4, z)) evaluated over F_{p^3}.
pub fn eval_s4_fp3(
    ctx: &Fp3Ctx,
    a: Fp3,
    b: Fp3,
    xs: [u64; 3],
    x4: Fp3,
    ops: &mut OpCounter,
) -> Fp3 {
    let [x1, x2, x3] = xs;
    let s3_c = |u: Fp3, v: Fp3, ops: &mut OpCounter| -> (Fp3, Fp3, Fp3) {
        let p = ctx.p;
        let d = ctx.sub(u, v);
        let c2 = ctx.mul(d, d, ops);
        let s = ctx.add(u, v);
        let pr = ctx.mul(u, v, ops);
        let inner = ctx.add(ctx.mul(s, ctx.add(pr, a), ops), ctx.scale(b, 2 % p));
        let c1 = ctx.neg(ctx.scale(inner, 2 % p));
        let pa = ctx.sub(pr, a);
        let c0 = ctx.sub(ctx.mul(pa, pa, ops), ctx.scale(ctx.mul(b, s, ops), 4 % p));
        (c2, c1, c0)
    };
    let (a2, a1, a0) = s3_c(Fp3::from_fp(x1, ctx.p), Fp3::from_fp(x2, ctx.p), ops);
    let (b2, b1, b0) = s3_c(Fp3::from_fp(x3, ctx.p), x4, ops);
    let t1 = ctx.sub(ctx.mul(a2, b0, ops), ctx.mul(a0, b2, ops));
    let t2 = ctx.sub(ctx.mul(a2, b1, ops), ctx.mul(a1, b2, ops));
    let t3 = ctx.sub(ctx.mul(a1, b0, ops), ctx.mul(a0, b1, ops));
    ctx.sub(ctx.mul(t1, t1, ops), ctx.mul(t2, t3, ops))
}

/// Precomputed 35x35 inverse Vandermonde interpolator for exact symmetric S_4^sym(e_1, e_2, e_3; x_R)
/// over F_{p^3} (35 monomials of total degree <= 4 in (e_1, e_2, e_3)).
#[derive(Clone, Debug)]
pub struct S4SymInterpolator {
    pub p: u64,
    pub mons: Vec<Mon>,
    pub sample_triples: Vec<(u64, u64, u64)>,
    pub inv_vand: Vec<Vec<u64>>,
}

impl S4SymInterpolator {
    pub fn new(p: u64) -> Self {
        let mut mons = Vec::with_capacity(35);
        for d in 0..=4u16 {
            for i in 0..=d {
                for j in 0..=(d - i) {
                    let k = d - i - j;
                    mons.push(Mon { e: [i, j, k, 0] });
                }
            }
        }
        assert_eq!(mons.len(), 35);
        let mut rng = SplitMix64::new(0x54a5_7701_u64 ^ p);
        loop {
            let mut triples = Vec::with_capacity(35);
            let mut mat = vec![vec![0u64; 70]; 35];
            for r in 0..35 {
                let x1 = rng.gen_range(p);
                let x2 = rng.gen_range(p);
                let x3 = rng.gen_range(p);
                triples.push((x1, x2, x3));
                let e1 = add_mod(add_mod(x1, x2, p), x3, p);
                let e2 = add_mod(
                    add_mod(mul_mod(x1, x2, p), mul_mod(x1, x3, p), p),
                    mul_mod(x2, x3, p),
                    p,
                );
                let e3 = mul_mod(mul_mod(x1, x2, p), x3, p);
                let pe1 = [
                    1,
                    e1,
                    mul_mod(e1, e1, p),
                    mul_mod(mul_mod(e1, e1, p), e1, p),
                    mul_mod(mul_mod(e1, e1, p), mul_mod(e1, e1, p), p),
                ];
                let pe2 = [
                    1,
                    e2,
                    mul_mod(e2, e2, p),
                    mul_mod(mul_mod(e2, e2, p), e2, p),
                    mul_mod(mul_mod(e2, e2, p), mul_mod(e2, e2, p), p),
                ];
                let pe3 = [
                    1,
                    e3,
                    mul_mod(e3, e3, p),
                    mul_mod(mul_mod(e3, e3, p), e3, p),
                    mul_mod(mul_mod(e3, e3, p), mul_mod(e3, e3, p), p),
                ];
                for (c, mon) in mons.iter().enumerate() {
                    let v = mul_mod(
                        mul_mod(pe1[mon.e[0] as usize], pe2[mon.e[1] as usize], p),
                        pe3[mon.e[2] as usize],
                        p,
                    );
                    mat[r][c] = v;
                }
                mat[r][35 + r] = 1;
            }
            // Gauss-Jordan invert 35x35 over F_p
            let mut ok = true;
            for col in 0..35 {
                let mut piv = col;
                while piv < 35 && mat[piv][col] == 0 {
                    piv += 1;
                }
                if piv == 35 {
                    ok = false;
                    break;
                }
                mat.swap(col, piv);
                let inv = inv_mod(mat[col][col], p).expect("nonzero pivot");
                for item in &mut mat[col][col..70] {
                    *item = mul_mod(*item, inv, p);
                }
                let piv_row = mat[col].clone();
                for (r, row) in mat.iter_mut().enumerate() {
                    if r != col && row[col] != 0 {
                        let f = row[col];
                        for (cell, &pv) in row[col..70].iter_mut().zip(&piv_row[col..70]) {
                            *cell = sub_mod(*cell, mul_mod(f, pv, p), p);
                        }
                    }
                }
            }
            if ok {
                let inv_vand = mat.into_iter().map(|row| row[35..70].to_vec()).collect();
                return Self {
                    p,
                    mons,
                    sample_triples: triples,
                    inv_vand,
                };
            }
        }
    }

    /// Build the exact 3 Weil-descent polynomials in F_p[e_1, e_2, e_3] for S_4^sym(e_1, e_2, e_3; x_r) = 0.
    pub fn build_fp3_system(
        &self,
        ctx: &Fp3Ctx,
        a: Fp3,
        b: Fp3,
        x_r: Fp3,
        order: MonomialOrder,
        ops: &mut OpCounter,
    ) -> Vec<Poly> {
        let mut vals = Vec::with_capacity(35);
        for &(x1, x2, x3) in &self.sample_triples {
            vals.push(eval_s4_fp3(ctx, a, b, [x1, x2, x3], x_r, ops));
        }
        let mut ts = [Vec::new(), Vec::new(), Vec::new()];
        for r in 0..35 {
            let mut s0 = 0u64;
            let mut s1 = 0u64;
            let mut s2 = 0u64;
            for (&w, val) in self.inv_vand[r].iter().zip(&vals) {
                if w != 0 {
                    s0 = add_mod(s0, mul_mod(w, val.c0, self.p), self.p);
                    s1 = add_mod(s1, mul_mod(w, val.c1, self.p), self.p);
                    s2 = add_mod(s2, mul_mod(w, val.c2, self.p), self.p);
                    ops.add_mul(3);
                }
            }
            if s0 != 0 {
                ts[0].push((self.mons[r], s0));
            }
            if s1 != 0 {
                ts[1].push((self.mons[r], s1));
            }
            if s2 != 0 {
                ts[2].push((self.mons[r], s2));
            }
        }
        ts.into_iter()
            .map(|t| Poly::from_terms(t, self.p, order))
            .collect()
    }

    /// Build S_4^sym(e_1, e_2, e_3; x_q) over prime field F_p (for Panel 3 S_4 regularity audit).
    pub fn build_fp_poly(
        &self,
        a: u64,
        b: u64,
        x_q: u64,
        order: MonomialOrder,
    ) -> Poly {
        let p = self.p;
        let s3_c = |u: u64, v: u64| -> (u64, u64, u64) {
            let d = sub_mod(u, v, p);
            let c2 = mul_mod(d, d, p);
            let s = add_mod(u, v, p);
            let pr = mul_mod(u, v, p);
            let inner = add_mod(mul_mod(s, add_mod(pr, a, p), p), mul_mod(2 % p, b, p), p);
            let c1 = neg_mod(mul_mod(2 % p, inner, p), p);
            let pa = sub_mod(pr, a, p);
            let c0 = sub_mod(mul_mod(pa, pa, p), mul_mod(4 % p, mul_mod(b, s, p), p), p);
            (c2, c1, c0)
        };
        let mut vals = Vec::with_capacity(35);
        for &(x1, x2, x3) in &self.sample_triples {
            let (a2, a1, a0) = s3_c(x1, x2);
            let (b2, b1, b0) = s3_c(x3, x_q);
            let t1 = sub_mod(mul_mod(a2, b0, p), mul_mod(a0, b2, p), p);
            let t2 = sub_mod(mul_mod(a2, b1, p), mul_mod(a1, b2, p), p);
            let t3 = sub_mod(mul_mod(a1, b0, p), mul_mod(a0, b1, p), p);
            vals.push(sub_mod(mul_mod(t1, t1, p), mul_mod(t2, t3, p), p));
        }
        let mut terms = Vec::new();
        for r in 0..35 {
            let mut acc = 0u64;
            for (&w, &val) in self.inv_vand[r].iter().zip(&vals) {
                if w != 0 {
                    acc = add_mod(acc, mul_mod(w, val, p), p);
                }
            }
            if acc != 0 {
                terms.push((self.mons[r], acc));
            }
        }
        Poly::from_terms(terms, p, order)
    }
}
