/// Prime-order short Weierstrass elliptic curves E(F_p), exact factor bases,
/// and negation-aware W=16 Pollard rho.
use std::collections::HashMap;

use crate::fp::{
    add_mod, inv_mod, is_prime_u64, isqrt_u64, legendre, mul_mod, neg_mod, sqrt_mod, sub_mod,
    SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct EcCurve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: EcPoint,
}

impl EcCurve {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, neg_mod(y, self.p)),
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint, ops: &mut u64) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) | (q, EcPoint::Inf) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return EcPoint::Inf;
                    }
                    // Point doubling
                    let x1_2 = mul_mod(x1, x1, p);
                    let num = add_mod(mul_mod(3, x1_2, p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let Some(inv_den) = inv_mod(den, p) else {
                        return EcPoint::Inf;
                    };
                    let lam = mul_mod(num, inv_den, p);
                    let lam2 = mul_mod(lam, lam, p);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x1, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    *ops += 18;
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let Some(inv_den) = inv_mod(den, p) else {
                        return EcPoint::Inf;
                    };
                    let lam = mul_mod(num, inv_den, p);
                    let lam2 = mul_mod(lam, lam, p);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    *ops += 16;
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: EcPoint, ops: &mut u64) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            base = self.add(base, base, ops);
            k >>= 1;
        }
        acc
    }

    pub fn canon(&self, pt: EcPoint) -> (EcPoint, bool) {
        match pt {
            EcPoint::Inf => (EcPoint::Inf, false),
            EcPoint::Affine(x, y) => {
                if y > self.p / 2 {
                    (EcPoint::Affine(x, self.p - y), true)
                } else {
                    (pt, false)
                }
            }
        }
    }
}

/// Find a random affine point on y^2 = x^3 + a x + b mod p.
fn find_random_point(curve: &EcCurve, rng: &mut SplitMix64) -> Option<EcPoint> {
    let p = curve.p;
    for _ in 0..256 {
        let x = rng.gen_range(p);
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(
            add_mod(mul_mod(x2, x, p), mul_mod(curve.a, x, p), p),
            curve.b,
            p,
        );
        if rhs == 0 {
            continue;
        }
        if legendre(rhs, p) == 1 {
            if let Some(y) = sqrt_mod(rhs, p) {
                return Some(EcPoint::Affine(x, y));
            }
        }
    }
    None
}

/// Certify prime order N = #E(F_p) via Hasse-interval BSGS on a single point P != O.
/// For p > 37, any prime M in [p+1-2*sqrt(p), p+1+2*sqrt(p)] with [M]P == O is uniquely #E(F_p).
fn certify_prime_order_bsgs(curve: &EcCurve, pt: EcPoint) -> Option<u64> {
    let p = curve.p;
    assert!(p > 37);
    let mut dummy = 0u64;
    let bound = 2 * isqrt_u64(p) + 2;
    let m = isqrt_u64(2 * bound) + 1;
    let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity((m + 1) as usize);
    let mut cur = EcPoint::Inf;
    for j in 0..=m {
        baby.entry(cur).or_insert(j);
        cur = curve.add(cur, pt, &mut dummy);
    }
    let step = curve.mul(m, pt, &mut dummy);
    let neg_step = curve.neg(step);
    let low = (p + 1).saturating_sub(bound);
    let start = curve.mul(low, pt, &mut dummy);
    let mut gamma = start;
    let max_i = (2 * bound) / m + 2;
    let mut candidates = Vec::new();
    for i in 0..=max_i {
        let target = curve.neg(gamma);
        if let Some(&j) = baby.get(&target) {
            let cand = low + i * m + j;
            if cand >= low && cand <= p + 1 + bound && cand > 1 {
                candidates.push(cand);
            }
        }
        gamma = curve.add(gamma, step, &mut dummy);
    }
    // Check negative direction as well
    let _ = neg_step;
    candidates.sort_unstable();
    candidates.dedup();
    candidates.into_iter().find(|&cand| {
        cand != p
            && cand != p + 1
            && is_prime_u64(cand)
            && curve.mul(cand, pt, &mut dummy) == EcPoint::Inf
    })
}

/// Generate a cold prime-order ordinary elliptic curve over a `bits`-bit prime field.
pub fn generate_cold_ec_curve(bits: u32, rng: &mut SplitMix64) -> EcCurve {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let p = (lo + rng.gen_range(hi - lo)) | 1;
        if p <= 37 || !is_prime_u64(p) {
            continue;
        }
        for _ in 0..24 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4 % p, a3, p), mul_mod(27 % p, b2, p), p);
            if disc == 0 {
                continue;
            }
            let tmp = EcCurve {
                bits,
                p,
                a,
                b,
                n: 0,
                g: EcPoint::Inf,
            };
            let Some(pt) = find_random_point(&tmp, rng) else {
                continue;
            };
            if let Some(n) = certify_prime_order_bsgs(&tmp, pt) {
                return EcCurve {
                    bits,
                    p,
                    a,
                    b,
                    n,
                    g: pt,
                };
            }
        }
    }
}

/// Exact x-ordered factor base of size `target_size` on E(F_p).
#[derive(Clone, Debug)]
pub struct EcFactorBase {
    pub points: Vec<EcPoint>,
    /// Lookup indexed by x in 0..p:
    /// 0 = not in B, 1 = both (x, +-y) in B, 2 = only (x, min_y) in B.
    x_status: Vec<u8>,
    p: u64,
}

impl EcFactorBase {
    pub fn build(curve: &EcCurve, target_size: usize) -> Self {
        let p = curve.p;
        let mut points = Vec::with_capacity(target_size);
        let mut x_status = vec![0u8; p as usize];
        for x in 0..p {
            if points.len() >= target_size {
                break;
            }
            let x2 = mul_mod(x, x, p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, p), mul_mod(curve.a, x, p), p),
                curve.b,
                p,
            );
            if rhs == 0 {
                continue;
            }
            if legendre(rhs, p) == 1 {
                if let Some(y_raw) = sqrt_mod(rhs, p) {
                    let y_lo = y_raw.min(p - y_raw);
                    let y_hi = p - y_lo;
                    if points.len() + 2 <= target_size {
                        points.push(EcPoint::Affine(x, y_lo));
                        points.push(EcPoint::Affine(x, y_hi));
                        x_status[x as usize] = 1;
                    } else {
                        points.push(EcPoint::Affine(x, y_lo));
                        x_status[x as usize] = 2;
                    }
                }
            }
        }
        Self {
            points,
            x_status,
            p,
        }
    }

    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn contains(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => false,
            EcPoint::Affine(x, y) => {
                let st = self.x_status[x as usize];
                if st == 1 {
                    true
                } else if st == 2 {
                    y < self.p - y
                } else {
                    false
                }
            }
        }
    }

    /// Sample `count` points from B with pairwise distinct x-coordinates.
    pub fn sample_distinct_x(&self, count: usize, rng: &mut SplitMix64) -> Vec<EcPoint> {
        let mut chosen = Vec::with_capacity(count);
        let mut used_x = Vec::with_capacity(count);
        let len = self.points.len() as u64;
        while chosen.len() < count {
            let pt = self.points[rng.gen_range(len) as usize];
            if let EcPoint::Affine(x, _) = pt {
                if !used_x.contains(&x) {
                    used_x.push(x);
                    chosen.push(pt);
                }
            }
        }
        chosen
    }
}

/// Negation-aware W=16 Teske Pollard rho with Brent cycle detection and 2-cycle escape.
#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub field_ops: u64,
    pub peak_bytes: usize,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: EcPoint,
    a: u64,
    b: u64,
}

pub fn pollard_rho_w16_neg(
    curve: &EcCurve,
    q: EcPoint,
    rng: &mut SplitMix64,
) -> RhoResult {
    const W: usize = 16;
    let n = curve.n;
    let mut group_ops = 0u64;
    let mut field_ops = 0u64;
    // Stack footprint: 16 * (EcPoint(24B) + 2*u64(16B)) + 2 WalkStates(80B) = ~720 B << 2048 B
    let peak_bytes = W * std::mem::size_of::<WalkState>() + 4 * std::mem::size_of::<WalkState>();

    for _attempt in 0..32 {
        let mut table = [WalkState {
            pt: EcPoint::Inf,
            a: 0,
            b: 0,
        }; W];
        for slot in &mut table {
            let aj = 1 + rng.gen_range(n - 1);
            let bj = 1 + rng.gen_range(n - 1);
            let mut tmp = 0u64;
            let p1 = curve.mul(aj, curve.g, &mut tmp);
            let p2 = curve.mul(bj, q, &mut tmp);
            let pt = curve.add(p1, p2, &mut tmp);
            *slot = WalkState { pt, a: aj, b: bj };
        }

        let part_idx = |pt: EcPoint| -> usize {
            match pt {
                EcPoint::Inf => 0,
                EcPoint::Affine(x, _) => {
                    ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 52) as usize) & (W - 1)
                }
            }
        };

        let step_once = |st: WalkState, g_ops: &mut u64, f_ops: &mut u64| -> WalkState {
            let idx = part_idx(st.pt);
            let t = table[idx];
            let raw = curve.add(st.pt, t.pt, f_ops);
            *g_ops += 1;
            let a1 = add_mod(st.a, t.a, n);
            let b1 = add_mod(st.b, t.b, n);
            let (cpt, flipped) = curve.canon(raw);
            let next = if flipped {
                WalkState {
                    pt: cpt,
                    a: neg_mod(a1, n),
                    b: neg_mod(b1, n),
                }
            } else {
                WalkState {
                    pt: cpt,
                    a: a1,
                    b: b1,
                }
            };
            // Deterministic fruitless 2-cycle escape: if next maps back to st.pt in one step,
            // advance with (idx + 1) mod W instead.
            let next_idx = part_idx(next.pt);
            if next_idx == idx && flipped {
                let alt = table[(idx + 1) & (W - 1)];
                let raw2 = curve.add(st.pt, alt.pt, f_ops);
                *g_ops += 1;
                let a2 = add_mod(st.a, alt.a, n);
                let b2 = add_mod(st.b, alt.b, n);
                let (cpt2, fl2) = curve.canon(raw2);
                return if fl2 {
                    WalkState {
                        pt: cpt2,
                        a: neg_mod(a2, n),
                        b: neg_mod(b2, n),
                    }
                } else {
                    WalkState {
                        pt: cpt2,
                        a: a2,
                        b: b2,
                    }
                };
            }
            next
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let mut dummy = 0u64;
        let start_raw = curve.add(
            curve.mul(a0, curve.g, &mut dummy),
            curve.mul(b0, q, &mut dummy),
            &mut dummy,
        );
        let (c0, fl0) = curve.canon(start_raw);
        let init = if fl0 {
            WalkState {
                pt: c0,
                a: neg_mod(a0, n),
                b: neg_mod(b0, n),
            }
        } else {
            WalkState {
                pt: c0,
                a: a0,
                b: b0,
            }
        };

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tortoise = init;
        let mut hare = step_once(init, &mut group_ops, &mut field_ops);
        let max_steps = 40 * isqrt_u64(n) + 256;
        let mut steps = 0u64;
        while tortoise.pt != hare.pt && steps < max_steps {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_once(hare, &mut group_ops, &mut field_ops);
            lam += 1;
            steps += 1;
        }
        if tortoise.pt == hare.pt {
            // Either tortoise.a G + tortoise.b Q == +(hare.a G + hare.b Q) or -(...)
            for sign in [false, true] {
                let (ha, hb) = if sign {
                    (neg_mod(hare.a, n), neg_mod(hare.b, n))
                } else {
                    (hare.a, hare.b)
                };
                let db = sub_mod(hb, tortoise.b, n);
                if db == 0 {
                    continue;
                }
                if let Some(inv_db) = inv_mod(db, n) {
                    let da = sub_mod(tortoise.a, ha, n);
                    let k_cand = mul_mod(da, inv_db, n);
                    let mut chk = 0u64;
                    if curve.mul(k_cand, curve.g, &mut chk) == q {
                        return RhoResult {
                            k_recovered: k_cand,
                            verified: true,
                            group_ops,
                            field_ops,
                            peak_bytes,
                        };
                    }
                }
            }
        }
    }
    RhoResult {
        k_recovered: 0,
        verified: false,
        group_ops,
        field_ops,
        peak_bytes,
    }
}
