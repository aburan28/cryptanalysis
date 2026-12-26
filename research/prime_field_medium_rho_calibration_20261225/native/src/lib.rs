#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::f64::consts::PI;

// ============================================================================
// Deterministic PRNG & Number Theory Helpers
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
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
    pub fn below(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    #[inline]
    pub fn nonzero_below(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 1);
        1 + self.below(bound - 1)
    }
}

#[inline]
pub fn mix64(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[inline]
pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    while ((x + 1) as u128) * ((x + 1) as u128) <= n as u128 {
        x += 1;
    }
    x
}

#[inline]
pub fn mod_mul_u64(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

#[inline]
pub fn mod_add_u64(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn mod_sub_u64(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

pub fn mod_pow_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) != 0 {
            res = mod_mul_u64(res, base, m);
        }
        base = mod_mul_u64(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = a as i128;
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
        t += m as i128;
    }
    Some(t as u64)
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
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
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul_u64(x, x, n);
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

// ============================================================================
// Fast u64 Montgomery Arithmetic (for odd primes p < 2^62)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct MontCtx {
    pub p: u64,
    pub half_p: u64,
    pub n_inv: u64,
    pub r: u64,
    pub r2: u64,
}

impl MontCtx {
    pub fn new(p: u64) -> Self {
        assert!(p > 3 && (p & 1) == 1 && p < (1u64 << 62));
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(inv)));
        }
        let n_inv = inv.wrapping_neg();
        let r = ((1u128 << 64) % (p as u128)) as u64;
        let r2 = (((r as u128) * (r as u128)) % (p as u128)) as u64;
        Self {
            p,
            half_p: (p - 1) >> 1,
            n_inv,
            r,
            r2,
        }
    }

    #[inline(always)]
    pub fn redc(&self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.n_inv);
        let u = ((t + (m as u128) * (self.p as u128)) >> 64) as u64;
        if u >= self.p {
            u - self.p
        } else {
            u
        }
    }

    #[inline(always)]
    pub fn to_mont(&self, x: u64) -> u64 {
        self.redc(((x % self.p) as u128) * (self.r2 as u128))
    }

    #[inline(always)]
    pub fn from_mont(&self, x: u64) -> u64 {
        self.redc(x as u128)
    }

    #[inline(always)]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline(always)]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    #[inline(always)]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline(always)]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        self.redc((a as u128) * (b as u128))
    }

    #[inline(always)]
    pub fn sqr(&self, a: u64) -> u64 {
        self.redc((a as u128) * (a as u128))
    }

    #[inline]
    pub fn inv(&self, a_mont: u64) -> Option<u64> {
        let std_val = self.from_mont(a_mont);
        let inv_std = mod_inv_u64(std_val, self.p)?;
        Some(self.to_mont(inv_std))
    }
}

// ============================================================================
// Short Weierstrass Prime-Order Curve E(F_p): y^2 = x^3 + a*x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct MontPoint {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl MontPoint {
    pub const INF: Self = Self {
        x: 0,
        y: 0,
        inf: true,
    };
}

#[derive(Clone, Debug)]
pub struct CurveSpec {
    pub bits: u32,
    pub curve_idx: usize,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order_n: u64,
    pub gx: u64,
    pub gy: u64,
    pub j_inv: u64,
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub spec: CurveSpec,
    pub mont: MontCtx,
    pub a_mont: u64,
    pub b_mont: u64,
    pub g: MontPoint,
}

impl Curve {
    pub fn new(spec: CurveSpec) -> Result<Self, String> {
        if !is_prime_u64(spec.p) {
            return Err(format!("p={} is not prime", spec.p));
        }
        if !is_prime_u64(spec.order_n) {
            return Err(format!("order_n={} is not prime", spec.order_n));
        }
        if spec.p == spec.order_n {
            return Err(format!("anomalous curve p == order_n == {}", spec.p));
        }
        let lo = 1u64 << (spec.bits - 1);
        let hi = 1u64 << spec.bits;
        if !(spec.order_n > lo && spec.order_n < hi) {
            return Err(format!(
                "order_n={} out of {}-bit range",
                spec.order_n, spec.bits
            ));
        }
        let diff = (spec.p as i128 + 1 - spec.order_n as i128).unsigned_abs();
        let hasse = 2u128 * (isqrt_u64(spec.p) as u128);
        if diff > hasse {
            return Err(format!("Hasse bound violated for p={}", spec.p));
        }
        let mont = MontCtx::new(spec.p);
        let a_mont = mont.to_mont(spec.a);
        let b_mont = mont.to_mont(spec.b);
        let a3 = mod_pow_u64(spec.a, 3, spec.p);
        let b2 = mod_pow_u64(spec.b, 2, spec.p);
        let disc = mod_add_u64(
            mod_mul_u64(4, a3, spec.p),
            mod_mul_u64(27, b2, spec.p),
            spec.p,
        );
        if disc == 0 {
            return Err("singular curve".to_string());
        }
        let j_num = mod_mul_u64(1728 % spec.p, mod_mul_u64(4, a3, spec.p), spec.p);
        let j_calc = mod_mul_u64(j_num, mod_inv_u64(disc, spec.p).unwrap(), spec.p);
        if j_calc != spec.j_inv || j_calc == 0 || j_calc == 1728 % spec.p {
            return Err(format!(
                "j-invariant mismatch or special: calc={}, spec={}",
                j_calc, spec.j_inv
            ));
        }
        let g = MontPoint {
            x: mont.to_mont(spec.gx),
            y: mont.to_mont(spec.gy),
            inf: false,
        };
        let curve = Self {
            spec,
            mont,
            a_mont,
            b_mont,
            g,
        };
        if !curve.is_on_curve(g) {
            return Err("generator G not on curve".to_string());
        }
        let ng = curve.scalar_mul(g, curve.spec.order_n);
        if !ng.inf {
            return Err("[N]G != O".to_string());
        }
        Ok(curve)
    }

    pub fn is_on_curve(&self, pt: MontPoint) -> bool {
        if pt.inf {
            return true;
        }
        let m = &self.mont;
        let y2 = m.sqr(pt.y);
        let x2 = m.sqr(pt.x);
        let x3 = m.mul(x2, pt.x);
        let ax = m.mul(self.a_mont, pt.x);
        let rhs = m.add(m.add(x3, ax), self.b_mont);
        y2 == rhs
    }

    #[inline(always)]
    pub fn neg(&self, pt: MontPoint) -> MontPoint {
        if pt.inf {
            pt
        } else {
            MontPoint {
                x: pt.x,
                y: self.mont.neg(pt.y),
                inf: false,
            }
        }
    }

    /// Canonicalize `pt` modulo `{+-1}` so standard `y <= (p - 1) / 2`.
    /// Returns `(canonical_pt, was_negated, x_std, y_std)`.
    #[inline(always)]
    pub fn canonicalize(&self, pt: MontPoint) -> (MontPoint, bool, u64, u64) {
        if pt.inf {
            return (pt, false, u64::MAX, u64::MAX);
        }
        let x_std = self.mont.from_mont(pt.x);
        let y_std = self.mont.from_mont(pt.y);
        if y_std > self.mont.half_p {
            let neg_y_std = self.mont.p - y_std;
            let neg_pt = MontPoint {
                x: pt.x,
                y: self.mont.neg(pt.y),
                inf: false,
            };
            (neg_pt, true, x_std, neg_y_std)
        } else {
            (pt, false, x_std, y_std)
        }
    }

    #[inline(always)]
    pub fn to_std_coords(&self, pt: MontPoint) -> (u64, u64) {
        if pt.inf {
            (u64::MAX, u64::MAX)
        } else {
            (self.mont.from_mont(pt.x), self.mont.from_mont(pt.y))
        }
    }

    #[inline]
    pub fn dbl(&self, p: MontPoint) -> MontPoint {
        if p.inf || p.y == 0 {
            return MontPoint::INF;
        }
        let m = &self.mont;
        let x2 = m.sqr(p.x);
        let num = m.add(m.add(x2, m.add(x2, x2)), self.a_mont);
        let den = m.add(p.y, p.y);
        let inv_den = match m.inv(den) {
            Some(v) => v,
            None => return MontPoint::INF,
        };
        let lam = m.mul(num, inv_den);
        let x3 = m.sub(m.sub(m.sqr(lam), p.x), p.x);
        let y3 = m.sub(m.mul(lam, m.sub(p.x, x3)), p.y);
        MontPoint {
            x: x3,
            y: y3,
            inf: false,
        }
    }

    #[inline]
    pub fn add(&self, p: MontPoint, q: MontPoint) -> MontPoint {
        if p.inf {
            return q;
        }
        if q.inf {
            return p;
        }
        if p.x == q.x {
            if p.y == q.y {
                return self.dbl(p);
            }
            return MontPoint::INF;
        }
        let m = &self.mont;
        let dx = m.sub(q.x, p.x);
        let dy = m.sub(q.y, p.y);
        let inv_dx = match m.inv(dx) {
            Some(v) => v,
            None => return MontPoint::INF,
        };
        let lam = m.mul(dy, inv_dx);
        let x3 = m.sub(m.sub(m.sqr(lam), p.x), q.x);
        let y3 = m.sub(m.mul(lam, m.sub(p.x, x3)), p.y);
        MontPoint {
            x: x3,
            y: y3,
            inf: false,
        }
    }

    /// Simultaneous Montgomery batched affine addition across `n` pairs.
    /// Guarantees bit-identical results to `self.add(lhs[i], rhs[i])` for all pairs
    /// (including identity, doubling, and inverse degeneracies).
    pub fn batch_add(
        &self,
        lhs: &[MontPoint],
        rhs: &[MontPoint],
        out: &mut [MontPoint],
        active: &mut [usize],
        dx_buf: &mut [u64],
        pref_buf: &mut [u64],
    ) {
        let n = lhs.len();
        debug_assert_eq!(n, rhs.len());
        debug_assert_eq!(n, out.len());
        let m = &self.mont;
        let mut count = 0usize;
        for i in 0..n {
            let p = lhs[i];
            let q = rhs[i];
            if p.inf || q.inf || p.x == q.x {
                out[i] = self.add(p, q);
            } else {
                let dx = m.sub(q.x, p.x);
                active[count] = i;
                dx_buf[count] = dx;
                pref_buf[count] = if count == 0 {
                    dx
                } else {
                    m.mul(pref_buf[count - 1], dx)
                };
                count += 1;
            }
        }
        if count == 0 {
            return;
        }
        let mut inv_acc = m.inv(pref_buf[count - 1]).expect("dx product nonzero mod p");
        for k in (1..count).rev() {
            let inv_dx = m.mul(inv_acc, pref_buf[k - 1]);
            inv_acc = m.mul(inv_acc, dx_buf[k]);
            let i = active[k];
            let p = lhs[i];
            let q = rhs[i];
            let dy = m.sub(q.y, p.y);
            let lam = m.mul(dy, inv_dx);
            let x3 = m.sub(m.sub(m.sqr(lam), p.x), q.x);
            let y3 = m.sub(m.mul(lam, m.sub(p.x, x3)), p.y);
            out[i] = MontPoint {
                x: x3,
                y: y3,
                inf: false,
            };
        }
        let i0 = active[0];
        let p0 = lhs[i0];
        let q0 = rhs[i0];
        let dy0 = m.sub(q0.y, p0.y);
        let lam0 = m.mul(dy0, inv_acc);
        let x3_0 = m.sub(m.sub(m.sqr(lam0), p0.x), q0.x);
        let y3_0 = m.sub(m.mul(lam0, m.sub(p0.x, x3_0)), p0.y);
        out[i0] = MontPoint {
            x: x3_0,
            y: y3_0,
            inf: false,
        };
    }

    pub fn scalar_mul(&self, mut base: MontPoint, mut k: u64) -> MontPoint {
        let mut acc = MontPoint::INF;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.dbl(base);
            }
        }
        acc
    }

    pub fn scalar_mul_counted(&self, mut base: MontPoint, mut k: u64) -> (MontPoint, u64) {
        let mut acc = MontPoint::INF;
        let mut ops = 0u64;
        while k > 0 {
            if (k & 1) != 0 {
                if !acc.inf {
                    ops += 1;
                }
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.dbl(base);
                ops += 1;
            }
        }
        (acc, ops)
    }
}

/// Precomputed `[2^k]G` and `[2^k]Q` tables for exact counted setup of `[a]G + [b]Q`.
pub struct PowerTable {
    pub pow_g: Vec<MontPoint>,
    pub pow_q: Vec<MontPoint>,
    pub build_ops: u64,
}

impl PowerTable {
    pub fn build(curve: &Curve, q_pt: MontPoint) -> Self {
        let bits = curve.spec.bits as usize;
        let mut pow_g = Vec::with_capacity(bits);
        let mut pow_q = Vec::with_capacity(bits);
        let mut cg = curve.g;
        let mut cq = q_pt;
        let mut build_ops = 0u64;
        for i in 0..bits {
            pow_g.push(cg);
            pow_q.push(cq);
            if i + 1 < bits {
                cg = curve.dbl(cg);
                cq = curve.dbl(cq);
                build_ops += 2;
            }
        }
        Self {
            pow_g,
            pow_q,
            build_ops,
        }
    }

    pub fn lincomb(&self, curve: &Curve, a: u64, b: u64) -> (MontPoint, u64) {
        let mut acc = MontPoint::INF;
        let mut ops = 0u64;
        for (bit, &pg) in self.pow_g.iter().enumerate() {
            if ((a >> bit) & 1) != 0 {
                if !acc.inf {
                    ops += 1;
                }
                acc = curve.add(acc, pg);
            }
        }
        for (bit, &pq) in self.pow_q.iter().enumerate() {
            if ((b >> bit) & 1) != 0 {
                if !acc.inf {
                    ops += 1;
                }
                acc = curve.add(acc, pq);
            }
        }
        (acc, ops)
    }
}

// ============================================================================
// Panel 1: Matched Pollard Rho (plain & negation w/ escape_full) + DP Replay
// ============================================================================

const RHO_WINDOW: u32 = 32;

#[inline(always)]
fn point_hash(x_std: u64, y_std: u64, walk_seed: u64) -> u64 {
    mix64(x_std ^ walk_seed) ^ mix64(y_std.wrapping_mul(0xD6E8_FEB8_6659_FD93) ^ (walk_seed >> 17))
}

#[inline(always)]
fn step_index(h: u64, r_mask: usize) -> usize {
    ((h >> 32) as usize) & r_mask
}

#[derive(Clone, Copy)]
struct LaneState {
    pt: MontPoint,
    a: u64,
    b: u64,
    h: u64,
    idx: usize,
    retry: usize,
    since_dp: u64,
    origin_pt: MontPoint,
    origin_a: u64,
    origin_b: u64,
    origin_steps: u64,
    hist_pt: [MontPoint; 4],
    hist_h: [u64; 4],
    hist_n: u8,
    hist_pos: usize,
    win: u32,
    saved: MontPoint,
}

#[derive(Clone, Copy)]
struct DpRecord {
    a: u64,
    b: u64,
    origin_pt: MontPoint,
    origin_a: u64,
    origin_b: u64,
    origin_steps: u64,
}

#[derive(Clone, Debug)]
pub struct RhoRunResult {
    pub solved: bool,
    pub verified: bool,
    pub replay_verified: bool,
    pub recovered_k: u64,
    pub setup_ops: u64,
    pub walk_ops: u64,
    pub escape_ops: u64,
    pub restart_ops: u64,
    pub total_ops: u64,
    pub aux_ops: u64,
    pub dp_events: u64,
    pub dp_table_entries: usize,
    pub dp_bits: u32,
    pub escapes: u64,
    pub lookahead_retries: u64,
    pub restarts: u64,
    pub replay_steps_1: u64,
    pub replay_steps_2: u64,
}

#[allow(clippy::too_many_arguments)]
fn step_single_state(
    curve: &Curve,
    m_pts: &[MontPoint],
    m_u: &[u64],
    m_v: &[u64],
    negmap: bool,
    walk_seed: u64,
    r_mask: usize,
    pt: &mut MontPoint,
    a: &mut u64,
    b: &mut u64,
    h: &mut u64,
    ops: &mut u64,
) {
    let r = m_pts.len();
    let n = curve.spec.order_n;
    let mut idx = step_index(*h, r_mask);
    let mut retry = 0usize;
    loop {
        let mut next_pt = curve.add(*pt, m_pts[idx]);
        *ops += 1;
        let (neg, x_std, y_std) = if negmap {
            let (cp, was_neg, xs, ys) = curve.canonicalize(next_pt);
            next_pt = cp;
            (was_neg, xs, ys)
        } else {
            let (xs, ys) = curve.to_std_coords(next_pt);
            (false, xs, ys)
        };
        let next_h = point_hash(x_std, y_std, walk_seed);
        if negmap && step_index(next_h, r_mask) == idx && retry + 1 < r {
            idx = (idx + 1) & r_mask;
            retry += 1;
            continue;
        }
        *pt = next_pt;
        *h = next_h;
        let mut na = mod_add_u64(*a, m_u[idx], n);
        let mut nb = mod_add_u64(*b, m_v[idx], n);
        if neg {
            na = if na == 0 { 0 } else { n - na };
            nb = if nb == 0 { 0 } else { n - nb };
        }
        *a = na;
        *b = nb;
        return;
    }
}

#[allow(clippy::too_many_arguments)]
fn escape_cycle_deterministic(
    curve: &Curve,
    m_pts: &[MontPoint],
    m_u: &[u64],
    m_v: &[u64],
    negmap: bool,
    walk_seed: u64,
    r_mask: usize,
    pt: &mut MontPoint,
    a: &mut u64,
    b: &mut u64,
    h: &mut u64,
    ops: &mut u64,
) {
    let start_pt = *pt;
    let mut cur_pt = *pt;
    let mut cur_a = *a;
    let mut cur_b = *b;
    let mut cur_h = *h;

    let mut best_pt = cur_pt;
    let mut best_a = cur_a;
    let mut best_b = cur_b;
    let mut best_h = cur_h;

    for _ in 0..(4 * RHO_WINDOW) {
        step_single_state(
            curve,
            m_pts,
            m_u,
            m_v,
            negmap,
            walk_seed,
            r_mask,
            &mut cur_pt,
            &mut cur_a,
            &mut cur_b,
            &mut cur_h,
            ops,
        );
        if cur_pt == start_pt {
            break;
        }
        if cur_h < best_h {
            best_h = cur_h;
            best_pt = cur_pt;
            best_a = cur_a;
            best_b = cur_b;
        }
    }

    let n = curve.spec.order_n;
    let mut jumped = curve.dbl(best_pt);
    *ops += 1;
    let mut ja = mod_add_u64(best_a, best_a, n);
    let mut jb = mod_add_u64(best_b, best_b, n);
    let (xs, ys) = if negmap {
        let (cp, was_neg, xs, ys) = curve.canonicalize(jumped);
        jumped = cp;
        if was_neg {
            ja = if ja == 0 { 0 } else { n - ja };
            jb = if jb == 0 { 0 } else { n - jb };
        }
        (xs, ys)
    } else {
        curve.to_std_coords(jumped)
    };
    *pt = jumped;
    *a = ja;
    *b = jb;
    *h = point_hash(xs, ys, walk_seed);
}

#[allow(clippy::too_many_arguments)]
fn check_cycle_and_escape(
    curve: &Curve,
    m_pts: &[MontPoint],
    m_u: &[u64],
    m_v: &[u64],
    walk_seed: u64,
    r_mask: usize,
    pt: &mut MontPoint,
    a: &mut u64,
    b: &mut u64,
    h: &mut u64,
    hist_pt: &mut [MontPoint; 4],
    hist_h: &mut [u64; 4],
    hist_n: &mut u8,
    hist_pos: &mut usize,
    win: &mut u32,
    saved: &mut MontPoint,
    escape_ops_out: &mut u64,
) -> bool {
    let p1 = (*hist_pos + 3) & 3;
    let p3 = (*hist_pos + 1) & 3;
    let mut in_cycle = (*hist_n >= 2 && *h == hist_h[p1] && *pt == hist_pt[p1])
        || (*hist_n >= 4 && *h == hist_h[p3] && *pt == hist_pt[p3]);
    if !in_cycle {
        let p0 = (*hist_pos + 1) & 3;
        *hist_pos = p0;
        hist_pt[p0] = *pt;
        hist_h[p0] = *h;
        if *hist_n < 4 {
            *hist_n += 1;
        }
        if *win == 0 {
            *saved = *pt;
            *win = RHO_WINDOW;
        } else {
            *win -= 1;
            in_cycle = *pt == *saved;
        }
    }
    if in_cycle {
        let mut eops = 0u64;
        escape_cycle_deterministic(
            curve, m_pts, m_u, m_v, true, walk_seed, r_mask, pt, a, b, h, &mut eops,
        );
        *escape_ops_out += eops;
        *hist_n = 0;
        *hist_pos = 0;
        *win = 0;
        return true;
    }
    false
}

/// Independent, unbatched single-walk DP-trail replay certificate verifier.
#[allow(clippy::too_many_arguments)]
fn verify_dp_trail_replay(
    curve: &Curve,
    q_pt: MontPoint,
    m_pts: &[MontPoint],
    m_u: &[u64],
    m_v: &[u64],
    negmap: bool,
    walk_seed: u64,
    r_mask: usize,
    origin_pt: MontPoint,
    origin_a: u64,
    origin_b: u64,
    origin_steps: u64,
    expected_dp: MontPoint,
    expected_a: u64,
    expected_b: u64,
) -> bool {
    let check_origin = curve.add(
        curve.scalar_mul(curve.g, origin_a),
        curve.scalar_mul(q_pt, origin_b),
    );
    if check_origin != origin_pt {
        return false;
    }
    let (xs, ys) = if negmap {
        let (cp, was_neg, xs, ys) = curve.canonicalize(origin_pt);
        if was_neg || cp != origin_pt {
            return false;
        }
        (xs, ys)
    } else {
        curve.to_std_coords(origin_pt)
    };
    let mut pt = origin_pt;
    let mut a = origin_a;
    let mut b = origin_b;
    let mut h = point_hash(xs, ys, walk_seed);
    let mut hist_pt = [MontPoint::INF; 4];
    let mut hist_h = [0u64; 4];
    let mut hist_n = 0u8;
    let mut hist_pos = 0usize;
    let mut win = 0u32;
    let mut saved = MontPoint::INF;
    let mut dummy_ops = 0u64;

    for _ in 0..origin_steps {
        step_single_state(
            curve,
            m_pts,
            m_u,
            m_v,
            negmap,
            walk_seed,
            r_mask,
            &mut pt,
            &mut a,
            &mut b,
            &mut h,
            &mut dummy_ops,
        );
        if negmap {
            let mut dummy_esc = 0u64;
            let _ = check_cycle_and_escape(
                curve,
                m_pts,
                m_u,
                m_v,
                walk_seed,
                r_mask,
                &mut pt,
                &mut a,
                &mut b,
                &mut h,
                &mut hist_pt,
                &mut hist_h,
                &mut hist_n,
                &mut hist_pos,
                &mut win,
                &mut saved,
                &mut dummy_esc,
            );
        }
    }
    pt == expected_dp && a == expected_a && b == expected_b
}

pub fn rho_solve(
    curve: &Curve,
    q_pt: MontPoint,
    run_seed: u64,
    negmap: bool,
    walks_w: usize,
    r_steps: usize,
) -> RhoRunResult {
    assert!(r_steps.is_power_of_two() && r_steps >= 4);
    assert!(walks_w >= 1);
    let r_mask = r_steps - 1;
    let n = curve.spec.order_n;
    let dp_bits = ((curve.spec.bits / 2) as i32 - 13).max(0) as u32;
    let dp_mask = if dp_bits == 0 {
        0u64
    } else {
        (1u64 << dp_bits) - 1
    };
    let abandon = 24u64 << dp_bits;

    let mut rng = SplitMix64::new(run_seed);
    let walk_seed = rng.next_u64();

    // 1. Setup: power tables + r multipliers + W lane starts via independent stride D
    let pt_table = PowerTable::build(curve, q_pt);
    let mut setup_ops = pt_table.build_ops;
    let mut m_pts = Vec::with_capacity(r_steps);
    let mut m_u = Vec::with_capacity(r_steps);
    let mut m_v = Vec::with_capacity(r_steps);
    for _ in 0..r_steps {
        let u = rng.nonzero_below(n);
        let v = rng.nonzero_below(n);
        let (mp, ops) = pt_table.lincomb(curve, u, v);
        setup_ops += ops;
        m_pts.push(mp);
        m_u.push(u);
        m_v.push(v);
    }

    let a0 = rng.nonzero_below(n);
    let b0 = rng.nonzero_below(n);
    let (mut cur_pt, ops0) = pt_table.lincomb(curve, a0, b0);
    setup_ops += ops0;
    let s1 = rng.nonzero_below(n);
    let s2 = rng.nonzero_below(n);
    let (stride_pt, ops_d) = pt_table.lincomb(curve, s1, s2);
    setup_ops += ops_d;

    let mut lanes = Vec::with_capacity(walks_w);
    let mut cur_a = a0;
    let mut cur_b = b0;
    for w in 0..walks_w {
        if w > 0 {
            cur_pt = curve.add(cur_pt, stride_pt);
            cur_a = mod_add_u64(cur_a, s1, n);
            cur_b = mod_add_u64(cur_b, s2, n);
            setup_ops += 1;
        }
        let mut init_pt = cur_pt;
        let mut init_a = cur_a;
        let mut init_b = cur_b;
        let (xs, ys) = if negmap {
            let (cp, was_neg, xs, ys) = curve.canonicalize(init_pt);
            init_pt = cp;
            if was_neg {
                init_a = if init_a == 0 { 0 } else { n - init_a };
                init_b = if init_b == 0 { 0 } else { n - init_b };
            }
            (xs, ys)
        } else {
            curve.to_std_coords(init_pt)
        };
        let h = point_hash(xs, ys, walk_seed);
        lanes.push(LaneState {
            pt: init_pt,
            a: init_a,
            b: init_b,
            h,
            idx: step_index(h, r_mask),
            retry: 0,
            since_dp: 0,
            origin_pt: init_pt,
            origin_a: init_a,
            origin_b: init_b,
            origin_steps: 0,
            hist_pt: [MontPoint::INF; 4],
            hist_h: [0u64; 4],
            hist_n: 0,
            hist_pos: 0,
            win: 0,
            saved: MontPoint::INF,
        });
    }

    // 2. Main batched walk loop with strict bounded op cap
    let sqrt_n = (n as f64).sqrt();
    let max_walk_ops =
        (64.0 * sqrt_n + 64.0 * (walks_w as f64) * ((1u64 << dp_bits) as f64) + 2_000_000.0) as u64;

    let mut lhs = vec![MontPoint::INF; walks_w];
    let mut rhs = vec![MontPoint::INF; walks_w];
    let mut next_pts = vec![MontPoint::INF; walks_w];
    let mut active = vec![0usize; walks_w];
    let mut dx_buf = vec![0u64; walks_w];
    let mut pref_buf = vec![0u64; walks_w];

    let mut dp_table: HashMap<(u64, u64), DpRecord> = HashMap::with_capacity(16_384);
    let mut walk_ops = 0u64;
    let mut escape_ops = 0u64;
    let mut restart_ops = 0u64;
    let mut aux_ops = 0u64;
    let mut dp_events = 0u64;
    let mut escapes = 0u64;
    let mut lookahead_retries = 0u64;
    let mut restarts = 0u64;

    while walk_ops < max_walk_ops {
        for w in 0..walks_w {
            lhs[w] = lanes[w].pt;
            rhs[w] = m_pts[lanes[w].idx];
        }
        curve.batch_add(
            &lhs,
            &rhs,
            &mut next_pts,
            &mut active,
            &mut dx_buf,
            &mut pref_buf,
        );
        walk_ops += walks_w as u64;

        for (w, lane) in lanes.iter_mut().enumerate() {
            let mut cand = next_pts[w];
            let (was_neg, xs, ys) = if negmap {
                aux_ops += 1; // canonicalization check
                let (cp, wn, xs, ys) = curve.canonicalize(cand);
                cand = cp;
                (wn, xs, ys)
            } else {
                let (xs, ys) = curve.to_std_coords(cand);
                (false, xs, ys)
            };
            let h = point_hash(xs, ys, walk_seed);
            if negmap && step_index(h, r_mask) == lane.idx && lane.retry + 1 < r_steps {
                lane.idx = (lane.idx + 1) & r_mask;
                lane.retry += 1;
                lookahead_retries += 1;
                continue;
            }
            let used_idx = lane.idx;
            lane.pt = cand;
            lane.h = h;
            let mut na = mod_add_u64(lane.a, m_u[used_idx], n);
            let mut nb = mod_add_u64(lane.b, m_v[used_idx], n);
            if was_neg {
                na = if na == 0 { 0 } else { n - na };
                nb = if nb == 0 { 0 } else { n - nb };
            }
            lane.a = na;
            lane.b = nb;
            lane.retry = 0;
            lane.idx = step_index(h, r_mask);
            lane.since_dp += 1;
            lane.origin_steps += 1;

            if negmap {
                aux_ops += 1; // cycle history ring/window check
                let mut eops = 0u64;
                if check_cycle_and_escape(
                    curve,
                    &m_pts,
                    &m_u,
                    &m_v,
                    walk_seed,
                    r_mask,
                    &mut lane.pt,
                    &mut lane.a,
                    &mut lane.b,
                    &mut lane.h,
                    &mut lane.hist_pt,
                    &mut lane.hist_h,
                    &mut lane.hist_n,
                    &mut lane.hist_pos,
                    &mut lane.win,
                    &mut lane.saved,
                    &mut eops,
                ) {
                    escape_ops += eops;
                    walk_ops += eops;
                    escapes += 1;
                    lane.idx = step_index(lane.h, r_mask);
                }
            }

            if (lane.h & dp_mask) == 0 {
                dp_events += 1;
                aux_ops += 1; // DP hash-table insert/probe
                let key = curve.to_std_coords(lane.pt);
                let rec = DpRecord {
                    a: lane.a,
                    b: lane.b,
                    origin_pt: lane.origin_pt,
                    origin_a: lane.origin_a,
                    origin_b: lane.origin_b,
                    origin_steps: lane.origin_steps,
                };
                if let Some(old) = dp_table.insert(key, rec) {
                    if old.b != lane.b {
                        let da = mod_sub_u64(old.a, lane.a, n);
                        let db = mod_sub_u64(lane.b, old.b, n);
                        if let Some(inv_db) = mod_inv_u64(db, n) {
                            let k_rec = mod_mul_u64(da, inv_db, n);
                            let verified = curve.scalar_mul(curve.g, k_rec) == q_pt;
                            let rep1 = verify_dp_trail_replay(
                                curve,
                                q_pt,
                                &m_pts,
                                &m_u,
                                &m_v,
                                negmap,
                                walk_seed,
                                r_mask,
                                old.origin_pt,
                                old.origin_a,
                                old.origin_b,
                                old.origin_steps,
                                lane.pt,
                                old.a,
                                old.b,
                            );
                            let rep2 = verify_dp_trail_replay(
                                curve,
                                q_pt,
                                &m_pts,
                                &m_u,
                                &m_v,
                                negmap,
                                walk_seed,
                                r_mask,
                                lane.origin_pt,
                                lane.origin_a,
                                lane.origin_b,
                                lane.origin_steps,
                                lane.pt,
                                lane.a,
                                lane.b,
                            );
                            return RhoRunResult {
                                solved: true,
                                verified,
                                replay_verified: verified && rep1 && rep2,
                                recovered_k: k_rec,
                                setup_ops,
                                walk_ops,
                                escape_ops,
                                restart_ops,
                                total_ops: setup_ops + walk_ops,
                                aux_ops,
                                dp_events,
                                dp_table_entries: dp_table.len(),
                                dp_bits,
                                escapes,
                                lookahead_retries,
                                restarts,
                                replay_steps_1: old.origin_steps,
                                replay_steps_2: lane.origin_steps,
                            };
                        }
                    }
                    // Self-collision or unsolvable duplicate: restart lane deterministically
                    let ra = rng.nonzero_below(n);
                    let rb = rng.nonzero_below(n);
                    let (mut rpt, rops) = pt_table.lincomb(curve, ra, rb);
                    restart_ops += rops;
                    walk_ops += rops;
                    restarts += 1;
                    let mut final_a = ra;
                    let mut final_b = rb;
                    let (rxs, rys) = if negmap {
                        let (cp, wn, xs, ys) = curve.canonicalize(rpt);
                        rpt = cp;
                        if wn {
                            final_a = if final_a == 0 { 0 } else { n - final_a };
                            final_b = if final_b == 0 { 0 } else { n - final_b };
                        }
                        (xs, ys)
                    } else {
                        curve.to_std_coords(rpt)
                    };
                    let rh = point_hash(rxs, rys, walk_seed);
                    lane.pt = rpt;
                    lane.a = final_a;
                    lane.b = final_b;
                    lane.h = rh;
                    lane.idx = step_index(rh, r_mask);
                    lane.retry = 0;
                    lane.since_dp = 0;
                    lane.origin_pt = rpt;
                    lane.origin_a = final_a;
                    lane.origin_b = final_b;
                    lane.origin_steps = 0;
                    lane.hist_n = 0;
                    lane.hist_pos = 0;
                    lane.win = 0;
                } else {
                    // Clean DP stored; start next self-contained replay segment
                    lane.since_dp = 0;
                    lane.origin_pt = lane.pt;
                    lane.origin_a = lane.a;
                    lane.origin_b = lane.b;
                    lane.origin_steps = 0;
                    lane.hist_n = 0;
                    lane.hist_pos = 0;
                    lane.win = 0;
                }
            } else if lane.since_dp > abandon {
                let ra = rng.nonzero_below(n);
                let rb = rng.nonzero_below(n);
                let (mut rpt, rops) = pt_table.lincomb(curve, ra, rb);
                restart_ops += rops;
                walk_ops += rops;
                restarts += 1;
                let mut final_a = ra;
                let mut final_b = rb;
                let (rxs, rys) = if negmap {
                    let (cp, wn, xs, ys) = curve.canonicalize(rpt);
                    rpt = cp;
                    if wn {
                        final_a = if final_a == 0 { 0 } else { n - final_a };
                        final_b = if final_b == 0 { 0 } else { n - final_b };
                    }
                    (xs, ys)
                } else {
                    curve.to_std_coords(rpt)
                };
                let rh = point_hash(rxs, rys, walk_seed);
                lane.pt = rpt;
                lane.a = final_a;
                lane.b = final_b;
                lane.h = rh;
                lane.idx = step_index(rh, r_mask);
                lane.retry = 0;
                lane.since_dp = 0;
                lane.origin_pt = rpt;
                lane.origin_a = final_a;
                lane.origin_b = final_b;
                lane.origin_steps = 0;
                lane.hist_n = 0;
                lane.hist_pos = 0;
                lane.win = 0;
            }
        }
    }

    RhoRunResult {
        solved: false,
        verified: false,
        replay_verified: false,
        recovered_k: 0,
        setup_ops,
        walk_ops,
        escape_ops,
        restart_ops,
        total_ops: setup_ops + walk_ops,
        aux_ops,
        dp_events,
        dp_table_entries: dp_table.len(),
        dp_bits,
        escapes,
        lookahead_retries,
        restarts,
        replay_steps_1: 0,
        replay_steps_2: 0,
    }
}

// ============================================================================
// Panel 1: Exact Batched bsgs.negation (Minimax M = ceil(sqrt(N / 2)))
// ============================================================================

#[derive(Clone, Debug)]
pub struct BsgsRunResult {
    pub solved: bool,
    pub verified: bool,
    pub recovered_k: u64,
    pub baby_m: u64,
    pub baby_ops: u64,
    pub stride_ops: u64,
    pub giant_ops: u64,
    pub total_ops: u64,
    pub aux_ops: u64,
}

struct FlatXTable {
    keys: Vec<u64>,
    vals: Vec<u32>,
    mask: usize,
}

impl FlatXTable {
    fn new(expected: usize) -> Self {
        let mut cap = 64usize;
        while cap < expected * 2 {
            cap <<= 1;
        }
        Self {
            keys: vec![u64::MAX; cap],
            vals: vec![0u32; cap],
            mask: cap - 1,
        }
    }

    #[inline(always)]
    fn hash_slot(&self, k: u64) -> usize {
        ((k.wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 24) as usize & self.mask
    }

    #[inline(always)]
    fn insert(&mut self, k: u64, v: u32) {
        let mut slot = self.hash_slot(k);
        loop {
            let cur = self.keys[slot];
            if cur == u64::MAX || cur == k {
                self.keys[slot] = k;
                self.vals[slot] = v;
                return;
            }
            slot = (slot + 1) & self.mask;
        }
    }

    #[inline(always)]
    fn get(&self, k: u64) -> Option<u32> {
        let mut slot = self.hash_slot(k);
        loop {
            let cur = self.keys[slot];
            if cur == k {
                return Some(self.vals[slot]);
            }
            if cur == u64::MAX {
                return None;
            }
            slot = (slot + 1) & self.mask;
        }
    }
}

pub fn bsgs_negation_solve(curve: &Curve, q_pt: MontPoint, batch_w: usize) -> BsgsRunResult {
    let n = curve.spec.order_n;
    if q_pt.inf {
        return BsgsRunResult {
            solved: true,
            verified: true,
            recovered_k: 0,
            baby_m: 1,
            baby_ops: 0,
            stride_ops: 0,
            giant_ops: 0,
            total_ops: 0,
            aux_ops: 0,
        };
    }
    let m = isqrt_u64(n / 2) + 1;
    let mut tab = FlatXTable::new((m + 1) as usize);

    // Baby phase: compute j*G for j = 1..=m in W-wide batches
    let w = batch_w.min(m as usize).max(1);
    let mut lanes = Vec::with_capacity(w);
    let mut cur = curve.g;
    for j in 1..=w {
        if j > 1 {
            cur = curve.add(cur, curve.g);
        }
        lanes.push(cur);
        tab.insert(cur.x, j as u32);
    }
    let stride_w = lanes[w - 1];
    let rhs_baby = vec![stride_w; w];
    let mut next_buf = vec![MontPoint::INF; w];
    let mut active = vec![0usize; w];
    let mut dx_buf = vec![0u64; w];
    let mut pref_buf = vec![0u64; w];

    let mut base_j = w as u64;
    while base_j < m {
        curve.batch_add(
            &lanes,
            &rhs_baby,
            &mut next_buf,
            &mut active,
            &mut dx_buf,
            &mut pref_buf,
        );
        lanes.copy_from_slice(&next_buf);
        for (lane_idx, pt) in lanes.iter().enumerate() {
            let j = base_j + (lane_idx as u64) + 1;
            if j <= m && !pt.inf {
                tab.insert(pt.x, j as u32);
            }
        }
        base_j += w as u64;
    }
    let baby_ops = m;

    // Giant phase: stride S_g = (2*m + 1) * G, walk Q - i*S_g
    let giant_stride_scalar = 2 * m + 1;
    let (s_g, stride_ops) = curve.scalar_mul_counted(curve.g, giant_stride_scalar);
    let neg_sg = curve.neg(s_g);
    let max_i = (n - 1 + m) / giant_stride_scalar + 1;

    // Check i = 0 first
    if let Some(j) = tab.get(q_pt.x) {
        let j64 = j as u64;
        for cand in [j64 % n, mod_sub_u64(0, j64 % n, n)] {
            if curve.scalar_mul(curve.g, cand) == q_pt {
                return BsgsRunResult {
                    solved: true,
                    verified: true,
                    recovered_k: cand,
                    baby_m: m,
                    baby_ops,
                    stride_ops,
                    giant_ops: 0,
                    total_ops: baby_ops + stride_ops,
                    aux_ops: m + 1,
                };
            }
        }
    }

    // Build initial W giant lanes: Q - 1*S_g, Q - 2*S_g, ..., Q - W*S_g
    let mut glanes = Vec::with_capacity(w);
    let mut gcur = q_pt;
    for i in 1..=w {
        gcur = curve.add(gcur, neg_sg);
        if gcur.inf {
            let cand = mod_mul_u64(i as u64, giant_stride_scalar % n, n);
            let verified = curve.scalar_mul(curve.g, cand) == q_pt;
            return BsgsRunResult {
                solved: true,
                verified,
                recovered_k: cand,
                baby_m: m,
                baby_ops,
                stride_ops,
                giant_ops: i as u64,
                total_ops: baby_ops + stride_ops + (i as u64),
                aux_ops: m + (i as u64) + 1,
            };
        }
        if let Some(j) = tab.get(gcur.x) {
            let base = mod_mul_u64(i as u64, giant_stride_scalar % n, n);
            let j64 = (j as u64) % n;
            for cand in [mod_add_u64(base, j64, n), mod_sub_u64(base, j64, n)] {
                if curve.scalar_mul(curve.g, cand) == q_pt {
                    return BsgsRunResult {
                        solved: true,
                        verified: true,
                        recovered_k: cand,
                        baby_m: m,
                        baby_ops,
                        stride_ops,
                        giant_ops: i as u64,
                        total_ops: baby_ops + stride_ops + (i as u64),
                        aux_ops: m + (i as u64) + 1,
                    };
                }
            }
        }
        glanes.push(gcur);
    }

    let giant_step_w = curve.scalar_mul(neg_sg, w as u64);
    let rhs_giant = vec![giant_step_w; w];
    let mut base_i = w as u64;
    while base_i <= max_i {
        curve.batch_add(
            &glanes,
            &rhs_giant,
            &mut next_buf,
            &mut active,
            &mut dx_buf,
            &mut pref_buf,
        );
        glanes.copy_from_slice(&next_buf);
        for (lane_idx, pt) in glanes.iter().enumerate() {
            let i = base_i + (lane_idx as u64) + 1;
            if i > max_i {
                break;
            }
            if pt.inf {
                let cand = mod_mul_u64(i, giant_stride_scalar % n, n);
                let verified = curve.scalar_mul(curve.g, cand) == q_pt;
                return BsgsRunResult {
                    solved: true,
                    verified,
                    recovered_k: cand,
                    baby_m: m,
                    baby_ops,
                    stride_ops,
                    giant_ops: i,
                    total_ops: baby_ops + stride_ops + i,
                    aux_ops: m + i + 1,
                };
            }
            if let Some(j) = tab.get(pt.x) {
                let base = mod_mul_u64(i, giant_stride_scalar % n, n);
                let j64 = (j as u64) % n;
                for cand in [mod_add_u64(base, j64, n), mod_sub_u64(base, j64, n)] {
                    if curve.scalar_mul(curve.g, cand) == q_pt {
                        return BsgsRunResult {
                            solved: true,
                            verified: true,
                            recovered_k: cand,
                            baby_m: m,
                            baby_ops,
                            stride_ops,
                            giant_ops: i,
                            total_ops: baby_ops + stride_ops + i,
                            aux_ops: m + i + 1,
                        };
                    }
                }
            }
        }
        base_i += w as u64;
    }

    BsgsRunResult {
        solved: false,
        verified: false,
        recovered_k: 0,
        baby_m: m,
        baby_ops,
        stride_ops,
        giant_ops: max_i,
        total_ops: baby_ops + stride_ops + max_i,
        aux_ops: m + max_i,
    }
}

// ============================================================================
// Panel 2: Exact r-Adding Cayley Spectral Gap, Mixing Time & Teske Constant
// ============================================================================

#[derive(Clone, Debug)]
pub struct SpectralCellResult {
    pub bits: u32,
    pub curve_idx: usize,
    pub order_n: u64,
    pub r: usize,
    pub is_degraded_control: bool,
    pub max_row_stochastic_err: f64,
    pub max_col_stochastic_err: f64,
    pub lam2_fourier: f64,
    pub lam2_lanczos: f64,
    pub lam2_crosscheck_err: f64,
    pub spectral_gap: f64,
    pub mixing_time_tv25: usize,
    pub mixing_censored: bool,
    pub tv_at_t10: f64,
    pub teske_empirical_c: f64,
    pub teske_runs: usize,
    pub teske_verified: usize,
}

/// Exact Sturm-sequence bisection for the largest eigenvalue of a symmetric
/// tridiagonal matrix with diagonal `alphas` and off-diagonal `betas`.
fn tridiag_max_eigenvalue(alphas: &[f64], betas: &[f64]) -> f64 {
    let m = alphas.len();
    if m == 0 {
        return 0.0;
    }
    // Gershgorin upper and lower bounds
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for i in 0..m {
        let r_left = if i > 0 { betas[i - 1].abs() } else { 0.0 };
        let r_right = if i + 1 < m { betas[i].abs() } else { 0.0 };
        lo = lo.min(alphas[i] - r_left - r_right);
        hi = hi.max(alphas[i] + r_left + r_right);
    }
    lo -= 1e-9;
    hi += 1e-9;

    // Count eigenvalues strictly greater than `x` via Sturm sign count
    let count_gt = |x: f64| -> usize {
        let mut cnt = 0usize;
        let mut d = alphas[0] - x;
        if d > 0.0 {
            cnt += 1;
        }
        for i in 1..m {
            let denom = if d.abs() < 1e-30 {
                if d >= 0.0 { 1e-30 } else { -1e-30 }
            } else {
                d
            };
            d = (alphas[i] - x) - (betas[i - 1] * betas[i - 1]) / denom;
            if d > 0.0 {
                cnt += 1;
            }
        }
        cnt
    };

    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if count_gt(mid) >= 1 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (0.5 * (lo + hi)).max(0.0)
}

/// Compute exact top deflated eigenvalue `|lambda_2|` of `P_r` via symmetric Lanczos on `(P_r^T P_r)^power`
/// (with full reorthogonalization against `1` and all previous Krylov basis vectors).
fn lanczos_lam2_normal(adj: &[Vec<usize>], r: usize, steps: usize, power: usize, seed: u64) -> f64 {
    let n = adj.len();
    let inv_r = 1.0 / (r as f64);
    let m = steps.min(n - 1).max(2);
    let mut rng = SplitMix64::new(seed);
    let mut q_basis: Vec<Vec<f64>> = Vec::with_capacity(m);
    let mut v0 = vec![0.0f64; n];
    let mut mean0 = 0.0f64;
    for x in &mut v0 {
        let u = ((rng.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64)) - 0.5;
        *x = u;
        mean0 += u;
    }
    mean0 /= n as f64;
    let mut norm0 = 0.0f64;
    for x in &mut v0 {
        *x -= mean0;
        norm0 += *x * *x;
    }
    norm0 = norm0.sqrt();
    for x in &mut v0 {
        *x /= norm0;
    }
    q_basis.push(v0);

    let mut alphas = vec![0.0f64; m];
    let mut betas = vec![0.0f64; m];
    let mut cur = vec![0.0f64; n];
    let mut tmp = vec![0.0f64; n];
    let mut w = vec![0.0f64; n];

    let mut actual_m = 0usize;
    for j in 0..m {
        let qj = &q_basis[j];
        cur.copy_from_slice(qj);
        for _ in 0..power {
            // tmp = P_r * cur
            for i in 0..n {
                let mut s = 0.0f64;
                for &dst in &adj[i] {
                    s += cur[dst];
                }
                tmp[i] = s * inv_r;
            }
            // w = P_r^T * tmp
            w.fill(0.0);
            for i in 0..n {
                let val = tmp[i] * inv_r;
                for &dst in &adj[i] {
                    w[dst] += val;
                }
            }
            // Project out uniform stationary vector 1
            let mean_w: f64 = w.iter().sum::<f64>() / (n as f64);
            for x in &mut w {
                *x -= mean_w;
            }
            std::mem::swap(&mut cur, &mut w);
        }
        std::mem::swap(&mut cur, &mut w);
        let mut alpha = 0.0f64;
        for i in 0..n {
            alpha += qj[i] * w[i];
        }
        alphas[j] = alpha;

        // Full double Gram-Schmidt reorthogonalization against q_basis[0..=j]
        for _pass in 0..2 {
            for qk in &q_basis {
                let mut dot = 0.0f64;
                for i in 0..n {
                    dot += qk[i] * w[i];
                }
                for i in 0..n {
                    w[i] -= dot * qk[i];
                }
            }
            let mw: f64 = w.iter().sum::<f64>() / (n as f64);
            for x in &mut w {
                *x -= mw;
            }
        }

        let beta = w.iter().map(|&x| x * x).sum::<f64>().sqrt();
        actual_m = j + 1;
        if beta < 1e-13 || j + 1 == m {
            break;
        }
        betas[j] = beta;
        let mut next_q = vec![0.0f64; n];
        for i in 0..n {
            next_q[i] = w[i] / beta;
        }
        q_basis.push(next_q);
    }

    tridiag_max_eigenvalue(&alphas[..actual_m], &betas[..actual_m.saturating_sub(1)])
        .powf(1.0 / (2.0 * (power as f64)))
}

pub fn run_panel2_curve(
    curve: &Curve,
    r_values: &[usize],
    empirical_runs: usize,
    mixing_max_steps: usize,
    master_seed: u64,
) -> Vec<SpectralCellResult> {
    let n = curve.spec.order_n as usize;
    // Enumerate all N points P_k = [k]G and verify exhaustiveness
    let mut pts = Vec::with_capacity(n);
    let mut pt_to_idx: HashMap<MontPoint, usize> = HashMap::with_capacity(n * 2);
    let mut cur = MontPoint::INF;
    for k in 0..n {
        pts.push(cur);
        pt_to_idx.insert(cur, k);
        cur = curve.add(cur, curve.g);
    }
    assert_eq!(pt_to_idx.len(), n, "exhaustive group enumeration failed");

    let mut cases: Vec<(usize, bool)> = r_values.iter().map(|&r| (r, false)).collect();
    cases.push((4, true)); // degraded consecutive-step {1, 2, 3, 4}*G control

    let mut out = Vec::with_capacity(cases.len());
    let floor_plain = (PI * (n as f64) / 2.0).sqrt();

    for (case_i, &(r, is_degraded)) in cases.iter().enumerate() {
        let cell_seed = mix64(
            master_seed
                ^ ((curve.spec.bits as u64) << 32)
                ^ ((curve.spec.curve_idx as u64) << 16)
                ^ ((r as u64) << 4)
                ^ (case_i as u64),
        );
        let mut rng = SplitMix64::new(cell_seed);
        let offsets: Vec<u64> = if is_degraded {
            vec![1, 2, 3, 4]
        } else {
            (0..r).map(|_| rng.nonzero_below(curve.spec.order_n)).collect()
        };
        let step_pts: Vec<MontPoint> = offsets.iter().map(|&s| pts[s as usize]).collect();

        // Build exact sparse N x N Cayley transition matrix directly on curve points
        let mut adj: Vec<Vec<usize>> = Vec::with_capacity(n);
        let mut col_counts = vec![0usize; n];
        let mut max_row_err = 0.0f64;
        for &p in &pts {
            let mut row = Vec::with_capacity(r);
            for &sp in &step_pts {
                let dst = pt_to_idx[&curve.add(p, sp)];
                row.push(dst);
                col_counts[dst] += 1;
            }
            let row_sum = (row.len() as f64) / (r as f64);
            max_row_err = max_row_err.max((row_sum - 1.0).abs());
            adj.push(row);
        }
        let mut max_col_err = 0.0f64;
        for &cc in &col_counts {
            let col_sum = (cc as f64) / (r as f64);
            max_col_err = max_col_err.max((col_sum - 1.0).abs());
        }

        // Exact Fourier |lambda_2| = max_{1 <= k < N} |(1/r) sum_j exp(2*pi*i*k*s_j/N)|
        let two_pi_over_n = 2.0 * PI / (n as f64);
        let inv_r = 1.0 / (r as f64);
        let mut lam2_fourier = 0.0f64;
        for k in 1..n {
            let mut re = 0.0f64;
            let mut im = 0.0f64;
            for &s in &offsets {
                let ks = ((k as u64) * s) % curve.spec.order_n;
                let ang = two_pi_over_n * (ks as f64);
                re += ang.cos();
                im += ang.sin();
            }
            let mag = (re * re + im * im).sqrt() * inv_r;
            if mag > lam2_fourier {
                lam2_fourier = mag;
            }
        }

        // Sparse Lanczos |lambda_2| directly on (P_r^T P_r)^power
        let (lanczos_dim, lanczos_power) = if is_degraded { (128, 256) } else { (96, 1) };
        let lam2_lanczos =
            lanczos_lam2_normal(&adj, r, lanczos_dim, lanczos_power, cell_seed ^ 0xA5A5_5A5A);
        let lam2_err = (lam2_fourier - lam2_lanczos).abs();

        // Exact L^1 total-variation mixing time t_mix(1/4)
        let mut dist = vec![0.0f64; n];
        let mut next_dist = vec![0.0f64; n];
        dist[0] = 1.0;
        let unif = 1.0 / (n as f64);
        let mut t_mix = mixing_max_steps;
        let mut mixing_censored = true;
        let mut tv_at_t10 = 1.0f64;
        for t in 1..=mixing_max_steps {
            next_dist.fill(0.0);
            for i in 0..n {
                let d = dist[i] * inv_r;
                if d != 0.0 {
                    for &dst in &adj[i] {
                        next_dist[dst] += d;
                    }
                }
            }
            std::mem::swap(&mut dist, &mut next_dist);
            let tv = 0.5 * dist.iter().map(|&x| (x - unif).abs()).sum::<f64>();
            if t == 10 {
                tv_at_t10 = tv;
            }
            if mixing_censored && tv <= 0.25 {
                t_mix = t;
                mixing_censored = false;
                if t >= 10 {
                    break;
                }
            }
        }

        // Empirical deterministic r-adding Pollard rho collision factor c(r)
        let mut sum_steps = 0u64;
        let mut verified_cnt = 0usize;
        for run_i in 0..empirical_runs {
            let rseed = mix64(cell_seed ^ ((run_i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
            let mut rrng = SplitMix64::new(rseed);
            let target_k = rrng.nonzero_below(curve.spec.order_n);
            let q_pt = pts[target_k as usize];
            let wseed = rrng.next_u64();

            // Build r-adding steps M_j = [u_j]G + [v_j]Q (or degraded consecutive [j+1]G + [0]Q?
            // For degraded control, use [1,2,3,4]G + [1,0,0,0]Q so collisions remain solvable while offsets stay small)
            let mut mu = Vec::with_capacity(r);
            let mut mv = Vec::with_capacity(r);
            let mut mp = Vec::with_capacity(r);
            for j in 0..r {
                let (u, v) = if is_degraded {
                    ((j as u64) + 1, if j == 0 { 1 } else { 0 })
                } else {
                    (
                        rrng.nonzero_below(curve.spec.order_n),
                        rrng.nonzero_below(curve.spec.order_n),
                    )
                };
                let idx_p = (mod_add_u64(u, mod_mul_u64(v, target_k, curve.spec.order_n), curve.spec.order_n))
                    as usize;
                mu.push(u);
                mv.push(v);
                mp.push(pts[idx_p]);
            }

            let mut a = rrng.nonzero_below(curve.spec.order_n);
            let mut b = rrng.nonzero_below(curve.spec.order_n);
            let mut idx_cur = (mod_add_u64(a, mod_mul_u64(b, target_k, curve.spec.order_n), curve.spec.order_n))
                as usize;
            let mut seen: HashMap<usize, (u64, u64)> = HashMap::with_capacity(256);
            seen.insert(idx_cur, (a, b));
            let cap = 25 * n;
            let mut steps_used = 0u64;
            for _ in 0..cap {
                let p_cur = pts[idx_cur];
                let (xs, ys) = curve.to_std_coords(p_cur);
                let h = point_hash(xs, ys, wseed);
                let j = ((h >> 32) as usize) % r;
                let next_p = curve.add(p_cur, mp[j]);
                idx_cur = pt_to_idx[&next_p];
                a = mod_add_u64(a, mu[j], curve.spec.order_n);
                b = mod_add_u64(b, mv[j], curve.spec.order_n);
                steps_used += 1;
                if let Some(&(oa, ob)) = seen.get(&idx_cur) {
                    if ob != b {
                        let da = mod_sub_u64(oa, a, curve.spec.order_n);
                        let db = mod_sub_u64(b, ob, curve.spec.order_n);
                        if let Some(inv_db) = mod_inv_u64(db, curve.spec.order_n) {
                            let k_rec = mod_mul_u64(da, inv_db, curve.spec.order_n);
                            if pts[k_rec as usize] == q_pt {
                                verified_cnt += 1;
                            }
                        }
                        break;
                    } else {
                        // Self-collision restart
                        a = rrng.nonzero_below(curve.spec.order_n);
                        b = rrng.nonzero_below(curve.spec.order_n);
                        idx_cur = (mod_add_u64(
                            a,
                            mod_mul_u64(b, target_k, curve.spec.order_n),
                            curve.spec.order_n,
                        )) as usize;
                    }
                } else {
                    seen.insert(idx_cur, (a, b));
                }
            }
            sum_steps += steps_used;
        }

        let mean_steps = (sum_steps as f64) / (empirical_runs as f64);
        out.push(SpectralCellResult {
            bits: curve.spec.bits,
            curve_idx: curve.spec.curve_idx,
            order_n: curve.spec.order_n,
            r,
            is_degraded_control: is_degraded,
            max_row_stochastic_err: max_row_err,
            max_col_stochastic_err: max_col_err,
            lam2_fourier,
            lam2_lanczos,
            lam2_crosscheck_err: lam2_err,
            spectral_gap: 1.0 - lam2_fourier,
            mixing_time_tv25: t_mix,
            mixing_censored,
            tv_at_t10,
            teske_empirical_c: mean_steps / floor_plain,
            teske_runs: empirical_runs,
            teske_verified: verified_cnt,
        });
    }
    out
}

// ============================================================================
// Statistics, Bootstrap CI, OLS Log-Log Slope, and Nonlinear Finite-Size Fit
// ============================================================================

#[derive(Clone, Debug)]
pub struct SummaryStats {
    pub n: usize,
    pub mean: f64,
    pub median: f64,
    pub std: f64,
    pub cv: f64,
    pub ci_low: f64,
    pub ci_high: f64,
}

pub fn summarize_with_bootstrap(values: &[f64], resamples: usize, seed: u64) -> SummaryStats {
    let n = values.len();
    assert!(n > 0);
    let mean = values.iter().sum::<f64>() / (n as f64);
    let var = if n > 1 {
        values.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / ((n - 1) as f64)
    } else {
        0.0
    };
    let std = var.sqrt();
    let cv = if mean > 0.0 { std / mean } else { 0.0 };

    let mut sorted = values.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let median = if n % 2 == 1 {
        sorted[n / 2]
    } else {
        0.5 * (sorted[n / 2 - 1] + sorted[n / 2])
    };

    let mut rng = SplitMix64::new(seed);
    let mut bmeans = Vec::with_capacity(resamples);
    for _ in 0..resamples {
        let mut s = 0.0;
        for _ in 0..n {
            let idx = rng.below(n as u64) as usize;
            s += values[idx];
        }
        bmeans.push(s / (n as f64));
    }
    bmeans.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = ((0.025 * (resamples as f64)).floor() as usize).min(resamples - 1);
    let hi_idx = ((0.975 * (resamples as f64)).floor() as usize).min(resamples - 1);

    SummaryStats {
        n,
        mean,
        median,
        std,
        cv,
        ci_low: bmeans[lo_idx],
        ci_high: bmeans[hi_idx],
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub se_slope: f64,
    pub r2: f64,
}

pub fn fit_ols(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 2 && n == ys.len());
    let mx = xs.iter().sum::<f64>() / (n as f64);
    let my = ys.iter().sum::<f64>() / (n as f64);
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let err = ys[i] - (intercept + slope * xs[i]);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se_slope = if n > 2 {
        (sse / ((n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    OlsFit {
        slope,
        intercept,
        se_slope,
        r2,
    }
}

#[derive(Clone, Debug)]
pub struct FiniteSizeFit {
    pub r_inf: f64,
    pub c: f64,
    pub beta: f64,
    pub rmse: f64,
    pub r2: f64,
}

/// Fit `R(N) = 1 + c / N^beta` by exact closed-form `c(beta)` over fine grid + golden-section.
pub fn fit_finite_size_fixed_one(ns: &[f64], rs: &[f64]) -> FiniteSizeFit {
    let eval = |beta: f64| -> (f64, f64) {
        let mut sxx = 0.0;
        let mut sxy = 0.0;
        for i in 0..ns.len() {
            let x = ns[i].powf(-beta);
            let y = rs[i] - 1.0;
            sxx += x * x;
            sxy += x * y;
        }
        let c = if sxx > 0.0 { sxy / sxx } else { 0.0 };
        let mut sse = 0.0;
        for i in 0..ns.len() {
            let pred = 1.0 + c * ns[i].powf(-beta);
            let e = rs[i] - pred;
            sse += e * e;
        }
        (sse, c)
    };

    let mut best_beta = 0.5;
    let mut best_sse = f64::INFINITY;
    for step in 50..=1000 {
        let beta = (step as f64) * 0.001;
        let (sse, _) = eval(beta);
        if sse < best_sse {
            best_sse = sse;
            best_beta = beta;
        }
    }
    // Golden-section refinement around best_beta
    let mut lo = (best_beta - 0.005).max(0.02);
    let mut hi = (best_beta + 0.005).min(1.2);
    let phi = 0.618_033_988_749_894_9;
    for _ in 0..60 {
        let x1 = hi - phi * (hi - lo);
        let x2 = lo + phi * (hi - lo);
        if eval(x1).0 < eval(x2).0 {
            hi = x2;
        } else {
            lo = x1;
        }
    }
    let beta = 0.5 * (lo + hi);
    let (sse, c) = eval(beta);
    let my = rs.iter().sum::<f64>() / (rs.len() as f64);
    let sst = rs.iter().map(|&y| (y - my).powi(2)).sum::<f64>();
    let r2 = if sst > 0.0 { 1.0 - sse / sst } else { 1.0 };
    FiniteSizeFit {
        r_inf: 1.0,
        c,
        beta,
        rmse: (sse / (rs.len() as f64)).sqrt(),
        r2,
    }
}

/// Fit 3-parameter `R(N) = R_inf + c / N^beta` to measure asymptotic floor excess directly.
pub fn fit_finite_size_free_asymptote(ns: &[f64], rs: &[f64]) -> FiniteSizeFit {
    let eval = |beta: f64| -> (f64, f64, f64) {
        let xs: Vec<f64> = ns.iter().map(|&n| n.powf(-beta)).collect();
        let ols = fit_ols(&xs, rs);
        let mut sse = 0.0;
        for i in 0..ns.len() {
            let e = rs[i] - (ols.intercept + ols.slope * xs[i]);
            sse += e * e;
        }
        (sse, ols.intercept, ols.slope)
    };

    let mut best_beta = 0.5;
    let mut best_sse = f64::INFINITY;
    for step in 100..=900 {
        let beta = (step as f64) * 0.001;
        let (sse, _, _) = eval(beta);
        if sse < best_sse {
            best_sse = sse;
            best_beta = beta;
        }
    }
    let mut lo = (best_beta - 0.005).max(0.05);
    let mut hi = (best_beta + 0.005).min(1.0);
    let phi = 0.618_033_988_749_894_9;
    for _ in 0..60 {
        let x1 = hi - phi * (hi - lo);
        let x2 = lo + phi * (hi - lo);
        if eval(x1).0 < eval(x2).0 {
            hi = x2;
        } else {
            lo = x1;
        }
    }
    let beta = 0.5 * (lo + hi);
    let (sse, r_inf, c) = eval(beta);
    let my = rs.iter().sum::<f64>() / (rs.len() as f64);
    let sst = rs.iter().map(|&y| (y - my).powi(2)).sum::<f64>();
    let r2 = if sst > 0.0 { 1.0 - sse / sst } else { 1.0 };
    FiniteSizeFit {
        r_inf,
        c,
        beta,
        rmse: (sse / (rs.len() as f64)).sqrt(),
        r2,
    }
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_curve_20b() -> Curve {
        Curve::new(CurveSpec {
            bits: 20,
            curve_idx: 0,
            p: 656_371,
            a: 88,
            b: 162,
            order_n: 656_527,
            gx: 1,
            gy: 165_421,
            j_inv: 100_925,
        })
        .expect("valid 20b curve")
    }

    fn sample_curve_12b() -> Curve {
        Curve::new(CurveSpec {
            bits: 12,
            curve_idx: 0,
            p: 2_663,
            a: 39,
            b: 71,
            order_n: 2_683,
            gx: 1,
            gy: 90,
            j_inv: 2_396,
        })
        .expect("valid 12b curve")
    }

    #[test]
    fn test_montgomery_arithmetic_exact() {
        let p = 10_995_116_284_769u64; // 44-bit prime
        let m = MontCtx::new(p);
        let mut rng = SplitMix64::new(42);
        for _ in 0..500 {
            let a = rng.below(p);
            let b = rng.below(p);
            let am = m.to_mont(a);
            let bm = m.to_mont(b);
            assert_eq!(m.from_mont(am), a);
            assert_eq!(m.from_mont(m.add(am, bm)), mod_add_u64(a, b, p));
            assert_eq!(m.from_mont(m.sub(am, bm)), mod_sub_u64(a, b, p));
            assert_eq!(m.from_mont(m.mul(am, bm)), mod_mul_u64(a, b, p));
            if a != 0 {
                let inv = m.inv(am).unwrap();
                assert_eq!(m.from_mont(m.mul(am, inv)), 1);
            }
        }
    }

    #[test]
    fn test_batch_add_matches_single_add() {
        let c = sample_curve_20b();
        let mut rng = SplitMix64::new(1234);
        let w = 64usize;
        let mut lhs = Vec::with_capacity(w);
        let mut rhs = Vec::with_capacity(w);
        for i in 0..w {
            let k1 = rng.nonzero_below(c.spec.order_n);
            let k2 = rng.nonzero_below(c.spec.order_n);
            let p1 = c.scalar_mul(c.g, k1);
            let p2 = match i {
                0 => MontPoint::INF,
                1 => p1,
                2 => c.neg(p1),
                _ => c.scalar_mul(c.g, k2),
            };
            lhs.push(if i == 3 { MontPoint::INF } else { p1 });
            rhs.push(p2);
        }
        let mut out = vec![MontPoint::INF; w];
        let mut active = vec![0usize; w];
        let mut dx = vec![0u64; w];
        let mut pref = vec![0u64; w];
        c.batch_add(&lhs, &rhs, &mut out, &mut active, &mut dx, &mut pref);
        for i in 0..w {
            assert_eq!(out[i], c.add(lhs[i], rhs[i]), "mismatch at lane {i}");
        }
    }

    #[test]
    fn test_rho_plain_negation_and_bsgs_verify_and_replay() {
        let c = sample_curve_20b();
        let k_true = 412_345u64;
        let q_pt = c.scalar_mul(c.g, k_true);

        let r_plain = rho_solve(&c, q_pt, 1001, false, 64, 32);
        assert!(r_plain.solved && r_plain.verified && r_plain.replay_verified);
        assert_eq!(r_plain.recovered_k, k_true);

        let r_neg_1 = rho_solve(&c, q_pt, 2002, true, 64, 32);
        let r_neg_2 = rho_solve(&c, q_pt, 2002, true, 64, 32);
        assert!(r_neg_1.solved && r_neg_1.verified && r_neg_1.replay_verified);
        assert_eq!(r_neg_1.recovered_k, k_true);
        // Bit-exact A/A replay check
        assert_eq!(r_neg_1.total_ops, r_neg_2.total_ops);
        assert_eq!(r_neg_1.walk_ops, r_neg_2.walk_ops);
        assert_eq!(r_neg_1.escapes, r_neg_2.escapes);

        let r_bsgs = bsgs_negation_solve(&c, q_pt, 64);
        assert!(r_bsgs.solved && r_bsgs.verified);
        assert_eq!(r_bsgs.recovered_k, k_true);

        // Edge targets for bsgs.negation
        for &ek in &[0u64, 1, c.spec.order_n - 1, r_bsgs.baby_m, r_bsgs.baby_m + 1] {
            let eq = c.scalar_mul(c.g, ek);
            let er = bsgs_negation_solve(&c, eq, 64);
            assert!(er.solved && er.verified && er.recovered_k == ek, "bsgs edge k={ek}");
        }
    }

    #[test]
    fn test_finite_size_fit_recovery() {
        let ns: [f64; 7] = [1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12];
        let rs: Vec<f64> = ns.iter().map(|&n| 1.0 + 420.0 * n.powf(-0.48)).collect();
        let fit = fit_finite_size_fixed_one(&ns, &rs);
        assert!((fit.beta - 0.48).abs() < 1e-4, "beta={}", fit.beta);
        assert!((fit.c - 420.0).abs() < 1.0, "c={}", fit.c);
        assert!(fit.r2 > 0.999_999);
    }

    #[test]
    fn test_panel2_spectral_crosscheck() {
        let c = sample_curve_12b();
        let cells = run_panel2_curve(&c, &[4, 16, 32], 32, 800, 999);
        assert_eq!(cells.len(), 4);
        for cell in &cells {
            assert!(cell.max_row_stochastic_err < 1e-13);
            assert!(cell.max_col_stochastic_err < 1e-13);
            assert!(
                cell.lam2_crosscheck_err < 1e-8,
                "r={} degraded={} err={}",
                cell.r,
                cell.is_degraded_control,
                cell.lam2_crosscheck_err
            );
            assert_eq!(cell.teske_verified, cell.teske_runs);
        }
        // Degraded control must have tiny spectral gap
        let deg = cells.iter().find(|x| x.is_degraded_control).unwrap();
        assert!(deg.spectral_gap < 1e-3);
        let r32 = cells.iter().find(|x| !x.is_degraded_control && x.r == 32).unwrap();
        assert!(r32.spectral_gap > 0.5);
    }
}
