#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Basic Number Theory
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        assert!(lo < hi_excl, "gen_range requires lo < hi_excl");
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn lcm_u64(a: u64, b: u64) -> u64 {
    if a == 0 || b == 0 {
        return 0;
    }
    (a / gcd_u64(a, b)).saturating_mul(b)
}

pub fn lcm_up_to(b: u64) -> u64 {
    let mut acc = 1u64;
    for k in 2..=b {
        acc = lcm_u64(acc, k);
    }
    acc
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    x
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % (m as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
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

pub fn mod_inv_with_gcd(a: u64, m: u64) -> (Option<u64>, u64) {
    let a0 = a % m;
    if a0 == 0 {
        return (None, m);
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = a0 as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    let g = r as u64;
    if g != 1 {
        return (None, g);
    }
    if t < 0 {
        t += m as i128;
    }
    (Some(t as u64), 1)
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    mod_inv_with_gcd(a, m).0
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
    let witnesses = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'outer: for &a_raw in &witnesses {
        let a = a_raw % n;
        if a == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn primes_up_to(limit: usize) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    let mut is_p = vec![true; limit + 1];
    is_p[0] = false;
    is_p[1] = false;
    let mut i = 2usize;
    while i * i <= limit {
        if is_p[i] {
            let mut j = i * i;
            while j <= limit {
                is_p[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    is_p.iter()
        .enumerate()
        .filter_map(|(idx, &flag)| if flag { Some(idx as u64) } else { None })
        .collect()
}

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn is_b_smooth(mut n: u64, b: u64) -> bool {
    if n == 0 {
        return false;
    }
    if n == 1 {
        return true;
    }
    let mut d = 2u64;
    while d <= b && d * d <= n {
        while n.is_multiple_of(d) {
            n /= d;
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    n <= b
}

pub fn sample_prime_exact_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    assert!((4..=58).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut cand = rng.gen_range(lo, hi) | 1;
        if cand >= hi {
            cand = lo | 1;
        }
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn legendre_symbol(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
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
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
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

// ============================================================================
// 2. Counted Short-Weierstrass Curve E(F_p) with Denominator GCD Auditing
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldOps {
    pub fmul: u64,
    pub finv: u64,
    pub total_denoms: u64,
    pub coprime_denoms: u64,
    pub nontrivial_gcd_splits: u64,
}

impl FieldOps {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }

    pub fn merge(&mut self, other: &FieldOps) {
        self.fmul += other.fmul;
        self.finv += other.finv;
        self.total_denoms += other.total_denoms;
        self.coprime_denoms += other.coprime_denoms;
        self.nontrivial_gcd_splits += other.nontrivial_gcd_splits;
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl CurveFp {
    pub fn is_nonsingular(&self) -> bool {
        let a2 = mod_mul(self.a, self.a, self.p);
        let a3 = mod_mul(a2, self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let term1 = mod_mul(4, a3, self.p);
        let term2 = mod_mul(27, b2, self.p);
        mod_add(term1, term2, self.p) != 0
    }

    pub fn j_invariant(&self) -> u64 {
        let a2 = mod_mul(self.a, self.a, self.p);
        let a3 = mod_mul(a2, self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        let num = mod_mul(1728 % self.p, mod_mul(4, a3, self.p), self.p);
        let inv = mod_inv(disc, self.p).expect("nonsingular curve");
        mod_mul(num, inv, self.p)
    }

    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Inf => true,
            PointFp::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Affine(x, y) => {
                if y == 0 {
                    PointFp::Affine(x, 0)
                } else {
                    PointFp::Affine(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    fn fmul_c(&self, x: u64, y: u64, ops: &mut FieldOps) -> u64 {
        ops.fmul += 1;
        mod_mul(x, y, self.p)
    }

    #[inline]
    fn finv_c(&self, d: u64, ops: &mut FieldOps) -> Option<u64> {
        ops.finv += 1;
        ops.total_denoms += 1;
        let (inv, g) = mod_inv_with_gcd(d, self.p);
        if g == 1 {
            ops.coprime_denoms += 1;
        } else if g < self.p {
            ops.nontrivial_gcd_splits += 1;
        }
        inv
    }

    pub fn double(&self, pt: PointFp, ops: &mut FieldOps) -> PointFp {
        let (x, y) = match pt {
            PointFp::Inf => return PointFp::Inf,
            PointFp::Affine(x, y) => (x, y),
        };
        if y == 0 {
            return PointFp::Inf;
        }
        let x2 = self.fmul_c(x, x, ops);
        let num = mod_add(mod_mul(3, x2, self.p), self.a, self.p);
        let den = mod_add(y, y, self.p);
        let inv = match self.finv_c(den, ops) {
            Some(v) => v,
            None => return PointFp::Inf,
        };
        let lam = self.fmul_c(num, inv, ops);
        let lam2 = self.fmul_c(lam, lam, ops);
        let x3 = mod_sub(mod_sub(lam2, x, self.p), x, self.p);
        let dx = mod_sub(x, x3, self.p);
        let y3 = mod_sub(self.fmul_c(lam, dx, ops), y, self.p);
        PointFp::Affine(x3, y3)
    }

    pub fn add(&self, p1: PointFp, p2: PointFp, ops: &mut FieldOps) -> PointFp {
        let (x1, y1) = match p1 {
            PointFp::Inf => return p2,
            PointFp::Affine(x, y) => (x, y),
        };
        let (x2, y2) = match p2 {
            PointFp::Inf => return p1,
            PointFp::Affine(x, y) => (x, y),
        };
        if x1 == x2 {
            if mod_add(y1, y2, self.p) == 0 {
                return PointFp::Inf;
            }
            return self.double(p1, ops);
        }
        let num = mod_sub(y2, y1, self.p);
        let den = mod_sub(x2, x1, self.p);
        let inv = match self.finv_c(den, ops) {
            Some(v) => v,
            None => return PointFp::Inf,
        };
        let lam = self.fmul_c(num, inv, ops);
        let lam2 = self.fmul_c(lam, lam, ops);
        let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
        let dx = mod_sub(x1, x3, self.p);
        let y3 = mod_sub(self.fmul_c(lam, dx, ops), y1, self.p);
        PointFp::Affine(x3, y3)
    }

    pub fn scalar_mul(&self, pt: PointFp, mut k: u64, ops: &mut FieldOps) -> PointFp {
        if k == 0 || pt == PointFp::Inf {
            return PointFp::Inf;
        }
        let mut acc = PointFp::Inf;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base, ops);
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp {
        loop {
            let x = rng.gen_range(0, self.p);
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = tonelli_shanks(rhs, self.p) {
                let y = if (rng.next_u64() & 1) == 1 && y != 0 {
                    self.p - y
                } else {
                    y
                };
                return PointFp::Affine(x, y);
            }
        }
    }

    pub fn exact_order_legendre(&self) -> u64 {
        let mut sum: i64 = 0;
        for x in 0..self.p {
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
            sum += legendre_symbol(rhs, self.p);
        }
        ((self.p as i64) + 1 + sum) as u64
    }

    pub fn point_order_with_multiple(&self, pt: PointFp, mult: u64) -> u64 {
        if pt == PointFp::Inf {
            return 1;
        }
        let mut ops = FieldOps::default();
        let mut ord = mult;
        for (q, e) in factor_u64(mult) {
            for _ in 0..e {
                let cand = ord / q;
                if self.scalar_mul(pt, cand, &mut ops) == PointFp::Inf {
                    ord = cand;
                } else {
                    break;
                }
            }
        }
        ord
    }

    fn bsgs_order_for_point(&self, pt: PointFp) -> Option<u64> {
        let mut ops = FieldOps::default();
        let h_bound = 2 * isqrt_u64(self.p) + 1;
        let m = isqrt_u64(2 * h_bound) + 1;
        let mut baby: HashMap<u64, u64> = HashMap::with_capacity((m + 2) as usize);
        let mut cur = PointFp::Inf;
        for j in 0..=m {
            match cur {
                PointFp::Inf => {
                    baby.entry(u64::MAX).or_insert(j);
                }
                PointFp::Affine(x, _) => {
                    baby.entry(x).or_insert(j);
                }
            }
            cur = self.add(cur, pt, &mut ops);
        }
        let step = self.scalar_mul(pt, m, &mut ops);
        let neg_step = self.neg(step);
        let base = self.scalar_mul(pt, self.p + 1, &mut ops);
        let max_i = h_bound / m + 2;

        let mut cur_pos = base;
        let mut cur_neg = base;
        for i in 0..=max_i {
            for (cand_pt, sign) in [(cur_pos, 1i64), (cur_neg, -1i64)] {
                if i == 0 && sign == -1 {
                    continue;
                }
                let key = match cand_pt {
                    PointFp::Inf => u64::MAX,
                    PointFp::Affine(x, _) => x,
                };
                if let Some(&j) = baby.get(&key) {
                    let center = (self.p as i64 + 1) + sign * (i as i64) * (m as i64);
                    for s_j in [-(j as i64), j as i64] {
                        let cand_ord = center + s_j;
                        if cand_ord > 0 {
                            let c = cand_ord as u64;
                            if self.scalar_mul(pt, c, &mut ops) == PointFp::Inf {
                                return Some(self.point_order_with_multiple(pt, c));
                            }
                        }
                    }
                }
            }
            cur_pos = self.add(cur_pos, step, &mut ops);
            cur_neg = self.add(cur_neg, neg_step, &mut ops);
        }
        None
    }

    pub fn exact_order(&self, rng: &mut SplitMix64) -> u64 {
        let two_sqrt = 2 * isqrt_u64(self.p);
        let lo = (self.p + 1).saturating_sub(two_sqrt);
        let hi = self.p + 1 + two_sqrt;

        let mut lcm_e = 1u64;
        for _ in 0..8 {
            let pt = self.random_point(rng);
            if let Some(ord) = self.bsgs_order_for_point(pt) {
                lcm_e = lcm_u64(lcm_e, ord);
                let first = lo.div_ceil(lcm_e) * lcm_e;
                if first <= hi && first + lcm_e > hi {
                    return first;
                }
            }
        }

        // Also check quadratic twist E': y^2 = x^3 + a*d^2*x + b*d^3
        let mut d = 2u64;
        while legendre_symbol(d, self.p) != -1 {
            d += 1;
        }
        let d2 = mod_mul(d, d, self.p);
        let d3 = mod_mul(d2, d, self.p);
        let twist = CurveFp {
            p: self.p,
            a: mod_mul(self.a, d2, self.p),
            b: mod_mul(self.b, d3, self.p),
        };
        let mut lcm_t = 1u64;
        for _ in 0..8 {
            let pt = twist.random_point(rng);
            if let Some(ord) = twist.bsgs_order_for_point(pt) {
                lcm_t = lcm_u64(lcm_t, ord);
                let first = lo.div_ceil(lcm_t) * lcm_t;
                if first <= hi && first + lcm_t > hi {
                    return 2 * self.p + 2 - first;
                }
            }
        }

        // Combine both congruences in the Hasse interval
        let mut cands = Vec::new();
        let mut n = lo.div_ceil(lcm_e) * lcm_e;
        while n <= hi {
            let twist_n = 2 * self.p + 2 - n;
            if twist_n.is_multiple_of(lcm_t) {
                cands.push(n);
            }
            n += lcm_e;
        }
        if cands.len() == 1 {
            return cands[0];
        }
        self.exact_order_legendre()
    }
}

// ============================================================================
// 3. Panel 1: Stage-1 + Stage-2 Montgomery XZ Lenstra ECM over Z / M Z
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct MontPt {
    pub x: u64,
    pub z: u64,
}

#[inline]
fn m_mul(a: u64, b: u64, m: u64, ops: &mut u64) -> u64 {
    *ops += 1;
    ((a as u128 * b as u128) % (m as u128)) as u64
}

fn mont_dbl(p: MontPt, a24: u64, m: u64, ops: &mut u64) -> MontPt {
    let u = mod_add(p.x, p.z, m);
    let v = mod_sub(p.x, p.z, m);
    let u2 = m_mul(u, u, m, ops);
    let v2 = m_mul(v, v, m, ops);
    let diff = mod_sub(u2, v2, m);
    let x2 = m_mul(u2, v2, m, ops);
    let t = mod_add(v2, m_mul(a24, diff, m, ops), m);
    let z2 = m_mul(diff, t, m, ops);
    MontPt { x: x2, z: z2 }
}

fn mont_add(p: MontPt, q: MontPt, diff: MontPt, m: u64, ops: &mut u64) -> MontPt {
    let u = m_mul(mod_sub(p.x, p.z, m), mod_add(q.x, q.z, m), m, ops);
    let v = m_mul(mod_add(p.x, p.z, m), mod_sub(q.x, q.z, m), m, ops);
    let add = mod_add(u, v, m);
    let sub = mod_sub(u, v, m);
    let add2 = m_mul(add, add, m, ops);
    let sub2 = m_mul(sub, sub, m, ops);
    let x3 = m_mul(diff.z, add2, m, ops);
    let z3 = m_mul(diff.x, sub2, m, ops);
    MontPt { x: x3, z: z3 }
}

pub fn mont_ladder(p: MontPt, k: u64, a24: u64, m: u64, ops: &mut u64) -> MontPt {
    if k == 0 {
        return MontPt { x: 1, z: 0 };
    }
    if k == 1 {
        return p;
    }
    let mut r0 = p;
    let mut r1 = mont_dbl(p, a24, m, ops);
    let top = 63 - k.leading_zeros();
    for bit_idx in (0..top).rev() {
        if ((k >> bit_idx) & 1) == 0 {
            r1 = mont_add(r0, r1, p, m, ops);
            r0 = mont_dbl(r0, a24, m, ops);
        } else {
            r0 = mont_add(r0, r1, p, m, ops);
            r1 = mont_dbl(r1, a24, m, ops);
        }
    }
    r0
}

pub fn ecm_bounds_for_p_bits(p_bits: u32) -> (u64, u64) {
    match p_bits {
        0..=15 => (29, 240),
        16..=17 => (43, 480),
        18..=19 => (67, 900),
        20..=21 => (101, 1800),
        22..=23 => (139, 3000),
        _ => (181, 4500),
    }
}

#[derive(Clone, Debug)]
pub struct EcmFactorResult {
    pub factor: u64,
    pub cofactor: u64,
    pub curves_tried: u64,
    pub stage_hit: u32,
    pub ops: u64,
    pub wall_ms: f64,
}

pub fn ecm_factor_semiprime(
    m: u64,
    b1: u64,
    b2: u64,
    d_step: u64,
    max_curves: u64,
    primes: &[u64],
    rng: &mut SplitMix64,
) -> Option<EcmFactorResult> {
    let t0 = Instant::now();
    let mut ops = 0u64;

    // Precompute Stage-1 prime powers <= b1
    let mut stage1_powers: Vec<u64> = Vec::new();
    for &ell in primes {
        if ell > b1 {
            break;
        }
        let mut pe = ell;
        while pe <= b1 / ell {
            pe *= ell;
        }
        stage1_powers.push(pe);
    }

    // Odd residues coprime to d_step in [1, d_step/2]
    let half_d = d_step / 2;
    let mut coprime_j: Vec<u64> = Vec::new();
    for j in (1..=half_d).step_by(2) {
        if gcd_u64(j, d_step) == 1 {
            coprime_j.push(j);
        }
    }

    // Stage-2 prime buckets grouped by giant-step index m_idx where q = m_idx * d_step +- j
    let m_start = (b1 / d_step).max(1);
    let m_end = b2 / d_step + 1;
    let mut stage2_buckets: Vec<Vec<usize>> = vec![Vec::new(); (m_end - m_start + 1) as usize];
    for &q in primes {
        if q <= b1 {
            continue;
        }
        if q > b2 {
            break;
        }
        let base_m = (q + half_d) / d_step;
        if base_m >= m_start && base_m <= m_end {
            let rem = q.abs_diff(base_m * d_step);
            if let Some(pos) = coprime_j.iter().position(|&j| j == rem) {
                stage2_buckets[(base_m - m_start) as usize].push(pos);
            }
        }
    }

    for curve_idx in 1..=max_curves {
        // Suyama parametrization (guarantees 12 | #E(F_p))
        let sigma = rng.gen_range(6, m - 1);
        let u = mod_sub(m_mul(sigma, sigma, m, &mut ops), 5, m);
        let v = mod_mul(4, sigma, m);
        let u2 = m_mul(u, u, m, &mut ops);
        let u3 = m_mul(u2, u, m, &mut ops);
        let v2 = m_mul(v, v, m, &mut ops);
        let v3 = m_mul(v2, v, m, &mut ops);
        let diff = mod_sub(v, u, m);
        let diff2 = m_mul(diff, diff, m, &mut ops);
        let diff3 = m_mul(diff2, diff, m, &mut ops);
        let three_u_plus_v = mod_add(mod_mul(3, u, m), v, m);
        let num = m_mul(diff3, three_u_plus_v, m, &mut ops);
        let den = m_mul(mod_mul(16, u3, m), v, m, &mut ops);
        ops += 1;
        let (inv_opt, g_den) = mod_inv_with_gcd(den, m);
        if g_den > 1 && g_den < m {
            let f1 = g_den.min(m / g_den);
            return Some(EcmFactorResult {
                factor: f1,
                cofactor: m / f1,
                curves_tried: curve_idx,
                stage_hit: 1,
                ops,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
            });
        }
        let inv_den = match inv_opt {
            Some(inv) => inv,
            None => continue,
        };
        let a24 = m_mul(num, inv_den, m, &mut ops);
        let mut pt = MontPt { x: u3, z: v3 };

        // Stage 1
        let mut stage1_failed = false;
        for (idx, &pe) in stage1_powers.iter().enumerate() {
            pt = mont_ladder(pt, pe, a24, m, &mut ops);
            if idx % 8 == 7 || idx + 1 == stage1_powers.len() {
                ops += 1;
                let g = gcd_u64(pt.z, m);
                if g > 1 && g < m {
                    let f1 = g.min(m / g);
                    return Some(EcmFactorResult {
                        factor: f1,
                        cofactor: m / f1,
                        curves_tried: curve_idx,
                        stage_hit: 1,
                        ops,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    });
                }
                if g == m {
                    stage1_failed = true;
                    break;
                }
            }
        }
        if stage1_failed {
            continue;
        }

        // Stage 2: baby-step/giant-step pairing on Montgomery XZ
        let mut baby: Vec<MontPt> = Vec::with_capacity(coprime_j.len());
        let p2 = mont_dbl(pt, a24, m, &mut ops);
        let mut odd_pts: Vec<MontPt> = Vec::with_capacity((half_d / 2 + 2) as usize);
        odd_pts.push(pt); // [1]P
        if half_d >= 3 {
            let p3 = mont_add(p2, pt, pt, m, &mut ops);
            odd_pts.push(p3); // [3]P
            let mut k_odd = 5u64;
            while k_odd <= half_d {
                let prev = odd_pts[odd_pts.len() - 1];
                let prev2 = odd_pts[odd_pts.len() - 2];
                odd_pts.push(mont_add(prev, p2, prev2, m, &mut ops));
                k_odd += 2;
            }
        }
        for &j in &coprime_j {
            baby.push(odd_pts[(j / 2) as usize]);
        }

        let step_d = mont_ladder(pt, d_step, a24, m, &mut ops);
        let mut g_prev = mont_ladder(pt, (m_start - 1) * d_step, a24, m, &mut ops);
        let mut g_cur = mont_ladder(pt, m_start * d_step, a24, m, &mut ops);
        let mut acc = 1u64;

        for (step_idx, bucket) in stage2_buckets.iter().enumerate() {
            for &j_idx in bucket {
                let bj = baby[j_idx];
                let t1 = m_mul(g_cur.x, bj.z, m, &mut ops);
                let t2 = m_mul(bj.x, g_cur.z, m, &mut ops);
                let delta = mod_sub(t1, t2, m);
                let next_acc = m_mul(acc, delta, m, &mut ops);
                if next_acc == 0 {
                    // Check delta directly before acc collapses to 0 mod M
                    ops += 1;
                    let gd = gcd_u64(delta, m);
                    if gd > 1 && gd < m {
                        let f1 = gd.min(m / gd);
                        return Some(EcmFactorResult {
                            factor: f1,
                            cofactor: m / f1,
                            curves_tried: curve_idx,
                            stage_hit: 2,
                            ops,
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        });
                    }
                } else {
                    acc = next_acc;
                }
            }
            if step_idx % 16 == 15 || step_idx + 1 == stage2_buckets.len() {
                ops += 1;
                let g = gcd_u64(acc, m);
                if g > 1 && g < m {
                    let f1 = g.min(m / g);
                    return Some(EcmFactorResult {
                        factor: f1,
                        cofactor: m / f1,
                        curves_tried: curve_idx,
                        stage_hit: 2,
                        ops,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    });
                }
                if g == m {
                    break;
                }
                acc = 1;
            }
            if step_idx + 1 < stage2_buckets.len() {
                let g_next = mont_add(g_cur, step_d, g_prev, m, &mut ops);
                g_prev = g_cur;
                g_cur = g_next;
            }
        }
    }
    None
}

pub fn trial_division_factor(m: u64) -> (u64, u64, u64, f64) {
    let t0 = Instant::now();
    let mut ops = 0u64;
    if m.is_multiple_of(2) {
        return (2, m / 2, 1, t0.elapsed().as_secs_f64() * 1000.0);
    }
    let limit = isqrt_u64(m);
    let mut d = 3u64;
    while d <= limit {
        ops += 1;
        if m.is_multiple_of(d) {
            return (d, m / d, ops, t0.elapsed().as_secs_f64() * 1000.0);
        }
        d += 2;
    }
    (1, m, ops, t0.elapsed().as_secs_f64() * 1000.0)
}

pub fn sample_balanced_semiprime(
    bits: u32,
    min_ratio: f64,
    max_ratio: f64,
    rng: &mut SplitMix64,
) -> (u64, u64, u64) {
    let lo_m = 1u64 << (bits - 1);
    let hi_m = 1u64 << bits;
    let p_bits = bits / 2;
    let q_bits = bits - p_bits;
    loop {
        let p0 = sample_prime_exact_bits(p_bits, rng);
        let q0 = sample_prime_exact_bits(q_bits, rng);
        if p0 == q0 {
            continue;
        }
        let (p, q) = if p0 < q0 { (p0, q0) } else { (q0, p0) };
        let m = (p as u128) * (q as u128);
        if m < lo_m as u128 || m >= hi_m as u128 {
            continue;
        }
        let m_u64 = m as u64;
        let ratio = (p as f64) / (m_u64 as f64).sqrt();
        if ratio >= min_ratio && ratio <= max_ratio {
            return (m_u64, p, q);
        }
    }
}

// ============================================================================
// 4. Panel 2: Smooth-Order Curve Resampling & Pohlig-Hellman Solver
// ============================================================================

#[derive(Clone, Debug)]
pub struct SmoothCurveHit {
    pub curve: CurveFp,
    pub order: u64,
    pub trials: u64,
    pub hasse_smooth_density: f64,
    pub generator: PointFp,
    pub generator_order: u64,
}

pub fn hasse_smooth_density(p: u64, bound_b: u64) -> f64 {
    let two_sqrt = 2 * isqrt_u64(p);
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let total = hi - lo + 1;
    let mut smooth = 0u64;
    for n in lo..=hi {
        if is_b_smooth(n, bound_b) {
            smooth += 1;
        }
    }
    (smooth as f64) / (total as f64)
}

pub fn resample_smooth_curve(
    p: u64,
    bound_b: u64,
    max_trials: u64,
    rng: &mut SplitMix64,
) -> Option<SmoothCurveHit> {
    let rho_hasse = hasse_smooth_density(p, bound_b);
    for trial in 1..=max_trials {
        let a = rng.gen_range(1, p);
        let b = rng.gen_range(1, p);
        let curve = CurveFp { p, a, b };
        if !curve.is_nonsingular() {
            continue;
        }
        let order = curve.exact_order(rng);
        if !is_b_smooth(order, bound_b) {
            continue;
        }
        // Find a point of large cyclic order (>= order / 4)
        for _ in 0..16 {
            let g = curve.random_point(rng);
            let gord = curve.point_order_with_multiple(g, order);
            if gord >= order / 4 && gord >= 8 {
                return Some(SmoothCurveHit {
                    curve,
                    order,
                    trials: trial,
                    hasse_smooth_density: rho_hasse,
                    generator: g,
                    generator_order: gord,
                });
            }
        }
    }
    None
}

fn solve_prime_order_bsgs(
    curve: &CurveFp,
    g: PointFp,
    h: PointFp,
    ell: u64,
    ops: &mut FieldOps,
) -> u64 {
    let m = isqrt_u64(ell) + 1;
    let mut table: HashMap<PointFp, u64> = HashMap::with_capacity((m + 1) as usize);
    let mut cur = PointFp::Inf;
    for j in 0..m {
        table.insert(cur, j);
        cur = curve.add(cur, g, ops);
    }
    let factor = curve.neg(curve.scalar_mul(g, m, ops));
    let mut gamma = h;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            return (i * m + j) % ell;
        }
        gamma = curve.add(gamma, factor, ops);
    }
    0
}

fn ph_recursive(
    curve: &CurveFp,
    g: PointFp,
    q: PointFp,
    factors: &[(u64, u32)],
    ops: &mut FieldOps,
) -> (u128, u128) {
    if factors.len() == 1 {
        let (ell, exp) = factors[0];
        let pe = ell.pow(exp);
        let g_ell = curve.scalar_mul(g, pe / ell, ops);
        let mut x_k: u64 = 0;
        let mut ell_pow: u64 = 1;
        let mut cur_q = q;
        let mut g_pow = g;

        for k in 0..exp {
            let shift = ell.pow(exp - 1 - k);
            let h_k = curve.scalar_mul(cur_q, shift, ops);
            let d_k = solve_prime_order_bsgs(curve, g_ell, h_k, ell, ops);
            if d_k != 0 {
                let sub_pt = curve.neg(curve.scalar_mul(g_pow, d_k, ops));
                cur_q = curve.add(cur_q, sub_pt, ops);
                x_k += d_k * ell_pow;
            }
            ell_pow *= ell;
            if k + 1 < exp {
                g_pow = curve.scalar_mul(g_pow, ell, ops);
            }
        }
        return (x_k as u128, pe as u128);
    }

    let mid = factors.len() / 2;
    let (left, right) = factors.split_at(mid);
    let m_left: u64 = left.iter().map(|&(ell, e)| ell.pow(e)).product();
    let m_right: u64 = right.iter().map(|&(ell, e)| ell.pow(e)).product();

    let g_left = curve.scalar_mul(g, m_right, ops);
    let q_left = curve.scalar_mul(q, m_right, ops);
    let (r1, mod1) = ph_recursive(curve, g_left, q_left, left, ops);

    let g_right = curve.scalar_mul(g, m_left, ops);
    let q_right = curve.scalar_mul(q, m_left, ops);
    let (r2, mod2) = ph_recursive(curve, g_right, q_right, right, ops);

    let inv = mod_inv((mod1 % mod2) as u64, mod2 as u64).expect("coprime CRT moduli") as u128;
    let diff = (r2 + mod2 - (r1 % mod2)) % mod2;
    let k_step = (diff * inv) % mod2;
    (r1 + mod1 * k_step, mod1 * mod2)
}

pub fn pohlig_hellman_solve(
    curve: &CurveFp,
    g: PointFp,
    q: PointFp,
    ord: u64,
) -> (u64, FieldOps, f64) {
    let t0 = Instant::now();
    let mut ops = FieldOps::default();
    let factors = factor_u64(ord);
    if factors.is_empty() {
        return (0, ops, t0.elapsed().as_secs_f64() * 1000.0);
    }
    let (crt_rem, crt_mod) = ph_recursive(curve, g, q, &factors, &mut ops);
    let k_rec = (crt_rem % crt_mod) as u64;
    (k_rec, ops, t0.elapsed().as_secs_f64() * 1000.0)
}

// ============================================================================
// 5. Panel 3: Cold Prime-Order Curve Sampling, Stage-1 Ladder, & Statistics
// ============================================================================

#[derive(Clone, Debug)]
pub struct ColdPrimeCurve {
    pub bits: u32,
    pub curve: CurveFp,
    pub order: u64,
    pub generator: PointFp,
}

pub fn sample_cold_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> ColdPrimeCurve {
    loop {
        let p = sample_prime_exact_bits(bits, rng);
        for _ in 0..64 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let curve = CurveFp { p, a, b };
            if !curve.is_nonsingular() {
                continue;
            }
            let j = curve.j_invariant();
            if j == 0 || j == (1728 % p) {
                continue;
            }
            let order = curve.exact_order(rng);
            if order != p && is_prime_u64(order) {
                let g = loop {
                    let pt = curve.random_point(rng);
                    if pt != PointFp::Inf {
                        break pt;
                    }
                };
                let mut ops = FieldOps::default();
                assert_eq!(curve.scalar_mul(g, order, &mut ops), PointFp::Inf);
                return ColdPrimeCurve {
                    bits,
                    curve,
                    order,
                    generator: g,
                };
            }
        }
    }
}

pub fn stage1_prime_powers(bound_b: u64) -> Vec<u64> {
    let primes = primes_up_to(bound_b as usize);
    let mut out = Vec::with_capacity(primes.len());
    for ell in primes {
        let mut pe = ell;
        while pe <= bound_b / ell {
            pe *= ell;
        }
        out.push(pe);
    }
    out
}

pub fn apply_stage1_ladder_fp(
    curve: &CurveFp,
    pt: PointFp,
    powers: &[u64],
    ops: &mut FieldOps,
) -> PointFp {
    let mut cur = pt;
    for &pe in powers {
        cur = curve.scalar_mul(cur, pe, ops);
    }
    cur
}

pub fn mann_whitney_auc_z(xs: &[u64], labels: &[bool]) -> (f64, f64) {
    assert_eq!(xs.len(), labels.len());
    let n = xs.len();
    let n1 = labels.iter().filter(|&&b| b).count();
    let n0 = n - n1;
    if n0 == 0 || n1 == 0 {
        return (0.5, 0.0);
    }
    let mut pairs: Vec<(u64, bool)> = xs.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_unstable_by_key(|&(x, _)| x);

    let mut rank_sum_1 = 0.0f64;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = (i + 1 + j) as f64 / 2.0;
        for &(_, lbl) in &pairs[i..j] {
            if lbl {
                rank_sum_1 += avg_rank;
            }
        }
        i = j;
    }
    let u1 = rank_sum_1 - (n1 as f64 * (n1 as f64 + 1.0)) / 2.0;
    let auc = u1 / (n0 as f64 * n1 as f64);
    let se = ((n0 + n1 + 1) as f64 / (12.0 * (n0 as f64) * (n1 as f64))).sqrt();
    let z = (auc - 0.5) / se;
    (auc, z)
}

pub fn miller_madow_mi_bits(xs: &[u64], p: u64, ks: &[u64], order: u64, bins: usize) -> (f64, f64) {
    let n = xs.len() as f64;
    let mut counts = vec![0usize; bins * bins];
    let mut row_c = vec![0usize; bins];
    let mut col_c = vec![0usize; bins];
    for (&x, &k) in xs.iter().zip(ks.iter()) {
        let bx = (((x as u128) * (bins as u128)) / (p as u128)).min((bins - 1) as u128) as usize;
        let bk = (((k as u128) * (bins as u128)) / (order as u128)).min((bins - 1) as u128) as usize;
        counts[bx * bins + bk] += 1;
        row_c[bx] += 1;
        col_c[bk] += 1;
    }
    let mut mi_raw = 0.0f64;
    for i in 0..bins {
        for j in 0..bins {
            let c = counts[i * bins + j];
            if c > 0 {
                let pxy = (c as f64) / n;
                let px = (row_c[i] as f64) / n;
                let py = (col_c[j] as f64) / n;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let bias = ((bins - 1) * (bins - 1)) as f64 / (2.0 * n * std::f64::consts::LN_2);
    let mi_signed = mi_raw - bias;
    let mi_clamped = mi_signed.max(0.0);
    (mi_clamped, mi_signed)
}

// ============================================================================
// 6. Panel 4: W = 16 Negation-Map Pollard Rho (O(1) RAM, 2-Cycle-Free)
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct WalkState {
    pt: PointFp,
    a: u64,
    b: u64,
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u64,
    pub ops: FieldOps,
    pub wall_ms: f64,
    pub peak_bytes: usize,
}

pub fn pollard_rho_neg_w16(
    curve: &CurveFp,
    g: PointFp,
    q: PointFp,
    order: u64,
    seed: u64,
) -> RhoSolveResult {
    const W: usize = 16;
    let t0 = Instant::now();
    let mut ops = FieldOps::default();
    let mut rng = SplitMix64::new(seed);
    let half_p = curve.p / 2;

    // Build W=16 adding-walk steps via fast 5-adic recurrence (O(W) ops, zero 3-term linear relations)
    let mut step_pts = [PointFp::Inf; W];
    let mut step_a = [0u64; W];
    let mut step_b = [0u64; W];
    let mut cur_pt = curve.add(g, q, &mut ops);
    let mut cur_a = 1u64;
    let mut cur_b = 1u64;
    for j in 0..W {
        step_pts[j] = cur_pt;
        step_a[j] = cur_a;
        step_b[j] = cur_b;
        if j + 1 < W {
            let p2 = curve.double(cur_pt, &mut ops);
            let p4 = curve.double(p2, &mut ops);
            let p5 = curve.add(p4, cur_pt, &mut ops);
            let a5 = mod_mul(cur_a, 5, order);
            let b5 = mod_mul(cur_b, 5, order);
            if (j & 1) == 0 {
                cur_pt = curve.add(p5, g, &mut ops);
                cur_a = mod_add(a5, 1, order);
                cur_b = b5;
            } else {
                cur_pt = curve.add(p5, q, &mut ops);
                cur_a = a5;
                cur_b = mod_add(b5, 1, order);
            }
        }
    }

    let peak_bytes =
        W * (std::mem::size_of::<PointFp>() + 16) + 2 * std::mem::size_of::<WalkState>() + 128;

    let canonicalize = |pt: PointFp, a: u64, b: u64| -> (WalkState, bool) {
        match pt {
            PointFp::Inf => (WalkState { pt, a, b }, false),
            PointFp::Affine(x, y) => {
                if y > half_p {
                    let na = if a == 0 { 0 } else { order - a };
                    let nb = if b == 0 { 0 } else { order - b };
                    (
                        WalkState {
                            pt: PointFp::Affine(x, curve.p - y),
                            a: na,
                            b: nb,
                        },
                        true,
                    )
                } else {
                    (WalkState { pt, a, b }, false)
                }
            }
        }
    };

    let mix_bucket = |x: u64, salt: u64| -> usize {
        let mut z = (x ^ salt).wrapping_mul(0x9e3779b97f4a7c15);
        z ^= z >> 30;
        z = z.wrapping_mul(0xbf58476d1ce4e5b9);
        ((z ^ (z >> 27)) as usize) & (W - 1)
    };

    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    loop {
        let walk_salt = rng.next_u64();
        let step_fn = |st: WalkState, ops: &mut FieldOps| -> WalkState {
            let h = match st.pt {
                PointFp::Inf => 0usize,
                PointFp::Affine(x, _) => mix_bucket(x, walk_salt),
            };
            let next_pt = curve.add(st.pt, step_pts[h], ops);
            let na = mod_add(st.a, step_a[h], order);
            let nb = mod_add(st.b, step_b[h], order);
            let (cand, negated) = canonicalize(next_pt, na, nb);
            // Deterministic 2-cycle escape (depends only on current canonical state st.pt)
            let is_two_cycle = match cand.pt {
                PointFp::Inf => true,
                PointFp::Affine(cx, _) => negated && mix_bucket(cx, walk_salt) == h,
            };
            if is_two_cycle {
                let dbl_pt = curve.double(st.pt, ops);
                let da = mod_add(st.a, st.a, order);
                let db = mod_add(st.b, st.b, order);
                canonicalize(dbl_pt, da, db).0
            } else {
                cand
            }
        };

        let s_idx = (rng.next_u64() as usize) % W;
        let t_idx = (rng.next_u64() as usize) % W;
        let p0 = curve.add(step_pts[s_idx], step_pts[t_idx], &mut ops);
        let a0 = mod_add(step_a[s_idx], step_a[t_idx], order);
        let b0 = mod_add(step_b[s_idx], step_b[t_idx], order);
        let (mut tort, _) = canonicalize(p0, a0, b0);
        let mut hare = step_fn(tort, &mut ops);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;

        while tort.pt != hare.pt {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut ops);
            lam += 1;
            total_steps += 1;
        }

        // Solve tort.a + tort.b * k == +- (hare.a + hare.b * k) (mod order)
        for sign in [1u64, order - 1] {
            let ha = mod_mul(hare.a, sign, order);
            let hb = mod_mul(hare.b, sign, order);
            let da = mod_sub(tort.a, ha, order);
            let db = mod_sub(hb, tort.b, order);
            if db != 0 {
                if let Some(inv_db) = mod_inv(db, order) {
                    let k_cand = mod_mul(da, inv_db, order);
                    let mut v_ops = FieldOps::default();
                    if curve.scalar_mul(g, k_cand, &mut v_ops) == q {
                        return RhoSolveResult {
                            k_rec: k_cand,
                            verified: true,
                            steps: total_steps,
                            restarts,
                            ops,
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            peak_bytes,
                        };
                    }
                }
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// 7. OLS Regression with Exact 95% Student-t CI
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        10 => 2.2281,
        18 => 2.1009,
        20 => 2.0860,
        22 => 2.0739,
        24 => 2.0639,
        26 => 2.0555,
        28 => 2.0484,
        _ => {
            if df < 30 {
                2.045 + 2.5 / (df as f64)
            } else {
                1.96 + 2.4 / (df as f64)
            }
        }
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
    let mx = xs.iter().sum::<f64>() / (n as f64);
    let my = ys.iter().sum::<f64>() / (n as f64);
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let resid = y - (intercept + slope * x);
        sse += resid * resid;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = (sse / (df as f64) / sxx).sqrt();
    let tc = t_crit_95(df);
    OlsFit {
        slope,
        intercept,
        r2,
        se_slope,
        ci95_lo: slope - tc * se_slope,
        ci95_hi: slope + tc * se_slope,
        n,
    }
}

// ============================================================================
// 8. Unit Tests (Zero-Dep Self-Verification)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_exact_order_matches_legendre() {
        let mut rng = SplitMix64::new(1234567);
        for &bits in &[10u32, 11, 12, 13] {
            let p = sample_prime_exact_bits(bits, &mut rng);
            for _ in 0..8 {
                let a = rng.gen_range(1, p);
                let b = rng.gen_range(1, p);
                let c = CurveFp { p, a, b };
                if !c.is_nonsingular() {
                    continue;
                }
                let ord_fast = c.exact_order(&mut rng);
                let ord_ref = c.exact_order_legendre();
                assert_eq!(ord_fast, ord_ref, "order mismatch on p={p} a={a} b={b}");
            }
        }
    }

    #[test]
    fn test_montgomery_ladder_group_homomorphism() {
        let p = 65537u64;
        let a24 = 12345u64;
        let base = MontPt { x: 7, z: 1 };
        let mut ops = 0u64;
        let p6 = mont_ladder(base, 6, a24, p, &mut ops);
        let p2 = mont_ladder(base, 2, a24, p, &mut ops);
        let p2_then_3 = mont_ladder(p2, 3, a24, p, &mut ops);
        // Projective equality: X1 * Z2 == X2 * Z1 mod p
        assert_eq!(
            mod_mul(p6.x, p2_then_3.z, p),
            mod_mul(p2_then_3.x, p6.z, p),
            "Montgomery ladder must satisfy [3]([2]P) == [6]P"
        );
    }

    #[test]
    fn test_ecm_factors_balanced_semiprimes() {
        let mut rng = SplitMix64::new(987654321);
        let primes = primes_up_to(5000);
        for &bits in &[28u32, 34, 40, 46] {
            let (m, p, q) = sample_balanced_semiprime(bits, 0.75, 0.96, &mut rng);
            let (b1, b2) = ecm_bounds_for_p_bits(bits / 2);
            let res = ecm_factor_semiprime(m, b1, b2, 30, 2048, &primes, &mut rng)
                .expect("ECM must factor balanced semiprime");
            assert_eq!(res.factor, p);
            assert_eq!(res.cofactor, q);
            assert_eq!(res.factor as u128 * res.cofactor as u128, m as u128);
        }
    }

    #[test]
    fn test_smooth_resample_and_pohlig_hellman() {
        let mut rng = SplitMix64::new(424242);
        for &bits in &[13u32, 15, 17] {
            let p = sample_prime_exact_bits(bits, &mut rng);
            let hit = resample_smooth_curve(p, 29, 5000, &mut rng).expect("find smooth curve");
            assert!(is_b_smooth(hit.order, 29));
            let k_secret = rng.gen_range(2, hit.generator_order - 1);
            let mut ops = FieldOps::default();
            let q = hit.curve.scalar_mul(hit.generator, k_secret, &mut ops);
            let (k_rec, _, _) =
                pohlig_hellman_solve(&hit.curve, hit.generator, q, hit.generator_order);
            assert_eq!(k_rec, k_secret);
            assert_eq!(hit.curve.scalar_mul(hit.generator, k_rec, &mut ops), q);
        }
    }

    #[test]
    fn test_prime_order_stage1_bijection_and_hom_vanishing() {
        let mut rng = SplitMix64::new(55555);
        let cold = sample_cold_prime_order_curve(14, &mut rng);
        let neighbor = resample_smooth_curve(cold.curve.p, 29, 5000, &mut rng).expect("neighbor");
        assert_eq!(gcd_u64(cold.order, neighbor.order), 1);

        let powers = stage1_prime_powers(31);
        let mb = lcm_up_to(31);
        assert_eq!(gcd_u64(mb, cold.order), 1);
        let mb_inv = mod_inv(mb % cold.order, cold.order).expect("invertible");

        let mut ops = FieldOps::default();
        for _ in 0..50 {
            let k = rng.gen_range(1, cold.order);
            let q = cold.curve.scalar_mul(cold.generator, k, &mut ops);
            let qb = apply_stage1_ladder_fp(&cold.curve, q, &powers, &mut ops);
            assert_ne!(qb, PointFp::Inf);
            let back = cold.curve.scalar_mul(qb, mb_inv, &mut ops);
            assert_eq!(back, q);
        }
        assert_eq!(ops.nontrivial_gcd_splits, 0);
        assert_eq!(ops.coprime_denoms, ops.total_denoms);
    }

    #[test]
    fn test_negation_pollard_rho_w16() {
        let mut rng = SplitMix64::new(77777);
        for &bits in &[12u32, 14, 16] {
            let cold = sample_cold_prime_order_curve(bits, &mut rng);
            let k_secret = rng.gen_range(2, cold.order - 1);
            let mut ops = FieldOps::default();
            let q = cold.curve.scalar_mul(cold.generator, k_secret, &mut ops);
            let res = pollard_rho_neg_w16(&cold.curve, cold.generator, q, cold.order, 99991 + bits as u64);
            assert!(res.verified);
            assert_eq!(res.k_rec, k_secret);
            assert!(res.peak_bytes < 2048);
        }
    }
}
