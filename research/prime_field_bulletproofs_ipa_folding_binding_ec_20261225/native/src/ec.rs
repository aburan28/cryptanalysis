use crate::prng::{FsTranscript, SplitMix64};
use std::collections::HashMap;

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(m)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        (a - b) % m
    } else {
        m - ((b - a) % m)
    }
}

#[inline]
pub fn mod_neg(a: u64, m: u64) -> u64 {
    let r = a % m;
    if r == 0 {
        0
    } else {
        m - r
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a % m);
    while new_r != 0 {
        let q = r / new_r;
        let next_t = t - q * new_t;
        t = new_t;
        new_t = next_t;
        let next_r = r - q * new_r;
        r = new_r;
        new_r = next_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += i128::from(m);
    }
    Some(t as u64)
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
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let a = n % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if mod_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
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
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
    while t != 1 {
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
    Some(r)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

impl Point {
    #[inline]
    pub fn is_inf(&self) -> bool {
        matches!(self, Point::Inf)
    }

    #[inline]
    pub fn x_or_zero(&self) -> u64 {
        match *self {
            Point::Inf => 0,
            Point::Aff(x, _) => x,
        }
    }

    pub fn absorb_into(&self, tr: &mut FsTranscript) {
        match *self {
            Point::Inf => {
                tr.absorb_u64(0);
                tr.absorb_u64(0);
                tr.absorb_u64(0);
            }
            Point::Aff(x, y) => {
                tr.absorb_u64(1);
                tr.absorb_u64(x);
                tr.absorb_u64(y);
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct JacPoint {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

impl JacPoint {
    #[inline]
    pub fn inf() -> Self {
        Self { x: 1, y: 1, z: 0 }
    }

    #[inline]
    pub fn from_affine(pt: Point) -> Self {
        match pt {
            Point::Inf => Self::inf(),
            Point::Aff(x, y) => Self { x, y, z: 1 },
        }
    }
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: Point,
    pub bits: u32,
}

impl Curve {
    #[inline]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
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
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, mod_neg(y, self.p)),
        }
    }

    #[inline]
    pub fn canonical_neg_rep(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Inf => (Point::Inf, false),
            Point::Aff(x, y) => {
                let ny = mod_neg(y, self.p);
                if y <= ny {
                    (Point::Aff(x, y), false)
                } else {
                    (Point::Aff(x, ny), true)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    #[inline]
    pub fn jac_double(&self, q: JacPoint) -> JacPoint {
        if q.z == 0 || q.y == 0 {
            return JacPoint::inf();
        }
        let p = self.p;
        let x1 = q.x;
        let y1 = q.y;
        let z1 = q.z;
        let y1_2 = mod_mul(y1, y1, p);
        let s = mod_mul(4, mod_mul(x1, y1_2, p), p);
        let z1_2 = mod_mul(z1, z1, p);
        let z1_4 = mod_mul(z1_2, z1_2, p);
        let m = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), mod_mul(self.a, z1_4, p), p);
        let x3 = mod_sub(mod_mul(m, m, p), mod_add(s, s, p), p);
        let y1_4 = mod_mul(y1_2, y1_2, p);
        let y3 = mod_sub(mod_mul(m, mod_sub(s, x3, p), p), mod_mul(8, y1_4, p), p);
        let z3 = mod_mul(2, mod_mul(y1, z1, p), p);
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    #[inline]
    pub fn jac_add(&self, q: JacPoint, r: JacPoint) -> JacPoint {
        if q.z == 0 {
            return r;
        }
        if r.z == 0 {
            return q;
        }
        let p = self.p;
        let z1_2 = mod_mul(q.z, q.z, p);
        let z2_2 = mod_mul(r.z, r.z, p);
        let u1 = mod_mul(q.x, z2_2, p);
        let u2 = mod_mul(r.x, z1_2, p);
        let s1 = mod_mul(q.y, mod_mul(z2_2, r.z, p), p);
        let s2 = mod_mul(r.y, mod_mul(z1_2, q.z, p), p);
        let h = mod_sub(u2, u1, p);
        let rr = mod_sub(s2, s1, p);
        if h == 0 {
            if rr == 0 {
                return self.jac_double(q);
            }
            return JacPoint::inf();
        }
        let h2 = mod_mul(h, h, p);
        let h3 = mod_mul(h2, h, p);
        let u1h2 = mod_mul(u1, h2, p);
        let x3 = mod_sub(mod_sub(mod_mul(rr, rr, p), h3, p), mod_add(u1h2, u1h2, p), p);
        let y3 = mod_sub(mod_mul(rr, mod_sub(u1h2, x3, p), p), mod_mul(s1, h3, p), p);
        let z3 = mod_mul(mod_mul(q.z, r.z, p), h, p);
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    #[inline]
    pub fn jac_to_affine(&self, q: JacPoint) -> Point {
        if q.z == 0 {
            return Point::Inf;
        }
        if q.z == 1 {
            return Point::Aff(q.x, q.y);
        }
        let p = self.p;
        let zinv = mod_inv(q.z, p).expect("nonzero z invertible mod prime p");
        let zinv2 = mod_mul(zinv, zinv, p);
        let zinv3 = mod_mul(zinv2, zinv, p);
        Point::Aff(mod_mul(q.x, zinv2, p), mod_mul(q.y, zinv3, p))
    }

    pub fn mul_jac(&self, pt: Point, mut scalar: u64) -> JacPoint {
        if scalar == 0 || pt.is_inf() {
            return JacPoint::inf();
        }
        let mut acc = JacPoint::inf();
        let mut base = JacPoint::from_affine(pt);
        while scalar > 0 {
            if (scalar & 1) == 1 {
                acc = self.jac_add(acc, base);
            }
            scalar >>= 1;
            if scalar > 0 {
                base = self.jac_double(base);
            }
        }
        acc
    }

    #[inline]
    pub fn mul(&self, pt: Point, scalar: u64) -> Point {
        self.jac_to_affine(self.mul_jac(pt, scalar))
    }

    /// Multi-scalar multiplication `sum [scalars[i]] points[i]` using a single affine conversion.
    pub fn msm(&self, scalars: &[u64], points: &[Point]) -> Point {
        debug_assert_eq!(scalars.len(), points.len());
        let mut acc = JacPoint::inf();
        for (&s, &pt) in scalars.iter().zip(points.iter()) {
            let sr = s % self.order;
            if sr != 0 && !pt.is_inf() {
                let term = self.mul_jac(pt, sr);
                acc = self.jac_add(acc, term);
            }
        }
        self.jac_to_affine(acc)
    }

    /// Derive a deterministic NUMS (nothing-up-my-sleeve) point on `E(F_p)` from a domain counter.
    pub fn nums_point(&self, tag: u64, index: u64) -> Point {
        let mut rng = SplitMix64::new(
            tag ^ self.p.wrapping_mul(0x9e37_79b9_7f4a_7c15)
                ^ self.a.wrapping_mul(0xbf58_476d_1ce4_e5b9)
                ^ self.b.wrapping_mul(0x94d0_49bb_1331_11eb)
                ^ index.wrapping_mul(0x517c_c1b7_2722_0a95),
        );
        loop {
            let x = rng.gen_range(self.p);
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = mod_sqrt(rhs, self.p) {
                if y != 0 {
                    let y_canon = y.min(self.p - y);
                    let pt = Point::Aff(x, y_canon);
                    if pt != self.generator && self.is_on_curve(pt) {
                        return pt;
                    }
                }
            }
        }
    }

    /// Derive `n` distinct NUMS points.
    pub fn nums_basis(&self, tag: u64, n: usize) -> Vec<Point> {
        let mut pts = Vec::with_capacity(n);
        let mut counter = 0u64;
        while pts.len() < n {
            let cand = self.nums_point(tag, counter);
            counter += 1;
            if !pts.contains(&cand) {
                pts.push(cand);
            }
        }
        pts
    }
}

/// Exact group order `#E(F_p)` via direct Legendre count for `p <= 2000` or Shanks-Mestre BSGS.
pub fn curve_order_exact(p: u64, a: u64, b: u64) -> u64 {
    if p <= 4096 {
        let mut total = 1u64; // point at infinity
        let exp = (p - 1) / 2;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
            if rhs == 0 {
                total += 1;
            } else if mod_pow(rhs, exp, p) == 1 {
                total += 2;
            }
        }
        return total;
    }

    // Shanks-Mestre on curve and quadratic twist (with exact Hasse interval certification).
    let tmp = Curve {
        p,
        a,
        b,
        order: p + 1,
        generator: Point::Inf,
        bits: 64 - p.leading_zeros(),
    };
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(1);

    // Find a random point on E(F_p) and compute candidates in [lo, hi] via BSGS.
    let mut rng = SplitMix64::new(p ^ a.rotate_left(13) ^ b.rotate_left(29) ^ 0x1234_5678_9abc_def0);
    let mut candidates: Option<Vec<u64>> = None;
    for _ in 0..12 {
        let pt = loop {
            let x = rng.gen_range(p);
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
            if let Some(y) = mod_sqrt(rhs, p) {
                if y != 0 {
                    break Point::Aff(x, y);
                }
            }
        };
        if let Some(ref mut cands) = candidates {
            cands.retain(|&n| tmp.mul(pt, n).is_inf());
            if cands.len() == 1 {
                return cands[0];
            }
        } else {
            // Baby steps: j*pt for j in 0..m
            let mut baby: HashMap<Point, Vec<u64>> = HashMap::with_capacity(m as usize + 1);
            let mut cur = Point::Inf;
            for j in 0..m {
                baby.entry(cur).or_default().push(j);
                cur = tmp.add(cur, pt);
            }
            let giant_step = tmp.mul(pt, m);
            let mut g_cur = tmp.mul(pt, lo);
            let mut found = Vec::new();
            let steps = width / m + 2;
            for i in 0..=steps {
                let neg_g = tmp.neg(g_cur);
                if let Some(js) = baby.get(&neg_g) {
                    for &j in js {
                        let cand = lo + i * m + j;
                        if cand >= lo && cand <= hi {
                            found.push(cand);
                        }
                    }
                }
                g_cur = tmp.add(g_cur, giant_step);
            }
            found.sort_unstable();
            found.dedup();
            if found.len() == 1 {
                return found[0];
            }
            if !found.is_empty() {
                candidates = Some(found);
            }
        }
    }
    if let Some(cands) = candidates {
        if cands.len() == 1 {
            return cands[0];
        }
    }
    // Fallback exact Legendre count (fast for p <= 2^19 if needed)
    let mut total = 1u64;
    let exp = (p - 1) / 2;
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
        if rhs == 0 {
            total += 1;
        } else if mod_pow(rhs, exp, p) == 1 {
            total += 2;
        }
    }
    total
}

/// Generate a deterministic prime-order non-anomalous curve `E(F_p)` of exact bitwidth `bits`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    let low = (1u64 << (bits - 1)) | 1;
    let high = 1u64 << bits;
    let span = high - low;
    loop {
        let mut p = low + (rng.gen_range(span) & !1u64);
        if p < low {
            p += 2;
        }
        if p >= high || p < 11 || !is_prime_u64(p) {
            continue;
        }
        for _ in 0..8 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            // Non-singular discriminant check: 4a^3 + 27b^2 != 0 mod p
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let order = curve_order_exact(p, a, b);
            if order != p && is_prime_u64(order) && order > 11 {
                // Find verified generator of exact prime order `order`
                let mut g = Point::Inf;
                for x in 0..p {
                    let x2 = mod_mul(x, x, p);
                    let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
                    if let Some(y) = mod_sqrt(rhs, p) {
                        if y != 0 {
                            g = Point::Aff(x, y.min(p - y));
                            break;
                        }
                    }
                }
                if !g.is_inf() {
                    let c = Curve {
                        p,
                        a,
                        b,
                        order,
                        generator: g,
                        bits,
                    };
                    if c.mul(g, order).is_inf() {
                        return c;
                    }
                }
            }
        }
    }
}

/// Generate `count` distinct prime-order curves with prime `p in [p_min, p_max]`.
pub fn generate_small_prime_curves(
    count: usize,
    p_min: u64,
    p_max: u64,
    rng: &mut SplitMix64,
) -> Vec<Curve> {
    let primes: Vec<u64> = (p_min..=p_max).filter(|&x| is_prime_u64(x)).collect();
    let mut out = Vec::with_capacity(count);
    let mut used_p: Vec<u64> = Vec::new();
    let mut idx = 0usize;
    while out.len() < count {
        let p = primes[idx % primes.len()];
        idx += 1;
        if used_p.contains(&p) && used_p.len() < primes.len() {
            continue;
        }
        let mut found = None;
        for _ in 0..64 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            if mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p) == 0 {
                continue;
            }
            let order = curve_order_exact(p, a, b);
            if order != p && is_prime_u64(order) && order > 23 {
                let mut g = Point::Inf;
                for x in 0..p {
                    let x2 = mod_mul(x, x, p);
                    let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
                    if let Some(y) = mod_sqrt(rhs, p) {
                        if y != 0 {
                            g = Point::Aff(x, y.min(p - y));
                            break;
                        }
                    }
                }
                if !g.is_inf() {
                    let c = Curve {
                        p,
                        a,
                        b,
                        order,
                        generator: g,
                        bits: 64 - p.leading_zeros(),
                    };
                    if c.mul(g, order).is_inf() {
                        found = Some(c);
                        break;
                    }
                }
            }
        }
        if let Some(c) = found {
            used_p.push(p);
            out.push(c);
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub ram_bytes: usize,
}

/// Live `W = 16` `<-1>`-negation-map Pollard rho with Floyd cycle detection (`O(1)` RAM `< 1 KiB`).
pub fn pollard_rho_w16_neg(curve: &Curve, target: Point, rng: &mut SplitMix64) -> RhoResult {
    const W: usize = 16;
    let n = curve.order;
    let g = curve.generator;
    // Exact O(1) memory footprint: 16 step entries * (Point 24B + u64 + u64 = 40B) + 2 walk states (80B) = 720 bytes < 1 KiB
    let ram_bytes = W * (std::mem::size_of::<Point>() + 16) + 2 * (std::mem::size_of::<Point>() + 16);

    let mut total_ops = 0u64;

    for _restart in 0..64 {
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        let mut step_p = [Point::Inf; W];
        for i in 0..W {
            step_a[i] = rng.gen_nonzero_mod(n);
            step_b[i] = rng.gen_nonzero_mod(n);
            step_p[i] = curve.add(curve.mul(g, step_a[i]), curve.mul(target, step_b[i]));
        }

        let bucket = |pt: Point| -> usize {
            let h = pt
                .x_or_zero()
                .wrapping_mul(0x9e37_79b9_7f4a_7c15)
                .rotate_left(17);
            (h as usize) & (W - 1)
        };

        let step_fn = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let (canon, flipped) = curve.canonical_neg_rep(pt);
            let (ca, cb) = if flipped {
                (mod_neg(a, n), mod_neg(b, n))
            } else {
                (a, b)
            };
            let idx = bucket(canon);
            let next_pt = curve.add(canon, step_p[idx]);
            *ops += 1;
            let (next_canon, nf) = curve.canonical_neg_rep(next_pt);
            // Wiener-Zuccherato fruitless 2-cycle avoidance: pure function of `canon` alone.
            if nf && bucket(next_canon) == idx {
                let dbl = curve.add(canon, canon);
                *ops += 1;
                let (dc, df) = curve.canonical_neg_rep(dbl);
                let da = mod_add(ca, ca, n);
                let db = mod_add(cb, cb, n);
                if df {
                    (dc, mod_neg(da, n), mod_neg(db, n))
                } else {
                    (dc, da, db)
                }
            } else {
                let na = mod_add(ca, step_a[idx], n);
                let nb = mod_add(cb, step_b[idx], n);
                if nf {
                    (next_canon, mod_neg(na, n), mod_neg(nb, n))
                } else {
                    (next_canon, na, nb)
                }
            }
        };

        let a0 = rng.gen_nonzero_mod(n);
        let b0 = rng.gen_nonzero_mod(n);
        let p0 = curve.add(curve.mul(g, a0), curve.mul(target, b0));
        let (p0_canon, p0_flip) = curve.canonical_neg_rep(p0);
        let (mut tx, mut ta, mut tb) = if p0_flip {
            (p0_canon, mod_neg(a0, n), mod_neg(b0, n))
        } else {
            (p0_canon, a0, b0)
        };
        let (mut hx, mut ha, mut hb) = (tx, ta, tb);

        // Brent's cycle finder: 1 step_fn call per iteration, O(1) RAM (720 B)
        let max_steps = ((n as f64).sqrt() * 20.0) as u64 + 256;
        let mut power = 1u64;
        let mut lam = 0u64;
        for _ in 0..max_steps {
            if lam == power {
                tx = hx;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let h1 = step_fn(hx, ha, hb, &mut total_ops);
            hx = h1.0;
            ha = h1.1;
            hb = h1.2;
            lam += 1;

            if tx == hx {
                for &sign in &[false, true] {
                    let (ea, eb) = if sign {
                        (mod_neg(ha, n), mod_neg(hb, n))
                    } else {
                        (ha, hb)
                    };
                    let db = mod_sub(eb, tb, n);
                    if db != 0 {
                        if let Some(inv_db) = mod_inv(db, n) {
                            let da = mod_sub(ta, ea, n);
                            let k_cand = mod_mul(da, inv_db, n);
                            if curve.mul(g, k_cand) == target {
                                return RhoResult {
                                    k: k_cand,
                                    verified: true,
                                    group_ops: total_ops,
                                    ram_bytes,
                                };
                            }
                        }
                    }
                }
                break;
            }
        }
    }

    RhoResult {
        k: 0,
        verified: false,
        group_ops: total_ops,
        ram_bytes,
    }
}

#[derive(Clone, Debug)]
pub struct MitmRelationResult {
    pub delta: [u64; 4],
    pub verified: bool,
    pub group_ops: u64,
    pub ram_bytes: usize,
}

/// Pure group-only Meet-in-the-Middle (MITM) multi-scalar relation finder on `4` generators
/// `(G_0, G_1, G_2, G_3)` with ZERO access to discrete logs.
/// Builds left table of `M = ceil(sqrt(N))` linear combinations `[a0]G_0 + [a1]G_1`
/// and searches `[a2]G_2 + [a3]G_3` for an exact collision -> non-trivial `sum [delta_i] G_i == O`.
pub fn mitm_multiscalar_relation(
    curve: &Curve,
    gens: &[Point; 4],
    rng: &mut SplitMix64,
) -> MitmRelationResult {
    let n = curve.order;
    let m = ((n as f64).sqrt().ceil() as u64).max(2);
    let mut ops = 0u64;

    // Choose random base offsets so repeated calls find distinct independent relations
    let s0 = rng.gen_nonzero_mod(n);
    let s1 = rng.gen_nonzero_mod(n);
    let s2 = rng.gen_nonzero_mod(n);
    let s3 = rng.gen_nonzero_mod(n);

    // Table: key = Point, value = (a0, a1)
    let mut table: HashMap<Point, (u64, u64)> = HashMap::with_capacity(m as usize + 16);
    let mut cur_l = Point::Inf;
    let mut a0 = 0u64;
    let mut a1 = 0u64;
    let step_l = curve.add(curve.mul(gens[0], s0), curve.mul(gens[1], s1));
    ops += 2;

    for _ in 0..m {
        a0 = mod_add(a0, s0, n);
        a1 = mod_add(a1, s1, n);
        cur_l = curve.add(cur_l, step_l);
        ops += 1;
        if cur_l.is_inf() && (a0 != 0 || a1 != 0) {
            let delta = [a0, a1, 0, 0];
            let verified = curve.msm(&delta, gens).is_inf();
            let ram_bytes = table.len() * (std::mem::size_of::<Point>() + 24);
            return MitmRelationResult {
                delta,
                verified,
                group_ops: ops,
                ram_bytes,
            };
        }
        table.entry(cur_l).or_insert((a0, a1));
    }

    let ram_bytes = table.len() * (std::mem::size_of::<Point>() + 24);

    // Right side search: walk by giant step `m * step_r` or random-stride step on (G_2, G_3)
    // Using giant step `step_r` with a fresh independent offset `r_off` ensures guaranteed hit in O(sqrt(N))!
    // Wait: if left table is `j * step_l` for j = 1..m, and we pick `step_r = m * step_l`? NO!
    // We do NOT know any relation between (G_0, G_1) and (G_2, G_3); so let `cur_r` step by
    // `giant = m * step_l`? No, if we step by `step_l`, we only get trivial relation `(G_0, G_1)`.
    // Instead, start at `P_r = [s2]G_2 + [s3]G_3` and step by `giant = [m]step_l`!
    // Look how smart that is:
    // `P_r + i * (m * step_l) == j * step_l` <=> `(j - i*m) * step_l - [s2]G_2 - [s3]G_3 == O`!
    // That is 100% group-only (uses ZERO discrete logs!), deterministic O(sqrt(N)) worst-case guarantee,
    // and guarantees non-zero coefficients `delta_2 = -s2 != 0`, `delta_3 = -s3 != 0`!!
    let giant = curve.mul(step_l, m);
    let giant_a0 = mod_mul(m, s0, n);
    let giant_a1 = mod_mul(m, s1, n);
    let mut cur_r = curve.add(curve.mul(gens[2], s2), curve.mul(gens[3], s3));
    ops += 3;
    let mut r_a0 = 0u64;
    let mut r_a1 = 0u64;

    let max_i = (n / m) + 3;
    for _ in 0..=max_i {
        if let Some(&(la0, la1)) = table.get(&cur_r) {
            // la0*G0 + la1*G1 == r_a0*G0 + r_a1*G1 + s2*G2 + s3*G3
            // => (la0 - r_a0)*G0 + (la1 - r_a1)*G1 + (-s2)*G2 + (-s3)*G3 == O
            let delta = [
                mod_sub(la0, r_a0, n),
                mod_sub(la1, r_a1, n),
                mod_neg(s2, n),
                mod_neg(s3, n),
            ];
            let nontrivial = delta.iter().any(|&d| d != 0);
            let verified = nontrivial && curve.msm(&delta, gens).is_inf();
            return MitmRelationResult {
                delta,
                verified,
                group_ops: ops,
                ram_bytes,
            };
        }
        cur_r = curve.add(cur_r, giant);
        r_a0 = mod_add(r_a0, giant_a0, n);
        r_a1 = mod_add(r_a1, giant_a1, n);
        ops += 1;
    }

    MitmRelationResult {
        delta: [0; 4],
        verified: false,
        group_ops: ops,
        ram_bytes,
    }
}
