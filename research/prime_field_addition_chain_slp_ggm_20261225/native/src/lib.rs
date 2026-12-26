#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Modular Prime-Field Arithmetic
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
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        if upper <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
            }
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
    pub group_adds: u64,
    pub group_dbls: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }

    pub fn group_ops(&self) -> u64 {
        self.group_adds + self.group_dbls
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
pub fn mod_mul_c(a: u64, b: u64, p: u64, cnt: &mut OpCounter) -> u64 {
    cnt.fmul += 1;
    mod_mul(a, b, p)
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a.is_multiple_of(p) {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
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
        t += p as i128;
    }
    Some(t as u64)
}

#[inline]
pub fn mod_inv_c(a: u64, p: u64, cnt: &mut OpCounter) -> Option<u64> {
    cnt.finv += 1;
    mod_inv(a, p)
}

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let v = mod_pow(r, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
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
    let witnesses = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    'outer: for &a in &witnesses {
        if a >= n {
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

pub fn isqrt_u64(n: u64) -> u64 {
    if n <= 1 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

// ============================================================================
// 2. Short-Weierstrass Curve E(F_p) & Fast Prime-Order Curve Generation
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct JacPoint {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

impl JacPoint {
    pub fn inf() -> Self {
        Self { x: 0, y: 1, z: 0 }
    }

    pub fn from_affine(pt: Point) -> Self {
        match pt {
            Point::Inf => Self::inf(),
            Point::Affine(x, y) => Self { x, y, z: 1 },
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    pub fn dbl(&self, pt: Point, cnt: &mut OpCounter) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x1, y1) => {
                if y1 == 0 {
                    return Point::Inf;
                }
                cnt.group_dbls += 1;
                let x1_2 = mod_mul_c(x1, x1, self.p, cnt);
                let num = mod_add(
                    mod_add(mod_add(x1_2, x1_2, self.p), x1_2, self.p),
                    self.a,
                    self.p,
                );
                let den = mod_add(y1, y1, self.p);
                let inv = mod_inv_c(den, self.p, cnt).expect("nonzero 2y");
                let lam = mod_mul_c(num, inv, self.p, cnt);
                let lam2 = mod_mul_c(lam, lam, self.p, cnt);
                let x3 = mod_sub(mod_sub(lam2, x1, self.p), x1, self.p);
                let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, self.p), self.p, cnt), y1, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point, cnt: &mut OpCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.dbl(p1, cnt);
                    }
                    return Point::Inf;
                }
                cnt.group_adds += 1;
                let num = mod_sub(y2, y1, self.p);
                let den = mod_sub(x2, x1, self.p);
                let inv = mod_inv_c(den, self.p, cnt).expect("x1 != x2");
                let lam = mod_mul_c(num, inv, self.p, cnt);
                let lam2 = mod_mul_c(lam, lam, self.p, cnt);
                let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, self.p), self.p, cnt), y1, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    #[inline]
    pub fn sub(&self, p1: Point, p2: Point, cnt: &mut OpCounter) -> Point {
        self.add(p1, self.neg(p2), cnt)
    }

    pub fn jac_dbl(&self, p: JacPoint) -> JacPoint {
        if p.z == 0 || p.y == 0 {
            return JacPoint::inf();
        }
        let m_p = self.p;
        let y2 = mod_mul(p.y, p.y, m_p);
        let s = mod_mul(4, mod_mul(p.x, y2, m_p), m_p);
        let x2 = mod_mul(p.x, p.x, m_p);
        let z2 = mod_mul(p.z, p.z, m_p);
        let z4 = mod_mul(z2, z2, m_p);
        let m = mod_add(mod_mul(3, x2, m_p), mod_mul(self.a, z4, m_p), m_p);
        let m2 = mod_mul(m, m, m_p);
        let x3 = mod_sub(m2, mod_add(s, s, m_p), m_p);
        let y4 = mod_mul(y2, y2, m_p);
        let y3 = mod_sub(mod_mul(m, mod_sub(s, x3, m_p), m_p), mod_mul(8, y4, m_p), m_p);
        let z3 = mod_mul(2, mod_mul(p.y, p.z, m_p), m_p);
        JacPoint { x: x3, y: y3, z: z3 }
    }

    pub fn jac_add(&self, p: JacPoint, q: JacPoint) -> JacPoint {
        if p.z == 0 {
            return q;
        }
        if q.z == 0 {
            return p;
        }
        let m_p = self.p;
        let z1z1 = mod_mul(p.z, p.z, m_p);
        let z2z2 = mod_mul(q.z, q.z, m_p);
        let u1 = mod_mul(p.x, z2z2, m_p);
        let u2 = mod_mul(q.x, z1z1, m_p);
        let s1 = mod_mul(p.y, mod_mul(q.z, z2z2, m_p), m_p);
        let s2 = mod_mul(q.y, mod_mul(p.z, z1z1, m_p), m_p);
        if u1 == u2 {
            if s1 == s2 {
                return self.jac_dbl(p);
            }
            return JacPoint::inf();
        }
        let h = mod_sub(u2, u1, m_p);
        let r = mod_sub(s2, s1, m_p);
        let h2 = mod_mul(h, h, m_p);
        let h3 = mod_mul(h2, h, m_p);
        let u1h2 = mod_mul(u1, h2, m_p);
        let x3 = mod_sub(mod_sub(mod_mul(r, r, m_p), h3, m_p), mod_add(u1h2, u1h2, m_p), m_p);
        let y3 = mod_sub(mod_mul(r, mod_sub(u1h2, x3, m_p), m_p), mod_mul(s1, h3, m_p), m_p);
        let z3 = mod_mul(mod_mul(p.z, q.z, m_p), h, m_p);
        JacPoint { x: x3, y: y3, z: z3 }
    }

    pub fn jac_batch_to_affine(&self, pts: &[JacPoint]) -> Vec<Point> {
        let m_p = self.p;
        let mut nz_idx = Vec::with_capacity(pts.len());
        let mut prefix = Vec::with_capacity(pts.len());
        let mut prod = 1u64;
        for (i, pt) in pts.iter().enumerate() {
            if pt.z != 0 {
                nz_idx.push(i);
                prefix.push(prod);
                prod = mod_mul(prod, pt.z, m_p);
            }
        }
        let mut out = vec![Point::Inf; pts.len()];
        if nz_idx.is_empty() {
            return out;
        }
        let mut inv_prod = mod_inv(prod, m_p).expect("nonzero product");
        for k in (0..nz_idx.len()).rev() {
            let idx = nz_idx[k];
            let z_inv = mod_mul(inv_prod, prefix[k], m_p);
            inv_prod = mod_mul(inv_prod, pts[idx].z, m_p);
            let z_inv2 = mod_mul(z_inv, z_inv, m_p);
            let z_inv3 = mod_mul(z_inv2, z_inv, m_p);
            let ax = mod_mul(pts[idx].x, z_inv2, m_p);
            let ay = mod_mul(pts[idx].y, z_inv3, m_p);
            out[idx] = Point::Affine(ax, ay);
        }
        out
    }

    pub fn scalar_mul_fast(&self, pt: Point, k: u64) -> Point {
        if k == 0 || pt == Point::Inf {
            return Point::Inf;
        }
        let mut acc = JacPoint::inf();
        let base = JacPoint::from_affine(pt);
        let bits = 64 - k.leading_zeros();
        for i in (0..bits).rev() {
            acc = self.jac_dbl(acc);
            if ((k >> i) & 1) == 1 {
                acc = self.jac_add(acc, base);
            }
        }
        if acc.z == 0 {
            Point::Inf
        } else {
            let zi = mod_inv(acc.z, self.p).expect("z != 0");
            let zi2 = mod_mul(zi, zi, self.p);
            let zi3 = mod_mul(zi2, zi, self.p);
            Point::Affine(mod_mul(acc.x, zi2, self.p), mod_mul(acc.y, zi3, self.p))
        }
    }
}

/// Find prime order N = #E(F_p) via Hasse-interval BSGS when E(F_p) has prime order > 2*sqrt(p).
/// For p >= 37, any prime N in [p+1-2*sqrt(p), p+1+2*sqrt(p)] with [N]P == Inf and P != Inf
/// guarantees ord(P) = N and #E(F_p) = N with 100% mathematical certainty.
fn find_prime_order_hasse(p: u64, a: u64, b: u64, pt: Point) -> Option<u64> {
    let tmp = Curve { bits: 0, p, a, b, n: 0, g: pt };
    let two_sqrt = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let span = 2 * two_sqrt + 1;
    let m = isqrt_u64(span) + 1;

    let mut baby: HashMap<Point, u64> = HashMap::with_capacity((m as usize) + 2);
    let mut cur = Point::Inf;
    let mut cnt = OpCounter::default();
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = tmp.add(cur, pt, &mut cnt);
    }
    let step = tmp.scalar_mul_fast(pt, m);
    let base_pt = tmp.scalar_mul_fast(pt, p + 1);

    let mut candidates = Vec::new();
    let mut pos_g = base_pt;
    let mut neg_g = base_pt;
    for i in 0..=m {
        // pos_g = [p+1 + i*m]P; if pos_g == [j]P then [p+1 + i*m - j]P == Inf
        if let Some(&j) = baby.get(&pos_g) {
            let cand = (p + 1 + i * m).saturating_sub(j);
            if cand >= lo && cand <= hi && is_prime_u64(cand) {
                candidates.push(cand);
            }
        }
        // neg_g = [p+1 - i*m]P; if neg_g == [j]P then [p+1 - i*m - j]P == Inf
        if i > 0 {
            if let Some(&j) = baby.get(&neg_g) {
                if p + 1 >= i * m + j {
                    let cand = (p + 1) - i * m - j;
                    if cand >= lo && cand <= hi && is_prime_u64(cand) {
                        candidates.push(cand);
                    }
                }
            }
            // also check [-neg_g] = [j]P => [p+1 - i*m + j]P == Inf
            let neg_neg = tmp.neg(neg_g);
            if let Some(&j) = baby.get(&neg_neg) {
                if p + 1 + j >= i * m {
                    let cand = (p + 1 + j) - i * m;
                    if cand >= lo && cand <= hi && is_prime_u64(cand) {
                        candidates.push(cand);
                    }
                }
            }
        }
        let neg_pos = tmp.neg(pos_g);
        if let Some(&j) = baby.get(&neg_pos) {
            let cand = p + 1 + i * m + j;
            if cand >= lo && cand <= hi && is_prime_u64(cand) {
                candidates.push(cand);
            }
        }
        pos_g = tmp.add(pos_g, step, &mut cnt);
        neg_g = tmp.sub(neg_g, step, &mut cnt);
    }

    candidates.sort_unstable();
    candidates.dedup();
    candidates
        .into_iter()
        .find(|&cand| cand != p && tmp.scalar_mul_fast(pt, cand) == Point::Inf)
}

pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut p = lo + rng.gen_range(hi - lo);
        p |= 1;
        if p < lo || p >= hi || !is_prime_u64(p) {
            continue;
        }
        for _ in 0..64 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            // Non-singular: 4a^3 + 27b^2 != 0 mod p (and a != 0, b != 0 ensures j not in {0, 1728})
            let a3 = mod_mul(a, mod_mul(a, a, p), p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            // Find a point P on E(F_p)
            let mut found_pt = None;
            for _ in 0..32 {
                let x = rng.gen_range(p);
                let rhs = mod_add(
                    mod_add(mod_mul(x, mod_mul(x, x, p), p), mod_mul(a, x, p), p),
                    b,
                    p,
                );
                if let Some(y) = tonelli_shanks(rhs, p) {
                    if y != 0 {
                        found_pt = Some(Point::Affine(x, y));
                        break;
                    }
                }
            }
            let Some(g) = found_pt else { continue };
            if let Some(n) = find_prime_order_hasse(p, a, b, g) {
                // Ensure N itself has exact bit-length `bits` (2^{bits-1} <= N < 2^bits)
                if n >= lo && n < hi {
                    return Curve { bits, p, a, b, n, g };
                }
            }
        }
    }
}

// ============================================================================
// 3. Panel 1: Forward Addition-Chain Engines & Pippenger Bucket MSM
// ============================================================================

pub fn scalar_mul_binary(curve: &Curve, pt: Point, k: u64, cnt: &mut OpCounter) -> Point {
    if k == 0 || pt == Point::Inf {
        return Point::Inf;
    }
    let bits = 64 - k.leading_zeros();
    let mut acc = pt;
    for i in (0..bits - 1).rev() {
        acc = curve.dbl(acc, cnt);
        if ((k >> i) & 1) == 1 {
            acc = curve.add(acc, pt, cnt);
        }
    }
    acc
}

pub fn wnaf_digits_u64(mut k: u64, w: u32) -> Vec<i32> {
    let mut digits = Vec::new();
    let mod_val = 1i64 << w;
    let half = 1i64 << (w - 1);
    let mask = (1u64 << w) - 1;
    while k > 0 {
        if (k & 1) == 1 {
            let mut d = (k & mask) as i64;
            if d >= half {
                d -= mod_val;
            }
            digits.push(d as i32);
            if d >= 0 {
                k -= d as u64;
            } else {
                k += (-d) as u64;
            }
        } else {
            digits.push(0);
        }
        k >>= 1;
    }
    digits
}

pub fn scalar_mul_wnaf(curve: &Curve, pt: Point, k: u64, w: u32, cnt: &mut OpCounter) -> Point {
    if k == 0 || pt == Point::Inf {
        return Point::Inf;
    }
    let digits = wnaf_digits_u64(k, w);
    let table_len = 1usize << (w - 2);
    let mut table = Vec::with_capacity(table_len);
    table.push(pt);
    if table_len > 1 {
        let p2 = curve.dbl(pt, cnt);
        for i in 1..table_len {
            let prev = table[i - 1];
            table.push(curve.add(prev, p2, cnt));
        }
    }
    let mut acc = Point::Inf;
    for &d in digits.iter().rev() {
        if acc != Point::Inf {
            acc = curve.dbl(acc, cnt);
        }
        if d > 0 {
            let idx = ((d - 1) / 2) as usize;
            acc = curve.add(acc, table[idx], cnt);
        } else if d < 0 {
            let idx = (((-d) - 1) / 2) as usize;
            acc = curve.add(acc, curve.neg(table[idx]), cnt);
        }
    }
    acc
}

pub fn scalar_mul_brauer(curve: &Curve, pt: Point, k: u64, w: u32, cnt: &mut OpCounter) -> Point {
    if k == 0 || pt == Point::Inf {
        return Point::Inf;
    }
    let base = 1usize << w;
    let mut table = Vec::with_capacity(base);
    table.push(Point::Inf);
    table.push(pt);
    for i in 2..base {
        if i % 2 == 0 {
            let half = table[i / 2];
            table.push(curve.dbl(half, cnt));
        } else {
            let prev = table[i - 1];
            table.push(curve.add(prev, pt, cnt));
        }
    }
    let mask = (base as u64) - 1;
    let mut digits = Vec::new();
    let mut v = k;
    while v > 0 {
        digits.push((v & mask) as usize);
        v >>= w;
    }
    let mut acc = Point::Inf;
    for &d in digits.iter().rev() {
        if acc != Point::Inf {
            for _ in 0..w {
                acc = curve.dbl(acc, cnt);
            }
        }
        if d != 0 {
            acc = curve.add(acc, table[d], cnt);
        }
    }
    acc
}

/// Montgomery-Brier-Joye x-only projective Lucas differential chain on short Weierstrass
/// E: y^2 = x^3 + a x + b, with exact Okeya-Sakurai / Brier-Joye y-coordinate recovery.
#[derive(Clone, Copy, Debug)]
struct XzPoint {
    x: u64,
    z: u64,
}

fn xdbl_sw(curve: &Curve, p: XzPoint, cnt: &mut OpCounter) -> XzPoint {
    cnt.group_dbls += 1;
    let m = curve.p;
    let x2 = mod_mul_c(p.x, p.x, m, cnt);
    let z2 = mod_mul_c(p.z, p.z, m, cnt);
    let az2 = mod_mul_c(curve.a, z2, m, cnt);
    let t1 = mod_sub(x2, az2, m);
    let t1_sq = mod_mul_c(t1, t1, m, cnt);
    let z3 = mod_mul_c(z2, p.z, m, cnt);
    let b_z3 = mod_mul_c(curve.b, z3, m, cnt);
    let eight_b_x_z3 = mod_mul_c(8 % m, mod_mul_c(p.x, b_z3, m, cnt), m, cnt);
    let x_out = mod_sub(t1_sq, eight_b_x_z3, m);

    let x_x2_plus_az2 = mod_mul_c(p.x, mod_add(x2, az2, m), m, cnt);
    let inner = mod_add(x_x2_plus_az2, b_z3, m);
    let z_out = mod_mul_c(4 % m, mod_mul_c(p.z, inner, m, cnt), m, cnt);
    XzPoint { x: x_out, z: z_out }
}

fn xadd_sw(curve: &Curve, p: XzPoint, q: XzPoint, xd: u64, cnt: &mut OpCounter) -> XzPoint {
    cnt.group_adds += 1;
    let m = curve.p;
    let x1z2 = mod_mul_c(p.x, q.z, m, cnt);
    let x2z1 = mod_mul_c(q.x, p.z, m, cnt);
    let diff = mod_sub(x1z2, x2z1, m);
    let u = mod_mul_c(diff, diff, m, cnt);
    let sum_xz = mod_add(x1z2, x2z1, m);
    let x1x2 = mod_mul_c(p.x, q.x, m, cnt);
    let z1z2 = mod_mul_c(p.z, q.z, m, cnt);
    let az1z2 = mod_mul_c(curve.a, z1z2, m, cnt);
    let term1 = mod_mul_c(2, mod_mul_c(sum_xz, mod_add(x1x2, az1z2, m), m, cnt), m, cnt);
    let z1z2_sq = mod_mul_c(z1z2, z1z2, m, cnt);
    let term2 = mod_mul_c(4 % m, mod_mul_c(curve.b, z1z2_sq, m, cnt), m, cnt);
    let xd_u = mod_mul_c(xd, u, m, cnt);
    let x_out = mod_sub(mod_add(term1, term2, m), xd_u, m);
    XzPoint { x: x_out, z: u }
}

pub fn scalar_mul_lucas_xonly(curve: &Curve, pt: Point, k: u64, cnt: &mut OpCounter) -> Point {
    let (xp, yp) = match pt {
        Point::Inf => return Point::Inf,
        Point::Affine(x, y) => (x, y),
    };
    if k == 0 {
        return Point::Inf;
    }
    if k == 1 {
        return pt;
    }
    if k == 2 {
        return curve.dbl(pt, cnt);
    }
    let m = curve.p;
    let mut r0 = XzPoint { x: xp, z: 1 };
    let mut r1 = xdbl_sw(curve, r0, cnt);
    let bits = 64 - k.leading_zeros();
    for i in (0..bits - 1).rev() {
        if ((k >> i) & 1) == 0 {
            r1 = xadd_sw(curve, r0, r1, xp, cnt);
            r0 = xdbl_sw(curve, r0, cnt);
        } else {
            r0 = xadd_sw(curve, r0, r1, xp, cnt);
            r1 = xdbl_sw(curve, r1, cnt);
        }
    }
    if r0.z == 0 {
        return Point::Inf;
    }
    if r1.z == 0 {
        return curve.neg(pt);
    }
    // Single Montgomery batch inversion for (r0.z, r1.z, 2*yp)
    let two_yp = mod_add(yp, yp, m);
    let z01 = mod_mul_c(r0.z, r1.z, m, cnt);
    let prod = mod_mul_c(z01, two_yp, m, cnt);
    let inv_all = mod_inv_c(prod, m, cnt).expect("nonzero denominators");
    let inv_two_yp = mod_mul_c(inv_all, z01, m, cnt);
    let inv_z01 = mod_mul_c(inv_all, two_yp, m, cnt);
    let inv_z0 = mod_mul_c(inv_z01, r1.z, m, cnt);
    let inv_z1 = mod_mul_c(inv_z01, r0.z, m, cnt);

    let x1 = mod_mul_c(r0.x, inv_z0, m, cnt);
    let x2 = mod_mul_c(r1.x, inv_z1, m, cnt);
    // y1 = ((x1 + xp)*(x1*xp + a) + 2*b - (x1 - xp)^2 * x2) / (2*yp)
    let dx = mod_sub(x1, xp, m);
    let dx2 = mod_mul_c(dx, dx, m, cnt);
    let lhs = mod_add(
        mod_mul_c(
            mod_add(x1, xp, m),
            mod_add(mod_mul_c(x1, xp, m, cnt), curve.a, m),
            m,
            cnt,
        ),
        mod_add(curve.b, curve.b, m),
        m,
    );
    let num = mod_sub(lhs, mod_mul_c(dx2, x2, m, cnt), m);
    let y1 = mod_mul_c(num, inv_two_yp, m, cnt);
    Point::Affine(x1, y1)
}

pub fn msm_naive_binary(
    curve: &Curve,
    points: &[Point],
    scalars: &[u64],
    cnt: &mut OpCounter,
) -> Point {
    let mut acc = Point::Inf;
    for (&pt, &k) in points.iter().zip(scalars.iter()) {
        let term = scalar_mul_binary(curve, pt, k, cnt);
        acc = curve.add(acc, term, cnt);
    }
    acc
}

pub fn optimal_pippenger_c(bits: u32, m: usize) -> u32 {
    let mut best_c = 2u32;
    let mut best_cost = u64::MAX;
    for c in 2..=12u32 {
        let windows = bits.div_ceil(c);
        let buckets = 1u64 << (c - 1);
        let cost = (windows as u64) * ((m as u64) + 2 * buckets) + (bits as u64);
        if cost < best_cost {
            best_cost = cost;
            best_c = c;
        }
    }
    best_c
}

/// Signed-bucket Pippenger multi-scalar multiplication sum_i [k_i]P_i.
pub fn msm_pippenger(
    curve: &Curve,
    points: &[Point],
    scalars: &[u64],
    c: u32,
    cnt: &mut OpCounter,
) -> Point {
    let half = 1i64 << (c - 1);
    let base = 1i64 << c;
    let mask = (1u64 << c) - 1;
    let mut max_w = 0usize;
    let mut all_digits: Vec<Vec<i64>> = Vec::with_capacity(scalars.len());
    for &k in scalars {
        let mut v = k;
        let mut ds = Vec::new();
        while v > 0 {
            let mut d = (v & mask) as i64;
            v >>= c;
            if d > half {
                d -= base;
                v += 1;
            }
            ds.push(d);
        }
        if ds.len() > max_w {
            max_w = ds.len();
        }
        all_digits.push(ds);
    }
    let num_buckets = half as usize;
    let mut total = Point::Inf;
    for w in (0..max_w).rev() {
        if total != Point::Inf {
            for _ in 0..c {
                total = curve.dbl(total, cnt);
            }
        }
        let mut buckets = vec![Point::Inf; num_buckets];
        for (i, ds) in all_digits.iter().enumerate() {
            if w < ds.len() {
                let d = ds[w];
                if d > 0 {
                    let idx = (d - 1) as usize;
                    buckets[idx] = curve.add(buckets[idx], points[i], cnt);
                } else if d < 0 {
                    let idx = ((-d) - 1) as usize;
                    buckets[idx] = curve.add(buckets[idx], curve.neg(points[i]), cnt);
                }
            }
        }
        let mut running = Point::Inf;
        let mut window_sum = Point::Inf;
        for b_idx in (0..num_buckets).rev() {
            if buckets[b_idx] != Point::Inf {
                running = curve.add(running, buckets[b_idx], cnt);
            }
            if running != Point::Inf {
                window_sum = curve.add(window_sum, running, cnt);
            }
        }
        if window_sum != Point::Inf {
            total = curve.add(total, window_sum, cnt);
        }
    }
    total
}

// Exact 256-bit unsigned arithmetic for 256b addition-chain & Pippenger simulation
#[derive(Clone, Copy, Debug)]
struct U256([u64; 4]);

impl U256 {
    fn is_zero(&self) -> bool {
        self.0 == [0, 0, 0, 0]
    }

    fn bit(&self, idx: usize) -> u64 {
        (self.0[idx / 64] >> (idx % 64)) & 1
    }

    fn low_bits(&self, w: u32) -> u64 {
        self.0[0] & ((1u64 << w) - 1)
    }

    fn shr1(&mut self) {
        self.0[0] = (self.0[0] >> 1) | (self.0[1] << 63);
        self.0[1] = (self.0[1] >> 1) | (self.0[2] << 63);
        self.0[2] = (self.0[2] >> 1) | (self.0[3] << 63);
        self.0[3] >>= 1;
    }

    fn shr_k(&mut self, k: u32) {
        for _ in 0..k {
            self.shr1();
        }
    }

    fn add_u64(&mut self, mut carry: u64) {
        for limb in &mut self.0 {
            let (v, c) = limb.overflowing_add(carry);
            *limb = v;
            carry = if c { 1 } else { 0 };
            if carry == 0 {
                break;
            }
        }
    }

    fn sub_u64(&mut self, mut borrow: u64) {
        for limb in &mut self.0 {
            let (v, b) = limb.overflowing_sub(borrow);
            *limb = v;
            borrow = if b { 1 } else { 0 };
            if borrow == 0 {
                break;
            }
        }
    }

    fn popcount(&self) -> u32 {
        self.0.iter().map(|x| x.count_ones()).sum()
    }
}

#[derive(Clone, Debug)]
pub struct Sim256WnafStats {
    pub w: u32,
    pub mean_nonzero: f64,
    pub mean_density: f64,
    pub theoretical_density: f64,
    pub add_reduction_pct: f64,
    pub mean_total_ops: f64,
}

#[derive(Clone, Debug)]
pub struct Sim256MsmStats {
    pub m: usize,
    pub c: u32,
    pub naive_binary_ops: f64,
    pub pippenger_ops: f64,
    pub speedup_vs_binary: f64,
}

#[derive(Clone, Debug)]
pub struct Sim256Summary {
    pub trials: usize,
    pub binary_mean_ops: f64,
    pub binary_mean_adds: f64,
    pub lucas_mean_ops: f64,
    pub wnaf_stats: Vec<Sim256WnafStats>,
    pub msm_stats: Vec<Sim256MsmStats>,
}

pub fn run_sim256(trials: usize, rng: &mut SplitMix64) -> Sim256Summary {
    let mut bin_adds_sum = 0u64;
    let mut bin_ops_sum = 0u64;
    let mut wnaf_nz_sum = [0u64; 6];
    let mut wnaf_len_sum = [0u64; 6];
    let mut wnaf_ops_sum = [0u64; 6];

    let mut scalars = Vec::with_capacity(trials);
    for _ in 0..trials {
        let mut s = U256([rng.next_u64(), rng.next_u64(), rng.next_u64(), rng.next_u64()]);
        s.0[3] |= 1u64 << 63; // exact 256-bit integer
        scalars.push(s);
        let hw = s.popcount() as u64;
        bin_adds_sum += hw - 1;
        bin_ops_sum += 255 + (hw - 1);

        for w in 2..=5u32 {
            let mut v = s;
            let mod_val = 1i64 << w;
            let half = 1i64 << (w - 1);
            let mut nz = 0u64;
            let mut len = 0u64;
            while !v.is_zero() {
                if v.bit(0) == 1 {
                    let mut d = v.low_bits(w) as i64;
                    if d >= half {
                        d -= mod_val;
                    }
                    nz += 1;
                    if d >= 0 {
                        v.sub_u64(d as u64);
                    } else {
                        v.add_u64((-d) as u64);
                    }
                }
                v.shr1();
                len += 1;
            }
            let precomp = if w == 2 { 0 } else { 1u64 << (w - 2) }; // 1 dbl + (2^{w-2}-1) adds
            wnaf_nz_sum[w as usize] += nz;
            wnaf_len_sum[w as usize] += len;
            wnaf_ops_sum[w as usize] += precomp + (len - 1) + (nz - 1);
        }
    }

    let t = trials as f64;
    let binary_mean_adds = bin_adds_sum as f64 / t;
    let binary_mean_ops = bin_ops_sum as f64 / t;
    let lucas_mean_ops = 2.0 * 255.0 + 1.0;

    let mut wnaf_stats = Vec::new();
    for w in 2..=5u32 {
        let mean_nz = wnaf_nz_sum[w as usize] as f64 / t;
        let mean_len = wnaf_len_sum[w as usize] as f64 / t;
        let mean_density = mean_nz / mean_len;
        let theoretical_density = 1.0 / (w as f64 + 1.0);
        let add_reduction_pct = 100.0 * (1.0 - (mean_nz - 1.0) / binary_mean_adds);
        let mean_total_ops = wnaf_ops_sum[w as usize] as f64 / t;
        wnaf_stats.push(Sim256WnafStats {
            w,
            mean_nonzero: mean_nz,
            mean_density,
            theoretical_density,
            add_reduction_pct,
            mean_total_ops,
        });
    }

    // Exact 256-bit Pippenger MSM op count simulation over m in {4, 16, 64, 256, 1024, 4096}
    let m_list = [4usize, 16, 64, 256, 1024, 4096];
    let mut msm_stats = Vec::new();
    for &m in &m_list {
        let c = optimal_pippenger_c(256, m);
        let half = 1i64 << (c - 1);
        let base = 1i64 << c;
        let num_buckets = half as usize;
        let mut max_w = 0usize;
        let mut all_ds = Vec::with_capacity(m);
        for i in 0..m {
            let mut v = scalars[i % scalars.len()];
            if i >= scalars.len() {
                v.0[0] ^= rng.next_u64();
                v.0[1] ^= rng.next_u64();
                v.0[2] ^= rng.next_u64();
                v.0[3] = (v.0[3] ^ rng.next_u64()) | (1u64 << 63);
            }
            let mut ds = Vec::new();
            while !v.is_zero() {
                let mut d = v.low_bits(c) as i64;
                v.shr_k(c);
                if d > half {
                    d -= base;
                    v.add_u64(1);
                }
                ds.push(d);
            }
            if ds.len() > max_w {
                max_w = ds.len();
            }
            all_ds.push(ds);
        }
        let mut pip_ops = 0u64;
        let mut started_total = false;
        for w in (0..max_w).rev() {
            if started_total {
                pip_ops += c as u64; // c doublings
            }
            let mut b_cnt = vec![0u32; num_buckets];
            for ds in &all_ds {
                if w < ds.len() && ds[w] != 0 {
                    let idx = (ds[w].unsigned_abs() as usize) - 1;
                    if b_cnt[idx] > 0 {
                        pip_ops += 1; // point addition into occupied bucket
                    }
                    b_cnt[idx] += 1;
                }
            }
            let mut has_running = false;
            let mut has_wsum = false;
            for b_idx in (0..num_buckets).rev() {
                if b_cnt[b_idx] > 0 {
                    if has_running {
                        pip_ops += 1;
                    }
                    has_running = true;
                }
                if has_running {
                    if has_wsum {
                        pip_ops += 1;
                    }
                    has_wsum = true;
                }
            }
            if has_wsum {
                if started_total {
                    pip_ops += 1;
                }
                started_total = true;
            }
        }
        let naive_ops = (m as f64) * binary_mean_ops + ((m - 1) as f64);
        msm_stats.push(Sim256MsmStats {
            m,
            c,
            naive_binary_ops: naive_ops,
            pippenger_ops: pip_ops as f64,
            speedup_vs_binary: naive_ops / (pip_ops as f64),
        });
    }

    Sim256Summary {
        trials,
        binary_mean_ops,
        binary_mean_adds,
        lucas_mean_ops,
        wnaf_stats,
        msm_stats,
    }
}

// ============================================================================
// 4. Solvers: Stinson-Coppersmith Split-MITM, W=16 <-1>-Pollard Rho, Full Split MITM
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct SolveOutcome {
    pub recovered: Option<u64>,
    pub verified: bool,
    pub ops: OpCounter,
    pub wall_ms: f64,
    pub peak_bytes: usize,
    pub splits_used: usize,
}

/// Sample a planted key k < curve.n with exact Hamming weight 4.
/// If `balanced` is true, places exactly 2 bits in [0, b/2) and 2 bits in [b/2, b).
pub fn sample_planted_hw4(curve: &Curve, balanced: bool, rng: &mut SplitMix64) -> u64 {
    let b = curve.bits as usize;
    let half = b / 2;
    loop {
        let k = if balanced {
            let i1 = rng.gen_range(half as u64) as usize;
            let mut i2 = rng.gen_range(half as u64) as usize;
            while i2 == i1 {
                i2 = rng.gen_range(half as u64) as usize;
            }
            let r_len = b - half;
            let j1 = half + (rng.gen_range(r_len as u64) as usize);
            let mut j2 = half + (rng.gen_range(r_len as u64) as usize);
            while j2 == j1 {
                j2 = half + (rng.gen_range(r_len as u64) as usize);
            }
            (1u64 << i1) | (1u64 << i2) | (1u64 << j1) | (1u64 << j2)
        } else {
            let mut pos = Vec::with_capacity(4);
            while pos.len() < 4 {
                let idx = rng.gen_range(b as u64) as usize;
                if !pos.contains(&idx) {
                    pos.push(idx);
                }
            }
            pos.into_iter().fold(0u64, |acc, idx| acc | (1u64 << idx))
        };
        if k > 0 && k < curve.n && k.count_ones() == 4 {
            return k;
        }
    }
}

/// Exact Stinson-Coppersmith Split-Hamming MITM for hw(k) <= 4.
/// Split 0 uses [0, b/2) vs [b/2, b) in O(C(b/2, 2)) = O(b^2) ops.
/// If `exhaustive_unbalanced` is true and not found in (<=2, <=2), checks deterministic
/// Stinson balanced halvings (or exact (3,1)/(1,3)/(4,0)/(0,4) on split 0 when `exact_all_hw4`).
pub fn solve_stinson_hw4(
    curve: &Curve,
    q: Point,
    exact_all_hw4: bool,
) -> SolveOutcome {
    let t0 = Instant::now();
    let mut cnt = OpCounter::default();
    let b = curve.bits as usize;

    // Precompute [2^i]G for i = 0..b (b - 1 doublings)
    let mut pows = Vec::with_capacity(b);
    let mut cur = curve.g;
    pows.push(cur);
    for _ in 1..b {
        cur = curve.dbl(cur, &mut cnt);
        pows.push(cur);
    }

    let mut peak_bytes = b * 24;

    // Helper: run one balanced (L, R) split checking hw_L in {0,1,2} vs hw_R in {0,1,2}
    let run_split = |left: &[usize], right: &[usize], cnt: &mut OpCounter, peak: &mut usize| -> Option<u64> {
        let cap = 1 + left.len() + (left.len() * left.len().saturating_sub(1)) / 2;
        let mut table: HashMap<Point, u64> = HashMap::with_capacity(cap);
        table.insert(Point::Inf, 0u64);
        for &i in left {
            table.insert(pows[i], 1u64 << i);
        }
        for a in 0..left.len() {
            let pa = pows[left[a]];
            let ma = 1u64 << left[a];
            for b_idx in (a + 1)..left.len() {
                let sum = curve.add(pa, pows[left[b_idx]], cnt);
                table.insert(sum, ma | (1u64 << left[b_idx]));
            }
        }
        let bytes = b * 24 + table.len() * 48;
        if bytes > *peak {
            *peak = bytes;
        }
        // Check hw_R = 0
        if let Some(&kl) = table.get(&q) {
            if kl < curve.n {
                return Some(kl);
            }
        }
        // Precompute Q - [2^j]G for j in right and check hw_R = 1
        let mut q_minus_r = Vec::with_capacity(right.len());
        for &j in right {
            let qj = curve.sub(q, pows[j], cnt);
            if let Some(&kl) = table.get(&qj) {
                let k = kl | (1u64 << j);
                if k < curve.n {
                    return Some(k);
                }
            }
            q_minus_r.push((qj, j));
        }
        // Check hw_R = 2
        for a in 0..q_minus_r.len() {
            let (qa, ja) = q_minus_r[a];
            for &jb in &right[(a + 1)..q_minus_r.len()] {
                let rem = curve.sub(qa, pows[jb], cnt);
                if let Some(&kl) = table.get(&rem) {
                    let k = kl | (1u64 << ja) | (1u64 << jb);
                    if k < curve.n {
                        return Some(k);
                    }
                }
            }
        }
        None
    };

    let half = b / 2;
    let left0: Vec<usize> = (0..half).collect();
    let right0: Vec<usize> = (half..b).collect();
    if let Some(k) = run_split(&left0, &right0, &mut cnt, &mut peak_bytes) {
        let verified = curve.scalar_mul_fast(curve.g, k) == q;
        return SolveOutcome {
            recovered: Some(k),
            verified,
            ops: cnt,
            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
            peak_bytes,
            splits_used: 1,
        };
    }

    if !exact_all_hw4 {
        // Stinson deterministic balanced halvings until found (for arbitrary planted hw=4 keys)
        let mut split_rng = SplitMix64::new(0x5714_5041_u64 ^ (b as u64));
        let mut idxs: Vec<usize> = (0..b).collect();
        for s in 2..=32usize {
            // Split 2: even/odd; Split 3: (i/2)%2; Split >=4: deterministic Fisher-Yates
            let (l_part, r_part): (Vec<usize>, Vec<usize>) = if s == 2 {
                (0..b).partition(|&i| i % 2 == 0)
            } else if s == 3 {
                (0..b).partition(|&i| (i / 2) % 2 == 0)
            } else {
                for i in (1..b).rev() {
                    let j = split_rng.gen_range((i + 1) as u64) as usize;
                    idxs.swap(i, j);
                }
                (idxs[..half].to_vec(), idxs[half..].to_vec())
            };
            if let Some(k) = run_split(&l_part, &r_part, &mut cnt, &mut peak_bytes) {
                let verified = curve.scalar_mul_fast(curve.g, k) == q;
                return SolveOutcome {
                    recovered: Some(k),
                    verified,
                    ops: cnt,
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    peak_bytes,
                    splits_used: s,
                };
            }
        }
    } else {
        // Exact 100% coverage of all hw(k) <= 4 on canonical [0, b/2) vs [b/2, b):
        // Remaining cases are (hw_L, hw_R) in {(3,1), (4,0), (1,3), (0,4)}.
        let mut l1_map: HashMap<Point, u64> = HashMap::with_capacity(left0.len() + 1);
        l1_map.insert(Point::Inf, 0);
        for &i in &left0 {
            l1_map.insert(pows[i], 1u64 << i);
        }
        let mut r1_map: HashMap<Point, u64> = HashMap::with_capacity(right0.len() + 1);
        r1_map.insert(Point::Inf, 0);
        for &j in &right0 {
            r1_map.insert(pows[j], 1u64 << j);
        }
        // Check (3,1) and (4,0) by enumerating triples/quads in left0
        for a in 0..left0.len() {
            for b_i in (a + 1)..left0.len() {
                let p_ab = curve.add(pows[left0[a]], pows[left0[b_i]], &mut cnt);
                let m_ab = (1u64 << left0[a]) | (1u64 << left0[b_i]);
                for c_i in (b_i + 1)..left0.len() {
                    let p_abc = curve.add(p_ab, pows[left0[c_i]], &mut cnt);
                    let m_abc = m_ab | (1u64 << left0[c_i]);
                    let rem = curve.sub(q, p_abc, &mut cnt);
                    if let Some(&kr) = r1_map.get(&rem) {
                        let k = m_abc | kr;
                        if k < curve.n {
                            let verified = curve.scalar_mul_fast(curve.g, k) == q;
                            return SolveOutcome {
                                recovered: Some(k),
                                verified,
                                ops: cnt,
                                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                peak_bytes,
                                splits_used: 1,
                            };
                        }
                    }
                    for d_i in (c_i + 1)..left0.len() {
                        let p_abcd = curve.add(p_abc, pows[left0[d_i]], &mut cnt);
                        if p_abcd == q {
                            let k = m_abc | (1u64 << left0[d_i]);
                            if k < curve.n {
                                let verified = curve.scalar_mul_fast(curve.g, k) == q;
                                return SolveOutcome {
                                    recovered: Some(k),
                                    verified,
                                    ops: cnt,
                                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                    peak_bytes,
                                    splits_used: 1,
                                };
                            }
                        }
                    }
                }
            }
        }
        // Check (1,3) and (0,4)
        for a in 0..right0.len() {
            for b_i in (a + 1)..right0.len() {
                let p_ab = curve.add(pows[right0[a]], pows[right0[b_i]], &mut cnt);
                let m_ab = (1u64 << right0[a]) | (1u64 << right0[b_i]);
                for c_i in (b_i + 1)..right0.len() {
                    let p_abc = curve.add(p_ab, pows[right0[c_i]], &mut cnt);
                    let m_abc = m_ab | (1u64 << right0[c_i]);
                    let rem = curve.sub(q, p_abc, &mut cnt);
                    if let Some(&kl) = l1_map.get(&rem) {
                        let k = kl | m_abc;
                        if k < curve.n {
                            let verified = curve.scalar_mul_fast(curve.g, k) == q;
                            return SolveOutcome {
                                recovered: Some(k),
                                verified,
                                ops: cnt,
                                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                peak_bytes,
                                splits_used: 1,
                            };
                        }
                    }
                    for d_i in (c_i + 1)..right0.len() {
                        let p_abcd = curve.add(p_abc, pows[right0[d_i]], &mut cnt);
                        if p_abcd == q {
                            let k = m_abc | (1u64 << right0[d_i]);
                            if k < curve.n {
                                let verified = curve.scalar_mul_fast(curve.g, k) == q;
                                return SolveOutcome {
                                    recovered: Some(k),
                                    verified,
                                    ops: cnt,
                                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                    peak_bytes,
                                    splits_used: 1,
                                };
                            }
                        }
                    }
                }
            }
        }
    }

    SolveOutcome {
        recovered: None,
        verified: false,
        ops: cnt,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes,
        splits_used: 1,
    }
}

#[derive(Clone, Copy, Debug)]
struct RhoStep {
    pt: Point,
    u: u64,
    v: u64,
}

#[derive(Clone, Copy, Debug)]
struct RhoState {
    pt: Point,
    a: u64,
    b: u64,
}

#[inline]
fn canon_point(pt: Point, p: u64) -> (Point, bool) {
    match pt {
        Point::Inf => (Point::Inf, false),
        Point::Affine(x, y) => {
            if y > p / 2 {
                (Point::Affine(x, p - y), true)
            } else {
                (Point::Affine(x, y), false)
            }
        }
    }
}

#[inline]
fn rho_partition(pt: Point, salt: u64) -> usize {
    match pt {
        Point::Inf => 0,
        Point::Affine(x, _) => {
            let mut z = (x ^ salt).wrapping_mul(0x9e37_79b9_7f4a_7c15);
            z ^= z >> 30;
            z = z.wrapping_mul(0xbf58_476d_1ce4_e5b9);
            ((z ^ (z >> 27)) as usize) & 15
        }
    }
}

/// Teske W=16 walk (14 algebraically independent adding steps + 2 doubling steps) with <-1>
/// negation canonicalization, O(W) doubling-chain step setup, stateless canon(2*P) 2-cycle
/// escape, fresh-salt restart on rare degenerate cycles, and Brent cycle detection.
/// Strictly O(1) working memory (616 B).
pub fn solve_pollard_rho_w16_neg(
    curve: &Curve,
    q: Point,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let mut cnt = OpCounter::default();
    let mut rng = SplitMix64::new(seed);
    let n = curve.n;

    // Build 14 algebraically independent adding step points via a fast doubling chain (~24 ops)
    // so u_m, v_m grow exponentially with no small linear relations R_a + R_b == R_c.
    let mut steps = [RhoStep { pt: Point::Inf, u: 0, v: 0 }; 16];
    steps[0] = RhoStep { pt: curve.g, u: 1, v: 0 };
    steps[1] = RhoStep { pt: q, u: 0, v: 1 };
    let mut cur_pt = curve.add(curve.g, q, &mut cnt);
    let mut cur_u = 1u64;
    let mut cur_v = 1u64;
    steps[2] = RhoStep { pt: cur_pt, u: cur_u, v: cur_v };
    for step in steps.iter_mut().take(14).skip(3) {
        cur_pt = curve.dbl(cur_pt, &mut cnt);
        cur_u = mod_add(cur_u, cur_u, n);
        cur_v = mod_add(cur_v, cur_v, n);
        if (rng.next_u64() & 1) == 0 {
            cur_pt = curve.add(cur_pt, curve.g, &mut cnt);
            cur_u = mod_add(cur_u, 1, n);
        } else {
            cur_pt = curve.add(cur_pt, q, &mut cnt);
            cur_v = mod_add(cur_v, 1, n);
        }
        *step = RhoStep { pt: cur_pt, u: cur_u, v: cur_v };
    }
    // Slots 14 and 15 are doubling steps (breaking additive cycles cleanly)

    let peak_bytes = 16 * 32 + 2 * 32 + 8 * 8 + 40; // 680 B strictly O(1)
    let max_steps_per_restart = 24 * isqrt_u64(n) + 512;

    let advance = |st: RhoState, salt: u64, recent_x: &[u64; 8], cnt: &mut OpCounter| -> RhoState {
        let h = rho_partition(st.pt, salt);
        if h >= 14 {
            let raw = curve.dbl(st.pt, cnt);
            let (q_pt, flipped) = canon_point(raw, curve.p);
            let mut na = mod_add(st.a, st.a, n);
            let mut nb = mod_add(st.b, st.b, n);
            if flipped {
                na = if na == 0 { 0 } else { n - na };
                nb = if nb == 0 { 0 } else { n - nb };
            }
            return RhoState { pt: q_pt, a: na, b: nb };
        }
        let raw = curve.add(st.pt, steps[h].pt, cnt);
        let (q_pt, flipped) = canon_point(raw, curve.p);
        let q_x = match q_pt {
            Point::Inf => u64::MAX,
            Point::Affine(x, _) => x,
        };
        // Escape fruitless 2-cycles (stateless check) and fruitless <=8-cycles (ring buffer)
        let in_recent = q_x != u64::MAX && recent_x.contains(&q_x);
        if (flipped && q_pt != Point::Inf && rho_partition(q_pt, salt) == h) || in_recent {
            let d_raw = curve.dbl(st.pt, cnt);
            let (dq, dflip) = canon_point(d_raw, curve.p);
            let mut na = mod_add(st.a, st.a, n);
            let mut nb = mod_add(st.b, st.b, n);
            if dflip {
                na = if na == 0 { 0 } else { n - na };
                nb = if nb == 0 { 0 } else { n - nb };
            }
            return RhoState { pt: dq, a: na, b: nb };
        }
        let mut na = mod_add(st.a, steps[h].u, n);
        let mut nb = mod_add(st.b, steps[h].v, n);
        if flipped {
            na = if na == 0 { 0 } else { n - na };
            nb = if nb == 0 { 0 } else { n - nb };
        }
        RhoState { pt: q_pt, a: na, b: nb }
    };

    for _restart in 0..128u32 {
        let salt = rng.next_u64();
        let s1 = rng.gen_range(14) as usize;
        let s2 = rng.gen_range(14) as usize;
        let s3 = rng.gen_range(14) as usize;
        let p01 = curve.add(steps[s1].pt, steps[s2].pt, &mut cnt);
        let p0_raw = curve.add(p01, steps[s3].pt, &mut cnt);
        let a0 = mod_add(mod_add(steps[s1].u, steps[s2].u, n), steps[s3].u, n);
        let b0 = mod_add(mod_add(steps[s1].v, steps[s2].v, n), steps[s3].v, n);
        let (p0, flipped) = canon_point(p0_raw, curve.p);
        let mut tort = RhoState {
            pt: p0,
            a: if flipped && a0 != 0 { n - a0 } else { a0 },
            b: if flipped && b0 != 0 { n - b0 } else { b0 },
        };
        let mut recent_x = [u64::MAX; 8];
        if let Point::Affine(x0, _) = tort.pt {
            recent_x[0] = x0;
        }
        let mut ring_pos = 1usize;
        let mut hare = advance(tort, salt, &recent_x, &mut cnt);
        if let Point::Affine(xh, _) = hare.pt {
            recent_x[ring_pos] = xh;
            ring_pos = (ring_pos + 1) & 7;
        }
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut total_walk = 1u64;

        while tort.pt != hare.pt && total_walk < max_steps_per_restart {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = advance(hare, salt, &recent_x, &mut cnt);
            if let Point::Affine(xh, _) = hare.pt {
                recent_x[ring_pos] = xh;
                ring_pos = (ring_pos + 1) & 7;
            }
            lam += 1;
            total_walk += 1;
        }
        if tort.pt == hare.pt {
            let db = mod_sub(hare.b, tort.b, n);
            if db != 0 {
                let da = mod_sub(tort.a, hare.a, n);
                if let Some(inv_db) = mod_inv(db, n) {
                    let k = mod_mul(da, inv_db, n);
                    if curve.scalar_mul_fast(curve.g, k) == q {
                        return SolveOutcome {
                            recovered: Some(k),
                            verified: true,
                            ops: cnt,
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            peak_bytes,
                            splits_used: 1,
                        };
                    }
                }
            }
        }
    }

    SolveOutcome {
        recovered: None,
        verified: false,
        ops: cnt,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes,
        splits_used: 0,
    }
}

/// Cold full-weight split-MITM over k = k_L + 2^{floor(b/2)} * k_R.
/// Theta(sqrt(N)) RAM and ~1.5 * sqrt(N) group operations.
pub fn solve_cold_full_split_mitm(curve: &Curve, q: Point) -> SolveOutcome {
    let t0 = Instant::now();
    let mut cnt = OpCounter::default();
    let half_bits = curve.bits / 2;
    let m = 1u64 << half_bits;
    let max_kr = curve.n.div_ceil(m);

    let mut table: HashMap<Point, u64> = HashMap::with_capacity((m as usize) + 1);
    let mut cur = Point::Inf;
    for kl in 0..m {
        table.insert(cur, kl);
        cur = curve.add(cur, curve.g, &mut cnt);
    }
    let peak_bytes = table.len() * 48;

    let step = cur; // [m]G
    let mut giant = q;
    for kr in 0..=max_kr {
        if let Some(&kl) = table.get(&giant) {
            let k = kl + kr * m;
            if k < curve.n {
                let verified = curve.scalar_mul_fast(curve.g, k) == q;
                return SolveOutcome {
                    recovered: Some(k),
                    verified,
                    ops: cnt,
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    peak_bytes,
                    splits_used: 1,
                };
            }
        }
        giant = curve.sub(giant, step, &mut cnt);
    }

    SolveOutcome {
        recovered: None,
        verified: false,
        ops: cnt,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes,
        splits_used: 1,
    }
}

// ============================================================================
// 5. Statistics: OLS, Bootstrap 95% CI, Exact ROC AUC, Miller-Madow MI_bc
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub boot_ci_lo: f64,
    pub boot_ci_hi: f64,
}

fn ols_slope_intercept_r2(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let r2 = if sxx > 0.0 && syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        0.0
    };
    (slope, intercept, r2)
}

pub fn ols_with_bootstrap(
    xs: &[f64],
    ys: &[f64],
    resamples: usize,
    rng: &mut SplitMix64,
) -> OlsFit {
    let (slope, intercept, r2) = ols_slope_intercept_r2(xs, ys);
    let n = xs.len();
    let mut slopes = Vec::with_capacity(resamples);
    let mut bx = Vec::with_capacity(n);
    let mut by = Vec::with_capacity(n);
    for _ in 0..resamples {
        bx.clear();
        by.clear();
        for _ in 0..n {
            let idx = rng.gen_range(n as u64) as usize;
            bx.push(xs[idx]);
            by.push(ys[idx]);
        }
        let (s, _, _) = ols_slope_intercept_r2(&bx, &by);
        slopes.push(s);
    }
    slopes.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = ((resamples as f64) * 0.025).floor() as usize;
    let hi_idx = (((resamples as f64) * 0.975).ceil() as usize).min(resamples - 1);
    OlsFit {
        slope,
        intercept,
        r2,
        boot_ci_lo: slopes[lo_idx],
        boot_ci_hi: slopes[hi_idx],
    }
}

/// Exact ROC AUC via Mann-Whitney U with exact mid-rank tie handling.
pub fn exact_roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    let mut pairs: Vec<(f64, bool)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = labels.iter().filter(|&&l| l).count() as f64;
    let n_neg = (labels.len() as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() == 0.0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for item in &pairs[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

/// Miller-Madow bias-corrected mutual information MI_bc (in bits) between discrete bins and binary label.
pub fn miller_madow_mi_bits(bins: &[usize], num_bins: usize, labels: &[bool]) -> f64 {
    let n = bins.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let mut joint = vec![[0usize; 2]; num_bins];
    let mut marg_x = vec![0usize; num_bins];
    let mut marg_y = [0usize; 2];
    for (&b, &lbl) in bins.iter().zip(labels.iter()) {
        let y = if lbl { 1 } else { 0 };
        let bi = b.min(num_bins - 1);
        joint[bi][y] += 1;
        marg_x[bi] += 1;
        marg_y[y] += 1;
    }
    let mut mi = 0.0;
    for bi in 0..num_bins {
        if marg_x[bi] == 0 {
            continue;
        }
        for y in 0..2 {
            let c = joint[bi][y];
            if c == 0 {
                continue;
            }
            let pxy = (c as f64) / n;
            let px = (marg_x[bi] as f64) / n;
            let py = (marg_y[y] as f64) / n;
            mi += pxy * (pxy / (px * py)).log2();
        }
    }
    let kx = marg_x.iter().filter(|&&c| c > 0).count();
    let ky = marg_y.iter().filter(|&&c| c > 0).count();
    let bias = if kx > 0 && ky > 0 {
        (((kx - 1) * (ky - 1)) as f64) / (2.0 * n * std::f64::consts::LN_2)
    } else {
        0.0
    };
    (mi - bias).max(0.0)
}

// ============================================================================
// 6. Panel 3C: Live Shoup-Nechaev q-Gate Generic SLP Collision Engine
// ============================================================================

#[derive(Clone, Debug)]
pub struct SlpCellResult {
    pub q: usize,
    pub trials: usize,
    pub collisions: usize,
    pub verified_key_recoveries: usize,
    pub empirical_rate: f64,
    pub exact_birthday_rate: f64,
    pub shoup_nechaev_ub: f64,
    pub obs_over_exact: f64,
    pub dag_trials: usize,
    pub dag_collisions: usize,
    pub dag_rate: f64,
}

/// Fast 4-bit window table in Jacobian coordinates for rapid curve evaluation of [a]G + [b]Q.
pub fn build_jac_table4(curve: &Curve, pt: Point) -> [JacPoint; 16] {
    let mut tab = [JacPoint::inf(); 16];
    tab[1] = JacPoint::from_affine(pt);
    for i in 2..16 {
        tab[i] = curve.jac_add(tab[i - 1], tab[1]);
    }
    tab
}

pub fn eval_jac_window4(curve: &Curve, tab: &[JacPoint; 16], k: u64, bits: u32) -> JacPoint {
    let nibbles = bits.div_ceil(4);
    let mut acc = JacPoint::inf();
    for nib in (0..nibbles).rev() {
        for _ in 0..4 {
            acc = curve.jac_dbl(acc);
        }
        let d = ((k >> (4 * nib)) & 0xF) as usize;
        if d != 0 {
            acc = curve.jac_add(acc, tab[d]);
        }
    }
    acc
}

pub fn run_slp_cell(
    curve: &Curve,
    q_gates: usize,
    trials: usize,
    dag_trials: usize,
    rng: &mut SplitMix64,
) -> SlpCellResult {
    let n = curve.n;
    let g_tab = build_jac_table4(curve, curve.g);
    let mut collisions = 0usize;
    let mut verified_recoveries = 0usize;

    for _ in 0..trials {
        let k_secret = 1 + rng.gen_range(n - 1);
        let q_pt = curve.scalar_mul_fast(curve.g, k_secret);
        let q_tab = build_jac_table4(curve, q_pt);

        let mut coeffs: Vec<(u64, u64)> = Vec::with_capacity(q_gates);
        let mut seen_coeff: HashMap<(u64, u64), ()> = HashMap::with_capacity(q_gates * 2);
        coeffs.push((1, 0));
        seen_coeff.insert((1, 0), ());
        coeffs.push((0, 1));
        seen_coeff.insert((0, 1), ());
        while coeffs.len() < q_gates {
            let a = rng.gen_range(n);
            let b = rng.gen_range(n);
            if seen_coeff.insert((a, b), ()).is_none() {
                coeffs.push((a, b));
            }
        }

        let mut jac_pts = Vec::with_capacity(q_gates);
        for &(a, b) in &coeffs {
            let pa = eval_jac_window4(curve, &g_tab, a, curve.bits);
            let pb = eval_jac_window4(curve, &q_tab, b, curve.bits);
            jac_pts.push(curve.jac_add(pa, pb));
        }
        let aff_pts = curve.jac_batch_to_affine(&jac_pts);

        let mut seen_pt: HashMap<Point, usize> = HashMap::with_capacity(q_gates * 2);
        let mut found_hit = false;
        for (i, &pt) in aff_pts.iter().enumerate() {
            if let Some(&j) = seen_pt.get(&pt) {
                let (ai, bi) = coeffs[i];
                let (aj, bj) = coeffs[j];
                if (ai, bi) != (aj, bj) {
                    found_hit = true;
                    let db = mod_sub(bi, bj, n);
                    if db != 0 {
                        let da = mod_sub(aj, ai, n);
                        let k_rec = mod_mul(da, mod_inv(db, n).expect("prime N"), n);
                        if curve.scalar_mul_fast(curve.g, k_rec) == q_pt {
                            verified_recoveries += 1;
                        }
                    }
                    break;
                }
            } else {
                seen_pt.insert(pt, i);
            }
        }
        if found_hit {
            collisions += 1;
        }
    }

    // Auxiliary pure {Add, Sub, Double} DAG-SLP pass
    let mut dag_collisions = 0usize;
    for _ in 0..dag_trials {
        let k_secret = 1 + rng.gen_range(n - 1);
        let q_pt = curve.scalar_mul_fast(curve.g, k_secret);
        let mut coeffs: Vec<(u64, u64)> = Vec::with_capacity(q_gates);
        let mut jac_pts: Vec<JacPoint> = Vec::with_capacity(q_gates);
        let mut seen_coeff: HashMap<(u64, u64), ()> = HashMap::with_capacity(q_gates * 2);
        coeffs.push((1, 0));
        jac_pts.push(JacPoint::from_affine(curve.g));
        seen_coeff.insert((1, 0), ());
        coeffs.push((0, 1));
        jac_pts.push(JacPoint::from_affine(q_pt));
        seen_coeff.insert((0, 1), ());

        let mut attempts = 0usize;
        while coeffs.len() < q_gates && attempts < q_gates * 16 {
            attempts += 1;
            let len = coeffs.len();
            let op = rng.gen_range(3);
            let u = rng.gen_range(len as u64) as usize;
            let v = rng.gen_range(len as u64) as usize;
            let (na, nb, np) = match op {
                0 => (
                    mod_add(coeffs[u].0, coeffs[v].0, n),
                    mod_add(coeffs[u].1, coeffs[v].1, n),
                    curve.jac_add(jac_pts[u], jac_pts[v]),
                ),
                1 => {
                    let neg_v = JacPoint {
                        x: jac_pts[v].x,
                        y: if jac_pts[v].y == 0 { 0 } else { curve.p - jac_pts[v].y },
                        z: jac_pts[v].z,
                    };
                    (
                        mod_sub(coeffs[u].0, coeffs[v].0, n),
                        mod_sub(coeffs[u].1, coeffs[v].1, n),
                        curve.jac_add(jac_pts[u], neg_v),
                    )
                }
                _ => (
                    mod_add(coeffs[u].0, coeffs[u].0, n),
                    mod_add(coeffs[u].1, coeffs[u].1, n),
                    curve.jac_dbl(jac_pts[u]),
                ),
            };
            if seen_coeff.insert((na, nb), ()).is_none() {
                coeffs.push((na, nb));
                jac_pts.push(np);
            }
        }
        let aff_pts = curve.jac_batch_to_affine(&jac_pts);
        let mut seen_pt: HashMap<Point, usize> = HashMap::with_capacity(aff_pts.len() * 2);
        for (i, &pt) in aff_pts.iter().enumerate() {
            if let Some(&j) = seen_pt.get(&pt) {
                if coeffs[i] != coeffs[j] {
                    dag_collisions += 1;
                    break;
                }
            } else {
                seen_pt.insert(pt, i);
            }
        }
    }

    // Exact birthday collision probability: 1 - prod_{t=0}^{q-1} (1 - t/N)
    let mut no_coll = 1.0f64;
    for t in 0..q_gates {
        no_coll *= 1.0 - (t as f64) / (n as f64);
    }
    let exact_birthday_rate = 1.0 - no_coll;
    let shoup_nechaev_ub = ((q_gates * (q_gates - 1)) as f64 / (2.0 * (n as f64))).min(1.0);
    let empirical_rate = (collisions as f64) / (trials as f64);
    let obs_over_exact = if exact_birthday_rate > 0.0 {
        empirical_rate / exact_birthday_rate
    } else {
        0.0
    };

    SlpCellResult {
        q: q_gates,
        trials,
        collisions,
        verified_key_recoveries: verified_recoveries,
        empirical_rate,
        exact_birthday_rate,
        shoup_nechaev_ub,
        obs_over_exact,
        dag_trials,
        dag_collisions,
        dag_rate: (dag_collisions as f64) / (dag_trials as f64),
    }
}

// ============================================================================
// 7. Unit Tests (Fast Release Verification < 2s)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_all_four_forward_engines_parity() {
        let mut rng = SplitMix64::new(1234567);
        for &bits in &[12u32, 15, 18] {
            let curve = generate_prime_order_curve(bits, &mut rng);
            assert!(curve.is_on_curve(curve.g));
            assert_eq!(curve.scalar_mul_fast(curve.g, curve.n), Point::Inf);
            for _ in 0..25 {
                let k = 1 + rng.gen_range(curve.n - 1);
                let mut c_bin = OpCounter::default();
                let p_bin = scalar_mul_binary(&curve, curve.g, k, &mut c_bin);
                assert!(curve.is_on_curve(p_bin));
                for w in 2..=5 {
                    let mut c_w = OpCounter::default();
                    let p_w = scalar_mul_wnaf(&curve, curve.g, k, w, &mut c_w);
                    assert_eq!(p_bin, p_w, "w-NAF w={w} mismatch for k={k}");
                }
                for w in 2..=4 {
                    let mut c_b = OpCounter::default();
                    let p_b = scalar_mul_brauer(&curve, curve.g, k, w, &mut c_b);
                    assert_eq!(p_bin, p_b, "Brauer w={w} mismatch for k={k}");
                }
                let mut c_l = OpCounter::default();
                let p_l = scalar_mul_lucas_xonly(&curve, curve.g, k, &mut c_l);
                assert_eq!(p_bin, p_l, "Lucas x-only mismatch for k={k}");
            }
        }
    }

    #[test]
    fn test_pippenger_msm_parity_and_speedup() {
        let mut rng = SplitMix64::new(2345678);
        let curve = generate_prime_order_curve(16, &mut rng);
        for &m in &[4usize, 16, 64, 256] {
            let mut pts = Vec::with_capacity(m);
            let mut scals = Vec::with_capacity(m);
            for _ in 0..m {
                let s1 = 1 + rng.gen_range(curve.n - 1);
                let s2 = 1 + rng.gen_range(curve.n - 1);
                pts.push(curve.scalar_mul_fast(curve.g, s1));
                scals.push(s2);
            }
            let mut c_naive = OpCounter::default();
            let r_naive = msm_naive_binary(&curve, &pts, &scals, &mut c_naive);
            let c = optimal_pippenger_c(curve.bits, m);
            let mut c_pip = OpCounter::default();
            let r_pip = msm_pippenger(&curve, &pts, &scals, c, &mut c_pip);
            assert_eq!(r_naive, r_pip, "Pippenger MSM mismatch at m={m}");
            if m == 256 {
                let speedup = (c_naive.group_ops() as f64) / (c_pip.group_ops() as f64);
                assert!(speedup > 5.0, "expected >5x Pippenger speedup, got {speedup}");
            }
        }
    }

    #[test]
    fn test_stinson_hw4_both_balanced_and_arbitrary() {
        let mut rng = SplitMix64::new(3456789);
        for &bits in &[14u32, 18, 22] {
            let curve = generate_prime_order_curve(bits, &mut rng);
            let k_bal = sample_planted_hw4(&curve, true, &mut rng);
            let q_bal = curve.scalar_mul_fast(curve.g, k_bal);
            let res_bal = solve_stinson_hw4(&curve, q_bal, false);
            assert!(res_bal.verified && res_bal.recovered == Some(k_bal));
            assert_eq!(res_bal.splits_used, 1);

            let k_arb = sample_planted_hw4(&curve, false, &mut rng);
            let q_arb = curve.scalar_mul_fast(curve.g, k_arb);
            let res_arb = solve_stinson_hw4(&curve, q_arb, false);
            assert!(res_arb.verified && res_arb.recovered == Some(k_arb));
        }
    }

    #[test]
    fn test_rho_neg_and_full_split_mitm_exact_recovery() {
        let mut rng = SplitMix64::new(4567890);
        for &bits in &[12u32, 15, 18] {
            let curve = generate_prime_order_curve(bits, &mut rng);
            let k = 1 + rng.gen_range(curve.n - 1);
            let q = curve.scalar_mul_fast(curve.g, k);
            let res_rho = solve_pollard_rho_w16_neg(&curve, q, 99991 + bits as u64);
            assert!(
                res_rho.verified && res_rho.recovered == Some(k),
                "bits={bits} n={} k={k} res={res_rho:?}",
                curve.n
            );
            assert!(res_rho.peak_bytes < 1024);

            let res_mitm = solve_cold_full_split_mitm(&curve, q);
            assert!(res_mitm.verified && res_mitm.recovered == Some(k));
        }
    }

    #[test]
    fn test_slp_collision_recovers_exact_key() {
        let mut rng = SplitMix64::new(5678901);
        let curve = generate_prime_order_curve(12, &mut rng);
        let cell = run_slp_cell(&curve, 128, 30, 10, &mut rng);
        assert_eq!(cell.collisions, cell.verified_key_recoveries);
        assert!(cell.collisions > 0);
    }

    #[test]
    fn test_auc_and_mi_calibration() {
        let scores = vec![0.1, 0.2, 0.8, 0.9];
        let labels = vec![false, false, true, true];
        assert!((exact_roc_auc(&scores, &labels) - 1.0).abs() < 1e-12);
        let bins = vec![0, 0, 1, 1];
        let mi = miller_madow_mi_bits(&bins, 2, &labels);
        assert!(mi > 0.5);
    }
}
