//! Zero-dependency finite-field (F_p, F_{p^2}, F_{p^k} for k in {2,3,5}),
//! Short Weierstrass elliptic curves E(F_p) & E(F_{p^k}), Miller Weil pairing,
//! Hasse-interval BSGS point counting, W=16 cycle-free Pollard rho, mod-N Gaussian
//! elimination, and OLS regression with 95% confidence bounds.

use std::collections::HashMap;

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn range_u64(&mut self, lo: u64, hi_exclusive: u64) -> u64 {
        assert!(lo < hi_exclusive);
        let span = hi_exclusive - lo;
        lo + (self.next_u64() % span)
    }
}

#[inline]
pub const fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    let p128 = p as u128;
    if s >= p128 { (s - p128) as u64 } else { s as u64 }
}

#[inline]
pub const fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
pub const fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub const fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            acc = fp_mul(acc, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn fp_inv(a: u64, p: u64) -> u64 {
    let a = a % p;
    assert!(a != 0, "fp_inv on zero mod {p}");
    fp_pow(a, p - 2, p)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    for _ in 0..128 {
        if b == 0 {
            return a;
        }
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn mod_inv_any(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    for _ in 0..128 {
        if new_r == 0 {
            break;
        }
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
    Some((t % (m as i128)) as u64)
}

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = fp_pow(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

pub fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    for _ in 0..64 {
        if (q & 1) == 1 {
            break;
        }
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    for cand in 2..p {
        if legendre_symbol(cand, p) == -1 {
            z = cand;
            break;
        }
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    for _ in 0..128 {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2 = fp_mul(t, t, p);
        while i < m && t2 != 1 {
            t2 = fp_mul(t2, t2, p);
            i += 1;
        }
        if i >= m {
            return None;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    None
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
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = fp_mul(x, x, n);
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

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut d = 2u64;
    for _ in 0..2_000_000 {
        if d.saturating_mul(d) > n {
            break;
        }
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

pub fn primitive_root_mod_prime(n: u64) -> u64 {
    assert!(is_prime_u64(n) && n >= 3);
    let phi = n - 1;
    let factors = factor_u64(phi);
    for g in 2..n {
        let mut ok = true;
        for &(q, _) in &factors {
            if fp_pow(g, phi / q, n) == 1 {
                ok = false;
                break;
            }
        }
        if ok {
            return g;
        }
    }
    panic!("no primitive root found for prime {n}");
}

pub fn sample_prime_in_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    for _ in 0..100_000 {
        let mut cand = rng.range_u64(lo, hi) | 1;
        if cand < 5 {
            cand = 5;
        }
        if is_prime_u64(cand) {
            return cand;
        }
    }
    panic!("failed to sample {bits}-bit prime");
}

pub fn sample_prime_3mod4_in_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    for _ in 0..100_000 {
        let cand = (rng.range_u64(lo, hi) & !3) | 3;
        if cand >= lo && cand < hi && is_prime_u64(cand) {
            return cand;
        }
    }
    panic!("failed to sample {bits}-bit prime == 3 mod 4");
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let a = a % p;
        let b = b % p;
        let a3 = fp_mul(fp_mul(a, a, p), a, p);
        let b2 = fp_mul(b, b, p);
        let disc = fp_add(fp_mul(4, a3, p), fp_mul(27, b2, p), p);
        if disc == 0 {
            return None;
        }
        Some(Self { p, a, b })
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = fp_mul(y, y, self.p);
                let x2 = fp_mul(x, x, self.p);
                let rhs = fp_add(fp_add(fp_mul(x2, x, self.p), fp_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, fp_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = fp_add(fp_mul(3, fp_mul(x1, x1, p), p), self.a, p);
                    let den = fp_mul(2, y1, p);
                    let lam = fp_mul(num, fp_inv(den, p), p);
                    let x3 = fp_sub(fp_mul(lam, lam, p), fp_add(x1, x2, p), p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, p);
                    let den = fp_sub(x2, x1, p);
                    let lam = fp_mul(num, fp_inv(den, p), p);
                    let x3 = fp_sub(fp_mul(lam, lam, p), fp_add(x1, x2, p), p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    pub fn mul(&self, pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        let mut cur = pt;
        for _ in 0..64 {
            if k == 0 {
                break;
            }
            if (k & 1) == 1 {
                acc = self.add(acc, cur);
            }
            cur = self.add(cur, cur);
            k >>= 1;
        }
        acc
    }

    pub fn mul_counted(&self, pt: Point, mut k: u64) -> (Point, u64) {
        let mut acc = Point::Inf;
        let mut cur = pt;
        let mut ops = 0u64;
        for _ in 0..64 {
            if k == 0 {
                break;
            }
            if (k & 1) == 1 {
                acc = self.add(acc, cur);
                ops += 1;
            }
            cur = self.add(cur, cur);
            ops += 1;
            k >>= 1;
        }
        (acc, ops)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        for _ in 0..10_000 {
            let x = rng.range_u64(0, self.p);
            let rhs = fp_add(
                fp_add(fp_mul(fp_mul(x, x, self.p), x, self.p), fp_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = fp_sqrt(rhs, self.p) {
                let y = if (rng.next_u64() & 1) == 1 { fp_neg(y, self.p) } else { y };
                return Point::Aff(x, y);
            }
        }
        panic!("failed to sample point on curve mod {}", self.p);
    }

    /// Exact point count `#E(F_p)` via Legendre-sum (small p <= 4096) or Hasse-interval BSGS.
    pub fn order(&self, rng: &mut SplitMix64) -> u64 {
        if self.p <= 4096 {
            let mut cnt = 1u64;
            for x in 0..self.p {
                let rhs = fp_add(
                    fp_add(fp_mul(fp_mul(x, x, self.p), x, self.p), fp_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                let ls = legendre_symbol(rhs, self.p);
                cnt = (cnt as i64 + 1 + ls as i64) as u64;
            }
            return cnt;
        }
        let h_rad = ((2.0 * (self.p as f64).sqrt()).ceil() as u64) + 2;
        let lo = (self.p + 1).saturating_sub(h_rad);
        let hi = self.p + 1 + h_rad;
        let m = (((hi - lo) as f64).sqrt().ceil() as u64) + 1;

        let mut cands: Vec<u64> = Vec::new();
        for _ in 0..24 {
            let pt = self.random_point(rng);
            if pt == Point::Inf {
                continue;
            }
            let mut baby: HashMap<Point, Vec<u64>> = HashMap::with_capacity(m as usize + 2);
            let mut cur = Point::Inf;
            for j in 0..m {
                baby.entry(cur).or_default().push(j);
                cur = self.add(cur, pt);
            }
            let step = self.mul(pt, m);
            let mut giant = self.mul(pt, lo);
            let mut local = Vec::new();
            for i in 0..=m + 1 {
                let target = self.neg(giant);
                if let Some(js) = baby.get(&target) {
                    for &j in js {
                        let cand = lo + i * m + j;
                        if cand >= lo && cand <= hi && self.mul(pt, cand) == Point::Inf {
                            local.push(cand);
                        }
                    }
                }
                giant = self.add(giant, step);
            }
            local.sort_unstable();
            local.dedup();
            if cands.is_empty() {
                cands = local;
            } else {
                cands.retain(|c| local.binary_search(c).is_ok());
            }
            if cands.len() == 1 {
                return cands[0];
            }
        }
        // Fallback exact Legendre count if multiple candidates survive (rare)
        let mut cnt = 1u64;
        for x in 0..self.p {
            let rhs = fp_add(
                fp_add(fp_mul(fp_mul(x, x, self.p), x, self.p), fp_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            let ls = legendre_symbol(rhs, self.p);
            cnt = (cnt as i64 + 1 + ls as i64) as u64;
        }
        cnt
    }

    pub fn generator_of_prime_order(&self, n: u64, rng: &mut SplitMix64) -> Point {
        for _ in 0..2_000 {
            let pt = self.random_point(rng);
            if pt != Point::Inf && self.mul(pt, n) == Point::Inf {
                return pt;
            }
        }
        panic!("no point of prime order {n}");
    }

    /// Evaluate Miller line `l_{T, Q}(R)` and vertical `v_{T+Q}(R)` over `F_p`.
    pub fn miller_line_fp(&self, t: Point, q: Point, r: Point) -> (u64, u64) {
        let p = self.p;
        let (rx, ry) = match r {
            Point::Aff(x, y) => (x, y),
            Point::Inf => panic!("Miller evaluation at Inf"),
        };
        match (t, q) {
            (Point::Aff(tx, ty), Point::Aff(qx, qy)) => {
                if tx == qx && fp_add(ty, qy, p) == 0 {
                    // Vertical line x - tx
                    (fp_sub(rx, tx, p), 1)
                } else {
                    let lam = if tx == qx && ty == qy {
                        let num = fp_add(fp_mul(3, fp_mul(tx, tx, p), p), self.a, p);
                        let den = fp_mul(2, ty, p);
                        fp_mul(num, fp_inv(den, p), p)
                    } else {
                        fp_mul(fp_sub(qy, ty, p), fp_inv(fp_sub(qx, tx, p), p), p)
                    };
                    let x3 = fp_sub(fp_mul(lam, lam, p), fp_add(tx, qx, p), p);
                    // l(R) = (ry - ty) - lam * (rx - tx)
                    let num = fp_sub(fp_sub(ry, ty, p), fp_mul(lam, fp_sub(rx, tx, p), p), p);
                    let den = fp_sub(rx, x3, p);
                    (num, den)
                }
            }
            _ => (1, 1),
        }
    }

    /// Miller function `f_{n, base}(eval)` over `F_p` (returns `None` if eval hits a zero/pole).
    pub fn miller_eval_fp(&self, n: u64, base: Point, eval: Point) -> Option<u64> {
        let p = self.p;
        let mut t = base;
        let mut f_num = 1u64;
        let mut f_den = 1u64;
        let bit_len = 64 - n.leading_zeros();
        for bit_idx in (0..bit_len - 1).rev() {
            let (ln, ld) = self.miller_line_fp(t, t, eval);
            if ln == 0 || ld == 0 {
                return None;
            }
            f_num = fp_mul(fp_mul(f_num, f_num, p), ln, p);
            f_den = fp_mul(fp_mul(f_den, f_den, p), ld, p);
            t = self.add(t, t);

            if ((n >> bit_idx) & 1) == 1 {
                let (ln2, ld2) = self.miller_line_fp(t, base, eval);
                if ln2 == 0 || ld2 == 0 {
                    return None;
                }
                f_num = fp_mul(f_num, ln2, p);
                f_den = fp_mul(f_den, ld2, p);
                t = self.add(t, base);
            }
        }
        if f_den == 0 {
            return None;
        }
        Some(fp_mul(f_num, fp_inv(f_den, p), p))
    }

    /// Exact rational Weil pairing `e_n(p1, p2) in F_p^*` via Miller's algorithm with random shift `S`.
    pub fn weil_pairing_fp(&self, n: u64, p1: Point, p2: Point, rng: &mut SplitMix64) -> u64 {
        if p1 == Point::Inf || p2 == Point::Inf {
            return 1;
        }
        let p = self.p;
        for _ in 0..256 {
            let s = self.random_point(rng);
            if s == Point::Inf {
                continue;
            }
            let p2_plus_s = self.add(p2, s);
            let neg_s = self.neg(s);
            let p1_minus_s = self.add(p1, neg_s);
            if p2_plus_s == Point::Inf || p1_minus_s == Point::Inf {
                continue;
            }
            let (Some(a1), Some(a2), Some(b1), Some(b2)) = (
                self.miller_eval_fp(n, p1, p2_plus_s),
                self.miller_eval_fp(n, p1, s),
                self.miller_eval_fp(n, p2, p1_minus_s),
                self.miller_eval_fp(n, p2, neg_s),
            ) else {
                continue;
            };
            let num = fp_mul(a1, b2, p);
            let den = fp_mul(a2, b1, p);
            if den != 0 {
                return fp_mul(num, fp_inv(den, p), p);
            }
        }
        panic!("failed to find shift point for Weil pairing over F_{p}");
    }
}

/// Sample an ordinary prime-order curve (`#E(F_p) = N` prime, `N != p`, `t = p + 1 - N != 0`).
pub fn sample_ordinary_prime_order_curve(
    rng: &mut SplitMix64,
    bits: u32,
) -> (Curve, u64, Point) {
    for _ in 0..50_000 {
        let p = sample_prime_in_bits(rng, bits);
        let a = rng.range_u64(1, p);
        let b = rng.range_u64(1, p);
        let Some(curve) = Curve::new(p, a, b) else {
            continue;
        };
        let n = curve.order(rng);
        if n != p && n != p + 1 && is_prime_u64(n) {
            let g = curve.generator_of_prime_order(n, rng);
            return (curve, n, g);
        }
    }
    panic!("failed to sample ordinary prime-order curve at {bits} bits");
}

/// Exact `W = 16` cycle-free Pollard rho returning `(recovered_x, counted_group_ops)`.
pub fn pollard_rho_w16(
    curve: &Curve,
    n: u64,
    g: Point,
    q: Point,
    rng: &mut SplitMix64,
) -> (u64, u64) {
    const W: usize = 16;
    let mut step_pts = [Point::Inf; W];
    let mut step_a = [0u64; W];
    let mut step_b = [0u64; W];
    let mut ops = 0u64;
    // Build W = 16 random-looking walk steps using O(W) additions (no O(W log N) constant bias)
    step_pts[0] = g;
    step_a[0] = 1;
    step_b[0] = 0;
    step_pts[1] = q;
    step_a[1] = 0;
    step_b[1] = 1;
    for i in 2..W {
        let j = (rng.next_u64() as usize) % i;
        let k = (rng.next_u64() as usize) % i;
        let cand_pt = curve.add(step_pts[j], step_pts[k]);
        ops += 1;
        if cand_pt == Point::Inf {
            step_pts[i] = curve.add(step_pts[i - 1], g);
            step_a[i] = (step_a[i - 1] + 1) % n;
            step_b[i] = step_b[i - 1];
            ops += 1;
        } else {
            step_pts[i] = cand_pt;
            step_a[i] = (step_a[j] + step_a[k]) % n;
            step_b[i] = (step_b[j] + step_b[k]) % n;
        }
    }

    let step_fn = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
        let idx = match pt {
            Point::Inf => 0usize,
            Point::Aff(x, y) => ((x.wrapping_mul(0x9E37_79B9) ^ y) as usize) & (W - 1),
        };
        let next_pt = curve.add(pt, step_pts[idx]);
        let next_a = (a + step_a[idx]) % n;
        let next_b = (b + step_b[idx]) % n;
        (next_pt, next_a, next_b)
    };

    let max_steps = ((n as f64).sqrt() * 40.0) as u64 + 10_000;
    for attempt in 0..32u64 {
        let (x0, a0, b0) = if attempt == 0 {
            let idx = (rng.next_u64() as usize) % W;
            (step_pts[idx], step_a[idx], step_b[idx])
        } else {
            let a0 = rng.range_u64(1, n);
            let b0 = rng.range_u64(1, n);
            let (p1, o1) = curve.mul_counted(g, a0);
            let (p2, o2) = curve.mul_counted(q, b0);
            ops += o1 + o2 + 1;
            (curve.add(p1, p2), a0, b0)
        };

        let (mut tx, mut ta, mut tb) = (x0, a0, b0);
        let (mut hx, mut ha, mut hb) = (x0, a0, b0);
        for _ in 0..max_steps {
            let t1 = step_fn(tx, ta, tb);
            tx = t1.0;
            ta = t1.1;
            tb = t1.2;
            let h1 = step_fn(hx, ha, hb);
            let h2 = step_fn(h1.0, h1.1, h1.2);
            hx = h2.0;
            ha = h2.1;
            hb = h2.2;
            ops += 3;
            if tx == hx {
                let da = if ta >= ha { ta - ha } else { n - (ha - ta) };
                let db = if hb >= tb { hb - tb } else { n - (tb - hb) };
                if db != 0 {
                    if let Some(inv_db) = mod_inv_any(db, n) {
                        let x = ((da as u128 * inv_db as u128) % (n as u128)) as u64;
                        if curve.mul(g, x) == q {
                            return (x, ops);
                        }
                    }
                }
                break;
            }
        }
    }
    panic!("pollard_rho_w16 failed to solve instance of order {n}");
}

// ============================================================================
// Extension Field F_{p^2} = F_p[i]/(i^2 + 1) for p == 3 (mod 4) & Miller Weil Pairing
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { c0: 0, c1: 0 };
    pub const ONE: Self = Self { c0: 1, c1: 0 };

    pub fn add(self, rhs: Self, p: u64) -> Self {
        Self {
            c0: fp_add(self.c0, rhs.c0, p),
            c1: fp_add(self.c1, rhs.c1, p),
        }
    }

    pub fn sub(self, rhs: Self, p: u64) -> Self {
        Self {
            c0: fp_sub(self.c0, rhs.c0, p),
            c1: fp_sub(self.c1, rhs.c1, p),
        }
    }

    pub fn neg(self, p: u64) -> Self {
        Self {
            c0: fp_neg(self.c0, p),
            c1: fp_neg(self.c1, p),
        }
    }

    /// Multiplication in `F_p[i]/(i^2 + 1)` (`p == 3 mod 4`).
    pub fn mul(self, rhs: Self, p: u64) -> Self {
        let a0b0 = fp_mul(self.c0, rhs.c0, p);
        let a1b1 = fp_mul(self.c1, rhs.c1, p);
        let a0b1 = fp_mul(self.c0, rhs.c1, p);
        let a1b0 = fp_mul(self.c1, rhs.c0, p);
        Self {
            c0: fp_sub(a0b0, a1b1, p),
            c1: fp_add(a0b1, a1b0, p),
        }
    }

    pub fn inv(self, p: u64) -> Self {
        let norm = fp_add(fp_mul(self.c0, self.c0, p), fp_mul(self.c1, self.c1, p), p);
        assert!(norm != 0, "Fp2::inv on zero");
        let inv_norm = fp_inv(norm, p);
        Self {
            c0: fp_mul(self.c0, inv_norm, p),
            c1: fp_mul(fp_neg(self.c1, p), inv_norm, p),
        }
    }

    pub fn pow(mut self, mut exp: u64, p: u64) -> Self {
        let mut acc = Self::ONE;
        for _ in 0..64 {
            if exp == 0 {
                break;
            }
            if (exp & 1) == 1 {
                acc = acc.mul(self, p);
            }
            self = self.mul(self, p);
            exp >>= 1;
        }
        acc
    }

    /// Frobenius `(c0 + c1*i)^p = c0 - c1*i` for `p == 3 mod 4`.
    pub fn frob(self, p: u64) -> Self {
        Self {
            c0: self.c0,
            c1: fp_neg(self.c1, p),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp2 {
    Inf,
    Aff(Fp2, Fp2),
}

impl Curve {
    pub fn embed_fp2(pt: Point) -> PointFp2 {
        match pt {
            Point::Inf => PointFp2::Inf,
            Point::Aff(x, y) => PointFp2::Aff(Fp2 { c0: x, c1: 0 }, Fp2 { c0: y, c1: 0 }),
        }
    }

    /// Supersingular distortion map `phi(x, y) = (-x, i*y)` on `y^2 = x^3 + x` (`p == 3 mod 4`).
    pub fn distortion_ss(&self, pt: Point) -> PointFp2 {
        match pt {
            Point::Inf => PointFp2::Inf,
            Point::Aff(x, y) => PointFp2::Aff(
                Fp2 { c0: fp_neg(x, self.p), c1: 0 },
                Fp2 { c0: 0, c1: y },
            ),
        }
    }

    pub fn neg_fp2(&self, pt: PointFp2) -> PointFp2 {
        match pt {
            PointFp2::Inf => PointFp2::Inf,
            PointFp2::Aff(x, y) => PointFp2::Aff(x, y.neg(self.p)),
        }
    }

    pub fn frob_fp2(&self, pt: PointFp2) -> PointFp2 {
        match pt {
            PointFp2::Inf => PointFp2::Inf,
            PointFp2::Aff(x, y) => PointFp2::Aff(x.frob(self.p), y.frob(self.p)),
        }
    }

    pub fn is_on_curve_fp2(&self, pt: PointFp2) -> bool {
        let p = self.p;
        match pt {
            PointFp2::Inf => true,
            PointFp2::Aff(x, y) => {
                let lhs = y.mul(y, p);
                let x3 = x.mul(x, p).mul(x, p);
                let ax = Fp2 { c0: self.a, c1: 0 }.mul(x, p);
                let rhs = x3.add(ax, p).add(Fp2 { c0: self.b, c1: 0 }, p);
                lhs == rhs
            }
        }
    }

    pub fn add_fp2(&self, p1: PointFp2, p2: PointFp2) -> PointFp2 {
        let p = self.p;
        match (p1, p2) {
            (PointFp2::Inf, q) => q,
            (q, PointFp2::Inf) => q,
            (PointFp2::Aff(x1, y1), PointFp2::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1.add(y2, p) == Fp2::ZERO {
                        return PointFp2::Inf;
                    }
                    let three = Fp2 { c0: 3 % p, c1: 0 };
                    let two = Fp2 { c0: 2 % p, c1: 0 };
                    let num = three.mul(x1.mul(x1, p), p).add(Fp2 { c0: self.a, c1: 0 }, p);
                    let den = two.mul(y1, p);
                    let lam = num.mul(den.inv(p), p);
                    let x3 = lam.mul(lam, p).sub(x1.add(x2, p), p);
                    let y3 = lam.mul(x1.sub(x3, p), p).sub(y1, p);
                    PointFp2::Aff(x3, y3)
                } else {
                    let lam = y2.sub(y1, p).mul(x2.sub(x1, p).inv(p), p);
                    let x3 = lam.mul(lam, p).sub(x1.add(x2, p), p);
                    let y3 = lam.mul(x1.sub(x3, p), p).sub(y1, p);
                    PointFp2::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_fp2(&self, pt: PointFp2, mut k: u64) -> PointFp2 {
        let mut acc = PointFp2::Inf;
        let mut cur = pt;
        for _ in 0..64 {
            if k == 0 {
                break;
            }
            if (k & 1) == 1 {
                acc = self.add_fp2(acc, cur);
            }
            cur = self.add_fp2(cur, cur);
            k >>= 1;
        }
        acc
    }

    pub fn miller_line_fp2(&self, t: PointFp2, q: PointFp2, r: PointFp2) -> (Fp2, Fp2) {
        let p = self.p;
        let (rx, ry) = match r {
            PointFp2::Aff(x, y) => (x, y),
            PointFp2::Inf => panic!("Miller Fp2 eval at Inf"),
        };
        match (t, q) {
            (PointFp2::Aff(tx, ty), PointFp2::Aff(qx, qy)) => {
                if tx == qx && ty.add(qy, p) == Fp2::ZERO {
                    (rx.sub(tx, p), Fp2::ONE)
                } else {
                    let lam = if tx == qx && ty == qy {
                        let three = Fp2 { c0: 3 % p, c1: 0 };
                        let two = Fp2 { c0: 2 % p, c1: 0 };
                        let num = three.mul(tx.mul(tx, p), p).add(Fp2 { c0: self.a, c1: 0 }, p);
                        let den = two.mul(ty, p);
                        num.mul(den.inv(p), p)
                    } else {
                        qy.sub(ty, p).mul(qx.sub(tx, p).inv(p), p)
                    };
                    let x3 = lam.mul(lam, p).sub(tx.add(qx, p), p);
                    let num = ry.sub(ty, p).sub(lam.mul(rx.sub(tx, p), p), p);
                    let den = rx.sub(x3, p);
                    (num, den)
                }
            }
            _ => (Fp2::ONE, Fp2::ONE),
        }
    }

    pub fn miller_eval_fp2(&self, n: u64, base: PointFp2, eval: PointFp2) -> Option<Fp2> {
        let p = self.p;
        let mut t = base;
        let mut f_num = Fp2::ONE;
        let mut f_den = Fp2::ONE;
        let bit_len = 64 - n.leading_zeros();
        for bit_idx in (0..bit_len - 1).rev() {
            let (ln, ld) = self.miller_line_fp2(t, t, eval);
            if ln == Fp2::ZERO || ld == Fp2::ZERO {
                return None;
            }
            f_num = f_num.mul(f_num, p).mul(ln, p);
            f_den = f_den.mul(f_den, p).mul(ld, p);
            t = self.add_fp2(t, t);

            if ((n >> bit_idx) & 1) == 1 {
                let (ln2, ld2) = self.miller_line_fp2(t, base, eval);
                if ln2 == Fp2::ZERO || ld2 == Fp2::ZERO {
                    return None;
                }
                f_num = f_num.mul(ln2, p);
                f_den = f_den.mul(ld2, p);
                t = self.add_fp2(t, base);
            }
        }
        if f_den == Fp2::ZERO {
            return None;
        }
        Some(f_num.mul(f_den.inv(p), p))
    }

    /// Exact Weil pairing `e_n(p1, p2) in F_{p^2}^*` using shift point `s` disjoint from `<p1>,<p2>`.
    pub fn weil_pairing_fp2(&self, n: u64, p1: PointFp2, p2: PointFp2, s_candidates: &[PointFp2]) -> Fp2 {
        if p1 == PointFp2::Inf || p2 == PointFp2::Inf {
            return Fp2::ONE;
        }
        let p = self.p;
        for &s in s_candidates {
            if s == PointFp2::Inf {
                continue;
            }
            let p2_plus_s = self.add_fp2(p2, s);
            let neg_s = self.neg_fp2(s);
            let p1_minus_s = self.add_fp2(p1, neg_s);
            if p2_plus_s == PointFp2::Inf || p1_minus_s == PointFp2::Inf {
                continue;
            }
            let (Some(a1), Some(a2), Some(b1), Some(b2)) = (
                self.miller_eval_fp2(n, p1, p2_plus_s),
                self.miller_eval_fp2(n, p1, s),
                self.miller_eval_fp2(n, p2, p1_minus_s),
                self.miller_eval_fp2(n, p2, neg_s),
            ) else {
                continue;
            };
            let num = a1.mul(b2, p);
            let den = a2.mul(b1, p);
            if den != Fp2::ZERO {
                return num.mul(den.inv(p), p);
            }
        }
        panic!("failed to evaluate Weil pairing over F_{{p^2}}");
    }
}

// ============================================================================
// General Extension Field F_{p^k} = F_p[t] / (f(t)) for k in {2, 3, 5}
// ============================================================================

#[derive(Clone, Debug)]
pub struct FpkCtx {
    pub p: u64,
    pub k: usize,
    /// Monic irreducible polynomial `t^k + sum_{i=0}^{k-1} mod_poly[i] t^i = 0`
    pub mod_poly: Vec<u64>,
}

impl FpkCtx {
    fn poly_trim(v: &mut Vec<u64>) {
        while v.len() > 1 && *v.last().unwrap() == 0 {
            v.pop();
        }
    }

    fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
        let mut out = vec![0u64; a.len() + b.len() - 1];
        for (i, &ai) in a.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in b.iter().enumerate() {
                if bj == 0 {
                    continue;
                }
                out[i + j] = fp_add(out[i + j], fp_mul(ai, bj, p), p);
            }
        }
        Self::poly_trim(&mut out);
        out
    }

    fn poly_rem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
        let mut r = a.to_vec();
        Self::poly_trim(&mut r);
        let mut m = b.to_vec();
        Self::poly_trim(&mut m);
        let db = m.len() - 1;
        let inv_lc = fp_inv(m[db], p);
        while r.len() > db && !(r.len() == 1 && r[0] == 0) {
            let dr = r.len() - 1;
            let coeff = fp_mul(r[dr], inv_lc, p);
            let shift = dr - db;
            for i in 0..=db {
                let sub = fp_mul(coeff, m[i], p);
                r[shift + i] = fp_sub(r[shift + i], sub, p);
            }
            Self::poly_trim(&mut r);
        }
        r
    }

    fn poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
        let mut x = a.to_vec();
        let mut y = b.to_vec();
        Self::poly_trim(&mut x);
        Self::poly_trim(&mut y);
        for _ in 0..128 {
            if y.len() == 1 && y[0] == 0 {
                break;
            }
            let r = Self::poly_rem(&x, &y, p);
            x = y;
            y = r;
        }
        let lc = *x.last().unwrap();
        if lc != 0 && lc != 1 {
            let inv = fp_inv(lc, p);
            for c in &mut x {
                *c = fp_mul(*c, inv, p);
            }
        }
        x
    }

    fn poly_pow_mod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
        let mut acc = vec![1u64];
        let mut cur = Self::poly_rem(base, modulus, p);
        for _ in 0..64 {
            if exp == 0 {
                break;
            }
            if (exp & 1) == 1 {
                acc = Self::poly_rem(&Self::poly_mul(&acc, &cur, p), modulus, p);
            }
            cur = Self::poly_rem(&Self::poly_mul(&cur, &cur, p), modulus, p);
            exp >>= 1;
        }
        acc
    }

    /// Rabin irreducibility test for prime degree `k in {2, 3, 5}`!
    /// A monic polynomial `f` of prime degree `k` over `F_p` is irreducible iff:
    /// 1) `x^{p^k} == x (mod f)`, and
    /// 2) `gcd(x^p - x, f) == 1`.
    fn is_irreducible_prime_deg(f: &[u64], k: usize, p: u64) -> bool {
        let x_poly = vec![0u64, 1u64];
        let xp = Self::poly_pow_mod(&x_poly, p, f, p);
        // Check gcd(x^p - x, f) == 1
        let mut diff = xp.clone();
        if diff.len() < 2 {
            diff.resize(2, 0);
        }
        diff[1] = fp_sub(diff[1], 1, p);
        Self::poly_trim(&mut diff);
        let g = Self::poly_gcd(&diff, f, p);
        if g.len() != 1 || g[0] != 1 {
            return false;
        }
        // Compute x^{p^k} mod f by repeated p-th powering k times
        let mut cur = xp;
        for _ in 1..k {
            cur = Self::poly_pow_mod(&cur, p, f, p);
        }
        cur == x_poly
    }

    /// Deterministically construct an irreducible monic polynomial of prime degree `k in {2, 3, 5}`.
    pub fn new(p: u64, k: usize) -> Self {
        assert!(k == 2 || k == 3 || k == 5);
        // Try binomials t^k + c first, then trinomials t^k + a*t + c
        for c in 1..p.min(500) {
            let mut f = vec![0u64; k + 1];
            f[0] = c;
            f[k] = 1;
            if Self::is_irreducible_prime_deg(&f, k, p) {
                return Self { p, k, mod_poly: f };
            }
        }
        for a in 1..p.min(100) {
            for c in 1..p.min(100) {
                let mut f = vec![0u64; k + 1];
                f[0] = c;
                f[1] = a;
                f[k] = 1;
                if Self::is_irreducible_prime_deg(&f, k, p) {
                    return Self { p, k, mod_poly: f };
                }
            }
        }
        panic!("failed to construct irreducible degree-{k} polynomial over F_{p}");
    }

    pub fn zero(&self) -> Vec<u64> {
        vec![0u64; self.k]
    }

    pub fn one(&self) -> Vec<u64> {
        let mut v = vec![0u64; self.k];
        v[0] = 1;
        v
    }

    pub fn embed_scalar(&self, c: u64) -> Vec<u64> {
        let mut v = vec![0u64; self.k];
        v[0] = c % self.p;
        v
    }

    pub fn is_zero(&self, a: &[u64]) -> bool {
        a.iter().all(|&x| x == 0)
    }

    pub fn add(&self, a: &[u64], b: &[u64]) -> Vec<u64> {
        (0..self.k).map(|i| fp_add(a[i], b[i], self.p)).collect()
    }

    pub fn sub(&self, a: &[u64], b: &[u64]) -> Vec<u64> {
        (0..self.k).map(|i| fp_sub(a[i], b[i], self.p)).collect()
    }

    pub fn neg(&self, a: &[u64]) -> Vec<u64> {
        (0..self.k).map(|i| fp_neg(a[i], self.p)).collect()
    }

    pub fn mul(&self, a: &[u64], b: &[u64]) -> Vec<u64> {
        let prod = Self::poly_mul(a, b, self.p);
        let mut rem = Self::poly_rem(&prod, &self.mod_poly, self.p);
        rem.resize(self.k, 0);
        rem
    }

    pub fn pow(&self, a: &[u64], mut exp: u64) -> Vec<u64> {
        let mut acc = self.one();
        let mut cur = a.to_vec();
        for _ in 0..64 {
            if exp == 0 {
                break;
            }
            if (exp & 1) == 1 {
                acc = self.mul(&acc, &cur);
            }
            cur = self.mul(&cur, &cur);
            exp >>= 1;
        }
        acc
    }

    /// Exact inverse in `F_{p^k}` via polynomial extended Euclidean algorithm.
    pub fn inv(&self, a: &[u64]) -> Vec<u64> {
        assert!(!self.is_zero(a), "FpkCtx::inv on zero");
        let p = self.p;
        let mut r0 = self.mod_poly.clone();
        let mut r1 = a.to_vec();
        Self::poly_trim(&mut r1);
        let mut t0 = vec![0u64];
        let mut t1 = vec![1u64];
        for _ in 0..64 {
            if r1.len() == 1 && r1[0] == 0 {
                break;
            }
            // Polynomial division r0 = q * r1 + rem
            let mut rem = r0.clone();
            let d1 = r1.len() - 1;
            let inv_lc = fp_inv(r1[d1], p);
            let mut q = vec![0u64; if rem.len() > d1 { rem.len() - d1 } else { 1 }];
            while rem.len() > d1 && !(rem.len() == 1 && rem[0] == 0) {
                let dr = rem.len() - 1;
                let coeff = fp_mul(rem[dr], inv_lc, p);
                let shift = dr - d1;
                q[shift] = fp_add(q[shift], coeff, p);
                for i in 0..=d1 {
                    rem[shift + i] = fp_sub(rem[shift + i], fp_mul(coeff, r1[i], p), p);
                }
                Self::poly_trim(&mut rem);
            }
            Self::poly_trim(&mut q);
            let qt1 = Self::poly_mul(&q, &t1, p);
            let max_len = t0.len().max(qt1.len());
            let mut t2 = vec![0u64; max_len];
            for (i, item) in t2.iter_mut().enumerate() {
                let v0 = if i < t0.len() { t0[i] } else { 0 };
                let v1 = if i < qt1.len() { qt1[i] } else { 0 };
                *item = fp_sub(v0, v1, p);
            }
            Self::poly_trim(&mut t2);
            r0 = r1;
            r1 = rem;
            t0 = t1;
            t1 = t2;
        }
        assert!(r0.len() == 1 && r0[0] != 0, "polynomial inverse failed");
        let scale = fp_inv(r0[0], p);
        let mut out = Self::poly_rem(&t0, &self.mod_poly, p);
        for c in &mut out {
            *c = fp_mul(*c, scale, p);
        }
        out.resize(self.k, 0);
        out
    }

    /// Frobenius `x -> x^p` in `F_{p^k}`.
    pub fn frob(&self, a: &[u64]) -> Vec<u64> {
        self.pow(a, self.p)
    }

    /// Square root in `F_{p^k}` (using Tonelli-Shanks / `q = p^k`, for `k = 3` odd prime `p`).
    pub fn sqrt(&self, a: &[u64], rng: &mut SplitMix64) -> Option<Vec<u64>> {
        if self.is_zero(a) {
            return Some(self.zero());
        }
        let q: u128 = (self.p as u128).pow(self.k as u32);
        // Euler criterion: a^{(q-1)/2} == 1
        let leg = self.pow_u128(a, (q - 1) / 2);
        if leg != self.one() {
            return None;
        }
        if q % 4 == 3 {
            return Some(self.pow_u128(a, (q + 1) / 4));
        }
        // Tonelli-Shanks over F_{p^k}
        let mut odd_q = q - 1;
        let mut s = 0u32;
        while (odd_q & 1) == 0 {
            odd_q >>= 1;
            s += 1;
        }
        let mut z = self.zero();
        let mut found_z = false;
        for _ in 0..200 {
            for c in &mut z {
                *c = rng.range_u64(0, self.p);
            }
            if !self.is_zero(&z) && self.pow_u128(&z, (q - 1) / 2) != self.one() {
                found_z = true;
                break;
            }
        }
        if !found_z {
            return None;
        }
        let mut m = s;
        let mut c = self.pow_u128(&z, odd_q);
        let mut t = self.pow_u128(a, odd_q);
        let mut r = self.pow_u128(a, odd_q.div_ceil(2));
        for _ in 0..128 {
            if t == self.one() {
                return Some(r);
            }
            let mut i = 1u32;
            let mut t2 = self.mul(&t, &t);
            while i < m && t2 != self.one() {
                t2 = self.mul(&t2, &t2);
                i += 1;
            }
            if i >= m {
                return None;
            }
            let b = self.pow_u128(&c, 1u128 << (m - i - 1));
            m = i;
            c = self.mul(&b, &b);
            t = self.mul(&t, &c);
            r = self.mul(&r, &b);
        }
        None
    }

    pub fn pow_u128(&self, a: &[u64], mut exp: u128) -> Vec<u64> {
        let mut acc = self.one();
        let mut cur = a.to_vec();
        for _ in 0..128 {
            if exp == 0 {
                break;
            }
            if (exp & 1) == 1 {
                acc = self.mul(&acc, &cur);
            }
            cur = self.mul(&cur, &cur);
            exp >>= 1;
        }
        acc
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PointFpk {
    Inf,
    Aff(Vec<u64>, Vec<u64>),
}

impl Curve {
    pub fn embed_fpk(&self, ctx: &FpkCtx, pt: Point) -> PointFpk {
        match pt {
            Point::Inf => PointFpk::Inf,
            Point::Aff(x, y) => PointFpk::Aff(ctx.embed_scalar(x), ctx.embed_scalar(y)),
        }
    }

    pub fn is_on_curve_fpk(&self, ctx: &FpkCtx, pt: &PointFpk) -> bool {
        match pt {
            PointFpk::Inf => true,
            PointFpk::Aff(x, y) => {
                let lhs = ctx.mul(y, y);
                let x3 = ctx.mul(&ctx.mul(x, x), x);
                let ax = ctx.mul(&ctx.embed_scalar(self.a), x);
                let rhs = ctx.add(&ctx.add(&x3, &ax), &ctx.embed_scalar(self.b));
                lhs == rhs
            }
        }
    }

    pub fn frob_fpk(&self, ctx: &FpkCtx, pt: &PointFpk) -> PointFpk {
        match pt {
            PointFpk::Inf => PointFpk::Inf,
            PointFpk::Aff(x, y) => PointFpk::Aff(ctx.frob(x), ctx.frob(y)),
        }
    }

    pub fn add_fpk(&self, ctx: &FpkCtx, p1: &PointFpk, p2: &PointFpk) -> PointFpk {
        match (p1, p2) {
            (PointFpk::Inf, q) => q.clone(),
            (q, PointFpk::Inf) => q.clone(),
            (PointFpk::Aff(x1, y1), PointFpk::Aff(x2, y2)) => {
                if x1 == x2 {
                    if ctx.is_zero(&ctx.add(y1, y2)) {
                        return PointFpk::Inf;
                    }
                    let three = ctx.embed_scalar(3 % self.p);
                    let two = ctx.embed_scalar(2 % self.p);
                    let num = ctx.add(&ctx.mul(&three, &ctx.mul(x1, x1)), &ctx.embed_scalar(self.a));
                    let den = ctx.mul(&two, y1);
                    let lam = ctx.mul(&num, &ctx.inv(&den));
                    let x3 = ctx.sub(&ctx.mul(&lam, &lam), &ctx.add(x1, x2));
                    let y3 = ctx.sub(&ctx.mul(&lam, &ctx.sub(x1, &x3)), y1);
                    PointFpk::Aff(x3, y3)
                } else {
                    let lam = ctx.mul(&ctx.sub(y2, y1), &ctx.inv(&ctx.sub(x2, x1)));
                    let x3 = ctx.sub(&ctx.mul(&lam, &lam), &ctx.add(x1, x2));
                    let y3 = ctx.sub(&ctx.mul(&lam, &ctx.sub(x1, &x3)), y1);
                    PointFpk::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_fpk_u128(&self, ctx: &FpkCtx, pt: &PointFpk, mut k: u128) -> PointFpk {
        let mut acc = PointFpk::Inf;
        let mut cur = pt.clone();
        for _ in 0..128 {
            if k == 0 {
                break;
            }
            if (k & 1) == 1 {
                acc = self.add_fpk(ctx, &acc, &cur);
            }
            cur = self.add_fpk(ctx, &cur, &cur);
            k >>= 1;
        }
        acc
    }

    pub fn trace_fpk(&self, ctx: &FpkCtx, pt: &PointFpk) -> PointFpk {
        let mut acc = PointFpk::Inf;
        let mut cur = pt.clone();
        for _ in 0..ctx.k {
            acc = self.add_fpk(ctx, &acc, &cur);
            cur = self.frob_fpk(ctx, &cur);
        }
        acc
    }
}

// ============================================================================
// Exact Linear Algebra mod Prime N & OLS Regression
// ============================================================================

/// Solve `A * x = b (mod n)` for prime `n` (`rows >= cols`), returning `(Some(x), ops)` if full column rank.
pub fn solve_linear_mod_prime(
    mut mat: Vec<Vec<u64>>,
    mut rhs: Vec<u64>,
    cols: usize,
    n: u64,
) -> (Option<Vec<u64>>, u64) {
    let rows = mat.len();
    let mut ops = 0u64;
    let mut pivot_row = 0usize;
    let mut pivot_cols = Vec::with_capacity(cols);

    for col in 0..cols {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(pivot_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(pr) = found else {
            continue;
        };
        mat.swap(pivot_row, pr);
        rhs.swap(pivot_row, pr);

        let inv = fp_inv(mat[pivot_row][col], n);
        ops += 1;
        for cell in mat[pivot_row].iter_mut().take(cols).skip(col) {
            *cell = fp_mul(*cell, inv, n);
            ops += 1;
        }
        rhs[pivot_row] = fp_mul(rhs[pivot_row], inv, n);
        ops += 1;

        let pivot_vals: Vec<u64> = mat[pivot_row].clone();
        for r in 0..rows {
            if r == pivot_row {
                continue;
            }
            let factor = mat[r][col];
            if factor == 0 {
                continue;
            }
            for (cell, &pv) in mat[r]
                .iter_mut()
                .zip(pivot_vals.iter())
                .take(cols)
                .skip(col)
            {
                let sub = fp_mul(factor, pv, n);
                *cell = fp_sub(*cell, sub, n);
                ops += 1;
            }
            let sub_b = fp_mul(factor, rhs[pivot_row], n);
            rhs[r] = fp_sub(rhs[r], sub_b, n);
            ops += 1;
        }
        pivot_cols.push((pivot_row, col));
        pivot_row += 1;
        if pivot_row == rows {
            break;
        }
    }
    if pivot_cols.len() < cols {
        return (None, ops);
    }
    // Check consistency on remaining rows
    for &b_rem in rhs.iter().skip(pivot_row) {
        if b_rem != 0 {
            return (None, ops);
        }
    }
    let mut sol = vec![0u64; cols];
    for &(r, c) in &pivot_cols {
        sol[c] = rhs[r];
    }
    (Some(sol), ops)
}

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0 | 1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10..=14 => 2.179,
        15..=24 => 2.086,
        25..=49 => 2.021,
        _ => 1.960,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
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
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let resid = y - (intercept + slope * x);
        sse += resid * resid;
    }
    let r2 = if syy > 1e-18 { 1.0 - sse / syy } else { 1.0 };
    let df = xs.len().saturating_sub(2);
    let se_slope = if df > 0 && sxx > 0.0 {
        ((sse / (df as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    let tc = t_crit_95(df);
    OlsFit {
        slope,
        intercept,
        r2,
        se_slope,
        ci95_lo: slope - tc * se_slope,
        ci95_hi: slope + tc * se_slope,
    }
}
