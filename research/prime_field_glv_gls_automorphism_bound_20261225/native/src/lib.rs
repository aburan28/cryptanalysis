#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, low: u64, high_excl: u64) -> u64 {
        debug_assert!(low < high_excl);
        let span = high_excl - low;
        low + (self.next_u64() % span)
    }
}

#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    let m128 = u128::from(m);
    (if s >= m128 { s - m128 } else { s }) as u64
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
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a % m);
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
        t += i128::from(m);
    }
    Some(t as u64)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

pub fn isqrt_u64(n: u64) -> u64 {
    if n <= 1 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

pub fn iroot4_u64(n: u64) -> u64 {
    isqrt_u64(isqrt_u64(n))
}

/// Tonelli-Shanks square root modulo odd prime `p`.
pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if mod_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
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

/// Primitive cube root of unity `beta` modulo prime `p == 1 mod 3`.
pub fn primitive_cube_root(p: u64) -> Option<u64> {
    if p % 3 != 1 {
        return None;
    }
    let exp = (p - 1) / 3;
    for g in 2..p {
        let b = mod_pow(g, exp, p);
        if b != 1 {
            let check = mod_add(mod_add(mod_mul(b, b, p), b, p), 1, p);
            if check == 0 {
                return Some(b);
            }
        }
    }
    None
}

/// Primitive 4th root of unity `i` (`i^2 = -1 mod p`) modulo prime `p == 1 mod 4`.
pub fn primitive_fourth_root(p: u64) -> Option<u64> {
    if p % 4 != 1 {
        return None;
    }
    let i = mod_sqrt(p - 1, p)?;
    if mod_mul(i, i, p) == p - 1 {
        Some(i)
    } else {
        None
    }
}

/// Cornacchia's algorithm: solve `x^2 + d * y^2 = m` for `m` (`p` or `4p`).
fn cornacchia(d: u64, m: u64, r0: u64) -> Option<(u64, u64)> {
    let mut a = m;
    let mut b = r0;
    let limit = isqrt_u64(m);
    while b > limit {
        let rem = a % b;
        a = b;
        b = rem;
    }
    let rem = m.checked_sub(b.checked_mul(b)?)?;
    if !rem.is_multiple_of(d) {
        return None;
    }
    let q = rem / d;
    let y = isqrt_u64(q);
    if y * y == q {
        Some((b, y))
    } else {
        None
    }
}

/// Find `(c, d)` with `c^2 + 3*d^2 = 4*p` for prime `p == 1 mod 3`.
pub fn cornacchia_4p_3(p: u64) -> Option<(u64, u64)> {
    let r = mod_sqrt(p - 3, p)?;
    let r0 = if r.is_multiple_of(2) {
        let alt = p - r;
        if alt > 2 * p {
            alt
        } else {
            2 * p + alt
        }
    } else if r > 2 * p {
        r
    } else {
        2 * p + r
    };
    let r0_norm = r0 % (4 * p);
    let r0_use = if r0_norm <= 2 * p {
        4 * p - r0_norm
    } else {
        r0_norm
    };
    if let Some((c, d)) = cornacchia(3, 4 * p, r0_use) {
        if c * c + 3 * d * d == 4 * p {
            return Some((c, d));
        }
    }
    // Fallback direct search with exact root mod 2p
    let mut r_odd = r;
    if r_odd.is_multiple_of(2) {
        r_odd = p - r_odd;
    }
    let r_big = 2 * p + r_odd;
    let (c, d) = cornacchia(3, 4 * p, r_big)?;
    if c * c + 3 * d * d == 4 * p {
        Some((c, d))
    } else {
        None
    }
}

/// Find `(u, v)` with `u^2 + v^2 = p`, `u` odd, `v` even, for prime `p == 1 mod 4`.
pub fn cornacchia_p_1(p: u64) -> Option<(u64, u64)> {
    let i = primitive_fourth_root(p)?;
    let r0 = i.max(p - i);
    let (x, y) = cornacchia(1, p, r0)?;
    if x * x + y * y != p {
        return None;
    }
    if x % 2 == 1 {
        Some((x, y))
    } else {
        Some((y, x))
    }
}

/// Short Weierstrass curve `E: y^2 = x^3 + a*x + b` over `F_p`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

impl Point {
    #[inline]
    pub fn is_inf(self) -> bool {
        matches!(self, Point::Inf)
    }
}

impl Curve {
    pub fn is_smooth(&self) -> bool {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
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
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Double
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let inv = match mod_inv(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = match mod_inv(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(
                        mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut base: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn signed_scalar_mul(&self, base: Point, k: i128) -> Point {
        if k >= 0 {
            self.scalar_mul(base, k as u64)
        } else {
            self.neg(self.scalar_mul(base, (-k) as u64))
        }
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(1, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(mod_mul(x, x, self.p), x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.p) {
                if y != 0 {
                    let pt = Point::Affine(x, y);
                    debug_assert!(self.is_on_curve(pt));
                    return pt;
                }
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurveFamily {
    J0,
    J1728,
    Generic,
}

impl CurveFamily {
    pub fn as_str(&self) -> &'static str {
        match self {
            CurveFamily::J0 => "j0",
            CurveFamily::J1728 => "j1728",
            CurveFamily::Generic => "generic",
        }
    }
}

#[derive(Clone, Debug)]
pub struct CurveSpec {
    pub id: String,
    pub family: CurveFamily,
    pub bits: u32,
    pub curve: Curve,
    pub full_order: u64,
    pub cofactor: u64,
    pub n: u64,
    pub generator: Point,
    /// For `j = 0`: `beta in F_p^*` (`beta^2+beta+1=0`); for `j = 1728`: `i in F_p^*` (`i^2=-1`); generic: 0.
    pub endo_fp: u64,
    /// For `j = 0`: `lambda in F_N^*` (`lambda^2+lambda+1=0`); for `j = 1728`: `mu in F_N^*` (`mu^2=-1`); generic: 0.
    pub endo_fn: u64,
    pub aut_size: u32,
}

impl CurveSpec {
    /// Apply the non-trivial GLV endomorphism `phi` (`j=0`) or `psi` (`j=1728`).
    #[inline]
    pub fn apply_endo(&self, pt: Point) -> Point {
        match (self.family, pt) {
            (_, Point::Inf) => Point::Inf,
            (CurveFamily::J0, Point::Affine(x, y)) => {
                Point::Affine(mod_mul(self.endo_fp, x, self.curve.p), y)
            }
            (CurveFamily::J1728, Point::Affine(x, y)) => Point::Affine(
                if x == 0 { 0 } else { self.curve.p - x },
                mod_mul(self.endo_fp, y, self.curve.p),
            ),
            (CurveFamily::Generic, p) => p,
        }
    }
}

/// Count exact `#E(F_p)` for small generic curves (`p <= 2^19`) via BSGS in Hasse interval.
fn count_curve_order_bsgs(curve: &Curve, rng: &mut SplitMix64) -> Option<u64> {
    let p = curve.p;
    let half_w = 2 * isqrt_u64(p) + 2;
    let low = (p + 1).saturating_sub(half_w);
    let high = p + 1 + half_w;
    let m = isqrt_u64(2 * half_w) + 1;

    // Intersect candidate orders across 3 random points
    let mut candidates: Option<Vec<u64>> = None;
    for _ in 0..3 {
        let pt = curve.random_point(rng);
        let mut baby: HashMap<u64, Vec<(u64, bool)>> = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::Inf;
        for j in 0..=m {
            if let Point::Affine(x, y) = cur {
                baby.entry(x).or_default().push((j, y <= p - y));
            } else {
                baby.entry(u64::MAX).or_default().push((j, true));
            }
            cur = curve.add(cur, pt);
        }
        let step_pt = curve.scalar_mul(pt, 2 * m);
        let mut base = curve.scalar_mul(pt, p + 1);
        let mut found = HashSet::new();
        let max_i = (half_w / (2 * m)) + 2;

        // Check center, +i, -i
        let check_base = |q: Point, center_ord: i128, out: &mut HashSet<u64>| {
            let key = match q {
                Point::Inf => u64::MAX,
                Point::Affine(x, _) => x,
            };
            if let Some(entries) = baby.get(&key) {
                for &(j, _) in entries {
                    for sign in [-1i128, 1i128] {
                        let cand = center_ord + sign * i128::from(j);
                        if cand >= i128::from(low) && cand <= i128::from(high) {
                            let c = cand as u64;
                            if curve.scalar_mul(pt, c).is_inf() {
                                out.insert(c);
                            }
                        }
                    }
                }
            }
        };

        check_base(base, i128::from(p + 1), &mut found);
        let mut pos = base;
        let mut neg = base;
        let neg_step = curve.neg(step_pt);
        for i in 1..=max_i {
            pos = curve.add(pos, step_pt);
            neg = curve.add(neg, neg_step);
            check_base(pos, i128::from(p + 1) + i128::from(i) * i128::from(2 * m), &mut found);
            check_base(neg, i128::from(p + 1) - i128::from(i) * i128::from(2 * m), &mut found);
        }
        let _ = &mut base;

        let mut vec_found: Vec<u64> = found.into_iter().collect();
        vec_found.sort_unstable();
        candidates = match candidates {
            None => Some(vec_found),
            Some(prev) => {
                let inter: Vec<u64> = prev
                    .into_iter()
                    .filter(|x| vec_found.binary_search(x).is_ok())
                    .collect();
                Some(inter)
            }
        };
        if let Some(ref cands) = candidates {
            if cands.len() == 1 {
                return Some(cands[0]);
            }
        }
    }
    let cands = candidates?;
    if cands.len() == 1 {
        Some(cands[0])
    } else {
        None
    }
}

/// Generate a prime-order `j = 0` curve (`y^2 = x^3 + b`, `p == 1 mod 3`, `h = 1`, `N` prime).
pub fn generate_j0_curve(
    id: String,
    bits: u32,
    used_primes: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> CurveSpec {
    let low = (1u64 << (bits - 1)) + 1;
    let high = 1u64 << bits;
    loop {
        let mut p = rng.gen_range(low, high) | 1;
        while p < high && (p % 3 != 1 || !is_prime_u64(p) || used_primes.contains(&p)) {
            p += 2;
        }
        if p >= high || p % 3 != 1 || !is_prime_u64(p) || used_primes.contains(&p) {
            continue;
        }
        let (c, d) = match cornacchia_4p_3(p) {
            Some(v) => v,
            None => continue,
        };
        // Candidate traces for y^2 = x^3 + b: +-c, (+-c +- 3d)/2
        let ci = i128::from(c);
        let di = i128::from(d);
        let traces = [
            ci,
            -ci,
            (ci + 3 * di) / 2,
            -(ci + 3 * di) / 2,
            (ci - 3 * di) / 2,
            -(ci - 3 * di) / 2,
        ];
        let mut prime_orders = Vec::new();
        for &t in &traces {
            let ord_i = i128::from(p) + 1 - t;
            if ord_i > 3 {
                let ord = ord_i as u64;
                if ord != p && ord % 3 == 1 && is_prime_u64(ord) {
                    prime_orders.push(ord);
                }
            }
        }
        if prime_orders.is_empty() {
            continue;
        }
        let beta = match primitive_cube_root(p) {
            Some(v) => v,
            None => continue,
        };
        // Try small b values until we match one of the prime orders
        for b in 1..40u64 {
            let curve = Curve { p, a: 0, b };
            if !curve.is_smooth() {
                continue;
            }
            let pt = curve.random_point(rng);
            for &n in &prime_orders {
                if curve.scalar_mul(pt, n).is_inf() {
                    // Double check with a second independent point
                    let pt2 = curve.random_point(rng);
                    if !curve.scalar_mul(pt2, n).is_inf() {
                        continue;
                    }
                    let lam_cand = match primitive_cube_root(n) {
                        Some(v) => v,
                        None => continue,
                    };
                    let phi_g = Point::Affine(
                        match pt {
                            Point::Affine(x, _) => mod_mul(beta, x, p),
                            Point::Inf => unreachable!(),
                        },
                        match pt {
                            Point::Affine(_, y) => y,
                            Point::Inf => unreachable!(),
                        },
                    );
                    let lam = if curve.scalar_mul(pt, lam_cand) == phi_g {
                        lam_cand
                    } else {
                        let lam2 = mod_mul(lam_cand, lam_cand, n);
                        if curve.scalar_mul(pt, lam2) == phi_g {
                            lam2
                        } else {
                            continue;
                        }
                    };
                    used_primes.insert(p);
                    return CurveSpec {
                        id,
                        family: CurveFamily::J0,
                        bits,
                        curve,
                        full_order: n,
                        cofactor: 1,
                        n,
                        generator: pt,
                        endo_fp: beta,
                        endo_fn: lam,
                        aut_size: 6,
                    };
                }
            }
        }
    }
}

/// Generate a minimal-cofactor (`h = 2`) `j = 1728` curve (`y^2 = x^3 + a*x`, `p == 1 mod 4`,
/// `#E(F_p) = 2*N` with prime subgroup order `N == 1 mod 4`).
pub fn generate_j1728_curve(
    id: String,
    bits: u32,
    used_primes: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> CurveSpec {
    // Subgroup order N has `bits` bits, so full order 2*N ~ p has `bits + 1` bits.
    let low = (1u64 << bits) + 1;
    let high = 1u64 << (bits + 1);
    loop {
        let mut p = rng.gen_range(low, high) | 1;
        while p < high && (p % 4 != 1 || !is_prime_u64(p) || used_primes.contains(&p)) {
            p += 2;
        }
        if p >= high || p % 4 != 1 || !is_prime_u64(p) || used_primes.contains(&p) {
            continue;
        }
        let (_u, v) = match cornacchia_p_1(p) {
            Some(pair) => pair,
            None => continue,
        };
        let i_fp = match primitive_fourth_root(p) {
            Some(r) => r,
            None => continue,
        };
        // For a QNR mod p, #E(F_p) = p + 1 +- 2v = 2 * N.
        let mut prime_subgroups = Vec::new();
        for sign in [-1i128, 1i128] {
            let full_i = i128::from(p) + 1 + sign * 2 * i128::from(v);
            if full_i > 6 && full_i % 2 == 0 {
                let n = (full_i / 2) as u64;
                if n != p
                    && n % 4 == 1
                    && (n >= (1u64 << (bits - 1)))
                    && (n < (1u64 << bits))
                    && is_prime_u64(n)
                {
                    prime_subgroups.push((full_i as u64, n));
                }
            }
        }
        if prime_subgroups.is_empty() {
            continue;
        }
        // Try small QNR `a` values
        for a in 2..80u64 {
            if mod_pow(a, (p - 1) / 2, p) != p - 1 {
                continue;
            }
            let curve = Curve { p, a, b: 0 };
            if !curve.is_smooth() {
                continue;
            }
            let raw = curve.random_point(rng);
            let g = curve.add(raw, raw); // [2]raw lies in prime-order subgroup
            if g.is_inf() {
                continue;
            }
            for &(full_order, n) in &prime_subgroups {
                if curve.scalar_mul(g, n).is_inf() && curve.scalar_mul(raw, full_order).is_inf() {
                    let raw2 = curve.random_point(rng);
                    if !curve.scalar_mul(raw2, full_order).is_inf() {
                        continue;
                    }
                    let mu_cand = match primitive_fourth_root(n) {
                        Some(m) => m,
                        None => continue,
                    };
                    let psi_g = match g {
                        Point::Affine(x, y) => {
                            Point::Affine(if x == 0 { 0 } else { p - x }, mod_mul(i_fp, y, p))
                        }
                        Point::Inf => unreachable!(),
                    };
                    let mu = if curve.scalar_mul(g, mu_cand) == psi_g {
                        mu_cand
                    } else {
                        let mu_neg = n - mu_cand;
                        if curve.scalar_mul(g, mu_neg) == psi_g {
                            mu_neg
                        } else {
                            continue;
                        }
                    };
                    used_primes.insert(p);
                    return CurveSpec {
                        id,
                        family: CurveFamily::J1728,
                        bits,
                        curve,
                        full_order,
                        cofactor: 2,
                        n,
                        generator: g,
                        endo_fp: i_fp,
                        endo_fn: mu,
                        aut_size: 4,
                    };
                }
            }
        }
    }
}

/// Generate a generic prime-order curve (`j not in {0, 1728}`, `a != 0`, `b != 0`, `h = 1`).
pub fn generate_generic_curve(
    id: String,
    bits: u32,
    used_primes: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> CurveSpec {
    let low = (1u64 << (bits - 1)) + 1;
    let high = 1u64 << bits;
    loop {
        let mut p = rng.gen_range(low, high) | 1;
        while p < high && (p < 11 || !is_prime_u64(p) || used_primes.contains(&p)) {
            p += 2;
        }
        if p >= high || p < 11 || !is_prime_u64(p) || used_primes.contains(&p) {
            continue;
        }
        for _ in 0..24 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let curve = Curve { p, a, b };
            if !curve.is_smooth() {
                continue;
            }
            if let Some(n) = count_curve_order_bsgs(&curve, rng) {
                if n != p && n >= low && n < high && is_prime_u64(n) {
                    let g = curve.random_point(rng);
                    if curve.scalar_mul(g, n).is_inf() {
                        used_primes.insert(p);
                        return CurveSpec {
                            id,
                            family: CurveFamily::Generic,
                            bits,
                            curve,
                            full_order: n,
                            cofactor: 1,
                            n,
                            generator: g,
                            endo_fp: 0,
                            endo_fn: 0,
                            aut_size: 2,
                        };
                    }
                }
            }
        }
    }
}

/// 2D Lagrange-Gauss reduced basis for `L_GLV = {(v1, v2) : v1 + v2 * lam = 0 mod N}`.
#[derive(Clone, Copy, Debug)]
pub struct GlvLattice {
    pub n: u64,
    pub lam: u64,
    pub v1: (i128, i128),
    pub v2: (i128, i128),
    pub det: i128,
}

#[inline]
fn norm2(v: (i128, i128)) -> i128 {
    v.0 * v.0 + v.1 * v.1
}

#[inline]
fn dot2(a: (i128, i128), b: (i128, i128)) -> i128 {
    a.0 * b.0 + a.1 * b.1
}

#[inline]
fn div_round_nearest(num: i128, den: i128) -> i128 {
    debug_assert!(den != 0);
    let (n, d) = if den > 0 { (num, den) } else { (-num, -den) };
    if n >= 0 {
        (n + d / 2) / d
    } else {
        (n - d / 2) / d
    }
}

impl GlvLattice {
    pub fn reduce(n: u64, lam: u64) -> Self {
        let mut u = (i128::from(n), 0i128);
        let mut v = (-i128::from(lam), 1i128);
        loop {
            if norm2(v) < norm2(u) {
                std::mem::swap(&mut u, &mut v);
            }
            let nu = norm2(u);
            let mu = div_round_nearest(dot2(u, v), nu);
            if mu == 0 {
                break;
            }
            v = (v.0 - mu * u.0, v.1 - mu * u.1);
        }
        let det = u.0 * v.1 - u.1 * v.0;
        Self {
            n,
            lam,
            v1: u,
            v2: v,
            det,
        }
    }

    /// Exact Babai nearest-plane decomposition `k == k1 + k2 * lam mod N`.
    pub fn decompose(&self, k: u64) -> (i128, i128) {
        let ki = i128::from(k);
        let c1 = div_round_nearest(ki * self.v2.1, self.det);
        let c2 = div_round_nearest(-ki * self.v1.1, self.det);
        let k1 = ki - c1 * self.v1.0 - c2 * self.v2.0;
        let k2 = -c1 * self.v1.1 - c2 * self.v2.1;
        (k1, k2)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RhoMode {
    Bare,
    Neg2,
    Glv4,
    Glv6,
}

impl RhoMode {
    pub fn aut_order(self) -> u64 {
        match self {
            RhoMode::Bare => 1,
            RhoMode::Neg2 => 2,
            RhoMode::Glv4 => 4,
            RhoMode::Glv6 => 6,
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct RhoState {
    p: Point,
    a: u64,
    b: u64,
}

#[inline]
fn hash_point_w16(pt: Point, salt: u64) -> usize {
    match pt {
        Point::Inf => (mix64(salt) & 15) as usize,
        Point::Affine(x, y) => {
            let h = mix64(x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ y.rotate_left(17) ^ salt);
            (h & 15) as usize
        }
    }
}

fn canonicalize(spec: &CurveSpec, pt: Point, mode: RhoMode) -> (Point, u64) {
    let p = spec.curve.p;
    let n = spec.n;
    match (mode, pt) {
        (_, Point::Inf) => (Point::Inf, 1),
        (RhoMode::Bare, pt) => (pt, 1),
        (RhoMode::Neg2, Point::Affine(x, y)) => {
            let ny = if y == 0 { 0 } else { p - y };
            if ny < y {
                (Point::Affine(x, ny), n - 1)
            } else {
                (Point::Affine(x, y), 1)
            }
        }
        (RhoMode::Glv4, Point::Affine(x, y)) => {
            let i_fp = spec.endo_fp;
            let mu = spec.endo_fn;
            let nx = if x == 0 { 0 } else { p - x };
            let ny = if y == 0 { 0 } else { p - y };
            let iy = mod_mul(i_fp, y, p);
            let niy = if iy == 0 { 0 } else { p - iy };
            let cands = [
                (x, y, 1u64),
                (x, ny, n - 1),
                (nx, iy, mu),
                (nx, niy, n - mu),
            ];
            let mut best = cands[0];
            for &c in &cands[1..] {
                if (c.0, c.1) < (best.0, best.1) {
                    best = c;
                }
            }
            (Point::Affine(best.0, best.1), best.2)
        }
        (RhoMode::Glv6, Point::Affine(x, y)) => {
            let beta = spec.endo_fp;
            let beta2 = mod_mul(beta, beta, p);
            let lam = spec.endo_fn;
            let lam2 = mod_mul(lam, lam, n);
            let ny = if y == 0 { 0 } else { p - y };
            let bx = mod_mul(beta, x, p);
            let b2x = mod_mul(beta2, x, p);
            let cands = [
                (x, y, 1u64),
                (x, ny, n - 1),
                (bx, y, lam),
                (bx, ny, n - lam),
                (b2x, y, lam2),
                (b2x, ny, n - lam2),
            ];
            let mut best = cands[0];
            for &c in &cands[1..] {
                if (c.0, c.1) < (best.0, best.1) {
                    best = c;
                }
            }
            (Point::Affine(best.0, best.1), best.2)
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub ec_ops: u64,
    pub restarts: u64,
}

/// Strict `O(1)`-RAM cycle-free `W = 16` quotient Pollard rho using Brent's algorithm.
pub fn pollard_rho_brent(
    spec: &CurveSpec,
    q: Point,
    mode: RhoMode,
    seed: u64,
) -> RhoResult {
    let n = spec.n;
    let g = spec.generator;
    let max_steps_attempt = 40 * isqrt_u64(n) + 2048;

    let mut total_steps = 0u64;
    let mut total_ec_ops = 0u64;

    for restart in 0..32u64 {
        let mut rng = SplitMix64::new(seed ^ mix64(restart.wrapping_add(1)));
        let salt = rng.next_u64();

        let mut step_pts = [Point::Inf; 16];
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        for j in 0..16 {
            let aj = rng.gen_range(1, n);
            let bj = rng.gen_range(1, n);
            step_a[j] = aj;
            step_b[j] = bj;
            step_pts[j] = spec.curve.add(spec.curve.scalar_mul(g, aj), spec.curve.scalar_mul(q, bj));
        }

        let do_step = |st: RhoState, ec_ops: &mut u64| -> RhoState {
            let base_idx = hash_point_w16(st.p, salt);
            for off in 0..16usize {
                let idx = (base_idx + off) & 15;
                let raw = spec.curve.add(st.p, step_pts[idx]);
                *ec_ops += 1;
                if raw.is_inf() {
                    continue;
                }
                let (cp, mult) = canonicalize(spec, raw, mode);
                if mode != RhoMode::Bare
                    && mult != 1
                    && hash_point_w16(cp, salt) == idx
                    && off < 15
                {
                    continue;
                }
                let a_sum = mod_add(st.a, step_a[idx], n);
                let b_sum = mod_add(st.b, step_b[idx], n);
                let a_new = if mult == 1 {
                    a_sum
                } else {
                    mod_mul(mult, a_sum, n)
                };
                let b_new = if mult == 1 {
                    b_sum
                } else {
                    mod_mul(mult, b_sum, n)
                };
                return RhoState {
                    p: cp,
                    a: a_new,
                    b: b_new,
                };
            }
            st
        };

        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let p0_raw = spec.curve.add(spec.curve.scalar_mul(g, a0), spec.curve.scalar_mul(q, b0));
        let (p0, m0) = canonicalize(spec, p0_raw, mode);
        let start = RhoState {
            p: p0,
            a: mod_mul(m0, a0, n),
            b: mod_mul(m0, b0, n),
        };

        let mut tortoise = start;
        let mut hare = do_step(start, &mut total_ec_ops);
        total_steps += 1;
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut attempt_steps = 1u64;

        while tortoise.p != hare.p && attempt_steps < max_steps_attempt {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = do_step(hare, &mut total_ec_ops);
            total_steps += 1;
            attempt_steps += 1;
            lam += 1;
        }

        if tortoise.p == hare.p {
            let db = mod_sub(hare.b, tortoise.b, n);
            if db != 0 {
                if let Some(inv_db) = mod_inv(db, n) {
                    let da = mod_sub(tortoise.a, hare.a, n);
                    let k_rec = mod_mul(da, inv_db, n);
                    let verified = spec.curve.scalar_mul(g, k_rec) == q;
                    if verified {
                        return RhoResult {
                            k_rec,
                            verified: true,
                            steps: total_steps,
                            ec_ops: total_ec_ops,
                            restarts: restart,
                        };
                    }
                }
            }
        }
    }

    RhoResult {
        k_rec: 0,
        verified: false,
        steps: total_steps,
        ec_ops: total_ec_ops,
        restarts: 32,
    }
}

#[derive(Clone, Debug)]
pub struct TwoDBsgsResult {
    pub found: bool,
    pub verified: bool,
    pub k_rec: u64,
    pub k1_rec: i128,
    pub k2_rec: i128,
    pub ec_ops: u64,
    pub table_entries: usize,
}

/// Live signed 2D BSGS on `[-bound, bound]^2` for `Q = [k1]G + [k2]phi(G)` exploiting `x`-symmetry.
pub fn bsgs_2d_glv(spec: &CurveSpec, q: Point, bound: u64) -> TwoDBsgsResult {
    let g = spec.generator;
    let phi_g = spec.apply_endo(g);
    let neg_phi_g = spec.curve.neg(phi_g);
    let n = spec.n;
    let lam = spec.endo_fn;

    let mut ec_ops = 0u64;
    // Baby-step table indexed by x-coordinate for k1 in [0, bound]
    let mut baby: HashMap<u64, (u64, u64)> = HashMap::with_capacity(bound as usize + 1);
    let mut cur = Point::Inf;
    for k1 in 0..=bound {
        match cur {
            Point::Inf => {
                baby.insert(u64::MAX, (0, 0));
            }
            Point::Affine(x, y) => {
                baby.entry(x).or_insert((k1, y));
            }
        }
        if k1 < bound {
            cur = spec.curve.add(cur, g);
            ec_ops += 1;
        }
    }

    let check_point = |cand: Point, k2: i128| -> Option<(u64, i128, i128)> {
        match cand {
            Point::Inf => {
                if baby.contains_key(&u64::MAX) {
                    let k1 = 0i128;
                    let k = (k1 + k2 * i128::from(lam)).rem_euclid(i128::from(n)) as u64;
                    return Some((k, k1, k2));
                }
            }
            Point::Affine(x, y) => {
                if let Some(&(k1_abs, y_stored)) = baby.get(&x) {
                    let k1 = if y == y_stored {
                        i128::from(k1_abs)
                    } else {
                        -i128::from(k1_abs)
                    };
                    let k = (k1 + k2 * i128::from(lam)).rem_euclid(i128::from(n)) as u64;
                    if spec.curve.scalar_mul(g, k) == q {
                        return Some((k, k1, k2));
                    }
                }
            }
        }
        None
    };

    if let Some((k, k1, k2)) = check_point(q, 0) {
        return TwoDBsgsResult {
            found: true,
            verified: spec.curve.scalar_mul(g, k) == q,
            k_rec: k,
            k1_rec: k1,
            k2_rec: k2,
            ec_ops,
            table_entries: baby.len(),
        };
    }

    let mut pos = q; // Q - k2 * phi(G) for k2 > 0
    let mut neg = q; // Q + |k2| * phi(G) for k2 < 0
    for step in 1..=bound {
        pos = spec.curve.add(pos, neg_phi_g);
        ec_ops += 1;
        if let Some((k, k1, k2)) = check_point(pos, i128::from(step)) {
            return TwoDBsgsResult {
                found: true,
                verified: spec.curve.scalar_mul(g, k) == q,
                k_rec: k,
                k1_rec: k1,
                k2_rec: k2,
                ec_ops,
                table_entries: baby.len(),
            };
        }

        neg = spec.curve.add(neg, phi_g);
        ec_ops += 1;
        if let Some((k, k1, k2)) = check_point(neg, -i128::from(step)) {
            return TwoDBsgsResult {
                found: true,
                verified: spec.curve.scalar_mul(g, k) == q,
                k_rec: k,
                k1_rec: k1,
                k2_rec: k2,
                ec_ops,
                table_entries: baby.len(),
            };
        }
    }

    TwoDBsgsResult {
        found: false,
        verified: false,
        k_rec: 0,
        k1_rec: 0,
        k2_rec: 0,
        ec_ops,
        table_entries: baby.len(),
    }
}

/// Exact OLS linear regression `y = intercept + slope * x` with `R^2` and 95% t-CI.
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub n: usize,
}

pub fn fit_ols(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 2);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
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
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se = if n > 2 && sxx > 0.0 {
        (sse / ((n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let z = 1.96;
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - z * se,
        ci95_high: slope + z * se,
        n,
    }
}

/// Exact ROC AUC via Mann-Whitney U rank sum (handles ties by average rank).
pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    let n = scores.len();
    let n_pos = labels.iter().filter(|&&b| b).count();
    let n_neg = n - n_pos;
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let mut pairs: Vec<(f64, bool)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && pairs[j].0 == pairs[i].0 {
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
    let u = rank_sum_pos - (n_pos as f64 * (n_pos as f64 + 1.0)) / 2.0;
    u / (n_pos as f64 * n_neg as f64)
}

/// Miller-Madow bias-corrected mutual information `MI_bc` in bits between discrete `x` and `y`.
pub fn mutual_info_miller_madow(xs: &[usize], ys: &[usize], nx: usize, ny: usize) -> f64 {
    let n = xs.len();
    if n == 0 {
        return 0.0;
    }
    let nf = n as f64;
    let mut joint = vec![0usize; nx * ny];
    let mut cx = vec![0usize; nx];
    let mut cy = vec![0usize; ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * ny + y] += 1;
        cx[x] += 1;
        cy[y] += 1;
    }
    let mut mi = 0.0;
    let mut k_xy = 0usize;
    for x in 0..nx {
        for y in 0..ny {
            let c = joint[x * ny + y];
            if c > 0 {
                k_xy += 1;
                let pxy = c as f64 / nf;
                let px = cx[x] as f64 / nf;
                let py = cy[y] as f64 / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let k_x = cx.iter().filter(|&&c| c > 0).count();
    let k_y = cy.iter().filter(|&&c| c > 0).count();
    let df = (k_xy as isize) - (k_x as isize) - (k_y as isize) + 1;
    let mm_bias = if df > 0 {
        (df as f64) / (2.0 * nf * std::f64::consts::LN_2)
    } else {
        0.0
    };
    (mi - mm_bias).max(0.0)
}

/// Exact squarefree part of positive integer `d` (`d = v^2 * sqfree`).
pub fn squarefree_part(mut d: u64) -> (u64, u64) {
    let mut v = 1u64;
    let mut f = 2u64;
    while f * f <= d {
        while d.is_multiple_of(f * f) {
            d /= f * f;
            v *= f;
        }
        f += if f == 2 { 1 } else { 2 };
    }
    (v, d)
}

/// Exact 256-bit unsigned integer for live `secp256k1` verification.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct U256(pub [u64; 4]); // little-endian limbs

impl U256 {
    pub const ZERO: Self = Self([0, 0, 0, 0]);
    pub const ONE: Self = Self([1, 0, 0, 0]);

    pub fn from_hex(s: &str) -> Self {
        let s = s.trim_start_matches("0x").trim_start_matches("0X");
        let padded = format!("{:0>64}", s);
        let mut limbs = [0u64; 4];
        for (i, limb) in limbs.iter_mut().enumerate() {
            let start = (3 - i) * 16;
            *limb = u64::from_str_radix(&padded[start..start + 16], 16).expect("valid hex");
        }
        Self(limbs)
    }

    pub fn from_u64(v: u64) -> Self {
        Self([v, 0, 0, 0])
    }

    pub fn is_zero(&self) -> bool {
        self.0 == [0, 0, 0, 0]
    }

    pub fn bit(&self, idx: usize) -> bool {
        ((self.0[idx / 64] >> (idx % 64)) & 1) == 1
    }

    fn cmp_ge(&self, other: &Self) -> bool {
        for i in (0..4).rev() {
            if self.0[i] != other.0[i] {
                return self.0[i] > other.0[i];
            }
        }
        true
    }

    fn add_with_carry(&self, other: &Self) -> (Self, bool) {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for (i, slot) in out.iter_mut().enumerate() {
            let sum = u128::from(self.0[i]) + u128::from(other.0[i]) + carry;
            *slot = sum as u64;
            carry = sum >> 64;
        }
        (Self(out), carry != 0)
    }

    fn sub_with_borrow(&self, other: &Self) -> (Self, bool) {
        let mut out = [0u64; 4];
        let mut borrow = 0i128;
        for (i, slot) in out.iter_mut().enumerate() {
            let diff = i128::from(self.0[i]) - i128::from(other.0[i]) - borrow;
            if diff < 0 {
                *slot = (diff + (1i128 << 64)) as u64;
                borrow = 1;
            } else {
                *slot = diff as u64;
                borrow = 0;
            }
        }
        (Self(out), borrow != 0)
    }

    pub fn add_mod(&self, other: &Self, m: &Self) -> Self {
        let (s, c) = self.add_with_carry(other);
        if c || s.cmp_ge(m) {
            s.sub_with_borrow(m).0
        } else {
            s
        }
    }

    pub fn sub_mod(&self, other: &Self, m: &Self) -> Self {
        let (d, b) = self.sub_with_borrow(other);
        if b {
            d.add_with_carry(m).0
        } else {
            d
        }
    }

    pub fn mul_mod(&self, other: &Self, m: &Self) -> Self {
        let mut res = Self::ZERO;
        let mut acc = *self;
        for i in 0..256 {
            if other.bit(i) {
                res = res.add_mod(&acc, m);
            }
            acc = acc.add_mod(&acc, m);
        }
        res
    }

    pub fn pow_mod(&self, exp: &Self, m: &Self) -> Self {
        let mut res = Self::ONE;
        let mut base = *self;
        for i in 0..256 {
            if exp.bit(i) {
                res = res.mul_mod(&base, m);
            }
            base = base.mul_mod(&base, m);
        }
        res
    }

    pub fn inv_mod_prime(&self, p: &Self) -> Self {
        let exp = p.sub_with_borrow(&Self::from_u64(2)).0;
        self.pow_mod(&exp, p)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point256 {
    Inf,
    Affine(U256, U256),
}

fn secp256k1_add(p1: Point256, p2: Point256, p: &U256) -> Point256 {
    match (p1, p2) {
        (Point256::Inf, q) => q,
        (q, Point256::Inf) => q,
        (Point256::Affine(x1, y1), Point256::Affine(x2, y2)) => {
            if x1 == x2 {
                if y1.add_mod(&y2, p).is_zero() {
                    return Point256::Inf;
                }
                let x1_2 = x1.mul_mod(&x1, p);
                let num = x1_2.add_mod(&x1_2, p).add_mod(&x1_2, p);
                let den = y1.add_mod(&y1, p);
                let lam = num.mul_mod(&den.inv_mod_prime(p), p);
                let x3 = lam.mul_mod(&lam, p).sub_mod(&x1, p).sub_mod(&x1, p);
                let y3 = lam.mul_mod(&x1.sub_mod(&x3, p), p).sub_mod(&y1, p);
                Point256::Affine(x3, y3)
            } else {
                let num = y2.sub_mod(&y1, p);
                let den = x2.sub_mod(&x1, p);
                let lam = num.mul_mod(&den.inv_mod_prime(p), p);
                let x3 = lam.mul_mod(&lam, p).sub_mod(&x1, p).sub_mod(&x2, p);
                let y3 = lam.mul_mod(&x1.sub_mod(&x3, p), p).sub_mod(&y1, p);
                Point256::Affine(x3, y3)
            }
        }
    }
}

fn secp256k1_scalar_mul(mut base: Point256, k: &U256, p: &U256) -> Point256 {
    let mut acc = Point256::Inf;
    for i in 0..256 {
        if k.bit(i) {
            acc = secp256k1_add(acc, base, p);
        }
        base = secp256k1_add(base, base, p);
    }
    acc
}

#[derive(Clone, Debug)]
pub struct Secp256k1Cert {
    pub g_on_curve: bool,
    pub beta_poly_zero: bool,
    pub lambda_poly_zero: bool,
    pub phi_g_eq_lambda_g: bool,
    pub bare_rho_bits: f64,
    pub neg2_rho_bits: f64,
    pub glv6_rho_bits: f64,
    pub glv6_bits_saved_vs_bare: f64,
    pub glv6_bits_saved_vs_neg2: f64,
}

pub fn verify_secp256k1() -> Secp256k1Cert {
    let p = U256::from_hex("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F");
    let n = U256::from_hex("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141");
    let gx = U256::from_hex("79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798");
    let gy = U256::from_hex("483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8");
    let beta = U256::from_hex("7AE96A2B657C07106E64479EAC3434E99CF0497512F58995C1396C28719501EE");
    let lambda = U256::from_hex("5363AD4CC05C30E0A5261C028812645A122E22EA20816678DF02967C1B23BD72");

    let lhs = gy.mul_mod(&gy, &p);
    let rhs = gx.mul_mod(&gx, &p).mul_mod(&gx, &p).add_mod(&U256::from_u64(7), &p);
    let g_on_curve = lhs == rhs;

    let beta_poly_zero = beta
        .mul_mod(&beta, &p)
        .add_mod(&beta, &p)
        .add_mod(&U256::ONE, &p)
        .is_zero();
    let lambda_poly_zero = lambda
        .mul_mod(&lambda, &n)
        .add_mod(&lambda, &n)
        .add_mod(&U256::ONE, &n)
        .is_zero();

    let g = Point256::Affine(gx, gy);
    let phi_g = Point256::Affine(beta.mul_mod(&gx, &p), gy);
    let lam_g = secp256k1_scalar_mul(g, &lambda, &p);
    let phi_g_eq_lambda_g = phi_g == lam_g;

    let log2_n = 256.0_f64;
    let bare_rho_bits = 0.5 * (std::f64::consts::PI.log2() + log2_n - 1.0); // sqrt(pi*N/2)
    let neg2_rho_bits = 0.5 * (std::f64::consts::PI.log2() + log2_n - 2.0); // sqrt(pi*N/4)
    let glv6_rho_bits = 0.5 * (std::f64::consts::PI.log2() + log2_n - 12.0_f64.log2()); // sqrt(pi*N/12)

    Secp256k1Cert {
        g_on_curve,
        beta_poly_zero,
        lambda_poly_zero,
        phi_g_eq_lambda_g,
        bare_rho_bits,
        neg2_rho_bits,
        glv6_rho_bits,
        glv6_bits_saved_vs_bare: bare_rho_bits - glv6_rho_bits,
        glv6_bits_saved_vs_neg2: neg2_rho_bits - glv6_rho_bits,
    }
}

/// Complete study configuration parsed from `SEEDS.json` (with exact frozen defaults).
#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub panel1_curve_gen_j0: u64,
    pub panel1_curve_gen_j1728: u64,
    pub panel1_point_samples: u64,
    pub panel2_short_targets: u64,
    pub panel2_glv6_rho: u64,
    pub panel3_curve_gen_j0: u64,
    pub panel3_curve_gen_j1728: u64,
    pub panel3_curve_gen_generic: u64,
    pub panel3a_targets: u64,
    pub panel3a_walks: u64,
    pub panel3a_calib_walks: u64,
    pub panel3b_cold_scalars: u64,
    pub panel4_cold_short_probe: u64,
    pub bootstrap_ci: u64,
    pub panel1_bits_j0: Vec<u32>,
    pub panel1_bits_j1728: Vec<u32>,
    pub panel1_points_per_curve: usize,
    pub panel2_targets_per_curve: usize,
    pub panel3_bits_j0: Vec<u32>,
    pub panel3_bits_j1728: Vec<u32>,
    pub panel3_bits_generic: Vec<u32>,
    pub panel3a_primary_seeds: usize,
    pub panel3a_calib_seeds: usize,
    pub panel3b_scalars_per_curve: usize,
    pub panel3b_mi_bins: usize,
}

impl Default for SeedsConfig {
    fn default() -> Self {
        Self {
            panel1_curve_gen_j0: 202612259311,
            panel1_curve_gen_j1728: 202612259312,
            panel1_point_samples: 202612259313,
            panel2_short_targets: 202612259321,
            panel2_glv6_rho: 202612259322,
            panel3_curve_gen_j0: 202612259331,
            panel3_curve_gen_j1728: 202612259332,
            panel3_curve_gen_generic: 202612259333,
            panel3a_targets: 202612259334,
            panel3a_walks: 202612259335,
            panel3a_calib_walks: 202612259336,
            panel3b_cold_scalars: 202612259337,
            panel4_cold_short_probe: 202612259341,
            bootstrap_ci: 202612259399,
            panel1_bits_j0: vec![12, 12, 14, 14, 16, 16, 18, 18, 20, 20, 22, 22],
            panel1_bits_j1728: vec![12, 12, 14, 14, 16, 16, 18, 18, 20, 20, 22, 22],
            panel1_points_per_curve: 1000,
            panel2_targets_per_curve: 4,
            panel3_bits_j0: vec![12, 13, 14, 14, 15, 16, 16, 17, 18, 18],
            panel3_bits_j1728: vec![12, 13, 14, 14, 15, 16, 16, 17, 18, 18],
            panel3_bits_generic: vec![12, 13, 14, 15, 16, 17, 18, 18],
            panel3a_primary_seeds: 4,
            panel3a_calib_seeds: 16,
            panel3b_scalars_per_curve: 1000,
            panel3b_mi_bins: 16,
        }
    }
}

fn extract_u64_field(json: &str, key: &str) -> Option<u64> {
    let pat = format!("\"{}\":", key);
    let idx = json.find(&pat)? + pat.len();
    let rest = json[idx..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().ok()
}

impl SeedsConfig {
    pub fn from_json_str(json: &str) -> Self {
        let mut cfg = Self::default();
        if let Some(v) = extract_u64_field(json, "panel1_curve_gen_j0") {
            cfg.panel1_curve_gen_j0 = v;
        }
        if let Some(v) = extract_u64_field(json, "panel1_curve_gen_j1728") {
            cfg.panel1_curve_gen_j1728 = v;
        }
        if let Some(v) = extract_u64_field(json, "panel1_point_samples") {
            cfg.panel1_point_samples = v;
        }
        if let Some(v) = extract_u64_field(json, "panel2_short_targets") {
            cfg.panel2_short_targets = v;
        }
        if let Some(v) = extract_u64_field(json, "panel2_glv6_rho") {
            cfg.panel2_glv6_rho = v;
        }
        if let Some(v) = extract_u64_field(json, "panel3_curve_gen_j0") {
            cfg.panel3_curve_gen_j0 = v;
        }
        if let Some(v) = extract_u64_field(json, "panel3_curve_gen_j1728") {
            cfg.panel3_curve_gen_j1728 = v;
        }
        if let Some(v) = extract_u64_field(json, "panel3_curve_gen_generic") {
            cfg.panel3_curve_gen_generic = v;
        }
        if let Some(v) = extract_u64_field(json, "panel3a_targets") {
            cfg.panel3a_targets = v;
        }
        if let Some(v) = extract_u64_field(json, "panel3a_walks") {
            cfg.panel3a_walks = v;
        }
        if let Some(v) = extract_u64_field(json, "panel3a_calib_walks") {
            cfg.panel3a_calib_walks = v;
        }
        if let Some(v) = extract_u64_field(json, "panel3b_cold_scalars") {
            cfg.panel3b_cold_scalars = v;
        }
        if let Some(v) = extract_u64_field(json, "panel4_cold_short_probe") {
            cfg.panel4_cold_short_probe = v;
        }
        if let Some(v) = extract_u64_field(json, "bootstrap_ci") {
            cfg.bootstrap_ci = v;
        }
        cfg
    }
}

fn bit_len_i128(x: i128) -> u32 {
    let a = x.unsigned_abs();
    if a == 0 {
        0
    } else {
        128 - a.leading_zeros()
    }
}

fn bit_len_u64(x: u64) -> u32 {
    if x == 0 {
        0
    } else {
        64 - x.leading_zeros()
    }
}

fn json_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6},\"n\":{}}}",
        o.slope, o.intercept, o.r2, o.ci95_low, o.ci95_high, o.n
    )
}

/// Run the full 5-panel experiment and return a JSON report string.
pub fn run_full_experiment(cfg: &SeedsConfig) -> String {
    let t_start = Instant::now();

    // =========================================================================
    // PANEL 1: 24 curves (12 j=0 + 12 j=1728, 12b..22b), 24,000 points
    // =========================================================================
    let mut used_p1 = HashSet::new();
    let mut rng_j0_p1 = SplitMix64::new(cfg.panel1_curve_gen_j0);
    let mut rng_j1728_p1 = SplitMix64::new(cfg.panel1_curve_gen_j1728);
    let mut p1_j0_curves = Vec::with_capacity(12);
    for (idx, &bits) in cfg.panel1_bits_j0.iter().enumerate() {
        p1_j0_curves.push(generate_j0_curve(
            format!("p1_j0_{:02}_{}b", idx, bits),
            bits,
            &mut used_p1,
            &mut rng_j0_p1,
        ));
    }
    let mut p1_j1728_curves = Vec::with_capacity(12);
    for (idx, &bits) in cfg.panel1_bits_j1728.iter().enumerate() {
        p1_j1728_curves.push(generate_j1728_curve(
            format!("p1_j1728_{:02}_{}b", idx, bits),
            bits,
            &mut used_p1,
            &mut rng_j1728_p1,
        ));
    }

    let mut rng_p1 = SplitMix64::new(cfg.panel1_point_samples);
    let mut p1_j0_endo_ok = 0usize;
    let mut p1_j0_orbit_ok = 0usize;
    let mut p1_j1728_endo_ok = 0usize;
    let mut p1_j1728_orbit_ok = 0usize;
    let mut p1_det_ok = 0usize;
    let mut p1_babai_ok = 0usize;
    let mut p1_max_norm_sum = 0.0f64;
    let mut p1_bit_ratio_sum = 0.0f64;
    let mut p1_total_pts = 0usize;
    let mut p1_curve_rows = Vec::new();

    for spec in p1_j0_curves.iter().chain(p1_j1728_curves.iter()) {
        let lat = GlvLattice::reduce(spec.n, spec.endo_fn);
        let det_ok = lat.det.unsigned_abs() == u128::from(spec.n);
        if det_ok {
            p1_det_ok += 1;
        }
        let sqrt_n = (spec.n as f64).sqrt();
        let n_bits = bit_len_u64(spec.n) as f64;
        let endo_g = spec.apply_endo(spec.generator);
        let mut c_endo = 0usize;
        let mut c_orb = 0usize;
        let mut c_babai = 0usize;
        let mut c_norm_sum = 0.0f64;
        let mut c_bit_sum = 0.0f64;

        for _ in 0..cfg.panel1_points_per_curve {
            let k = rng_p1.gen_range(1, spec.n);
            let pt = spec.curve.scalar_mul(spec.generator, k);
            let endo_pt = spec.apply_endo(pt);
            let mul_pt = spec.curve.scalar_mul(pt, spec.endo_fn);
            if endo_pt == mul_pt {
                c_endo += 1;
            }
            // Exact automorphism orbit size
            let mut orbit = HashSet::new();
            let mut cur = pt;
            let ord = if spec.family == CurveFamily::J0 { 3 } else { 2 };
            for _ in 0..ord {
                orbit.insert(cur);
                orbit.insert(spec.curve.neg(cur));
                cur = spec.apply_endo(cur);
            }
            let expected_orb = if spec.family == CurveFamily::J0 { 6 } else { 4 };
            if orbit.len() == expected_orb {
                c_orb += 1;
            }
            // Exact 2D Gauss Babai decomposition & reconstruction
            let (k1, k2) = lat.decompose(k);
            let recon = spec.curve.add(
                spec.curve.signed_scalar_mul(spec.generator, k1),
                spec.curve.signed_scalar_mul(endo_g, k2),
            );
            if recon == pt {
                c_babai += 1;
            }
            let max_comp = k1.abs().max(k2.abs()) as f64;
            c_norm_sum += max_comp / sqrt_n;
            let comp_bits = bit_len_i128(k1).max(bit_len_i128(k2)) as f64;
            c_bit_sum += comp_bits / n_bits;
        }

        if spec.family == CurveFamily::J0 {
            p1_j0_endo_ok += c_endo;
            p1_j0_orbit_ok += c_orb;
        } else {
            p1_j1728_endo_ok += c_endo;
            p1_j1728_orbit_ok += c_orb;
        }
        p1_babai_ok += c_babai;
        p1_max_norm_sum += c_norm_sum;
        p1_bit_ratio_sum += c_bit_sum;
        p1_total_pts += cfg.panel1_points_per_curve;

        p1_curve_rows.push(format!(
            "{{\"id\":\"{}\",\"family\":\"{}\",\"bits\":{},\"p\":{},\"n\":{},\"cofactor\":{},\"aut\":{},\"det_ok\":{},\"endo_ok\":{},\"orbit_ok\":{},\"babai_ok\":{},\"mean_max_k_over_sqrt_n\":{:.4},\"mean_bit_ratio\":{:.4}}}",
            spec.id,
            spec.family.as_str(),
            spec.bits,
            spec.curve.p,
            spec.n,
            spec.cofactor,
            spec.aut_size,
            det_ok,
            c_endo,
            c_orb,
            c_babai,
            c_norm_sum / cfg.panel1_points_per_curve as f64,
            c_bit_sum / cfg.panel1_points_per_curve as f64
        ));
    }

    // =========================================================================
    // PANEL 2: Active Faulty Short-2D-GLV-Scalar Positive Control B (12 j=0 curves, 48 targets)
    // =========================================================================
    let mut rng_p2_t = SplitMix64::new(cfg.panel2_short_targets);
    let mut rng_p2_rho = SplitMix64::new(cfg.panel2_glv6_rho);
    let mut p2_bsgs_verified = 0usize;
    let mut p2_rho_verified = 0usize;
    let mut p2_log_n = Vec::new();
    let mut p2_log_bsgs = Vec::new();
    let mut p2_log_rho = Vec::new();
    let mut p2_bsgs_22b_sum = 0.0f64;
    let mut p2_rho_22b_sum = 0.0f64;
    let mut p2_22b_count = 0usize;
    let mut p2_curve_rows = Vec::new();

    for spec in &p1_j0_curves {
        let bound = iroot4_u64(spec.n).max(2);
        let span = 2 * bound + 1;
        let mut c_bsgs_ops = 0.0f64;
        let mut c_rho_ops = 0.0f64;
        let mut c_bsgs_ok = 0usize;
        let mut c_rho_ok = 0usize;
        for _ in 0..cfg.panel2_targets_per_curve {
            let (k1, k2) = loop {
                let a = i128::from(rng_p2_t.gen_range(0, span)) - i128::from(bound);
                let b = i128::from(rng_p2_t.gen_range(0, span)) - i128::from(bound);
                if a != 0 || b != 0 {
                    break (a, b);
                }
            };
            let k = (k1 + k2 * i128::from(spec.endo_fn)).rem_euclid(i128::from(spec.n)) as u64;
            let q = spec.curve.scalar_mul(spec.generator, k);

            let bres = bsgs_2d_glv(spec, q, bound);
            if bres.verified {
                p2_bsgs_verified += 1;
                c_bsgs_ok += 1;
            }
            let rres = pollard_rho_brent(spec, q, RhoMode::Glv6, rng_p2_rho.next_u64());
            if rres.verified {
                p2_rho_verified += 1;
                c_rho_ok += 1;
            }

            let ln = (spec.n as f64).log2();
            p2_log_n.push(ln);
            p2_log_bsgs.push((bres.ec_ops as f64).log2());
            p2_log_rho.push((rres.ec_ops as f64).log2());

            c_bsgs_ops += bres.ec_ops as f64;
            c_rho_ops += rres.ec_ops as f64;
            if spec.bits == 22 {
                p2_bsgs_22b_sum += bres.ec_ops as f64;
                p2_rho_22b_sum += rres.ec_ops as f64;
                p2_22b_count += 1;
            }
        }
        let m_bsgs = c_bsgs_ops / cfg.panel2_targets_per_curve as f64;
        let m_rho = c_rho_ops / cfg.panel2_targets_per_curve as f64;
        p2_curve_rows.push(format!(
            "{{\"id\":\"{}\",\"bits\":{},\"n\":{},\"bound\":{},\"bsgs_ok\":{},\"rho_ok\":{},\"mean_bsgs_ops\":{:.2},\"mean_glv6_rho_ops\":{:.2},\"speedup_vs_glv6\":{:.3}}}",
            spec.id,
            spec.bits,
            spec.n,
            bound,
            c_bsgs_ok,
            c_rho_ok,
            m_bsgs,
            m_rho,
            m_rho / m_bsgs.max(1.0)
        ));
    }

    let p2_bsgs_ols = fit_ols(&p2_log_n, &p2_log_bsgs);
    let p2_rho_ols = fit_ols(&p2_log_n, &p2_log_rho);
    let p2_speedup_22b = if p2_22b_count > 0 && p2_bsgs_22b_sum > 0.0 {
        p2_rho_22b_sum / p2_bsgs_22b_sum
    } else {
        0.0
    };

    // =========================================================================
    // PANEL 3: 28 Cold Prime-Order Curves (12b..18b: 10 j=0, 10 j=1728, 8 generic)
    // =========================================================================
    let mut used_p3 = HashSet::new();
    let mut rng_p3_j0 = SplitMix64::new(cfg.panel3_curve_gen_j0);
    let mut rng_p3_j1728 = SplitMix64::new(cfg.panel3_curve_gen_j1728);
    let mut rng_p3_gen = SplitMix64::new(cfg.panel3_curve_gen_generic);

    let mut p3_j0 = Vec::with_capacity(10);
    for (idx, &bits) in cfg.panel3_bits_j0.iter().enumerate() {
        p3_j0.push(generate_j0_curve(
            format!("p3_j0_{:02}_{}b", idx, bits),
            bits,
            &mut used_p3,
            &mut rng_p3_j0,
        ));
    }
    let mut p3_j1728 = Vec::with_capacity(10);
    for (idx, &bits) in cfg.panel3_bits_j1728.iter().enumerate() {
        p3_j1728.push(generate_j1728_curve(
            format!("p3_j1728_{:02}_{}b", idx, bits),
            bits,
            &mut used_p3,
            &mut rng_p3_j1728,
        ));
    }
    let mut p3_generic = Vec::with_capacity(8);
    for (idx, &bits) in cfg.panel3_bits_generic.iter().enumerate() {
        p3_generic.push(generate_generic_curve(
            format!("p3_gen_{:02}_{}b", idx, bits),
            bits,
            &mut used_p3,
            &mut rng_p3_gen,
        ));
    }

    // --- Panel 3A: Quotient-Rho Constant-Factor Speedup Ceiling ---
    let mut rng_p3a_t = SplitMix64::new(cfg.panel3a_targets);
    let mut rng_p3a_w = SplitMix64::new(cfg.panel3a_walks);
    let mut rng_p3a_cal = SplitMix64::new(cfg.panel3a_calib_walks);

    let mut p3a_primary_bare_ok = 0usize;
    let mut p3a_primary_neg2_ok = 0usize;
    let mut p3a_primary_glv4_ok = 0usize;
    let mut p3a_primary_glv6_ok = 0usize;
    let mut p3a_primary_generic_neg2_ok = 0usize;

    let mut log_n_bare = Vec::new();
    let mut log_s_bare = Vec::new();
    let mut log_n_neg2 = Vec::new();
    let mut log_s_neg2 = Vec::new();
    let mut log_n_glv4 = Vec::new();
    let mut log_s_glv4 = Vec::new();
    let mut log_n_glv6 = Vec::new();
    let mut log_s_glv6 = Vec::new();
    let mut log_n_gen_neg2 = Vec::new();
    let mut log_s_gen_neg2 = Vec::new();

    // Primary step ratios (normalized by sqrt(N) per curve)
    let mut p3a_j0_bare_norm = Vec::new();
    let mut p3a_j0_neg2_norm = Vec::new();
    let mut p3a_j0_glv6_norm = Vec::new();
    let mut p3a_j1728_bare_norm = Vec::new();
    let mut p3a_j1728_neg2_norm = Vec::new();
    let mut p3a_j1728_glv4_norm = Vec::new();
    let mut p3a_gen_bare_norm = Vec::new();
    let mut p3a_gen_neg2_norm = Vec::new();

    // High-precision 16-seed calibration ratios
    let mut cal_bare_ok = 0usize;
    let mut cal_neg2_ok = 0usize;
    let mut cal_glv4_ok = 0usize;
    let mut cal_glv6_ok = 0usize;
    let mut cal_j0_bare_n = Vec::new();
    let mut cal_j0_neg2_n = Vec::new();
    let mut cal_j0_glv6_n = Vec::new();
    let mut cal_j1728_bare_n = Vec::new();
    let mut cal_j1728_glv4_n = Vec::new();
    let mut cal_all_bare_n = Vec::new();
    let mut cal_all_neg2_n = Vec::new();
    let mut cal_log_n_bare = Vec::new();
    let mut cal_log_s_bare = Vec::new();
    let mut cal_log_n_neg2 = Vec::new();
    let mut cal_log_s_neg2 = Vec::new();
    let mut cal_log_n_glv4 = Vec::new();
    let mut cal_log_s_glv4 = Vec::new();
    let mut cal_log_n_glv6 = Vec::new();
    let mut cal_log_s_glv6 = Vec::new();
    let mut cal_log_n_gen_neg2 = Vec::new();
    let mut cal_log_s_gen_neg2 = Vec::new();
    let mut p3a_curve_rows = Vec::new();

    for spec in p3_j0.iter().chain(p3_j1728.iter()).chain(p3_generic.iter()) {
        let sqrt_n = (spec.n as f64).sqrt();
        let ln = (spec.n as f64).log2();
        let mut c_bare_steps = 0.0f64;
        let mut c_neg2_steps = 0.0f64;
        let mut c_aut_steps = 0.0f64;

        for _ in 0..cfg.panel3a_primary_seeds {
            let k = rng_p3a_t.gen_range(2, spec.n - 1);
            let q = spec.curve.scalar_mul(spec.generator, k);

            let r_bare = pollard_rho_brent(spec, q, RhoMode::Bare, rng_p3a_w.next_u64());
            if r_bare.verified {
                p3a_primary_bare_ok += 1;
            }
            log_n_bare.push(ln);
            log_s_bare.push((r_bare.steps as f64).log2());
            c_bare_steps += r_bare.steps as f64;

            let r_neg2 = pollard_rho_brent(spec, q, RhoMode::Neg2, rng_p3a_w.next_u64());
            if r_neg2.verified {
                p3a_primary_neg2_ok += 1;
            }
            log_n_neg2.push(ln);
            log_s_neg2.push((r_neg2.steps as f64).log2());
            c_neg2_steps += r_neg2.steps as f64;

            match spec.family {
                CurveFamily::J0 => {
                    let r_glv6 = pollard_rho_brent(spec, q, RhoMode::Glv6, rng_p3a_w.next_u64());
                    if r_glv6.verified {
                        p3a_primary_glv6_ok += 1;
                    }
                    log_n_glv6.push(ln);
                    log_s_glv6.push((r_glv6.steps as f64).log2());
                    c_aut_steps += r_glv6.steps as f64;
                    p3a_j0_bare_norm.push(r_bare.steps as f64 / sqrt_n);
                    p3a_j0_neg2_norm.push(r_neg2.steps as f64 / sqrt_n);
                    p3a_j0_glv6_norm.push(r_glv6.steps as f64 / sqrt_n);
                }
                CurveFamily::J1728 => {
                    let r_glv4 = pollard_rho_brent(spec, q, RhoMode::Glv4, rng_p3a_w.next_u64());
                    if r_glv4.verified {
                        p3a_primary_glv4_ok += 1;
                    }
                    log_n_glv4.push(ln);
                    log_s_glv4.push((r_glv4.steps as f64).log2());
                    c_aut_steps += r_glv4.steps as f64;
                    p3a_j1728_bare_norm.push(r_bare.steps as f64 / sqrt_n);
                    p3a_j1728_neg2_norm.push(r_neg2.steps as f64 / sqrt_n);
                    p3a_j1728_glv4_norm.push(r_glv4.steps as f64 / sqrt_n);
                }
                CurveFamily::Generic => {
                    if r_neg2.verified {
                        p3a_primary_generic_neg2_ok += 1;
                    }
                    log_n_gen_neg2.push(ln);
                    log_s_gen_neg2.push((r_neg2.steps as f64).log2());
                    c_aut_steps += r_neg2.steps as f64;
                    p3a_gen_bare_norm.push(r_bare.steps as f64 / sqrt_n);
                    p3a_gen_neg2_norm.push(r_neg2.steps as f64 / sqrt_n);
                }
            }
        }

        // 16-seed calibration sweep on same curve for tight ratio CIs
        let mut cal_b_sum = 0.0f64;
        let mut cal_n_sum = 0.0f64;
        let mut cal_a_sum = 0.0f64;
        for _ in 0..cfg.panel3a_calib_seeds {
            let k = rng_p3a_cal.gen_range(2, spec.n - 1);
            let q = spec.curve.scalar_mul(spec.generator, k);
            let rb = pollard_rho_brent(spec, q, RhoMode::Bare, rng_p3a_cal.next_u64());
            let rn = pollard_rho_brent(spec, q, RhoMode::Neg2, rng_p3a_cal.next_u64());
            if rb.verified {
                cal_bare_ok += 1;
            }
            if rn.verified {
                cal_neg2_ok += 1;
            }
            let bn = rb.steps as f64 / sqrt_n;
            let nn = rn.steps as f64 / sqrt_n;
            cal_all_bare_n.push(bn);
            cal_all_neg2_n.push(nn);
            cal_log_n_bare.push(ln);
            cal_log_s_bare.push((rb.steps as f64).log2());
            cal_log_n_neg2.push(ln);
            cal_log_s_neg2.push((rn.steps as f64).log2());
            cal_b_sum += rb.steps as f64;
            cal_n_sum += rn.steps as f64;
            match spec.family {
                CurveFamily::J0 => {
                    let rg = pollard_rho_brent(spec, q, RhoMode::Glv6, rng_p3a_cal.next_u64());
                    if rg.verified {
                        cal_glv6_ok += 1;
                    }
                    cal_j0_bare_n.push(bn);
                    cal_j0_neg2_n.push(nn);
                    cal_j0_glv6_n.push(rg.steps as f64 / sqrt_n);
                    cal_log_n_glv6.push(ln);
                    cal_log_s_glv6.push((rg.steps as f64).log2());
                    cal_a_sum += rg.steps as f64;
                }
                CurveFamily::J1728 => {
                    let rg = pollard_rho_brent(spec, q, RhoMode::Glv4, rng_p3a_cal.next_u64());
                    if rg.verified {
                        cal_glv4_ok += 1;
                    }
                    cal_j1728_bare_n.push(bn);
                    cal_j1728_glv4_n.push(rg.steps as f64 / sqrt_n);
                    cal_log_n_glv4.push(ln);
                    cal_log_s_glv4.push((rg.steps as f64).log2());
                    cal_a_sum += rg.steps as f64;
                }
                CurveFamily::Generic => {
                    cal_log_n_gen_neg2.push(ln);
                    cal_log_s_gen_neg2.push((rn.steps as f64).log2());
                    cal_a_sum += rn.steps as f64;
                }
            }
        }

        let ps = cfg.panel3a_primary_seeds as f64;
        let cs = cfg.panel3a_calib_seeds as f64;
        p3a_curve_rows.push(format!(
            "{{\"id\":\"{}\",\"family\":\"{}\",\"bits\":{},\"n\":{},\"aut\":{},\"primary_bare_steps\":{:.2},\"primary_neg2_steps\":{:.2},\"primary_max_aut_steps\":{:.2},\"calib_bare_steps\":{:.2},\"calib_neg2_steps\":{:.2},\"calib_max_aut_steps\":{:.2},\"calib_ratio_bare_over_aut\":{:.4}}}",
            spec.id,
            spec.family.as_str(),
            spec.bits,
            spec.n,
            spec.aut_size,
            c_bare_steps / ps,
            c_neg2_steps / ps,
            c_aut_steps / ps,
            cal_b_sum / cs,
            cal_n_sum / cs,
            cal_a_sum / cs,
            cal_b_sum / cal_a_sum.max(1.0)
        ));
    }

    let mean = |v: &[f64]| v.iter().sum::<f64>() / (v.len().max(1) as f64);

    let ols_bare = fit_ols(&log_n_bare, &log_s_bare);
    let ols_neg2 = fit_ols(&log_n_neg2, &log_s_neg2);
    let ols_glv4 = fit_ols(&log_n_glv4, &log_s_glv4);
    let ols_glv6 = fit_ols(&log_n_glv6, &log_s_glv6);
    let ols_gen_neg2 = fit_ols(&log_n_gen_neg2, &log_s_gen_neg2);
    let cal_ols_bare = fit_ols(&cal_log_n_bare, &cal_log_s_bare);
    let cal_ols_neg2 = fit_ols(&cal_log_n_neg2, &cal_log_s_neg2);
    let cal_ols_glv4 = fit_ols(&cal_log_n_glv4, &cal_log_s_glv4);
    let cal_ols_glv6 = fit_ols(&cal_log_n_glv6, &cal_log_s_glv6);
    let cal_ols_gen_neg2 = fit_ols(&cal_log_n_gen_neg2, &cal_log_s_gen_neg2);

    let prim_bare_over_neg2 =
        (p3a_j0_bare_norm.iter().chain(&p3a_j1728_bare_norm).chain(&p3a_gen_bare_norm).sum::<f64>())
            / (p3a_j0_neg2_norm.iter().chain(&p3a_j1728_neg2_norm).chain(&p3a_gen_neg2_norm).sum::<f64>());
    let prim_bare_over_glv4 = mean(&p3a_j1728_bare_norm) / mean(&p3a_j1728_glv4_norm);
    let prim_bare_over_glv6 = mean(&p3a_j0_bare_norm) / mean(&p3a_j0_glv6_norm);
    let prim_neg2_over_glv6 = mean(&p3a_j0_neg2_norm) / mean(&p3a_j0_glv6_norm);

    let cal_bare_over_neg2 = mean(&cal_all_bare_n) / mean(&cal_all_neg2_n);
    let cal_bare_over_glv4 = mean(&cal_j1728_bare_n) / mean(&cal_j1728_glv4_n);
    let cal_bare_over_glv6 = mean(&cal_j0_bare_n) / mean(&cal_j0_glv6_n);
    let cal_neg2_over_glv6 = mean(&cal_j0_neg2_n) / mean(&cal_j0_glv6_n);
    let cal_glv6_bits_saved = cal_bare_over_glv6.log2();

    // --- Panel 3B: 2D GLV Area-Conservation Wall on 20,000 Cold Scalars ---
    let mut rng_p3b = SplitMix64::new(cfg.panel3b_cold_scalars);
    let mut p3b_total = 0usize;
    let mut p3b_max_k_over_sqrt_n_sum = 0.0f64;
    let mut p3b_max_k_over_sqrt_n_sq = 0.0f64;
    let mut p3b_area_over_n_sum = 0.0f64;
    let mut p3b_short_hits = 0usize;
    let mut p3b_expected_short_hits = 0.0f64;
    let mut p3b_scores_xq = Vec::with_capacity(20_000);
    let mut p3b_scores_xor = Vec::with_capacity(20_000);
    let mut p3b_labels_sign = Vec::with_capacity(20_000);
    let mut p3b_labels_lsb = Vec::with_capacity(20_000);
    let mut p3b_mi_x = Vec::with_capacity(20_000);
    let mut p3b_mi_y = Vec::with_capacity(20_000);

    for spec in p3_j0.iter().chain(p3_j1728.iter()) {
        let lat = GlvLattice::reduce(spec.n, spec.endo_fn);
        let sqrt_n = (spec.n as f64).sqrt();
        let n_f = spec.n as f64;
        let bound = iroot4_u64(spec.n) as i128;
        let box_cnt = ((2 * bound + 1) * (2 * bound + 1) - 1) as f64;
        p3b_expected_short_hits +=
            (cfg.panel3b_scalars_per_curve as f64) * (box_cnt / (spec.n as f64 - 1.0));

        for _ in 0..cfg.panel3b_scalars_per_curve {
            let k = rng_p3b.gen_range(1, spec.n);
            let (k1, k2) = lat.decompose(k);
            let max_c = k1.abs().max(k2.abs());
            let r = (max_c as f64) / sqrt_n;
            p3b_max_k_over_sqrt_n_sum += r;
            p3b_max_k_over_sqrt_n_sq += r * r;
            p3b_area_over_n_sum += ((k1.abs() * k2.abs()) as f64) / n_f;
            if max_c <= bound {
                p3b_short_hits += 1;
            }
            let q = spec.curve.scalar_mul(spec.generator, k);
            let phi_q = spec.apply_endo(q);
            let (xq, xpq) = match (q, phi_q) {
                (Point::Affine(x1, _), Point::Affine(x2, _)) => (x1, x2),
                _ => (0, 0),
            };
            let norm_x = (xq as f64) / (spec.curve.p as f64);
            let norm_xor = ((xq ^ xpq) as f64) / (spec.curve.p as f64);
            p3b_scores_xq.push(norm_x);
            p3b_scores_xor.push(norm_xor);
            let sign_bit = k1 >= 0;
            let lsb_bit = (k1.unsigned_abs() & 1) == 1;
            p3b_labels_sign.push(sign_bit);
            p3b_labels_lsb.push(lsb_bit);

            let bx = (((u128::from(xq) * (cfg.panel3b_mi_bins as u128)) / u128::from(spec.curve.p))
                as usize)
                .min(cfg.panel3b_mi_bins - 1);
            let bxp = (((u128::from(xpq) * 4u128) / u128::from(spec.curve.p)) as usize).min(3);
            p3b_mi_x.push(bx * 4 + bxp);
            p3b_mi_y.push((usize::from(sign_bit) << 1) | usize::from(lsb_bit));
            p3b_total += 1;
        }
    }

    let p3b_mean_ratio = p3b_max_k_over_sqrt_n_sum / (p3b_total as f64);
    let p3b_std_ratio = (p3b_max_k_over_sqrt_n_sq / (p3b_total as f64) - p3b_mean_ratio * p3b_mean_ratio)
        .max(0.0)
        .sqrt();
    let p3b_mean_area_over_n = p3b_area_over_n_sum / (p3b_total as f64);
    let p3b_short_z = (p3b_short_hits as f64 - p3b_expected_short_hits)
        / p3b_expected_short_hits.max(1.0).sqrt();
    let p3b_auc_sign = roc_auc(&p3b_scores_xq, &p3b_labels_sign);
    let p3b_auc_lsb = roc_auc(&p3b_scores_xor, &p3b_labels_lsb);
    let p3b_mi_bc = mutual_info_miller_madow(&p3b_mi_x, &p3b_mi_y, cfg.panel3b_mi_bins * 4, 4);

    // --- Panel 3C: Generic `j not in {0, 1728}` Zero-Extra-Automorphism Wall ---
    let mut p3c_aut2_count = 0usize;
    let mut p3c_extra_aut_total = 0usize;
    let mut p3c_delta_ratio_sum = 0.0f64;
    let mut p3c_rows = Vec::new();
    for spec in &p3_generic {
        let p = spec.curve.p;
        let a = spec.curve.a;
        let b = spec.curve.b;
        let mut aut_roots = 0usize;
        for u in 1..p {
            let u2 = mod_mul(u, u, p);
            let u4 = mod_mul(u2, u2, p);
            let u6 = mod_mul(u4, u2, p);
            if mod_mul(u4, a, p) == a && mod_mul(u6, b, p) == b {
                aut_roots += 1;
            }
        }
        if aut_roots == 2 {
            p3c_aut2_count += 1;
        }
        p3c_extra_aut_total += aut_roots.saturating_sub(2);
        let t = i128::from(p) + 1 - i128::from(spec.n);
        let abs_delta = (4 * i128::from(p) - t * t).unsigned_abs() as u64;
        let delta_over_p = (abs_delta as f64) / (p as f64);
        let (_v, dk) = squarefree_part(abs_delta);
        p3c_delta_ratio_sum += delta_over_p;
        p3c_rows.push(format!(
            "{{\"id\":\"{}\",\"bits\":{},\"p\":{},\"n\":{},\"aut_size\":{},\"trace\":{},\"abs_delta_pi\":{},\"delta_over_p\":{:.4},\"abs_dk_squarefree\":{}}}",
            spec.id, spec.bits, p, spec.n, aut_roots, t, abs_delta, delta_over_p, dk
        ));
    }
    let p3c_mean_delta_over_p = p3c_delta_ratio_sum / (p3_generic.len() as f64);

    // =========================================================================
    // PANEL 4: Cold Short-Box Probe (20 cold j=0/j=1728 curves) & E2E Table + secp256k1
    // =========================================================================
    let mut rng_p4 = SplitMix64::new(cfg.panel4_cold_short_probe);
    let mut p4_cold_probe_solved = 0usize;
    let mut p4_cold_probe_total = 0usize;
    let mut p4_cold_probe_ops_sum = 0u64;
    let mut p4_cold_probe_expected_random = 0.0f64;
    for spec in p3_j0.iter().chain(p3_j1728.iter()) {
        let k = rng_p4.gen_range(1, spec.n);
        let q = spec.curve.scalar_mul(spec.generator, k);
        let bound = iroot4_u64(spec.n).max(2);
        let box_cnt = ((2 * bound + 1) * (2 * bound + 1) - 1) as f64;
        p4_cold_probe_expected_random += box_cnt / (spec.n as f64 - 1.0);
        let res = bsgs_2d_glv(spec, q, bound);
        p4_cold_probe_total += 1;
        p4_cold_probe_ops_sum += res.ec_ops;
        if res.found && res.verified {
            p4_cold_probe_solved += 1;
        }
    }

    let secp = verify_secp256k1();
    let wall_s = t_start.elapsed().as_secs_f64();

    format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-AUTOMORPHISM-GLV-GLS-ENDOMORPHISM-SPEEDUP-BOUND-20261225\",\n",
            "  \"experiment_id\": \"EXP-PGLV-001\",\n",
            "  \"wall_s\": {:.6},\n",
            "  \"panel1\": {{\n",
            "    \"curves_total\": 24,\n",
            "    \"j0_curves\": 12,\n",
            "    \"j1728_curves\": 12,\n",
            "    \"points_total\": {},\n",
            "    \"j0_endo_verified\": {},\n",
            "    \"j0_orbit6_verified\": {},\n",
            "    \"j1728_endo_verified\": {},\n",
            "    \"j1728_orbit4_verified\": {},\n",
            "    \"gauss_det_verified\": {},\n",
            "    \"babai_recon_verified\": {},\n",
            "    \"mean_max_k_over_sqrt_n\": {:.6},\n",
            "    \"mean_scalar_bit_ratio\": {:.6},\n",
            "    \"curves\": [{}]\n",
            "  }},\n",
            "  \"panel2\": {{\n",
            "    \"curves_total\": 12,\n",
            "    \"targets_total\": 48,\n",
            "    \"bsgs_2d_verified\": {},\n",
            "    \"glv6_rho_verified\": {},\n",
            "    \"bsgs_2d_ols\": {},\n",
            "    \"glv6_rho_ols\": {},\n",
            "    \"speedup_22b_vs_glv6\": {:.4},\n",
            "    \"curves\": [{}]\n",
            "  }},\n",
            "  \"panel3a\": {{\n",
            "    \"curves_total\": 28,\n",
            "    \"primary_bare_verified\": {},\n",
            "    \"primary_neg2_verified\": {},\n",
            "    \"primary_glv4_verified\": {},\n",
            "    \"primary_glv6_verified\": {},\n",
            "    \"primary_generic_neg2_verified\": {},\n",
            "    \"calib_bare_verified\": {},\n",
            "    \"calib_neg2_verified\": {},\n",
            "    \"calib_glv4_verified\": {},\n",
            "    \"calib_glv6_verified\": {},\n",
            "    \"ols_bare\": {},\n",
            "    \"ols_neg2\": {},\n",
            "    \"ols_glv4\": {},\n",
            "    \"ols_glv6\": {},\n",
            "    \"ols_generic_neg2\": {},\n",
            "    \"calib_ols_bare\": {},\n",
            "    \"calib_ols_neg2\": {},\n",
            "    \"calib_ols_glv4\": {},\n",
            "    \"calib_ols_glv6\": {},\n",
            "    \"calib_ols_generic_neg2\": {},\n",
            "    \"primary_ratio_bare_over_neg2\": {:.6},\n",
            "    \"primary_ratio_bare_over_glv4\": {:.6},\n",
            "    \"primary_ratio_bare_over_glv6\": {:.6},\n",
            "    \"primary_ratio_neg2_over_glv6\": {:.6},\n",
            "    \"calib_ratio_bare_over_neg2\": {:.6},\n",
            "    \"calib_ratio_bare_over_glv4\": {:.6},\n",
            "    \"calib_ratio_bare_over_glv6\": {:.6},\n",
            "    \"calib_ratio_neg2_over_glv6\": {:.6},\n",
            "    \"calib_glv6_bits_saved_vs_bare\": {:.6},\n",
            "    \"curves\": [{}]\n",
            "  }},\n",
            "  \"panel3b\": {{\n",
            "    \"cold_scalars_total\": {},\n",
            "    \"mean_max_k_over_sqrt_n\": {:.6},\n",
            "    \"std_max_k_over_sqrt_n\": {:.6},\n",
            "    \"mean_k1_k2_area_over_n\": {:.6},\n",
            "    \"short_box_hits\": {},\n",
            "    \"short_box_expected_random\": {:.4},\n",
            "    \"short_box_z_score\": {:.4},\n",
            "    \"auc_xq_vs_sign_k1\": {:.6},\n",
            "    \"auc_xor_vs_lsb_k1\": {:.6},\n",
            "    \"mi_bc_bits\": {:.6}\n",
            "  }},\n",
            "  \"panel3c\": {{\n",
            "    \"generic_curves_total\": 8,\n",
            "    \"exact_aut2_curves\": {},\n",
            "    \"extra_automorphisms_found\": {},\n",
            "    \"mean_abs_delta_pi_over_p\": {:.6},\n",
            "    \"curves\": [{}]\n",
            "  }},\n",
            "  \"panel4\": {{\n",
            "    \"biased_glv_2d_box_bsgs_verified\": {},\n",
            "    \"j0_glv6_equivalence_rho_verified\": {},\n",
            "    \"j1728_glv4_equivalence_rho_verified\": {},\n",
            "    \"generic_neg2_rho_verified\": {},\n",
            "    \"cold_glv_short_box_probe_total\": {},\n",
            "    \"cold_glv_short_box_probe_solved\": {},\n",
            "    \"cold_glv_short_box_probe_expected_random\": {:.4},\n",
            "    \"cold_glv_short_box_probe_mean_ops\": {:.2},\n",
            "    \"secp256k1\": {{\n",
            "      \"g_on_curve\": {},\n",
            "      \"beta_poly_zero\": {},\n",
            "      \"lambda_poly_zero\": {},\n",
            "      \"phi_g_eq_lambda_g\": {},\n",
            "      \"bare_rho_bits\": {:.4},\n",
            "      \"neg2_rho_bits\": {:.4},\n",
            "      \"glv6_rho_bits\": {:.4},\n",
            "      \"glv6_bits_saved_vs_bare\": {:.4},\n",
            "      \"glv6_bits_saved_vs_neg2\": {:.4}\n",
            "    }}\n",
            "  }}\n",
            "}}\n"
        ),
        wall_s,
        p1_total_pts,
        p1_j0_endo_ok,
        p1_j0_orbit_ok,
        p1_j1728_endo_ok,
        p1_j1728_orbit_ok,
        p1_det_ok,
        p1_babai_ok,
        p1_max_norm_sum / p1_total_pts as f64,
        p1_bit_ratio_sum / p1_total_pts as f64,
        p1_curve_rows.join(","),
        p2_bsgs_verified,
        p2_rho_verified,
        json_ols(&p2_bsgs_ols),
        json_ols(&p2_rho_ols),
        p2_speedup_22b,
        p2_curve_rows.join(","),
        p3a_primary_bare_ok,
        p3a_primary_neg2_ok,
        p3a_primary_glv4_ok,
        p3a_primary_glv6_ok,
        p3a_primary_generic_neg2_ok,
        cal_bare_ok,
        cal_neg2_ok,
        cal_glv4_ok,
        cal_glv6_ok,
        json_ols(&ols_bare),
        json_ols(&ols_neg2),
        json_ols(&ols_glv4),
        json_ols(&ols_glv6),
        json_ols(&ols_gen_neg2),
        json_ols(&cal_ols_bare),
        json_ols(&cal_ols_neg2),
        json_ols(&cal_ols_glv4),
        json_ols(&cal_ols_glv6),
        json_ols(&cal_ols_gen_neg2),
        prim_bare_over_neg2,
        prim_bare_over_glv4,
        prim_bare_over_glv6,
        prim_neg2_over_glv6,
        cal_bare_over_neg2,
        cal_bare_over_glv4,
        cal_bare_over_glv6,
        cal_neg2_over_glv6,
        cal_glv6_bits_saved,
        p3a_curve_rows.join(","),
        p3b_total,
        p3b_mean_ratio,
        p3b_std_ratio,
        p3b_mean_area_over_n,
        p3b_short_hits,
        p3b_expected_short_hits,
        p3b_short_z,
        p3b_auc_sign,
        p3b_auc_lsb,
        p3b_mi_bc,
        p3c_aut2_count,
        p3c_extra_aut_total,
        p3c_mean_delta_over_p,
        p3c_rows.join(","),
        p2_bsgs_verified,
        p3a_primary_glv6_ok,
        p3a_primary_glv4_ok,
        p3a_primary_generic_neg2_ok,
        p4_cold_probe_total,
        p4_cold_probe_solved,
        p4_cold_probe_expected_random,
        p4_cold_probe_ops_sum as f64 / p4_cold_probe_total.max(1) as f64,
        secp.g_on_curve,
        secp.beta_poly_zero,
        secp.lambda_poly_zero,
        secp.phi_g_eq_lambda_g,
        secp.bare_rho_bits,
        secp.neg2_rho_bits,
        secp.glv6_rho_bits,
        secp.glv6_bits_saved_vs_bare,
        secp.glv6_bits_saved_vs_neg2,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_secp256k1_exact_glv_identity() {
        let cert = verify_secp256k1();
        assert!(cert.g_on_curve, "secp256k1 G must lie on y^2 = x^3 + 7");
        assert!(cert.beta_poly_zero, "beta^2 + beta + 1 == 0 mod p");
        assert!(cert.lambda_poly_zero, "lambda^2 + lambda + 1 == 0 mod N");
        assert!(cert.phi_g_eq_lambda_g, "phi(G) == [lambda]G on secp256k1");
        assert!((cert.glv6_bits_saved_vs_bare - 1.2925).abs() < 0.001);
        assert!((cert.glv6_bits_saved_vs_neg2 - 0.7925).abs() < 0.001);
    }

    #[test]
    fn test_j0_and_j1728_glv_and_gauss_decomposition() {
        let mut used = HashSet::new();
        let mut rng = SplitMix64::new(42);
        let c0 = generate_j0_curve("t_j0".to_string(), 14, &mut used, &mut rng);
        assert_eq!(c0.cofactor, 1);
        assert_eq!(c0.aut_size, 6);
        let lat0 = GlvLattice::reduce(c0.n, c0.endo_fn);
        assert_eq!(lat0.det.unsigned_abs(), u128::from(c0.n));
        for k in [1u64, 7, 137, c0.n - 1] {
            let p = c0.curve.scalar_mul(c0.generator, k);
            assert_eq!(c0.apply_endo(p), c0.curve.scalar_mul(p, c0.endo_fn));
            let (k1, k2) = lat0.decompose(k);
            let recon = c0.curve.add(
                c0.curve.signed_scalar_mul(c0.generator, k1),
                c0.curve.signed_scalar_mul(c0.apply_endo(c0.generator), k2),
            );
            assert_eq!(recon, p);
        }

        let c1 = generate_j1728_curve("t_j1728".to_string(), 14, &mut used, &mut rng);
        assert_eq!(c1.cofactor, 2);
        assert_eq!(c1.aut_size, 4);
        assert!(c1.curve.is_on_curve(Point::Affine(0, 0)));
        let lat1 = GlvLattice::reduce(c1.n, c1.endo_fn);
        assert_eq!(lat1.det.unsigned_abs(), u128::from(c1.n));
        for k in [1u64, 19, 513, c1.n - 1] {
            let p = c1.curve.scalar_mul(c1.generator, k);
            assert_eq!(c1.apply_endo(p), c1.curve.scalar_mul(p, c1.endo_fn));
            let (k1, k2) = lat1.decompose(k);
            let recon = c1.curve.add(
                c1.curve.signed_scalar_mul(c1.generator, k1),
                c1.curve.signed_scalar_mul(c1.apply_endo(c1.generator), k2),
            );
            assert_eq!(recon, p);
        }
    }

    #[test]
    fn test_short_2d_bsgs_and_quotient_rho() {
        let mut used = HashSet::new();
        let mut rng = SplitMix64::new(99);
        let c0 = generate_j0_curve("t_j0_rho".to_string(), 14, &mut used, &mut rng);
        let bound = iroot4_u64(c0.n);
        let k1 = (bound as i128) - 1;
        let k2 = -(bound as i128) + 2;
        let k = (k1 + k2 * i128::from(c0.endo_fn)).rem_euclid(i128::from(c0.n)) as u64;
        let q = c0.curve.scalar_mul(c0.generator, k);

        let bres = bsgs_2d_glv(&c0, q, bound);
        assert!(bres.found && bres.verified);
        assert_eq!(bres.k_rec, k);

        for mode in [RhoMode::Bare, RhoMode::Neg2, RhoMode::Glv6] {
            let rres = pollard_rho_brent(&c0, q, mode, 12345);
            assert!(rres.verified);
            assert_eq!(rres.k_rec, k);
        }

        let c1 = generate_j1728_curve("t_j1728_rho".to_string(), 14, &mut used, &mut rng);
        let k17 = 1234u64 % c1.n;
        let q17 = c1.curve.scalar_mul(c1.generator, k17);
        for mode in [RhoMode::Bare, RhoMode::Neg2, RhoMode::Glv4] {
            let rres = pollard_rho_brent(&c1, q17, mode, 54321);
            assert!(rres.verified);
            assert_eq!(rres.k_rec, k17);
        }
    }

    #[test]
    fn test_generic_curve_aut_size_2() {
        let mut used = HashSet::new();
        let mut rng = SplitMix64::new(777);
        let cg = generate_generic_curve("t_gen".to_string(), 12, &mut used, &mut rng);
        let mut roots = 0usize;
        for u in 1..cg.curve.p {
            let u2 = mod_mul(u, u, cg.curve.p);
            let u4 = mod_mul(u2, u2, cg.curve.p);
            let u6 = mod_mul(u4, u2, cg.curve.p);
            if mod_mul(u4, cg.curve.a, cg.curve.p) == cg.curve.a
                && mod_mul(u6, cg.curve.b, cg.curve.p) == cg.curve.b
            {
                roots += 1;
            }
        }
        assert_eq!(roots, 2);
    }
}
