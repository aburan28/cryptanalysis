#![forbid(unsafe_code)]

use crate::prng::SplitMix64;
use std::collections::HashMap;

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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
    for &a_raw in &witnesses {
        let a = a_raw % n;
        if a == 0 {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

pub fn legendre(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        return Some(pow_mod(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

pub fn factorize_u64(mut n: u64) -> Vec<u64> {
    let mut factors = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            factors.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        factors.push(n);
    }
    factors
}

pub fn primitive_root(p: u64) -> u64 {
    let phi = p - 1;
    let pf = factorize_u64(phi);
    for g in 2..p {
        let mut ok = true;
        for &q in &pf {
            if pow_mod(g, phi / q, p) == 1 {
                ok = false;
                break;
            }
        }
        if ok {
            return g;
        }
    }
    unreachable!("prime has primitive root")
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct JacPoint {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

impl JacPoint {
    pub const INF: Self = Self { x: 0, y: 1, z: 0 };

    #[inline]
    pub fn from_affine(pt: Point) -> Self {
        match pt {
            Point::Inf => Self::INF,
            Point::Affine(x, y) => Self { x, y, z: 1 },
        }
    }
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: Point,
    pub bits: u32,
    pub family: String,
}

impl Curve {
    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let lam = mul_mod(num, inv_mod(den, p).unwrap(), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let lam = mul_mod(num, inv_mod(den, p).unwrap(), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    #[inline]
    pub fn jac_dbl(&self, q: JacPoint) -> JacPoint {
        if q.z == 0 || q.y == 0 {
            return JacPoint::INF;
        }
        let p = self.p;
        let xx = mul_mod(q.x, q.x, p);
        let yy = mul_mod(q.y, q.y, p);
        let yyyy = mul_mod(yy, yy, p);
        let zz = mul_mod(q.z, q.z, p);
        let s = mul_mod(4, mul_mod(q.x, yy, p), p);
        let m = add_mod(
            mul_mod(3, xx, p),
            mul_mod(self.a, mul_mod(zz, zz, p), p),
            p,
        );
        let x3 = sub_mod(mul_mod(m, m, p), add_mod(s, s, p), p);
        let y3 = sub_mod(
            mul_mod(m, sub_mod(s, x3, p), p),
            mul_mod(8, yyyy, p),
            p,
        );
        let z3 = mul_mod(2, mul_mod(q.y, q.z, p), p);
        JacPoint { x: x3, y: y3, z: z3 }
    }

    /// Mixed addition: Jacobian Q + Affine (ax, ay)
    #[inline]
    pub fn jac_add_mixed(&self, q: JacPoint, ax: u64, ay: u64) -> JacPoint {
        if q.z == 0 {
            return JacPoint { x: ax, y: ay, z: 1 };
        }
        let p = self.p;
        let z1z1 = mul_mod(q.z, q.z, p);
        let u2 = mul_mod(ax, z1z1, p);
        let s2 = mul_mod(ay, mul_mod(q.z, z1z1, p), p);
        if q.x == u2 {
            if q.y == s2 {
                return self.jac_dbl(q);
            } else {
                return JacPoint::INF;
            }
        }
        let h = sub_mod(u2, q.x, p);
        let hh = mul_mod(h, h, p);
        let hhh = mul_mod(h, hh, p);
        let r = sub_mod(s2, q.y, p);
        let v = mul_mod(q.x, hh, p);
        let x3 = sub_mod(sub_mod(mul_mod(r, r, p), hhh, p), add_mod(v, v, p), p);
        let y3 = sub_mod(mul_mod(r, sub_mod(v, x3, p), p), mul_mod(q.y, hhh, p), p);
        let z3 = mul_mod(q.z, h, p);
        JacPoint { x: x3, y: y3, z: z3 }
    }

    pub fn jac_to_affine(&self, q: JacPoint) -> Point {
        if q.z == 0 {
            return Point::Inf;
        }
        let p = self.p;
        let zi = inv_mod(q.z, p).unwrap();
        let zi2 = mul_mod(zi, zi, p);
        let zi3 = mul_mod(zi2, zi, p);
        Point::Affine(mul_mod(q.x, zi2, p), mul_mod(q.y, zi3, p))
    }

    /// Batch extract affine x-coordinates from Jacobian points via Montgomery's trick
    pub fn jac_batch_x(&self, pts: &[JacPoint], out_x: &mut Vec<u64>) {
        let p = self.p;
        out_x.clear();
        out_x.resize(pts.len(), 0);
        let mut prod = Vec::with_capacity(pts.len());
        let mut acc = 1u64;
        for pt in pts {
            if pt.z == 0 {
                prod.push(acc);
            } else {
                acc = mul_mod(acc, pt.z, p);
                prod.push(acc);
            }
        }
        let mut inv_acc = inv_mod(acc, p).unwrap();
        for i in (0..pts.len()).rev() {
            if pts[i].z == 0 {
                out_x[i] = 0;
            } else {
                let prev = if i == 0 { 1 } else { prod[i - 1] };
                let zi = mul_mod(inv_acc, prev, p);
                inv_acc = mul_mod(inv_acc, pts[i].z, p);
                let zi2 = mul_mod(zi, zi, p);
                out_x[i] = mul_mod(pts[i].x, zi2, p);
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, pt: Point) -> Point {
        let mut acc = JacPoint::INF;
        let mut base = match pt {
            Point::Inf => return Point::Inf,
            Point::Affine(x, y) => JacPoint { x, y, z: 1 },
        };
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.jac_add(acc, base);
            }
            base = self.jac_dbl(base);
            k >>= 1;
        }
        self.jac_to_affine(acc)
    }

    #[inline]
    pub fn jac_add(&self, p1: JacPoint, p2: JacPoint) -> JacPoint {
        if p1.z == 0 {
            return p2;
        }
        if p2.z == 0 {
            return p1;
        }
        let p = self.p;
        let z1z1 = mul_mod(p1.z, p1.z, p);
        let z2z2 = mul_mod(p2.z, p2.z, p);
        let u1 = mul_mod(p1.x, z2z2, p);
        let u2 = mul_mod(p2.x, z1z1, p);
        let s1 = mul_mod(p1.y, mul_mod(p2.z, z2z2, p), p);
        let s2 = mul_mod(p2.y, mul_mod(p1.z, z1z1, p), p);
        if u1 == u2 {
            if s1 == s2 {
                return self.jac_dbl(p1);
            } else {
                return JacPoint::INF;
            }
        }
        let h = sub_mod(u2, u1, p);
        let hh = mul_mod(h, h, p);
        let hhh = mul_mod(h, hh, p);
        let r = sub_mod(s2, s1, p);
        let v = mul_mod(u1, hh, p);
        let x3 = sub_mod(sub_mod(mul_mod(r, r, p), hhh, p), add_mod(v, v, p), p);
        let y3 = sub_mod(mul_mod(r, sub_mod(v, x3, p), p), mul_mod(s1, hhh, p), p);
        let z3 = mul_mod(mul_mod(p1.z, p2.z, p), h, p);
        JacPoint { x: x3, y: y3, z: z3 }
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.next_range(self.p);
            let rhs = add_mod(
                add_mod(mul_mod(mul_mod(x, x, self.p), x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod(rhs, self.p) {
                let y = if (rng.next_u64() & 1) == 1 && y != 0 {
                    self.p - y
                } else {
                    y
                };
                return Point::Affine(x, y);
            }
        }
    }
}

pub fn count_points_legendre(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = (p as i64) + 1;
    for x in 0..p {
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        sum += legendre(rhs, p) as i64;
    }
    sum as u64
}

/// Fast Hasse-interval BSGS point-count for b <= 30 (checks candidate prime order)
pub fn count_points_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<u64> {
    if p <= (1u64 << 18) {
        return Some(count_points_legendre(p, a, b));
    }
    let tmp = Curve {
        p,
        a,
        b,
        order: 0,
        g: Point::Inf,
        bits: 64 - p.leading_zeros(),
        family: String::new(),
    };
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let m = ((2.0 * bound as f64).sqrt()).ceil() as u64 + 1;
    let low = (p + 1).saturating_sub(bound);
    let high = p + 1 + bound;

    // Intersect candidate orders across 3 random points
    let mut candidates: Option<Vec<u64>> = None;
    for _ in 0..3 {
        let pt = tmp.random_point(rng);
        if pt == Point::Inf {
            continue;
        }
        let mut baby = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::Inf;
        for j in 0..m {
            baby.entry(cur).or_insert(j);
            cur = tmp.add(cur, pt);
        }
        let giant_step = tmp.scalar_mul(m, pt);
        let mut gcur = tmp.scalar_mul(low, pt);
        let mut found = Vec::new();
        let steps = (high - low) / m + 2;
        for i in 0..=steps {
            let neg_g = tmp.neg(gcur);
            if let Some(&j) = baby.get(&neg_g) {
                let ord = low + i * m + j;
                if ord >= low && ord <= high {
                    found.push(ord);
                }
            }
            gcur = tmp.add(gcur, giant_step);
        }
        candidates = match candidates {
            None => Some(found),
            Some(prev) => Some(prev.into_iter().filter(|x| found.contains(x)).collect()),
        };
        if let Some(ref c) = candidates {
            if c.len() == 1 {
                return Some(c[0]);
            }
        }
    }
    candidates.and_then(|c| if c.len() == 1 { Some(c[0]) } else { None })
}

pub fn random_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = lo;
    loop {
        let cand = (lo + rng.next_range(span)) | 1;
        if cand >= 11 && is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn generate_curve(bits: u32, family: &str, rng: &mut SplitMix64) -> Curve {
    loop {
        let p = random_prime_bits(bits, rng);
        if family == "j0" && p % 3 != 1 {
            continue;
        }
        if family == "j1728" && p % 4 != 1 {
            continue;
        }
        for _attempt in 0..48 {
            let (a, b) = match family {
                "j0" => (0u64, 1 + rng.next_range(p - 1)),
                "j1728" => (1 + rng.next_range(p - 1), 0u64),
                _ => (1 + rng.next_range(p - 1), 1 + rng.next_range(p - 1)),
            };
            let disc = add_mod(
                mul_mod(4, mul_mod(mul_mod(a, a, p), a, p), p),
                mul_mod(27, mul_mod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let total = match count_points_bsgs(p, a, b, rng) {
                Some(t) => t,
                None => continue,
            };
            let (order, cofactor) = if family == "j1728" {
                if total.is_multiple_of(2) && is_prime_u64(total / 2) {
                    (total / 2, 2)
                } else {
                    continue;
                }
            } else if is_prime_u64(total) && total != p {
                (total, 1)
            } else {
                continue;
            };
            let mut curve = Curve {
                p,
                a,
                b,
                order,
                g: Point::Inf,
                bits,
                family: family.to_string(),
            };
            for _ in 0..32 {
                let raw = curve.random_point(rng);
                let g = curve.scalar_mul(cofactor, raw);
                if g != Point::Inf && curve.scalar_mul(order, g) == Point::Inf {
                    curve.g = g;
                    return curve;
                }
            }
        }
    }
}

/// Generate an anomalous curve #E(F_p) = p and a non-anomalous prime-order twin over the SAME prime p
pub fn generate_anomalous_and_twin(bits: u32, rng: &mut SplitMix64) -> (Curve, Curve) {
    loop {
        let p = random_prime_bits(bits, rng);
        // Fast scan for anomalous (a, b) where [p]P == O for 2 random points, then confirm exact count == p
        let mut anom_opt: Option<Curve> = None;
        for _ in 0..4000 {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            let disc = add_mod(
                mul_mod(4, mul_mod(mul_mod(a, a, p), a, p), p),
                mul_mod(27, mul_mod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let tmp = Curve {
                p,
                a,
                b,
                order: p,
                g: Point::Inf,
                bits,
                family: "anomalous".to_string(),
            };
            let p1 = tmp.random_point(rng);
            if p1 == Point::Inf || tmp.scalar_mul(p, p1) != Point::Inf {
                continue;
            }
            let p2 = tmp.random_point(rng);
            if p2 == Point::Inf || tmp.scalar_mul(p, p2) != Point::Inf {
                continue;
            }
            let exact = count_points_legendre(p, a, b);
            if exact == p {
                let mut c = tmp;
                c.g = p1;
                anom_opt = Some(c);
                break;
            }
        }
        let anom = match anom_opt {
            Some(c) => c,
            None => continue,
        };
        // Find non-anomalous prime-order twin over the EXACT same prime p
        for _ in 0..4000 {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            let disc = add_mod(
                mul_mod(4, mul_mod(mul_mod(a, a, p), a, p), p),
                mul_mod(27, mul_mod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let exact = count_points_legendre(p, a, b);
            if exact != p && is_prime_u64(exact) {
                let mut twin = Curve {
                    p,
                    a,
                    b,
                    order: exact,
                    g: Point::Inf,
                    bits,
                    family: "null1_twin".to_string(),
                };
                loop {
                    let g = twin.random_point(rng);
                    if g != Point::Inf {
                        twin.g = g;
                        return (anom, twin);
                    }
                }
            }
        }
    }
}

/// Complete Renes-Costello-Batina projective addition over Z / m Z (m = p^2, gcd(m, 6) = 1).
/// Used for Smart-Satoh-Araki-Semaev formal-group p-adic logarithm on anomalous curves (#E(F_p) = p).
#[derive(Clone, Copy, Debug)]
struct Proj128 {
    x: u128,
    y: u128,
    z: u128,
}

#[inline]
fn add128(a: u128, b: u128, m: u128) -> u128 {
    let s = a + b;
    if s >= m { s - m } else { s }
}

#[inline]
fn sub128(a: u128, b: u128, m: u128) -> u128 {
    if a >= b { a - b } else { m - (b - a) }
}

#[inline]
fn mul128(a: u128, b: u128, m: u128) -> u128 {
    (a * b) % m
}

fn rcb_add_mod_p2(p1: Proj128, p2: Proj128, a: u128, b3: u128, m: u128) -> Proj128 {
    // Algorithm 1 of Renes-Costello-Batina (2015), complete addition for y^2*Z = X^3 + a*X*Z^2 + b*Z^3
    let t0 = mul128(p1.x, p2.x, m);
    let t1 = mul128(p1.y, p2.y, m);
    let t2 = mul128(p1.z, p2.z, m);
    let t3 = add128(p1.x, p1.y, m);
    let t4 = add128(p2.x, p2.y, m);
    let t3 = mul128(t3, t4, m);
    let t4 = add128(t0, t1, m);
    let t3 = sub128(t3, t4, m);
    let t4 = add128(p1.x, p1.z, m);
    let t5 = add128(p2.x, p2.z, m);
    let t4 = mul128(t4, t5, m);
    let t5 = add128(t0, t2, m);
    let t4 = sub128(t4, t5, m);
    let t5 = add128(p1.y, p1.z, m);
    let x3 = add128(p2.y, p2.z, m);
    let t5 = mul128(t5, x3, m);
    let x3 = add128(t1, t2, m);
    let t5 = sub128(t5, x3, m);
    let z3 = mul128(a, t4, m);
    let x3 = mul128(b3, t2, m);
    let z3 = add128(x3, z3, m);
    let x3 = sub128(t1, z3, m);
    let z3 = add128(t1, z3, m);
    let y3 = mul128(x3, z3, m);
    let t1 = add128(t0, t0, m);
    let t1 = add128(t1, t0, m);
    let t2 = mul128(a, t2, m);
    let t4 = mul128(b3, t4, m);
    let t1 = add128(t1, t2, m);
    let t2 = sub128(t0, t2, m);
    let t2 = mul128(a, t2, m);
    let t4 = add128(t4, t2, m);
    let t0 = mul128(t1, t4, m);
    let y3 = add128(y3, t0, m);
    let t0 = mul128(t5, t4, m);
    let x3 = mul128(t3, x3, m);
    let x3 = sub128(x3, t0, m);
    let t0 = mul128(t3, t1, m);
    let z3 = mul128(t5, z3, m);
    let z3 = add128(z3, t0, m);
    Proj128 { x: x3, y: y3, z: z3 }
}

fn rcb_scalar_mul_mod_p2(mut k: u64, mut base: Proj128, a: u128, b3: u128, m: u128) -> Proj128 {
    let mut acc = Proj128 { x: 0, y: 1, z: 0 };
    while k > 0 {
        if (k & 1) == 1 {
            acc = rcb_add_mod_p2(acc, base, a, b3, m);
        }
        base = rcb_add_mod_p2(base, base, a, b3, m);
        k >>= 1;
    }
    acc
}

fn inv_mod_u128(a: u128, m: u128) -> Option<u128> {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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
    Some(t as u128)
}

/// Evaluate the Smart-Satoh-Araki-Semaev formal-group p-adic logarithm phi(P) in F_p
/// for a curve with #E(F_p) = p using a non-canonical lift (a, b + delta_b * p) mod p^2.
pub fn smart_padic_log(curve: &Curve, pt: Point, delta_b: u64) -> Option<u64> {
    let (x, y) = match pt {
        Point::Inf => return Some(0),
        Point::Affine(x, y) => (x, y),
    };
    if y == 0 {
        return None;
    }
    let p = curve.p as u128;
    let p2 = p * p;
    let a = curve.a as u128;
    let b_lift = (curve.b as u128 + (delta_b as u128) * p) % p2;
    let b3 = (3 * b_lift) % p2;
    let x_l = x as u128;
    let y0 = y as u128;
    let rhs = add128(
        add128(mul128(mul128(x_l, x_l, p2), x_l, p2), mul128(a, x_l, p2), p2),
        b_lift,
        p2,
    );
    let diff = sub128(rhs, mul128(y0, y0, p2), p2);
    debug_assert_eq!(diff % p, 0);
    let q_p = (diff / p) % p;
    let inv_2y = inv_mod(add_mod(y, y, curve.p), curve.p)? as u128;
    let dy = (q_p * inv_2y) % p;
    let y_l = (y0 + dy * p) % p2;
    let lifted = Proj128 { x: x_l, y: y_l, z: 1 };
    let pp = rcb_scalar_mul_mod_p2(curve.p, lifted, a, b3, p2);
    // For P in E(F_p) with #E(F_p)=p, [p]P_lift reduces to O = (0:1:0) mod p,
    // so Y is a unit mod p^2 and X is divisible by p.
    if pp.y.is_multiple_of(p) || !pp.x.is_multiple_of(p) {
        return None;
    }
    let inv_y = inv_mod_u128(pp.y, p2)?;
    let neg_x = if pp.x == 0 { 0 } else { p2 - pp.x };
    let t = mul128(neg_x, inv_y, p2);
    if !t.is_multiple_of(p) {
        return None;
    }
    Some(((t / p) % p) as u64)
}

/// Find delta_b in {0, 1, 2} such that smart_padic_log(G) != 0 (non-canonical lift)
pub fn find_smart_lift_delta(curve: &Curve) -> Option<u64> {
    for delta_b in 0..5u64 {
        if let Some(lg) = smart_padic_log(curve, curve.g, delta_b) {
            if lg != 0 {
                return Some(delta_b);
            }
        }
    }
    None
}
