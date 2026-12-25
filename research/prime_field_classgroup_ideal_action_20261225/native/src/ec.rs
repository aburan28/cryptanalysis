//! Exact prime-field arithmetic, deterministic primality, short Weierstrass
//! elliptic curves E(F_p), BSGS point counting, and Frobenius discriminant analysis.

pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn egcd_i128(a: i128, b: i128) -> (i128, i128, i128) {
    let (mut old_r, mut r) = (a, b);
    let (mut old_s, mut s) = (1i128, 0i128);
    let (mut old_t, mut t) = (0i128, 1i128);
    while r != 0 {
        let q = old_r.div_euclid(r);
        let next_r = old_r - q * r;
        old_r = r;
        r = next_r;
        let next_s = old_s - q * s;
        old_s = s;
        s = next_s;
        let next_t = old_t - q * t;
        old_t = t;
        t = next_t;
    }
    if old_r < 0 {
        (-old_r, -old_s, -old_t)
    } else {
        (old_r, old_s, old_t)
    }
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (g, x, _) = egcd_i128(a as i128, m as i128);
    if g != 1 {
        return None;
    }
    Some(x.rem_euclid(m as i128) as u64)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: &[u64] = &[2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut r = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        r += 1;
    }
    const BASES: &[u64] = &[2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    'witness: for &a in BASES {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..r {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

pub fn legendre_i128(a: i128, p: u64) -> i8 {
    let am = a.rem_euclid(p as i128) as u64;
    if am == 0 {
        return 0;
    }
    if p == 2 {
        return 1;
    }
    let r = mod_pow(am, (p - 1) / 2, p);
    if r == 1 {
        1
    } else if r == p - 1 {
        -1
    } else {
        0
    }
}

pub fn kronecker_disc(disc: i64, l: u64) -> i8 {
    if l == 2 {
        let r = disc.rem_euclid(8);
        return match r {
            1 | 7 => 1,
            3 | 5 => -1,
            _ => 0,
        };
    }
    legendre_i128(disc as i128, l)
}

pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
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

pub fn primes_up_to(limit: u64) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    let n = limit as usize;
    let mut is_comp = vec![false; n + 1];
    let mut out = Vec::new();
    for i in 2..=n {
        if !is_comp[i] {
            out.push(i as u64);
            let mut j = i.saturating_mul(i);
            while j <= n {
                is_comp[j] = true;
                j += i;
            }
        }
    }
    out
}

pub fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = 1u128 << ((128 - n.leading_zeros()).div_ceil(2));
    loop {
        let y = (x + n / x) >> 1;
        if y >= x {
            return x;
        }
        x = y;
    }
}

/// Decompose negative discriminant `delta_pi = t^2 - 4p < 0` into `(delta_k, conductor_v)`
/// such that `delta_pi = v^2 * delta_k` and `delta_k` is a fundamental discriminant.
pub fn fundamental_disc_and_conductor(delta_pi: i64) -> (i64, u64) {
    assert!(delta_pi < 0);
    let mut d = (-delta_pi) as u64;
    let mut v = 1u64;
    let mut f = 2u64;
    while f * f <= d {
        while d.is_multiple_of(f * f) {
            let cand_d = -(d as i64) / ((f * f) as i64);
            if cand_d.rem_euclid(4) == 0 || cand_d.rem_euclid(4) == 1 {
                d /= f * f;
                v *= f;
            } else {
                break;
            }
        }
        f += if f == 2 { 1 } else { 2 };
    }
    (-(d as i64), v)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let a = a % p;
        let b = b % p;
        // 4 a^3 + 27 b^2 != 0 mod p
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        if disc == 0 {
            return None;
        }
        Some(Self { p, a, b })
    }

    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = mod_mul(mod_mul(self.a, self.a, p), self.a, p);
        let b2 = mod_mul(self.b, self.b, p);
        let num = mod_mul(1728, mod_mul(4, a3, p), p);
        let den = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        mod_mul(num, mod_inv(den, p).expect("singular curve"), p)
    }

    pub fn eval_rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        mod_add(mod_add(x3, mod_mul(self.a, x, p), p), self.b, p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                x < self.p && y < self.p && mod_mul(y, y, self.p) == self.eval_rhs(x)
            }
        }
    }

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

    pub fn frobenius(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(mod_pow(x, self.p, self.p), mod_pow(y, self.p, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // doubling
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_mul(2, y1, p);
                    let inv = mod_inv(den, p).expect("y=0 handled above");
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = mod_inv(den, p).expect("x1 != x2");
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add_counted(&self, p1: Point, p2: Point, ops: &mut u64) -> Point {
        *ops += 1;
        self.add(p1, p2)
    }

    pub fn mul(&self, mut pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn mul_counted(&self, mut pt: Point, mut k: u64, ops: &mut u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, pt, ops);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add_counted(pt, pt, ops);
            }
        }
        acc
    }

    pub fn find_point_from(&self, start_x: u64) -> Point {
        let p = self.p;
        for step in 0..p {
            let x = (start_x + step) % p;
            let rhs = self.eval_rhs(x);
            if let Some(y) = mod_sqrt(rhs, p) {
                let y_can = if y <= p - y { y } else { p - y };
                return Point::Affine(x, y_can);
            }
        }
        Point::Inf
    }

    /// Exact point count `#E(F_p)` via Hasse-interval BSGS (fast for up to 32-bit primes).
    pub fn order_bsgs(&self) -> u64 {
        let p = self.p;
        if p <= 2048 {
            return self.order_exact_legendre();
        }
        let two_sqrt_p = isqrt_u128(4u128 * (p as u128)) as u64 + 2;
        let lo = (p + 1).saturating_sub(two_sqrt_p);
        let hi = p + 1 + two_sqrt_p;
        let width = hi - lo + 1;
        let m = (isqrt_u128(width as u128) as u64) + 1;

        // Try up to 16 points until unique order in Hasse interval is pinned.
        let mut candidates: Vec<u64> = Vec::new();
        for trial in 0..16u64 {
            let pt = self.find_point_from((trial * 137 + 1) % p);
            if pt == Point::Inf {
                continue;
            }
            // Baby steps: j*pt for j in 0..m
            let mut table = std::collections::HashMap::with_capacity(m as usize + 1);
            let mut cur = Point::Inf;
            for j in 0..m {
                table.entry(cur).or_insert(j);
                cur = self.add(cur, pt);
            }
            let giant_step = self.mul(pt, m);
            let mut gamma = self.mul(pt, lo);
            let mut hits = Vec::new();
            for i in 0..=m {
                let target = self.neg(gamma);
                if let Some(&j) = table.get(&target) {
                    let ord_cand = lo + i * m + j;
                    if ord_cand >= lo && ord_cand <= hi && self.mul(pt, ord_cand) == Point::Inf {
                        hits.push(ord_cand);
                    }
                }
                gamma = self.add(gamma, giant_step);
            }
            if hits.is_empty() {
                continue;
            }
            if candidates.is_empty() {
                candidates = hits;
            } else {
                candidates.retain(|c| hits.contains(c));
            }
            candidates.sort_unstable();
            candidates.dedup();
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback to exact Legendre count if multiple candidates survived
        self.order_exact_legendre()
    }

    pub fn order_exact_legendre(&self) -> u64 {
        let p = self.p;
        let mut sum: i64 = 0;
        for x in 0..p {
            let rhs = self.eval_rhs(x);
            sum += legendre_i128(rhs as i128, p) as i64;
        }
        ((p as i64) + 1 + sum) as u64
    }

    /// Compute exact F_p-isomorphism `u` such that `(x, y) -> (u^2 x, u^3 y)` maps `self` onto `target`.
    /// Requires `self.j_invariant() == target.j_invariant()`, `a != 0`, `b != 0` (`j != 0, 1728`).
    pub fn isomorphism_to(&self, target: &Curve) -> Option<u64> {
        let p = self.p;
        if self.p != target.p || self.a == 0 || self.b == 0 || target.a == 0 || target.b == 0 {
            return None;
        }
        // target.a = u^4 * self.a, target.b = u^6 * self.b => u^2 = (target.b * self.a) / (self.b * target.a)
        let num = mod_mul(target.b, self.a, p);
        let den = mod_mul(self.b, target.a, p);
        let u2 = mod_mul(num, mod_inv(den, p)?, p);
        let u = mod_sqrt(u2, p)?;
        let u4 = mod_mul(u2, u2, p);
        let u6 = mod_mul(u4, u2, p);
        if mod_mul(u4, self.a, p) == target.a && mod_mul(u6, self.b, p) == target.b {
            Some(u)
        } else {
            None
        }
    }

    pub fn apply_iso(&self, pt: Point, u: u64) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                let u2 = mod_mul(u, u, self.p);
                let u3 = mod_mul(u2, u, self.p);
                Point::Affine(mod_mul(u2, x, self.p), mod_mul(u3, y, self.p))
            }
        }
    }
}
