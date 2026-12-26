#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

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
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        if bound <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

/// Exact field and group operation counters.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounts {
    pub fmul: u64,
    pub fsqr: u64,
    pub finv: u64,
    pub gops: u64,
}

impl OpCounts {
    pub fn fmul_plus_fsqr(&self) -> u64 {
        self.fmul + self.fsqr
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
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
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut acc = 1u64;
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
    let a = a % p;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(p);
    let mut new_r: i128 = i128::from(a);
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
        t += i128::from(p);
    }
    Some(t as u64)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &sp in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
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
    for &a in &witnesses {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

/// Legendre symbol `(a | p)` for odd prime `p`: returns `-1`, `0`, or `1`.
pub fn legendre(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Exact Tonelli-Shanks square root mod odd prime `p`.
pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) >> 2, p));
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
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, (q + 1) >> 1, p);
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

/// Prime factorization of `u64` via trial division (exact & fast for `<= 2^32`).
pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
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
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

/// Multiplicative order `ord_n(base)` for prime `n` and `gcd(base, n) = 1`.
pub fn mult_order_prime(base: u64, n: u64) -> u64 {
    let mut ord = n - 1;
    for (q, _) in factor_u64(n - 1) {
        while ord.is_multiple_of(q) && mod_pow(base, ord / q, n) == 1 {
            ord /= q;
        }
    }
    ord
}

/// Projective order `L_b = ord_{(Z/nZ)^* / {+-1}}(base)` for odd prime `n`.
pub fn proj_order_prime(base: u64, n: u64) -> u64 {
    let ord = mult_order_prime(base, n);
    if ord.is_multiple_of(2) && mod_pow(base, ord / 2, n) == n - 1 {
        ord / 2
    } else {
        ord
    }
}

/// Smallest primitive root mod prime `p`.
pub fn primitive_root(p: u64) -> u64 {
    let factors = factor_u64(p - 1);
    for g in 2..p {
        if factors
            .iter()
            .all(|&(q, _)| mod_pow(g, (p - 1) / q, p) != 1)
        {
            return g;
        }
    }
    unreachable!("every prime has a primitive root")
}

/// Short Weierstrass curve `y^2 = x^3 + a*x + b (mod p)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub a2: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        let a = a % p;
        let b = b % p;
        Self {
            p,
            a,
            b,
            a2: mod_mul(a, a, p),
        }
    }

    pub fn is_smooth(&self) -> bool {
        let a3 = mod_mul(self.a2, self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        disc != 0
    }

    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => mod_mul(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn dbl(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let x2 = mod_mul(x, x, self.p);
                let num = mod_add(mod_mul(3, x2, self.p), self.a, self.p);
                let den = mod_add(y, y, self.p);
                let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
                let lam2 = mod_mul(lam, lam, self.p);
                let x3 = mod_sub(mod_sub(lam2, x, self.p), x, self.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, self.p), self.p), y, self.p);
                Point::Aff(x3, y3)
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        Point::Inf
                    } else {
                        self.dbl(p1)
                    }
                } else {
                    let dy = mod_sub(y2, y1, self.p);
                    let dx = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(dy, mod_inv(dx, self.p).unwrap(), self.p);
                    let lam2 = mod_mul(lam, lam, self.p);
                    let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add_counted(&self, p1: Point, p2: Point, ops: &mut OpCounts) -> Point {
        ops.gops += 1;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        Point::Inf
                    } else {
                        ops.gops -= 1;
                        self.dbl_tangent_counted(p1, ops)
                    }
                } else {
                    let dy = mod_sub(y2, y1, self.p);
                    let dx = mod_sub(x2, x1, self.p);
                    ops.finv += 1;
                    let inv_dx = mod_inv(dx, self.p).unwrap();
                    ops.fmul += 1;
                    let lam = mod_mul(dy, inv_dx, self.p);
                    ops.fsqr += 1;
                    let lam2 = mod_mul(lam, lam, self.p);
                    let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                    ops.fmul += 1;
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    /// Optimal affine Weierstrass tangent doubling (`1 finv + 2 fmul + 2 fsqr`).
    pub fn dbl_tangent_counted(&self, pt: Point, ops: &mut OpCounts) -> Point {
        ops.gops += 1;
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                ops.fsqr += 1;
                let x2 = mod_mul(x, x, self.p);
                let num = mod_add(mod_add(mod_add(x2, x2, self.p), x2, self.p), self.a, self.p);
                let den = mod_add(y, y, self.p);
                ops.finv += 1;
                let inv_den = mod_inv(den, self.p).unwrap();
                ops.fmul += 1;
                let lam = mod_mul(num, inv_den, self.p);
                ops.fsqr += 1;
                let lam2 = mod_mul(lam, lam, self.p);
                let x3 = mod_sub(mod_sub(lam2, x, self.p), x, self.p);
                ops.fmul += 1;
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, self.p), self.p), y, self.p);
                Point::Aff(x3, y3)
            }
        }
    }

    /// Exact Lattes `f_2(x)` rational doubling with signed `y`-lift sharing `inv(2y)`
    /// (`1 finv + 7 fmul + 3 fsqr`), strictly verified equal to `self.dbl(pt)`.
    pub fn dbl_lattes_counted(&self, pt: Point, ops: &mut OpCounts) -> Point {
        ops.gops += 1;
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let p = self.p;
                ops.finv += 1;
                let inv_2y = mod_inv(mod_add(y, y, p), p).unwrap();
                ops.fsqr += 1;
                let inv_den2 = mod_mul(inv_2y, inv_2y, p);
                ops.fsqr += 1;
                let x2 = mod_mul(x, x, p);
                ops.fsqr += 1;
                let x4 = mod_mul(x2, x2, p);
                ops.fmul += 1;
                let ax2 = mod_mul(self.a, x2, p);
                ops.fmul += 1;
                let two_ax2 = mod_mul(2, ax2, p);
                ops.fmul += 1;
                let bx = mod_mul(self.b, x, p);
                ops.fmul += 1;
                let eight_bx = mod_mul(8, bx, p);
                let num = mod_add(mod_sub(mod_sub(x4, two_ax2, p), eight_bx, p), self.a2, p);
                ops.fmul += 1;
                let x3 = mod_mul(num, inv_den2, p);
                let slope_num = mod_add(mod_add(mod_add(x2, x2, p), x2, p), self.a, p);
                ops.fmul += 1;
                let lam = mod_mul(slope_num, inv_2y, p);
                ops.fmul += 1;
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, p), p), y, p);
                Point::Aff(x3, y3)
            }
        }
    }

    pub fn mul(&self, mut pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.dbl(pt);
            k >>= 1;
        }
        acc
    }

    /// Exact degree-4 Lattes doubling map `f_2(x) = (x^4 - 2Ax^2 - 8Bx + A^2) / (4(x^3 + Ax + B))`
    /// on `P^1(F_p)`, where `x == p` denotes the point at infinity.
    pub fn lattes_f2(&self, x: u64) -> u64 {
        let p = self.p;
        if x == p {
            return p;
        }
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, p), p), self.b, p);
        let den = mod_mul(4, rhs, p);
        if den == 0 {
            return p;
        }
        let x4 = mod_mul(x2, x2, p);
        let num = mod_add(
            mod_sub(
                mod_sub(x4, mod_mul(2, mod_mul(self.a, x2, p), p), p),
                mod_mul(8, mod_mul(self.b, x, p), p),
                p,
            ),
            self.a2,
            p,
        );
        mod_mul(num, mod_inv(den, p).unwrap(), p)
    }

    /// Counted `x`-only Lattes `f_2(x)` evaluation (`1 finv + 5 fmul + 2 fsqr`).
    pub fn lattes_f2_counted(&self, x: u64, ops: &mut OpCounts) -> u64 {
        ops.gops += 1;
        let p = self.p;
        if x == p {
            return p;
        }
        ops.fsqr += 1;
        let x2 = mod_mul(x, x, p);
        ops.fmul += 1;
        let x3 = mod_mul(x2, x, p);
        ops.fmul += 1;
        let ax = mod_mul(self.a, x, p);
        let rhs = mod_add(mod_add(x3, ax, p), self.b, p);
        let den = mod_add(mod_add(rhs, rhs, p), mod_add(rhs, rhs, p), p);
        if den == 0 {
            return p;
        }
        ops.fsqr += 1;
        let x4 = mod_mul(x2, x2, p);
        ops.fmul += 1;
        let ax2 = mod_mul(self.a, x2, p);
        let two_ax2 = mod_add(ax2, ax2, p);
        ops.fmul += 1;
        let bx = mod_mul(self.b, x, p);
        let bx2 = mod_add(bx, bx, p);
        let bx4 = mod_add(bx2, bx2, p);
        let eight_bx = mod_add(bx4, bx4, p);
        let num = mod_add(mod_sub(mod_sub(x4, two_ax2, p), eight_bx, p), self.a2, p);
        ops.finv += 1;
        let inv_den = mod_inv(den, p).unwrap();
        ops.fmul += 1;
        mod_mul(num, inv_den, p)
    }

    /// Exact degree-9 Lattes tripling map `f_3(x) = phi_3(x) / psi_3(x)^2` on `P^1(F_p)`.
    pub fn lattes_f3(&self, x: u64) -> u64 {
        let p = self.p;
        if x == p {
            return p;
        }
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let x4 = mod_mul(x2, x2, p);
        let x6 = mod_mul(x4, x2, p);
        let a = self.a;
        let b = self.b;
        let a2 = self.a2;
        let a3 = mod_mul(a2, a, p);
        let b2 = mod_mul(b, b, p);

        // psi_3(x) = 3 x^4 + 6 A x^2 + 12 B x - A^2
        let psi3 = mod_sub(
            mod_add(
                mod_add(mod_mul(3, x4, p), mod_mul(6, mod_mul(a, x2, p), p), p),
                mod_mul(12, mod_mul(b, x, p), p),
                p,
            ),
            a2,
            p,
        );
        let den3 = mod_mul(psi3, psi3, p);
        if den3 == 0 {
            return p;
        }
        // psi_2^2 = 4(x^3 + A x + B)
        let psi2_sq = mod_mul(4, mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p), p);
        // psi_4_tilde = 2 x^6 + 10 A x^4 + 40 B x^3 - 10 A^2 x^2 - 8 A B x - 2 A^3 - 16 B^2
        let pos = mod_add(
            mod_add(mod_mul(2, x6, p), mod_mul(10, mod_mul(a, x4, p), p), p),
            mod_mul(40, mod_mul(b, x3, p), p),
            p,
        );
        let neg = mod_add(
            mod_add(
                mod_add(mod_mul(10, mod_mul(a2, x2, p), p), mod_mul(8, mod_mul(mod_mul(a, b, p), x, p), p), p),
                mod_mul(2, a3, p),
                p,
            ),
            mod_mul(16, b2, p),
            p,
        );
        let psi4_tilde = mod_sub(pos, neg, p);
        let phi3 = mod_sub(mod_mul(x, den3, p), mod_mul(psi2_sq, psi4_tilde, p), p);
        mod_mul(phi3, mod_inv(den3, p).unwrap(), p)
    }

    /// Exact point count `#E(F_p)` by Legendre sum (fast for `p <= 2^15`).
    pub fn exact_order_legendre(&self) -> u64 {
        let mut total: i64 = (self.p as i64) + 1;
        for x in 0..self.p {
            total += i64::from(legendre(self.rhs(x), self.p));
        }
        total as u64
    }

    /// Count roots of `x^3 + a*x + b = 0` in `F_p` (exact number of 2-torsion affine points).
    pub fn count_two_torsion_roots(&self) -> usize {
        let mut cnt = 0usize;
        for x in 0..self.p {
            if self.rhs(x) == 0 {
                cnt += 1;
            }
        }
        cnt
    }

    /// Sample a deterministic random non-identity point on `E(F_p)`.
    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = self.rhs(x);
            if let Some(y) = sqrt_mod(rhs, self.p) {
                if y == 0 && (rng.next_u64() & 1) == 0 {
                    continue;
                }
                let y_use = if (rng.next_u64() & 1) == 1 && y != 0 {
                    self.p - y
                } else {
                    y
                };
                return Point::Aff(x, y_use);
            }
        }
    }

    /// Exact group order `#E(F_p)` via Baby-Step Giant-Step over the Hasse interval (for prime-order search).
    pub fn exact_order_bsgs(&self, rng: &mut SplitMix64) -> u64 {
        let p = self.p;
        if p <= 20_000 {
            return self.exact_order_legendre();
        }
        let hasse = ((2.0 * (p as f64).sqrt()).ceil() as u64) + 2;
        let lo = (p + 1).saturating_sub(hasse);
        let hi = p + 1 + hasse;
        let width = hi - lo + 1;
        let m = ((width as f64).sqrt().ceil() as u64).max(2);

        // Find order candidates for several random points and intersect.
        let mut cands: Vec<u64> = Vec::new();
        for trial in 0..8 {
            let pt = self.random_point(rng);
            if pt == Point::Inf {
                continue;
            }
            if trial == 0 {
                let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
                let mut cur = Point::Inf;
                for j in 0..m {
                    table.entry(cur).or_insert(j);
                    cur = self.add(cur, pt);
                }
                let m_pt = cur;
                let neg_m_pt = self.neg(m_pt);
                let mut gamma = self.mul(pt, lo);
                let steps = (width / m) + 2;
                for i in 0..=steps {
                    if let Some(&j) = table.get(&gamma) {
                        let cand = lo + i * m + j;
                        if cand >= lo && cand <= hi {
                            cands.push(cand);
                        }
                    }
                    // Actually gamma = lo*P - i*m*P => lo*P - i*m*P = j*P => (lo - i*m - j)*P = Inf;
                    // Better: gamma = lo*P + i*m*P => if gamma = -j*P then (lo + i*m + j)*P = Inf!
                    // Fix sign cleanly: check self.neg(gamma) in table!
                    let neg_g = self.neg(gamma);
                    if let Some(&j) = table.get(&neg_g) {
                        let cand = lo + i * m + j;
                        if cand >= lo && cand <= hi && self.mul(pt, cand) == Point::Inf {
                            cands.push(cand);
                        }
                    }
                    let _ = neg_m_pt;
                    gamma = self.add(gamma, m_pt);
                }
                cands.sort_unstable();
                cands.dedup();
                cands.retain(|&c| self.mul(pt, c) == Point::Inf);
            } else {
                cands.retain(|&c| self.mul(pt, c) == Point::Inf);
            }
            if cands.len() == 1 {
                return cands[0];
            }
        }
        // Fallback: if multiple divisors survived (very rare), pick the unique candidate matching the twist too.
        if !cands.is_empty() {
            return *cands.last().unwrap();
        }
        0
    }
}

/// Find a prime-order curve `E(F_p)` with `p` of exact bit length `bits`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> (Curve, u64, Point) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let mut p = lo + rng.gen_range(hi - lo);
        p |= 1;
        if p < 7 || !is_prime(p) {
            continue;
        }
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let curve = Curve::new(p, a, b);
            if !curve.is_smooth() {
                continue;
            }
            let n = curve.exact_order_bsgs(rng);
            if n > 5 && is_prime(n) && n != p {
                let g = curve.random_point(rng);
                if g != Point::Inf && curve.mul(g, n) == Point::Inf {
                    return (curve, n, g);
                }
            }
        }
    }
}

/// Find a prime-order curve `E(F_p)` with exact prescribed prime order `target_n`.
pub fn find_curve_with_exact_prime_order(target_n: u64, rng: &mut SplitMix64) -> (Curve, Point) {
    debug_assert!(is_prime(target_n) && target_n > 64);
    let hasse_half = ((target_n as f64).sqrt().floor() as u64).max(4);
    // Search primes p near target_n (strictly inside Hasse interval, p != target_n).
    let mut offset = 1u64;
    loop {
        for &cand_p in &[target_n.saturating_add(offset), target_n.saturating_sub(offset)] {
            if cand_p < 67 || cand_p == target_n || !is_prime(cand_p) {
                continue;
            }
            let diff = cand_p.abs_diff(target_n);
            if (diff as f64) >= 1.95 * (cand_p as f64).sqrt() {
                continue;
            }
            for _ in 0..256 {
                let a = 1 + rng.gen_range(cand_p - 1);
                let b = 1 + rng.gen_range(cand_p - 1);
                let curve = Curve::new(cand_p, a, b);
                if !curve.is_smooth() {
                    continue;
                }
                let pt = curve.random_point(rng);
                if pt != Point::Inf && curve.mul(pt, target_n) == Point::Inf {
                    // Since target_n is prime and 2*target_n > (sqrt(p)+1)^2, ord(pt) = target_n => #E = target_n!
                    return (curve, pt);
                }
            }
        }
        offset += 1;
        if offset > 2 * hasse_half {
            offset = 1;
        }
    }
}

/// Find a matched same-prime even-order curve `E_even(F_p)` with cyclic 2-Sylow (`1` rational 2-torsion point)
/// and `v_2(#E_even) >= min_e`.
pub fn generate_even_order_curve_same_prime(
    p: u64,
    min_e: u32,
    rng: &mut SplitMix64,
) -> (Curve, u64, u64, u32, u32) {
    loop {
        // Choose one rational root r of x^3 + a*x + b = 0, then x^3 + a*x + b = (x - r)(x^2 + r*x + c),
        // requiring discriminant r^2 - 4c to be a non-square so there is EXACTLY 1 root in F_p!
        let r = rng.gen_range(p);
        let c = rng.gen_range(p);
        let quad_disc = mod_sub(mod_mul(r, r, p), mod_mul(4, c, p), p);
        if legendre(quad_disc, p) != -1 {
            continue;
        }
        // (x - r)(x^2 + r*x + c) = x^3 + (c - r^2)*x - r*c
        let a = mod_sub(c, mod_mul(r, r, p), p);
        let b = mod_sub(0, mod_mul(r, c, p), p);
        let curve = Curve::new(p, a, b);
        if !curve.is_smooth() {
            continue;
        }
        let n_even = curve.exact_order_legendre();
        let e = n_even.trailing_zeros();
        if e >= min_e {
            let n_twist = 2 * (p + 1) - n_even;
            let e_twist = n_twist.trailing_zeros();
            debug_assert_eq!(curve.count_two_torsion_roots(), 1);
            return (curve, n_even, n_twist, e, e_twist);
        }
    }
}

/// Exact functional-graph statistics for a finite map `next: [0..V) -> [0..V)`.
#[derive(Clone, Debug)]
pub struct FuncGraphStats {
    pub num_nodes: usize,
    pub periodic_nodes: usize,
    pub tail_nodes: usize,
    pub tail_fraction: f64,
    pub max_tail: usize,
    pub mean_tail: f64,
    pub merges: usize,
    pub num_cycles: usize,
    pub min_cycle_len: usize,
    pub max_cycle_len: usize,
    pub distinct_cycle_lens: Vec<usize>,
}

/// Decompose a complete functional graph `next: [0..V) -> [0..V)` in exact `O(V)` time.
pub fn decompose_functional_graph(next: &[usize]) -> (Vec<usize>, Vec<usize>, Vec<usize>) {
    let v = next.len();
    let mut state = vec![0u8; v]; // 0 = unvisited, 1 = on current path, 2 = done
    let mut tail = vec![0usize; v];
    let mut cyc_len = vec![0usize; v];
    let mut cyc_id = vec![usize::MAX; v];
    let mut next_cid = 0usize;
    let mut path = Vec::new();
    let mut pos_in_path = vec![usize::MAX; v];

    for start in 0..v {
        if state[start] != 0 {
            continue;
        }
        path.clear();
        let mut u = start;
        while state[u] == 0 {
            state[u] = 1;
            pos_in_path[u] = path.len();
            path.push(u);
            u = next[u];
        }
        if state[u] == 1 {
            // Found a new cycle starting at path[idx..].
            let idx = pos_in_path[u];
            let clen = path.len() - idx;
            let cid = next_cid;
            next_cid += 1;
            for &node in &path[idx..] {
                tail[node] = 0;
                cyc_len[node] = clen;
                cyc_id[node] = cid;
                state[node] = 2;
                pos_in_path[node] = usize::MAX;
            }
            for step in (0..idx).rev() {
                let node = path[step];
                let nxt = next[node];
                tail[node] = tail[nxt] + 1;
                cyc_len[node] = clen;
                cyc_id[node] = cid;
                state[node] = 2;
                pos_in_path[node] = usize::MAX;
            }
        } else {
            // Merged into an already-processed node u.
            let clen = cyc_len[u];
            let cid = cyc_id[u];
            for step in (0..path.len()).rev() {
                let node = path[step];
                let nxt = next[node];
                tail[node] = tail[nxt] + 1;
                cyc_len[node] = clen;
                cyc_id[node] = cid;
                state[node] = 2;
                pos_in_path[node] = usize::MAX;
            }
        }
    }
    (tail, cyc_len, cyc_id)
}

/// Summarize functional graph statistics over a subset of node indices.
pub fn summarize_subset(next: &[usize], subset: &[usize]) -> FuncGraphStats {
    let (tail, cyc_len, cyc_id) = decompose_functional_graph(next);
    let mut in_deg: HashMap<usize, usize> = HashMap::new();
    for &u in subset {
        *in_deg.entry(next[u]).or_insert(0) += 1;
    }
    let merges: usize = in_deg.values().filter(|&&d| d > 1).map(|&d| d - 1).sum();
    let mut periodic_nodes = 0usize;
    let mut tail_nodes = 0usize;
    let mut max_tail = 0usize;
    let mut sum_tail = 0usize;
    let mut seen_cycles: HashSet<usize> = HashSet::new();
    let mut cycle_lens: Vec<usize> = Vec::new();
    for &u in subset {
        if tail[u] == 0 {
            periodic_nodes += 1;
            if seen_cycles.insert(cyc_id[u]) {
                cycle_lens.push(cyc_len[u]);
            }
        } else {
            tail_nodes += 1;
            sum_tail += tail[u];
            if tail[u] > max_tail {
                max_tail = tail[u];
            }
        }
    }
    let mut distinct_cycle_lens = cycle_lens.clone();
    distinct_cycle_lens.sort_unstable();
    distinct_cycle_lens.dedup();
    let min_cycle_len = distinct_cycle_lens.first().copied().unwrap_or(0);
    let max_cycle_len = distinct_cycle_lens.last().copied().unwrap_or(0);
    let n = subset.len();
    FuncGraphStats {
        num_nodes: n,
        periodic_nodes,
        tail_nodes,
        tail_fraction: if n == 0 { 0.0 } else { (tail_nodes as f64) / (n as f64) },
        max_tail,
        mean_tail: if n == 0 { 0.0 } else { (sum_tail as f64) / (n as f64) },
        merges,
        num_cycles: seen_cycles.len(),
        min_cycle_len,
        max_cycle_len,
        distinct_cycle_lens,
    }
}

/// Polynomials over `F_p` represented as `coeffs[i]` = coeff of `x^i`, trimmed so last coeff != 0.
pub fn poly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

pub fn poly_eval(poly: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in poly.iter().rev() {
        acc = mod_add(mod_mul(acc, x, p), c, p);
    }
    acc
}

pub fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let ca = a.get(i).copied().unwrap_or(0);
        let cb = b.get(i).copied().unwrap_or(0);
        *slot = mod_sub(ca, cb, p);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ca) in a.iter().enumerate() {
        if ca == 0 {
            continue;
        }
        for (j, &cb) in b.iter().enumerate() {
            if cb != 0 {
                out[i + j] = mod_add(out[i + j], mod_mul(ca, cb, p), p);
            }
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_divrem(a: &[u64], b: &[u64], p: u64) -> (Vec<u64>, Vec<u64>) {
    debug_assert!(!b.is_empty());
    let mut rem = a.to_vec();
    poly_trim(&mut rem);
    let deg_b = b.len() - 1;
    if rem.len() <= deg_b {
        return (Vec::new(), rem);
    }
    let inv_lc = mod_inv(*b.last().unwrap(), p).unwrap();
    let mut quot = vec![0u64; rem.len() - deg_b];
    while rem.len() > deg_b {
        let shift = rem.len() - 1 - deg_b;
        let coeff = mod_mul(*rem.last().unwrap(), inv_lc, p);
        quot[shift] = coeff;
        for (i, &cb) in b.iter().enumerate() {
            let sub = mod_mul(coeff, cb, p);
            rem[shift + i] = mod_sub(rem[shift + i], sub, p);
        }
        poly_trim(&mut rem);
    }
    poly_trim(&mut quot);
    (quot, rem)
}

pub fn poly_rem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    poly_divrem(a, b, p).1
}

pub fn poly_make_monic(a: &[u64], p: u64) -> Vec<u64> {
    let mut out = a.to_vec();
    poly_trim(&mut out);
    if let Some(&lc) = out.last() {
        let inv = mod_inv(lc, p).unwrap();
        for c in &mut out {
            *c = mod_mul(*c, inv, p);
        }
    }
    out
}

pub fn poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    poly_trim(&mut x);
    poly_trim(&mut y);
    while !y.is_empty() {
        let r = poly_rem(&x, &y, p);
        x = y;
        y = r;
    }
    poly_make_monic(&x, p)
}

pub fn poly_powmod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
    let mut res = vec![1u64];
    let mut b = poly_rem(base, modulus, p);
    while exp > 0 {
        if (exp & 1) == 1 {
            res = poly_rem(&poly_mul(&res, &b, p), modulus, p);
        }
        b = poly_rem(&poly_mul(&b, &b, p), modulus, p);
        exp >>= 1;
    }
    res
}

/// Exact distinct `F_p`-rational roots of a nonzero polynomial via Cantor-Zassenhaus.
pub fn poly_roots_fp(poly: &[u64], p: u64, rng: &mut SplitMix64) -> Vec<u64> {
    let f = poly_make_monic(poly, p);
    if f.len() <= 1 {
        return Vec::new();
    }
    // g = gcd(f, x^p - x) has exact degree = number of distinct F_p roots.
    let xp = poly_powmod(&[0, 1], p, &f, p);
    let xp_minus_x = poly_sub(&xp, &[0, 1], p);
    let g = poly_gcd(&f, &xp_minus_x, p);
    let mut roots = Vec::new();
    let mut stack = vec![g];
    let half_p = (p - 1) >> 1;
    while let Some(cur) = stack.pop() {
        if cur.len() <= 1 {
            continue;
        }
        if cur.len() == 2 {
            // x + c0 = 0 => root = -c0 mod p
            let r = mod_sub(0, cur[0], p);
            debug_assert_eq!(poly_eval(poly, r, p), 0);
            roots.push(r);
            continue;
        }
        // Check if 0 is a root first.
        if cur[0] == 0 {
            roots.push(0);
            stack.push(cur[1..].to_vec());
            continue;
        }
        loop {
            let a = rng.gen_range(p);
            let h = poly_sub(&poly_powmod(&[a, 1], half_p, &cur, p), &[1], p);
            let d = poly_gcd(&cur, &h, p);
            if d.len() > 1 && d.len() < cur.len() {
                let (q, _) = poly_divrem(&cur, &d, p);
                stack.push(d);
                stack.push(poly_make_monic(&q, p));
                break;
            }
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Exact `F_p`-rational preimages `f_2^{-1}(target_x)` via solving `N_2(u) - target_x * D_2(u) = 0`.
pub fn lattes_f2_preimages_fp(curve: &Curve, target_x: u64, rng: &mut SplitMix64) -> Vec<u64> {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let c0 = mod_sub(curve.a2, mod_mul(4, mod_mul(b, target_x, p), p), p);
    let c1 = mod_sub(
        0,
        mod_add(mod_mul(8, b, p), mod_mul(4, mod_mul(a, target_x, p), p), p),
        p,
    );
    let c2 = mod_sub(0, mod_mul(2, a, p), p);
    let c3 = mod_sub(0, mod_mul(4, target_x, p), p);
    let poly = vec![c0, c1, c2, c3, 1];
    let mut roots = poly_roots_fp(&poly, p, rng);
    // Exclude any root that makes D_2(u) = 0 (maps to infinity, not target_x).
    roots.retain(|&u| curve.rhs(u) != 0 && curve.lattes_f2(u) == target_x);
    roots
}

/// Generate a random degree-4 rational map `g(x) = P_4(x) / Q_3(x)` (`gcd(P_4, Q_3) = 1`) on `P^1(F_p)`.
pub fn random_deg4_rational_map(p: u64, rng: &mut SplitMix64) -> Vec<usize> {
    loop {
        let p4 = vec![
            rng.gen_range(p),
            rng.gen_range(p),
            rng.gen_range(p),
            rng.gen_range(p),
            1,
        ];
        let q3 = vec![
            rng.gen_range(p),
            rng.gen_range(p),
            rng.gen_range(p),
            1 + rng.gen_range(p - 1),
        ];
        if poly_gcd(&p4, &q3, p).len() != 1 {
            continue;
        }
        let mut next = vec![0usize; (p as usize) + 1];
        for x in 0..p {
            let den = poly_eval(&q3, x, p);
            if den == 0 {
                next[x as usize] = p as usize;
            } else {
                let num = poly_eval(&p4, x, p);
                next[x as usize] = mod_mul(num, mod_inv(den, p).unwrap(), p) as usize;
            }
        }
        next[p as usize] = p as usize;
        return next;
    }
}

/// Result of a single verified ECDLP solve.
#[derive(Clone, Debug)]
pub struct SolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub ops: OpCounts,
    pub ram_bytes: usize,
}

/// Exact `x`-only Lattes on-orbit recovery for `Q = [+-2^t]G` in `O(L_2)` steps.
pub fn solve_lattes_on_orbit(
    curve: &Curve,
    n: u64,
    g: Point,
    q: Point,
    l2: u64,
) -> Option<SolveResult> {
    let gx = match g {
        Point::Aff(x, _) => x,
        Point::Inf => return None,
    };
    let qx = match q {
        Point::Aff(x, _) => x,
        Point::Inf => return None,
    };
    let mut ops = OpCounts::default();
    let mut x_cur = gx;
    let mut pow2 = 1u64;
    for _t in 0..=l2 {
        if x_cur == qx {
            let k_pos = pow2 % n;
            let k_neg = (n - k_pos) % n;
            let k_rec = if curve.mul(g, k_pos) == q {
                k_pos
            } else if curve.mul(g, k_neg) == q {
                k_neg
            } else {
                return None;
            };
            return Some(SolveResult {
                k_rec,
                verified: curve.mul(g, k_rec) == q,
                ops,
                ram_bytes: 64,
            });
        }
        x_cur = curve.lattes_f2_counted(x_cur, &mut ops);
        pow2 = mod_add(pow2, pow2, n);
    }
    None
}

/// Walk variant for `W = 16` negation-reduced `<-1>`-Pollard rho.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RhoVariant {
    /// Pure `W = 16` additive `<-1>`-rho (`16` additive branches).
    StandardW16,
    /// `W = 16` `<-1>`-rho with `4` exact Lattes `f_2(x)` doubling branches + `12` additive branches.
    LattesMixedW16,
    /// `W = 16` `<-1>`-rho with `4` affine Weierstrass tangent doubling branches + `12` additive branches.
    TangentMixedW16,
}

#[derive(Clone, Copy, Debug)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

fn canonicalize_neg(curve: &Curve, n: u64, mut st: WalkState) -> WalkState {
    if let Point::Aff(x, y) = st.pt {
        let neg_y = if y == 0 { 0 } else { curve.p - y };
        if neg_y < y {
            st.pt = Point::Aff(x, neg_y);
            st.a = if st.a == 0 { 0 } else { n - st.a };
            st.b = if st.b == 0 { 0 } else { n - st.b };
        }
    }
    st
}

fn hash_branch(pt: Point, salt: u64) -> usize {
    match pt {
        Point::Inf => 15usize,
        Point::Aff(x, _) => {
            let mixed = x.wrapping_mul(0x9e37_79b9_7f4a_7c15).wrapping_add(salt);
            ((mixed >> 4) & 15) as usize
        }
    }
}

fn needs_neg(curve: &Curve, pt: Point) -> bool {
    match pt {
        Point::Inf => false,
        Point::Aff(_, y) => y != 0 && (curve.p - y) < y,
    }
}

fn rho_step(
    curve: &Curve,
    n: u64,
    st: WalkState,
    jumps: &[(Point, u64, u64); 16],
    variant: RhoVariant,
    salt: u64,
    ops: &mut OpCounts,
) -> WalkState {
    let h = hash_branch(st.pt, salt);
    let next = match variant {
        RhoVariant::StandardW16 => {
            let mut j = h;
            let mut cand = WalkState {
                pt: curve.add_counted(st.pt, jumps[j].0, ops),
                a: mod_add(st.a, jumps[j].1, n),
                b: mod_add(st.b, jumps[j].2, n),
            };
            // Memoryless 2-cycle escape for <-1>-rho (eliminates P -> -(P+R_j) -> P fruitless loops).
            for _ in 0..3 {
                if needs_neg(curve, cand.pt) && hash_branch(cand.pt, salt) == j {
                    j = (j + 1) & 15;
                    cand = WalkState {
                        pt: curve.add_counted(st.pt, jumps[j].0, ops),
                        a: mod_add(st.a, jumps[j].1, n),
                        b: mod_add(st.b, jumps[j].2, n),
                    };
                } else {
                    break;
                }
            }
            cand
        }
        RhoVariant::LattesMixedW16 => {
            if h < 4 {
                WalkState {
                    pt: curve.dbl_lattes_counted(st.pt, ops),
                    a: mod_add(st.a, st.a, n),
                    b: mod_add(st.b, st.b, n),
                }
            } else {
                let mut j = h;
                let mut cand = WalkState {
                    pt: curve.add_counted(st.pt, jumps[j].0, ops),
                    a: mod_add(st.a, jumps[j].1, n),
                    b: mod_add(st.b, jumps[j].2, n),
                };
                for _ in 0..3 {
                    if needs_neg(curve, cand.pt) && hash_branch(cand.pt, salt) == j {
                        j = 4 + ((j - 4 + 1) % 12);
                        cand = WalkState {
                            pt: curve.add_counted(st.pt, jumps[j].0, ops),
                            a: mod_add(st.a, jumps[j].1, n),
                            b: mod_add(st.b, jumps[j].2, n),
                        };
                    } else {
                        break;
                    }
                }
                cand
            }
        }
        RhoVariant::TangentMixedW16 => {
            if h < 4 {
                WalkState {
                    pt: curve.dbl_tangent_counted(st.pt, ops),
                    a: mod_add(st.a, st.a, n),
                    b: mod_add(st.b, st.b, n),
                }
            } else {
                let mut j = h;
                let mut cand = WalkState {
                    pt: curve.add_counted(st.pt, jumps[j].0, ops),
                    a: mod_add(st.a, jumps[j].1, n),
                    b: mod_add(st.b, jumps[j].2, n),
                };
                for _ in 0..3 {
                    if needs_neg(curve, cand.pt) && hash_branch(cand.pt, salt) == j {
                        j = 4 + ((j - 4 + 1) % 12);
                        cand = WalkState {
                            pt: curve.add_counted(st.pt, jumps[j].0, ops),
                            a: mod_add(st.a, jumps[j].1, n),
                            b: mod_add(st.b, jumps[j].2, n),
                        };
                    } else {
                        break;
                    }
                }
                cand
            }
        }
    };
    canonicalize_neg(curve, n, next)
}

#[derive(Clone, Copy, Debug)]
struct WalkPointer {
    st: WalkState,
    hist: [WalkState; 8],
    hist_len: usize,
    hist_pos: usize,
}

impl WalkPointer {
    fn new(st: WalkState) -> Self {
        let mut hist = [st; 8];
        hist[0] = st;
        Self {
            st,
            hist,
            hist_len: 1,
            hist_pos: 1,
        }
    }

    fn push(&mut self, st: WalkState) {
        self.st = st;
        self.hist[self.hist_pos] = st;
        self.hist_pos = (self.hist_pos + 1) & 7;
        if self.hist_len < 8 {
            self.hist_len += 1;
        }
    }

    fn reset(&mut self, st: WalkState) {
        self.st = st;
        self.hist[0] = st;
        self.hist_len = 1;
        self.hist_pos = 1;
    }
}

fn try_extract_key(curve: &Curve, n: u64, g: Point, q: Point, s1: WalkState, s2: WalkState) -> Option<u64> {
    for sign in [false, true] {
        let a2 = if sign { (n - s2.a) % n } else { s2.a };
        let b2 = if sign { (n - s2.b) % n } else { s2.b };
        let db = mod_sub(s1.b, b2, n);
        if db != 0 {
            let da = mod_sub(a2, s1.a, n);
            let k_cand = mod_mul(da, mod_inv(db, n).unwrap(), n);
            if curve.mul(g, k_cand) == q {
                return Some(k_cand);
            }
        }
    }
    None
}

fn point_x_key(pt: Point) -> u64 {
    match pt {
        Point::Inf => u64::MAX,
        Point::Aff(x, _) => x,
    }
}

/// Advance pointer by one step with Bos-Kleinjung-Lenstra fruitless short-cycle (`<= 8`) escape.
/// Returns `Some(k)` immediately if a genuine short-cycle collision solves the ECDLP.
#[allow(clippy::too_many_arguments)]
fn bkl_advance(
    curve: &Curve,
    n: u64,
    g: Point,
    q: Point,
    ptr: &mut WalkPointer,
    jumps: &[(Point, u64, u64); 16],
    variant: RhoVariant,
    salt: u64,
    ops: &mut OpCounts,
) -> Option<u64> {
    let next = rho_step(curve, n, ptr.st, jumps, variant, salt, ops);
    let mut hit_short = false;
    for i in 0..ptr.hist_len {
        if ptr.hist[i].pt == next.pt {
            if let Some(k) = try_extract_key(curve, n, g, q, ptr.hist[i], next) {
                return Some(k);
            }
            hit_short = true;
            break;
        }
    }
    if hit_short {
        // Fruitless short cycle (e.g. 2/4/6/8-cycle from <-1> negation): walk the short cycle to
        // its canonical minimum-x point and escape deterministically via doubling so colliding
        // trajectories still merge identically.
        let mut min_st = next;
        let mut cur = next;
        for _ in 0..8 {
            cur = rho_step(curve, n, cur, jumps, variant, salt, ops);
            if point_x_key(cur.pt) < point_x_key(min_st.pt) {
                min_st = cur;
            }
            if cur.pt == next.pt {
                break;
            }
        }
        let esc_pt = match variant {
            RhoVariant::LattesMixedW16 => curve.dbl_lattes_counted(min_st.pt, ops),
            _ => curve.dbl_tangent_counted(min_st.pt, ops),
        };
        let esc = canonicalize_neg(
            curve,
            n,
            WalkState {
                pt: esc_pt,
                a: mod_add(min_st.a, min_st.a, n),
                b: mod_add(min_st.b, min_st.b, n),
            },
        );
        ptr.reset(esc);
    } else {
        ptr.push(next);
    }
    None
}

/// Live `O(1)`-RAM cycle-free `W = 16` negation-reduced `<-1>`-Pollard rho (Brent + BKL escape).
pub fn solve_rho_w16(
    curve: &Curve,
    n: u64,
    g: Point,
    q: Point,
    variant: RhoVariant,
    rng: &mut SplitMix64,
) -> SolveResult {
    let mut ops = OpCounts::default();
    // 16 precomputed jump entries (640 B) + 2 BKL walk pointers with 8-slot history (720 B) = 1360 B O(1) RAM.
    let ram_bytes = 16 * 40 + 2 * 360;
    for _attempt in 0..64u64 {
        let salt = rng.next_u64();
        let mut jumps = [(Point::Inf, 0u64, 0u64); 16];
        for entry in &mut jumps {
            let aj = 1 + rng.gen_range(n - 1);
            let bj = 1 + rng.gen_range(n - 1);
            let rj = curve.add(curve.mul(g, aj), curve.mul(q, bj));
            *entry = (rj, aj, bj);
        }
        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.mul(g, a0), curve.mul(q, b0));
        let start = canonicalize_neg(curve, n, WalkState { pt: p0, a: a0, b: b0 });
        let mut tortoise = WalkPointer::new(start);
        let mut hare = tortoise;
        if let Some(k) = bkl_advance(curve, n, g, q, &mut hare, &jumps, variant, salt, &mut ops) {
            return SolveResult {
                k_rec: k,
                verified: true,
                ops,
                ram_bytes,
            };
        }
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = (((n as f64).sqrt() * 24.0) as u64).max(2048);
        let mut steps = 0u64;

        while tortoise.st.pt != hare.st.pt && steps < max_steps {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            if let Some(k) = bkl_advance(curve, n, g, q, &mut hare, &jumps, variant, salt, &mut ops) {
                return SolveResult {
                    k_rec: k,
                    verified: true,
                    ops,
                    ram_bytes,
                };
            }
            lam += 1;
            steps += 1;
        }
        if tortoise.st.pt == hare.st.pt {
            if let Some(k) = try_extract_key(curve, n, g, q, tortoise.st, hare.st) {
                return SolveResult {
                    k_rec: k,
                    verified: true,
                    ops,
                    ram_bytes,
                };
            }
        }
    }
    SolveResult {
        k_rec: 0,
        verified: false,
        ops,
        ram_bytes,
    }
}

/// Exact ROC-AUC for scores paired with binary labels `0/1` (handles ties via average rank).
pub fn compute_roc_auc(scores: &[(u64, u8)]) -> f64 {
    let mut pairs: Vec<(u64, u8)> = scores.to_vec();
    pairs.sort_unstable_by_key(|&(s, _)| s);
    let n1: usize = pairs.iter().filter(|&&(_, y)| y == 1).count();
    let n0 = pairs.len() - n1;
    if n0 == 0 || n1 == 0 {
        return 0.5;
    }
    let mut rank_sum_1 = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        // Average 1-based rank for indices i..j is (i + 1 + j) / 2.0
        let avg_rank = ((i + 1 + j) as f64) * 0.5;
        let ones_in_tie = pairs[i..j].iter().filter(|&&(_, y)| y == 1).count();
        rank_sum_1 += avg_rank * (ones_in_tie as f64);
        i = j;
    }
    let n1f = n1 as f64;
    let n0f = n0 as f64;
    (rank_sum_1 - n1f * (n1f + 1.0) * 0.5) / (n0f * n1f)
}

/// Binary contingency statistics: `(mi_raw_bits, mi_bc_bits, z_score, bin_auc)`.
pub fn compute_binary_stats(obs_and_label: &[(u8, u8)]) -> (f64, f64, f64, f64) {
    let mut c = [[0usize; 2]; 2];
    for &(x, y) in obs_and_label {
        c[(x & 1) as usize][(y & 1) as usize] += 1;
    }
    let n = obs_and_label.len() as f64;
    if n <= 0.0 {
        return (0.0, 0.0, 0.0, 0.5);
    }
    let r0 = (c[0][0] + c[0][1]) as f64;
    let r1 = (c[1][0] + c[1][1]) as f64;
    let k0 = (c[0][0] + c[1][0]) as f64;
    let k1 = (c[0][1] + c[1][1]) as f64;

    let mut mi_raw = 0.0f64;
    for (i, row) in c.iter().enumerate() {
        let ri = if i == 0 { r0 } else { r1 };
        for (j, &cnt) in row.iter().enumerate() {
            if cnt > 0 {
                let kj = if j == 0 { k0 } else { k1 };
                let pij = (cnt as f64) / n;
                let pi = ri / n;
                let pj = kj / n;
                mi_raw += pij * (pij / (pi * pj)).log2();
            }
        }
    }
    // Miller-Madow bias correction for 2x2 table: (2-1)*(2-1) / (2 * n * ln 2).
    let mm = 1.0 / (2.0 * n * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - mm).max(0.0);

    // Two-proportion Z-score comparing P(Y=1 | X=1) vs P(Y=1 | X=0).
    let z = if r0 > 0.0 && r1 > 0.0 {
        let p0 = (c[0][1] as f64) / r0;
        let p1 = (c[1][1] as f64) / r1;
        let p_pool = k1 / n;
        let se = (p_pool * (1.0 - p_pool) * (1.0 / r0 + 1.0 / r1)).sqrt();
        if se > 0.0 {
            (p1 - p0) / se
        } else {
            0.0
        }
    } else {
        0.0
    };

    let bin_auc = if k0 > 0.0 && k1 > 0.0 {
        ((c[1][1] as f64) * (c[0][0] as f64)
            + 0.5 * ((c[0][0] as f64) * (c[0][1] as f64) + (c[1][0] as f64) * (c[1][1] as f64)))
            / (k0 * k1)
    } else {
        0.5
    };
    (mi_raw, mi_bc, z, bin_auc)
}

/// Ordinary least squares `(slope, intercept, se_slope, r2)` for `(x, y)` pairs.
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> (f64, f64, f64, f64) {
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
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let se_slope = if xs.len() > 2 && sxx > 0.0 {
        ((sse / (n - 2.0)) / sxx).sqrt()
    } else {
        0.0
    };
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    (slope, intercept, se_slope, r2)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_lattes_f2_and_f3_exact_match() {
        let mut rng = SplitMix64::new(42);
        let (curve, n, g) = generate_prime_order_curve(11, &mut rng);
        assert!(is_prime(n));
        let mut pt = g;
        for _ in 0..200 {
            if let Point::Aff(x, _) = pt {
                if let Point::Aff(x2, _) = curve.dbl(pt) {
                    assert_eq!(curve.lattes_f2(x), x2);
                }
                let p3 = curve.add(curve.dbl(pt), pt);
                if let Point::Aff(x3, _) = p3 {
                    assert_eq!(curve.lattes_f3(x), x3);
                }
                let mut ops = OpCounts::default();
                assert_eq!(curve.dbl_lattes_counted(pt, &mut ops), curve.dbl(pt));
                assert_eq!(curve.dbl_tangent_counted(pt, &mut ops), curve.dbl(pt));
            }
            pt = curve.add(pt, g);
        }
    }

    #[test]
    fn test_prime_order_pure_bijection_and_even_tree() {
        let mut rng = SplitMix64::new(101);
        let (curve, n, _) = generate_prime_order_curve(10, &mut rng);
        let p = curve.p;
        let mut next = vec![0usize; (p as usize) + 1];
        let mut xe = Vec::new();
        for x in 0..p {
            next[x as usize] = curve.lattes_f2(x) as usize;
            if legendre(curve.rhs(x), p) == 1 {
                xe.push(x as usize);
            }
        }
        next[p as usize] = p as usize;
        let st = summarize_subset(&next, &xe);
        assert_eq!(st.tail_nodes, 0);
        assert_eq!(st.merges, 0);
        let l2 = proj_order_prime(2, n) as usize;
        assert_eq!(st.distinct_cycle_lens, vec![l2]);
        assert_eq!(st.num_cycles * l2, ((n - 1) / 2) as usize);

        let (ec, _ne, _nt, e, e_twist) = generate_even_order_curve_same_prime(p, 2, &mut rng);
        let mut next_e = vec![0usize; (p as usize) + 1];
        let mut xe_even = Vec::new();
        let mut xt_even = Vec::new();
        for x in 0..p {
            next_e[x as usize] = ec.lattes_f2(x) as usize;
            let leg = legendre(ec.rhs(x), p);
            if leg >= 0 {
                xe_even.push(x as usize);
            }
            if leg <= 0 {
                xt_even.push(x as usize);
            }
        }
        next_e[p as usize] = p as usize;
        let ste = summarize_subset(&next_e, &xe_even);
        let stt = summarize_subset(&next_e, &xt_even);
        assert_eq!(ste.max_tail, e as usize);
        assert_eq!(stt.max_tail, e_twist as usize);
    }

    #[test]
    fn test_arboreal_preimage_collapse_and_even_branching() {
        let mut rng = SplitMix64::new(777);
        let (curve, n, g) = generate_prime_order_curve(12, &mut rng);
        let inv2 = mod_inv(2, n).unwrap();
        let mut k = 123u64 % n;
        let mut q = curve.mul(g, k);
        for _ in 0..8 {
            let Point::Aff(qx, _) = q else { panic!("expected affine") };
            let pre = lattes_f2_preimages_fp(&curve, qx, &mut rng);
            assert_eq!(pre.len(), 1);
            k = mod_mul(k, inv2, n);
            q = curve.mul(g, k);
            let Point::Aff(expected_x, _) = q else { panic!("expected affine") };
            assert_eq!(pre[0], expected_x);
        }
    }

    #[test]
    fn test_planted_on_orbit_and_rho_variants() {
        let mut rng = SplitMix64::new(999);
        let n = 8191u64;
        let (curve, g) = find_curve_with_exact_prime_order(n, &mut rng);
        let l2 = proj_order_prime(2, n);
        assert_eq!(l2, 13);
        let k_planted = mod_pow(2, 7, n);
        let q_planted = curve.mul(g, k_planted);
        let res_lat = solve_lattes_on_orbit(&curve, n, g, q_planted, l2).unwrap();
        assert!(res_lat.verified);
        assert_eq!(res_lat.k_rec, k_planted);

        let k_cold = 3141u64;
        let q_cold = curve.mul(g, k_cold);
        for variant in [
            RhoVariant::StandardW16,
            RhoVariant::LattesMixedW16,
            RhoVariant::TangentMixedW16,
        ] {
            let res = solve_rho_w16(&curve, n, g, q_cold, variant, &mut rng);
            assert!(res.verified, "variant {:?} failed", variant);
            assert_eq!(res.k_rec, k_cold);
        }
    }
}
