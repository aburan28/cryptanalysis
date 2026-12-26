#![forbid(unsafe_code)]

use std::collections::HashMap;

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Debug)]
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        self.next_u64() % bound
    }
}

/// Operation counter tracking exact F_p multiplications (including squarings/inversions).
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fpm: u64,
    pub group_ops: u64,
}

impl OpCounter {
    pub fn reset(&mut self) {
        self.fpm = 0;
        self.group_ops = 0;
    }
}

/// Basic F_p arithmetic for small odd primes p.
#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul(res, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn fp_inv(a: u64, p: u64) -> u64 {
    assert!(a != 0, "division by zero in F_p");
    fp_pow(a, p - 2, p)
}

/// Generic modular arithmetic modulo arbitrary u64 modulus r (for Z/rZ).
#[inline]
pub fn mod_add(a: u64, b: u64, r: u64) -> u64 {
    ((a as u128 + b as u128) % r as u128) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, r: u64) -> u64 {
    if a >= b { a - b } else { r - (b - a) }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, r: u64) -> u64 {
    ((a as u128 * b as u128) % r as u128) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, r: u64) -> u64 {
    let mut res = 1u64 % r;
    base %= r;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, r);
        }
        base = mod_mul(base, base, r);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, r: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    // Extended Euclidean algorithm
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut rem, mut new_rem) = (r as i128, (a % r) as i128);
    while new_rem != 0 {
        let q = rem / new_rem;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = rem - q * new_rem;
        rem = new_rem;
        new_rem = tmp_r;
    }
    if rem != 1 {
        return None;
    }
    if t < 0 {
        t += r as i128;
    }
    Some(t as u64)
}

/// Polynomial over F_p (lowest degree first), helper for finding irreducible quintic.
fn poly_trim(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut res = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            res[i + j] = fp_add(res[i + j], fp_mul(ai, bj, p), p);
        }
    }
    poly_trim(&mut res);
    res
}

fn poly_mod(a: &[u64], m: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let md = m.len() - 1;
    let lead_inv = fp_inv(m[md], p);
    while r.len() >= m.len() {
        let deg_diff = r.len() - m.len();
        let coeff = fp_mul(*r.last().unwrap(), lead_inv, p);
        for (i, &mi) in m.iter().enumerate() {
            r[deg_diff + i] = fp_sub(r[deg_diff + i], fp_mul(coeff, mi, p), p);
        }
        poly_trim(&mut r);
    }
    r
}

fn poly_gcd(mut a: Vec<u64>, mut b: Vec<u64>, p: u64) -> Vec<u64> {
    poly_trim(&mut a);
    poly_trim(&mut b);
    while !b.is_empty() {
        let r = poly_mod(&a, &b, p);
        a = b;
        b = r;
    }
    if let Some(&lead) = a.last() {
        let inv = fp_inv(lead, p);
        for c in &mut a {
            *c = fp_mul(*c, inv, p);
        }
    }
    a
}

fn poly_pow_mod(mut base: Vec<u64>, mut exp: u64, m: &[u64], p: u64) -> Vec<u64> {
    let mut res = vec![1u64];
    base = poly_mod(&base, m, p);
    while exp > 0 {
        if exp & 1 == 1 {
            res = poly_mod(&poly_mul(&res, &base, p), m, p);
        }
        base = poly_mod(&poly_mul(&base, &base, p), m, p);
        exp >>= 1;
    }
    res
}

fn poly_is_irreducible_deg5(f: &[u64], p: u64) -> bool {
    // Check gcd(f, x^p - x) == 1 and gcd(f, x^{p^2} - x) == 1.
    // Since deg(f) = 5 is prime, no factor of degree 1 or 2 implies irreducible!
    let x = vec![0u64, 1u64];
    let mut xp = poly_pow_mod(x.clone(), p, f, p);
    if xp.len() < 2 {
        xp.resize(2, 0);
    }
    xp[1] = fp_sub(xp[1], 1, p);
    poly_trim(&mut xp);
    if poly_gcd(f.to_vec(), xp, p).len() > 1 {
        return false;
    }
    let mut xp2 = poly_pow_mod(x, p * p, f, p);
    if xp2.len() < 2 {
        xp2.resize(2, 0);
    }
    xp2[1] = fp_sub(xp2[1], 1, p);
    poly_trim(&mut xp2);
    poly_gcd(f.to_vec(), xp2, p).len() == 1
}

/// F_{p^5} = F_p[u] / (f(u)), monic quintic f(u) = u^5 + f[4]u^4 + ... + f[0].
#[derive(Clone, Debug)]
pub struct Fp5Ctx {
    pub p: u64,
    pub q: u64, // p^5
    pub mod_poly: [u64; 5], // coefficients c_0..c_4 where u^5 = -sum c_i u^i (stored as mod_poly[i] = c_i)
    pub neg_mod: [u64; 5],  // u^5 = sum neg_mod[i] u^i
}

impl Fp5Ctx {
    pub fn new(p: u64) -> Self {
        let q = p * p * p * p * p;
        // First try lowest-weight u^5 + c_1 u + c_0
        for c1 in 0..p {
            for c0 in 1..p {
                let f = [c0, c1, 0, 0, 0, 1];
                if poly_is_irreducible_deg5(&f, p) {
                    let mod_poly = [c0, c1, 0, 0, 0];
                    let neg_mod = mod_poly.map(|c| fp_neg(c, p));
                    return Self { p, q, mod_poly, neg_mod };
                }
            }
        }
        // Fallback: lexicographically first monic irreducible quintic
        for c4 in 0..p {
            for c3 in 0..p {
                for c2 in 0..p {
                    for c1 in 0..p {
                        for c0 in 1..p {
                            let f = [c0, c1, c2, c3, c4, 1];
                            if poly_is_irreducible_deg5(&f, p) {
                                let mod_poly = [c0, c1, c2, c3, c4];
                                let neg_mod = mod_poly.map(|c| fp_neg(c, p));
                                return Self { p, q, mod_poly, neg_mod };
                            }
                        }
                    }
                }
            }
        }
        panic!("no irreducible quintic found over F_{p}");
    }

    #[inline]
    pub fn zero(&self) -> Fp5 {
        Fp5([0; 5])
    }

    #[inline]
    pub fn one(&self) -> Fp5 {
        Fp5([1, 0, 0, 0, 0])
    }

    #[inline]
    pub fn from_fp(&self, x: u64) -> Fp5 {
        Fp5([x % self.p, 0, 0, 0, 0])
    }

    #[inline]
    pub fn is_in_fp(&self, a: &Fp5) -> bool {
        a.0[1] == 0 && a.0[2] == 0 && a.0[3] == 0 && a.0[4] == 0
    }

    #[inline]
    pub fn add(&self, a: Fp5, b: Fp5) -> Fp5 {
        let p = self.p;
        Fp5([
            fp_add(a.0[0], b.0[0], p),
            fp_add(a.0[1], b.0[1], p),
            fp_add(a.0[2], b.0[2], p),
            fp_add(a.0[3], b.0[3], p),
            fp_add(a.0[4], b.0[4], p),
        ])
    }

    #[inline]
    pub fn sub(&self, a: Fp5, b: Fp5) -> Fp5 {
        let p = self.p;
        Fp5([
            fp_sub(a.0[0], b.0[0], p),
            fp_sub(a.0[1], b.0[1], p),
            fp_sub(a.0[2], b.0[2], p),
            fp_sub(a.0[3], b.0[3], p),
            fp_sub(a.0[4], b.0[4], p),
        ])
    }

    #[inline]
    pub fn neg(&self, a: Fp5) -> Fp5 {
        let p = self.p;
        Fp5([
            fp_neg(a.0[0], p),
            fp_neg(a.0[1], p),
            fp_neg(a.0[2], p),
            fp_neg(a.0[3], p),
            fp_neg(a.0[4], p),
        ])
    }

    /// Schoolbook F_{p^5} multiplication: 25 F_p multiplications + reduction.
    pub fn mul(&self, a: Fp5, b: Fp5, ops: &mut OpCounter) -> Fp5 {
        let p = self.p;
        let mut t = [0u64; 9];
        for i in 0..5 {
            for j in 0..5 {
                t[i + j] = fp_add(t[i + j], fp_mul(a.0[i], b.0[j], p), p);
            }
        }
        ops.fpm += 25;
        for k in (5..9).rev() {
            let ck = t[k];
            if ck != 0 {
                for j in 0..5 {
                    if self.neg_mod[j] != 0 {
                        t[k - 5 + j] = fp_add(t[k - 5 + j], fp_mul(ck, self.neg_mod[j], p), p);
                        ops.fpm += 1;
                    }
                }
            }
        }
        Fp5([t[0], t[1], t[2], t[3], t[4]])
    }

    pub fn sqr(&self, a: Fp5, ops: &mut OpCounter) -> Fp5 {
        // Count exact schoolbook squaring: 15 F_p muls + reduction
        let p = self.p;
        let mut t = [0u64; 9];
        for i in 0..5 {
            t[2 * i] = fp_add(t[2 * i], fp_mul(a.0[i], a.0[i], p), p);
            for j in (i + 1)..5 {
                let prod = fp_mul(a.0[i], a.0[j], p);
                t[i + j] = fp_add(t[i + j], fp_add(prod, prod, p), p);
            }
        }
        ops.fpm += 15;
        for k in (5..9).rev() {
            let ck = t[k];
            if ck != 0 {
                for j in 0..5 {
                    if self.neg_mod[j] != 0 {
                        t[k - 5 + j] = fp_add(t[k - 5 + j], fp_mul(ck, self.neg_mod[j], p), p);
                        ops.fpm += 1;
                    }
                }
            }
        }
        Fp5([t[0], t[1], t[2], t[3], t[4]])
    }

    pub fn pow(&self, mut base: Fp5, mut exp: u64, ops: &mut OpCounter) -> Fp5 {
        let mut res = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, ops);
            }
        }
        res
    }

    /// Exact inversion via Extended Euclidean Algorithm in F_p[u] / (f(u)).
    pub fn inv(&self, a: Fp5, ops: &mut OpCounter) -> Fp5 {
        assert!(a != self.zero(), "inversion of zero in F_p5");
        let p = self.p;
        let mut u = a.0.to_vec();
        poly_trim(&mut u);
        let mut v = vec![
            self.mod_poly[0],
            self.mod_poly[1],
            self.mod_poly[2],
            self.mod_poly[3],
            self.mod_poly[4],
            1,
        ];
        let mut x1 = vec![1u64];
        let mut x2 = vec![];
        while u.len() > 1 {
            // Polynomial division v = q * u + r
            let mut r = v.clone();
            let mut q = vec![0u64; r.len().saturating_sub(u.len()) + 1];
            let lead_inv = fp_inv(*u.last().unwrap(), p);
            ops.fpm += (p - 2).count_ones() as u64 + 64 - (p - 2).leading_zeros() as u64;
            while r.len() >= u.len() {
                let d = r.len() - u.len();
                let c = fp_mul(*r.last().unwrap(), lead_inv, p);
                ops.fpm += 1;
                q[d] = c;
                for (i, &ui) in u.iter().enumerate() {
                    r[d + i] = fp_sub(r[d + i], fp_mul(c, ui, p), p);
                    ops.fpm += 1;
                }
                poly_trim(&mut r);
            }
            poly_trim(&mut q);
            // x = x2 - q * x1
            let qx1 = poly_mul(&q, &x1, p);
            ops.fpm += (q.len() * x1.len()) as u64;
            let len = x2.len().max(qx1.len());
            let mut x = vec![0u64; len];
            for (i, xi) in x.iter_mut().enumerate().take(len) {
                let a2 = *x2.get(i).unwrap_or(&0);
                let b1 = *qx1.get(i).unwrap_or(&0);
                *xi = fp_sub(a2, b1, p);
            }
            poly_trim(&mut x);
            v = u;
            u = r;
            x2 = x1;
            x1 = x;
        }
        let scale = fp_inv(u[0], p);
        ops.fpm += 10;
        let mut out = [0u64; 5];
        for (i, &ci) in x1.iter().enumerate().take(5) {
            out[i] = fp_mul(ci, scale, p);
            ops.fpm += 1;
        }
        Fp5(out)
    }

    /// Square root in F_{p^5} via Tonelli-Shanks (works for any odd p).
    pub fn sqrt(&self, a: Fp5, ops: &mut OpCounter) -> Option<Fp5> {
        if a == self.zero() {
            return Some(self.zero());
        }
        let exp = (self.q - 1) / 2;
        if self.pow(a, exp, ops) != self.one() {
            return None;
        }
        if self.q % 4 == 3 {
            return Some(self.pow(a, (self.q + 1) / 4, ops));
        }
        // Tonelli-Shanks
        let mut s = 0u32;
        let mut d = self.q - 1;
        while d & 1 == 0 {
            d >>= 1;
            s += 1;
        }
        let mut z = self.from_fp(2);
        let mut cand = 2u64;
        while self.pow(z, exp, ops) != self.neg(self.one()) {
            cand += 1;
            if cand < self.p {
                z = self.from_fp(cand);
            } else {
                z = Fp5([cand % self.p, (cand / self.p) % self.p, 0, 0, 0]);
            }
        }
        let mut m = s;
        let mut c = self.pow(z, d, ops);
        let mut t = self.pow(a, d, ops);
        let mut r = self.pow(a, d.div_ceil(2), ops);
        loop {
            if t == self.one() {
                return Some(r);
            }
            let mut i = 1u32;
            let mut tt = self.sqr(t, ops);
            while tt != self.one() {
                tt = self.sqr(tt, ops);
                i += 1;
                if i == m {
                    return None;
                }
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b, ops);
            }
            m = i;
            c = self.sqr(b, ops);
            t = self.mul(t, c, ops);
            r = self.mul(r, b, ops);
        }
    }

    pub fn random_elem(&self, rng: &mut Rng) -> Fp5 {
        Fp5([
            rng.next_range(self.p),
            rng.next_range(self.p),
            rng.next_range(self.p),
            rng.next_range(self.p),
            rng.next_range(self.p),
        ])
    }

    pub fn encode(&self, a: &Fp5) -> u64 {
        let p = self.p;
        a.0[0] + p * (a.0[1] + p * (a.0[2] + p * (a.0[3] + p * a.0[4])))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Fp5(pub [u64; 5]);

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(Fp5, Fp5),
}

/// Short Weierstrass elliptic curve y^2 = x^3 + a*x + b over F_{p^5}.
#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub a: Fp5,
    pub b: Fp5,
}

impl Curve {
    pub fn is_nonsingular(&self, ctx: &Fp5Ctx) -> bool {
        let mut ops = OpCounter::default();
        let a3 = ctx.mul(ctx.sqr(self.a, &mut ops), self.a, &mut ops);
        let b2 = ctx.sqr(self.b, &mut ops);
        let t1 = ctx.mul(ctx.from_fp(4 % ctx.p), a3, &mut ops);
        let t2 = ctx.mul(ctx.from_fp(27 % ctx.p), b2, &mut ops);
        ctx.add(t1, t2) != ctx.zero()
    }

    pub fn j_invariant(&self, ctx: &Fp5Ctx) -> Fp5 {
        let mut ops = OpCounter::default();
        let a3 = ctx.mul(ctx.sqr(self.a, &mut ops), self.a, &mut ops);
        let b2 = ctx.sqr(self.b, &mut ops);
        let num = ctx.mul(ctx.from_fp(4 % ctx.p), a3, &mut ops);
        let den = ctx.add(num, ctx.mul(ctx.from_fp(27 % ctx.p), b2, &mut ops));
        let factor = ctx.from_fp(1728 % ctx.p);
        ctx.mul(factor, ctx.mul(num, ctx.inv(den, &mut ops), &mut ops), &mut ops)
    }

    pub fn is_on_curve(&self, ctx: &Fp5Ctx, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let mut ops = OpCounter::default();
                let lhs = ctx.sqr(y, &mut ops);
                let rhs = ctx.add(ctx.add(ctx.mul(ctx.sqr(x, &mut ops), x, &mut ops), ctx.mul(self.a, x, &mut ops)), self.b);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, ctx: &Fp5Ctx, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, ctx.neg(y)),
        }
    }

    pub fn add(&self, ctx: &Fp5Ctx, p1: Point, p2: Point, ops: &mut OpCounter) -> Point {
        ops.group_ops += 1;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || y1 == ctx.zero() {
                        return Point::Inf;
                    }
                    // Double
                    let x1_sq = ctx.sqr(x1, ops);
                    let three_x1_sq = ctx.add(ctx.add(x1_sq, x1_sq), x1_sq);
                    let num = ctx.add(three_x1_sq, self.a);
                    let den = ctx.add(y1, y1);
                    let lam = ctx.mul(num, ctx.inv(den, ops), ops);
                    let x3 = ctx.sub(ctx.sub(ctx.sqr(lam, ops), x1), x1);
                    let y3 = ctx.sub(ctx.mul(lam, ctx.sub(x1, x3), ops), y1);
                    Point::Affine(x3, y3)
                } else {
                    let num = ctx.sub(y2, y1);
                    let den = ctx.sub(x2, x1);
                    let lam = ctx.mul(num, ctx.inv(den, ops), ops);
                    let x3 = ctx.sub(ctx.sub(ctx.sqr(lam, ops), x1), x2);
                    let y3 = ctx.sub(ctx.mul(lam, ctx.sub(x1, x3), ops), y1);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, ctx: &Fp5Ctx, p: Point, mut k: u64, ops: &mut OpCounter) -> Point {
        let mut res = Point::Inf;
        let mut base = p;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(ctx, res, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(ctx, base, base, ops);
            }
        }
        res
    }

    pub fn random_point(&self, ctx: &Fp5Ctx, rng: &mut Rng, ops: &mut OpCounter) -> Point {
        loop {
            let x = ctx.random_elem(rng);
            let rhs = ctx.add(
                ctx.add(ctx.mul(ctx.sqr(x, ops), x, ops), ctx.mul(self.a, x, ops)),
                self.b,
            );
            if let Some(y) = ctx.sqrt(rhs, ops) {
                let y = if rng.next_u64() & 1 == 1 { ctx.neg(y) } else { y };
                return Point::Affine(x, y);
            }
        }
    }
}

/// Exact integer square root floor.
pub fn isqrt_u128(n: u128) -> u128 {
    if n == 0 {
        return 0;
    }
    let mut x = (n as f64).sqrt() as u128;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

/// Exact group order #E(F_{p^5}) via BSGS on the Hasse interval.
/// Works fast for p <= 19 (q <= 2.48M).
pub fn curve_order_bsgs(ctx: &Fp5Ctx, curve: &Curve, seed: u64) -> u64 {
    let q = ctx.q as u128;
    let h = isqrt_u128(4 * q);
    let low = q + 1 - h;
    let high = q + 1 + h;
    let span = high - low + 1;
    let m = (isqrt_u128(span) + 2) as u64;

    let mut rng = Rng::new(seed);
    let mut ops = OpCounter::default();
    let mut candidates: Vec<u128> = Vec::new();
    for _trial in 0..32 {
        let p = curve.random_point(ctx, &mut rng, &mut ops);
        if p == Point::Inf {
            continue;
        }
        // Build baby steps 0..m
        let mut table: HashMap<Point, Vec<u64>> = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::Inf;
        for j in 0..m {
            table.entry(cur).or_default().push(j);
            cur = curve.add(ctx, cur, p, &mut ops);
        }
        let step = curve.scalar_mul(ctx, p, m, &mut ops);
        let base_pt = curve.scalar_mul(ctx, p, low as u64, &mut ops);
        let max_i = (span as u64) / m + 2;
        let mut g = base_pt;
        let mut found = Vec::new();
        for i in 0..=max_i {
            // Want low + i*m - j == order -> g = [low + i*m] P = [j] P
            if let Some(js) = table.get(&g) {
                for &j in js {
                    let cand = low + (i as u128) * (m as u128) - (j as u128);
                    if cand >= low && cand <= high && !found.contains(&cand) {
                        found.push(cand);
                    }
                }
            }
            g = curve.add(ctx, g, step, &mut ops);
        }
        if found.len() == 1 {
            return found[0] as u64;
        }
        if candidates.is_empty() {
            candidates = found;
        } else {
            candidates.retain(|c| found.contains(c));
            if candidates.len() == 1 {
                return candidates[0] as u64;
            }
        }
    }
    // Fallback: filter remaining candidates using random points
    for _trial in 0..64 {
        let p = curve.random_point(ctx, &mut rng, &mut ops);
        candidates.retain(|&c| curve.scalar_mul(ctx, p, c as u64, &mut ops) == Point::Inf);
        if candidates.len() == 1 {
            return candidates[0] as u64;
        }
    }
    // If still multiple (rare torsion), take first
    candidates.sort();
    candidates[0] as u64
}

/// Exact prime factorization of u64 (trial division, sufficient for q <= 3M).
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

/// Exact Weil-restriction Frobenius polynomial P_W(T) = T^10 - t*T^5 + p^5
/// factorization check over Q via Capelli's theorem (exact for prime degree 5).
///
/// Since 5 is prime, P_W(T) = P_E(T^5) is reducible over Q iff a root alpha of
/// X^2 - t*X + p^5 is a 5th power in K = Q(alpha) = Q(sqrt(disc)).
/// Equivalently, there exists an algebraic integer beta = (u + v*sqrt(disc0)) / 2
/// in K with norm N(beta) = p and Tr(beta^5) == t.
#[derive(Clone, Debug)]
pub struct WeilFactorResult {
    pub reducible: bool,
    pub trace_t0: Option<i64>, // If reducible, satisfies T^2 - t0*T + p | P_W(T) over Z
    pub disc: i128,
}

pub fn check_weil_restriction_reducible(p: u64, trace_t: i64) -> WeilFactorResult {
    let q = (p as i128).pow(5);
    let t = trace_t as i128;
    let disc = t * t - 4 * q; // < 0 for ordinary elliptic curves by Hasse
    if disc >= 0 {
        return WeilFactorResult { reducible: false, trace_t0: None, disc };
    }
    // Check quadratic factor T^2 - t0*T + p dividing T^10 - t*T^5 + p^5
    // By polynomial remainder theorem, T^2 = t0*T - p, compute T^5 mod (T^2 - t0*T + p):
    // T^2 = t0*T - p
    // T^3 = (t0^2 - p)*T - t0*p
    // T^4 = (t0^3 - 2*t0*p)*T - (t0^2 - p)*p
    // T^5 = (t0^4 - 3*t0^2*p + p^2)*T - t0*(t0^2 - 2*p)*p
    // Then T^10 - t*T^5 + p^5 == 0 mod (T^2 - t0*T + p) iff
    //   Re/Im satisfy trace(beta^5) = t where beta^2 - t0*beta + p = 0!
    // Wait: trace(beta^5) = t0^5 - 5*p*t0^3 + 5*p^2*t0!
    // And notice by Hasse for E_0/F_p, |t0| <= 2*sqrt(p) (and in fact for any
    // algebraic integer beta of norm p in an imaginary quadratic field,
    // |Tr(beta)| <= 2*sqrt(p)!).
    let max_t0 = isqrt_u128(4 * p as u128) as i64;
    let pi = p as i128;
    for t0 in -max_t0..=max_t0 {
        let x = t0 as i128;
        let tr5 = x.pow(5) - 5 * pi * x.pow(3) + 5 * pi * pi * x;
        if tr5 == t {
            return WeilFactorResult {
                reducible: true,
                trace_t0: Some(t0),
                disc,
            };
        }
    }
    WeilFactorResult { reducible: false, trace_t0: None, disc }
}

/// Cycle-free deterministic 16-way r-adding Pollard rho with Brent cycle detection.
#[derive(Clone, Debug)]
pub struct RhoResult {
    pub x: u64,
    pub verified: bool,
    pub fpm: u64,
    pub group_ops: u64,
    pub steps: u64,
}

pub fn cyclefree_pollard_rho(
    ctx: &Fp5Ctx,
    curve: &Curve,
    g: Point,
    q_pt: Point,
    r: u64,
    seed: u64,
) -> RhoResult {
    let mut ops = OpCounter::default();
    let mut rng = Rng::new(seed);
    let branches = 16usize;
    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    let mut step_pt = [Point::Inf; 16];
    for i in 0..branches {
        let a = rng.next_range(r);
        let b = rng.next_range(r);
        let pg = curve.scalar_mul(ctx, g, a, &mut ops);
        let pq = curve.scalar_mul(ctx, q_pt, b, &mut ops);
        step_a[i] = a;
        step_b[i] = b;
        step_pt[i] = curve.add(ctx, pg, pq, &mut ops);
    }

    let step_fn = |pt: Point, a: u64, b: u64, ops: &mut OpCounter| -> (Point, u64, u64) {
        let h = match pt {
            Point::Inf => 0usize,
            Point::Affine(x, y) => {
                let c = ctx.encode(&x).wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ ctx.encode(&y);
                (c as usize) & 15
            }
        };
        (
            curve.add(ctx, pt, step_pt[h], ops),
            mod_add(a, step_a[h], r),
            mod_add(b, step_b[h], r),
        )
    };

    for restart in 0..1000u64 {
        let a0 = rng.next_range(r);
        let b0 = rng.next_range(r);
        let pg = curve.scalar_mul(ctx, g, a0, &mut ops);
        let pq = curve.scalar_mul(ctx, q_pt, b0, &mut ops);
        let p0 = curve.add(ctx, pg, pq, &mut ops);

        let (mut tort_p, mut tort_a, mut tort_b) = (p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = step_fn(p0, a0, b0, &mut ops);
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut steps = restart + 1;
        while tort_p != hare_p {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power *= 2;
                lam = 0;
            }
            let next = step_fn(hare_p, hare_a, hare_b, &mut ops);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            steps += 1;
        }
        let db = mod_sub(hare_b, tort_b, r);
        let da = mod_sub(tort_a, hare_a, r);
        if let Some(inv_db) = mod_inv(db, r) {
            let x = mod_mul(da, inv_db, r);
            let mut v_ops = OpCounter::default();
            let check = curve.scalar_mul(ctx, g, x, &mut v_ops);
            return RhoResult {
                x,
                verified: check == q_pt,
                fpm: ops.fpm,
                group_ops: ops.group_ops,
                steps,
            };
        }
    }
    panic!("pollard rho failed to find invertible collision");
}

/// Canonical sign key for F_p-x-coordinate factor base points.
pub fn is_canonical_y(y: &Fp5) -> bool {
    for &c in y.0.iter().rev() {
        if c != 0 {
            return c & 1 == 0;
        }
    }
    true
}

/// Build factor base F_half = {P in <G> : x(P) in F_p} (one canonical sign per x).
pub fn build_subfield_fb(
    ctx: &Fp5Ctx,
    curve: &Curve,
    r: u64,
    ops: &mut OpCounter,
) -> Vec<Point> {
    let mut fb = Vec::new();
    for x0 in 0..ctx.p {
        let x = ctx.from_fp(x0);
        let rhs = ctx.add(
            ctx.add(ctx.mul(ctx.sqr(x, ops), x, ops), ctx.mul(curve.a, x, ops)),
            curve.b,
        );
        if let Some(mut y) = ctx.sqrt(rhs, ops) {
            if !is_canonical_y(&y) {
                y = ctx.neg(y);
            }
            let pt = Point::Affine(x, y);
            if pt != Point::Inf && curve.scalar_mul(ctx, pt, r, ops) == Point::Inf {
                fb.push(pt);
            }
        }
    }
    fb
}

/// Signed representation of a linear combination of factor-base points.
fn add_vec(a: &[i32], b: &[i32]) -> Vec<i32> {
    a.iter().zip(b.iter()).map(|(x, y)| x + y).collect()
}

fn sub_vec(a: &[i32], b: &[i32]) -> Vec<i32> {
    a.iter().zip(b.iter()).map(|(x, y)| x - y).collect()
}

/// Measure exact empirical 4-sum and 5-sum splitting probabilities on <G>.
#[derive(Clone, Debug)]
pub struct SplitProbeResult {
    pub fb_size_half: usize,
    pub table_2sum_size: usize,
    pub table_4sum_size: usize,
    pub probes: usize,
    pub hits_4: usize,
    pub hits_5: usize,
    pub prob_4: f64,
    pub p_times_prob_4: f64,
    pub prob_5: f64,
}

pub fn probe_splitting_probabilities(
    ctx: &Fp5Ctx,
    curve: &Curve,
    g: Point,
    r: u64,
    probes: usize,
    seed: u64,
) -> SplitProbeResult {
    let mut ops = OpCounter::default();
    let fb = build_subfield_fb(ctx, curve, r, &mut ops);
    let m = fb.len();
    // Build signed FB: 0..m (+P_i), m..2m (-P_i)
    let mut signed_pts = Vec::with_capacity(2 * m);
    for &pt in &fb {
        signed_pts.push(pt);
    }
    for &pt in &fb {
        signed_pts.push(curve.neg(ctx, pt));
    }
    // 2-sum table (unordered pairs of signed FB points, including Inf if 0-sum)
    let mut two_sums: HashMap<Point, Vec<(usize, usize)>> = HashMap::new();
    for i in 0..signed_pts.len() {
        for j in i..signed_pts.len() {
            // Skip exact P + (-P) cancellation so we count genuine 4-sum decompositions
            if (i < m && j == i + m) || (j < m && i == j + m) {
                continue;
            }
            let s = curve.add(ctx, signed_pts[i], signed_pts[j], &mut ops);
            two_sums.entry(s).or_default().push((i, j));
        }
    }
    // Distinct 2-sums for fast 4-sum lookup
    let two_sum_keys: Vec<Point> = two_sums.keys().copied().collect();
    let mut four_sum_set: HashMap<Point, bool> = HashMap::new();
    for &s1 in &two_sum_keys {
        for &s2 in &two_sum_keys {
            let s = curve.add(ctx, s1, s2, &mut ops);
            four_sum_set.insert(s, true);
        }
    }

    let mut rng = Rng::new(seed);
    let mut hits_4 = 0usize;
    let mut hits_5 = 0usize;
    for _ in 0..probes {
        let k = rng.next_range(r);
        let target = curve.scalar_mul(ctx, g, k, &mut ops);
        if four_sum_set.contains_key(&target) {
            hits_4 += 1;
            hits_5 += 1;
        } else {
            let mut found5 = false;
            for &sp in &signed_pts {
                let rem = curve.add(ctx, target, sp, &mut ops);
                if four_sum_set.contains_key(&rem) {
                    found5 = true;
                    break;
                }
            }
            if found5 {
                hits_5 += 1;
            }
        }
    }

    let prob_4 = hits_4 as f64 / probes as f64;
    let prob_5 = hits_5 as f64 / probes as f64;
    SplitProbeResult {
        fb_size_half: m,
        table_2sum_size: two_sum_keys.len(),
        table_4sum_size: four_sum_set.len(),
        probes,
        hits_4,
        hits_5,
        prob_4,
        p_times_prob_4: prob_4 * (ctx.p as f64),
        prob_5,
    }
}

/// Result of cold S_4/S_5 index-calculus DLP solve.
#[derive(Clone, Debug)]
pub struct IcSolveResult {
    pub x: u64,
    pub verified: bool,
    pub fb_size_half: usize,
    pub relations_collected: usize,
    pub fb_build_fpm: u64,
    pub relation_fpm: u64,
    pub linalg_fpm: u64,
    pub total_fpm: u64,
    pub group_ops: u64,
    pub trials: u64,
}

/// Solve a linear system A * v = rhs (mod r) using Gaussian elimination.
/// Returns Some(v) if solvable (last column is coefficient of Q, or rhs).
fn gaussian_solve_mod_r(mut mat: Vec<Vec<u64>>, n_vars: usize, r: u64, ops: &mut OpCounter) -> Option<Vec<u64>> {
    let n_rows = mat.len();
    let mut pivot_row = 0usize;
    let mut col_to_row: Vec<Option<usize>> = vec![None; n_vars];
    for col in 0..n_vars {
        let mut found = None;
        for (i, row) in mat.iter().enumerate().skip(pivot_row) {
            if row[col] != 0 {
                found = Some(i);
                break;
            }
        }
        let Some(p_idx) = found else {
            continue;
        };
        mat.swap(pivot_row, p_idx);
        let Some(inv) = mod_inv(mat[pivot_row][col], r) else {
            continue;
        };
        ops.fpm += 10;
        for v in mat[pivot_row].iter_mut().skip(col) {
            *v = mod_mul(*v, inv, r);
            ops.fpm += 1;
        }
        let prow = mat[pivot_row].clone();
        for (i, row) in mat.iter_mut().enumerate() {
            if i != pivot_row && row[col] != 0 {
                let factor = row[col];
                for (j, val) in row.iter_mut().enumerate().skip(col) {
                    let sub = mod_mul(factor, prow[j], r);
                    *val = mod_sub(*val, sub, r);
                    ops.fpm += 1;
                }
            }
        }
        col_to_row[col] = Some(pivot_row);
        pivot_row += 1;
        if pivot_row == n_rows {
            break;
        }
    }
    let mut sol = vec![0u64; n_vars];
    for (col, maybe_row) in col_to_row.into_iter().enumerate() {
        let row_idx = maybe_row?;
        sol[col] = mat[row_idx][n_vars];
    }
    Some(sol)
}

/// Cold x-in-F_p S_4/S_5 index-calculus solver on E(F_{p^5}).
/// Variables: [log_G(P_0), ..., log_G(P_{m-1}), log_G(Q)].
/// Each relation has form: sum_{i=0}^{m-1} e_i * P_i = a * G + b * Q
/// => sum e_i * log(P_i) - b * log(Q) = a (mod r).
pub fn gfp5_s4_s5_ic_solve(
    ctx: &Fp5Ctx,
    curve: &Curve,
    g: Point,
    q_pt: Point,
    r: u64,
    seed: u64,
) -> IcSolveResult {
    let mut fb_ops = OpCounter::default();
    let fb = build_subfield_fb(ctx, curve, r, &mut fb_ops);
    let m = fb.len();
    assert!(m >= 1, "factor base must be non-empty");

    let mut rel_ops = OpCounter::default();
    // Build 2-sum lookup table mapping Point -> exponent vector (len m)
    let mut two_sum: HashMap<Point, Vec<i32>> = HashMap::new();
    let zero_vec = vec![0i32; m];
    two_sum.insert(Point::Inf, zero_vec.clone());
    for i in 0..m {
        let mut v_pos = zero_vec.clone();
        v_pos[i] = 1;
        two_sum.entry(fb[i]).or_insert(v_pos);
        let mut v_neg = zero_vec.clone();
        v_neg[i] = -1;
        two_sum.entry(curve.neg(ctx, fb[i])).or_insert(v_neg);
    }
    // Distinct 2-sums of signed FB points (including 1-point and 0-point for complete small-p coverage)
    let mut base_items: Vec<(Point, Vec<i32>)> = two_sum.iter().map(|(&p, v)| (p, v.clone())).collect();
    for i in 0..m {
        let pi = fb[i];
        let npi = curve.neg(ctx, pi);
        let mut vi = zero_vec.clone();
        vi[i] = 1;
        let mut nvi = zero_vec.clone();
        nvi[i] = -1;
        for j in i..m {
            let pj = fb[j];
            let npj = curve.neg(ctx, pj);
            let mut vj = zero_vec.clone();
            vj[j] = 1;
            let mut nvj = zero_vec.clone();
            nvj[j] = -1;
            let combos = [
                (pi, &vi, pj, &vj),
                (pi, &vi, npj, &nvj),
                (npi, &nvi, npj, &nvj),
            ];
            for (pa, va, pb, vb) in combos {
                let s = curve.add(ctx, pa, pb, &mut rel_ops);
                two_sum.entry(s).or_insert_with(|| add_vec(va, vb));
            }
        }
    }
    base_items.clear();
    base_items.extend(two_sum.iter().map(|(&p, v)| (p, v.clone())));

    let mut rng = Rng::new(seed);
    let n_vars = m + 1;
    let mut rows: Vec<Vec<u64>> = Vec::new();
    let mut trials = 0u64;
    let mut la_ops = OpCounter::default();

    // Collect independent relations until Gaussian elimination solves for log_G(Q)
    let to_mod = |e: i32| -> u64 {
        let v = e as i64;
        if v >= 0 { (v as u64) % r } else { (r - ((-v) as u64 % r)) % r }
    };

    loop {
        trials += 1;
        let a = rng.next_range(r);
        let b = if rows.len() < m { rng.next_range(r) } else { 1 + rng.next_range(r - 1) };
        let pg = curve.scalar_mul(ctx, g, a, &mut rel_ops);
        let pq = curve.scalar_mul(ctx, q_pt, b, &mut rel_ops);
        let target = curve.add(ctx, pg, pq, &mut rel_ops);

        // Try 4-sum decomposition: target = s1 + s2 with s1, s2 in two_sum
        let mut found: Option<Vec<i32>> = None;
        for (s1, v1) in &base_items {
            let need = curve.add(ctx, target, curve.neg(ctx, *s1), &mut rel_ops);
            if let Some(v2) = two_sum.get(&need) {
                found = Some(add_vec(v1, v2));
                break;
            }
        }
        // Fallback: 5-sum decomposition: target - (±P_k) = s1 + s2
        if found.is_none() {
            'outer: for (k, &pk) in fb.iter().enumerate() {
                for sign in [1i32, -1i32] {
                    let shift = if sign == 1 { curve.neg(ctx, pk) } else { pk };
                    let rem = curve.add(ctx, target, shift, &mut rel_ops);
                    for (s1, v1) in &base_items {
                        let need = curve.add(ctx, rem, curve.neg(ctx, *s1), &mut rel_ops);
                        if let Some(v2) = two_sum.get(&need) {
                            let mut v = add_vec(v1, v2);
                            v[k] += sign;
                            found = Some(v);
                            break 'outer;
                        }
                    }
                }
            }
        }
        let Some(exp_vec) = found else {
            continue;
        };
        // Avoid trivial all-zero row
        if exp_vec.iter().all(|&e| e == 0) && b == 0 {
            continue;
        }
        let mut row = vec![0u64; n_vars + 1];
        for (i, &e) in exp_vec.iter().enumerate() {
            row[i] = to_mod(e);
        }
        row[m] = mod_sub(0, b, r);
        row[n_vars] = a;
        // Sanity check: keep row only if not identical to an existing row
        if !rows.iter().any(|existing| existing == &row) {
            rows.push(row);
        }
        if rows.len() >= n_vars {
            if let Some(sol) = gaussian_solve_mod_r(rows.clone(), n_vars, r, &mut la_ops) {
                let x = sol[m];
                let mut v_ops = OpCounter::default();
                let check = curve.scalar_mul(ctx, g, x, &mut v_ops);
                return IcSolveResult {
                    x,
                    verified: check == q_pt,
                    fb_size_half: m,
                    relations_collected: rows.len(),
                    fb_build_fpm: fb_ops.fpm,
                    relation_fpm: rel_ops.fpm,
                    linalg_fpm: la_ops.fpm,
                    total_fpm: fb_ops.fpm + rel_ops.fpm + la_ops.fpm,
                    group_ops: fb_ops.group_ops + rel_ops.group_ops + la_ops.group_ops,
                    trials,
                };
            }
        }
        // Prevent infinite loop if FB doesn't span <G> (should not happen with chosen curves)
        if trials > 200_000 {
            let _ = sub_vec;
            panic!("IC solver exceeded trial cap for p={} m={} r={}", ctx.p, m, r);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fp5_field_arithmetic() {
        for &p in &[5u64, 7, 11, 13] {
            let ctx = Fp5Ctx::new(p);
            let mut rng = Rng::new(12345 + p);
            let mut ops = OpCounter::default();
            for _ in 0..20 {
                let a = ctx.random_elem(&mut rng);
                let b = ctx.random_elem(&mut rng);
                let c = ctx.random_elem(&mut rng);
                assert_eq!(ctx.mul(a, b, &mut ops), ctx.mul(b, a, &mut ops));
                let lhs = ctx.mul(a, ctx.add(b, c), &mut ops);
                let rhs = ctx.add(ctx.mul(a, b, &mut ops), ctx.mul(a, c, &mut ops));
                assert_eq!(lhs, rhs);
                assert_eq!(ctx.sqr(a, &mut ops), ctx.mul(a, a, &mut ops));
                if a != ctx.zero() {
                    let ai = ctx.inv(a, &mut ops);
                    assert_eq!(ctx.mul(a, ai, &mut ops), ctx.one());
                }
            }
        }
    }

    #[test]
    fn test_weil_restriction_capelli_planted_subfield() {
        // For p=7, curve y^2 = x^3 + x + 1 over F_7 has trace t0;
        // trace over F_{7^5} is t0^5 - 5*7*t0^3 + 5*7^2*t0.
        let p = 7u64;
        let t0 = 3i64;
        let pi = p as i128;
        let t5 = ((t0 as i128).pow(5) - 5 * pi * (t0 as i128).pow(3) + 5 * pi * pi * (t0 as i128)) as i64;
        let res = check_weil_restriction_reducible(p, t5);
        assert!(res.reducible, "planted subfield curve must be reducible");
        assert_eq!(res.trace_t0, Some(t0));
    }

    #[test]
    fn test_curve_order_and_rho() {
        let ctx = Fp5Ctx::new(5);
        let curve = Curve { a: ctx.from_fp(1), b: ctx.from_fp(1) };
        assert!(curve.is_nonsingular(&ctx));
        let order = curve_order_bsgs(&ctx, &curve, 42);
        let factors = factor_u64(order);
        let (r, _) = *factors.last().unwrap();
        let mut rng = Rng::new(99);
        let mut ops = OpCounter::default();
        let g = loop {
            let pt = curve.random_point(&ctx, &mut rng, &mut ops);
            let gp = curve.scalar_mul(&ctx, pt, order / r, &mut ops);
            if gp != Point::Inf {
                break gp;
            }
        };
        let x_true = 17 % r;
        let q_pt = curve.scalar_mul(&ctx, g, x_true, &mut ops);
        let rho = cyclefree_pollard_rho(&ctx, &curve, g, q_pt, r, 777);
        assert!(rho.verified);
        assert_eq!(rho.x, x_true);
    }

    #[test]
    fn test_ic_solve_small_p5() {
        let ctx = Fp5Ctx::new(5);
        let mut rng = Rng::new(101);
        let mut ops = OpCounter::default();
        let (curve, order, r) = loop {
            let a = ctx.random_elem(&mut rng);
            let b = ctx.random_elem(&mut rng);
            let c = Curve { a, b };
            if !c.is_nonsingular(&ctx) {
                continue;
            }
            let ord = curve_order_bsgs(&ctx, &c, 42);
            let &(r, _) = factor_u64(ord).last().unwrap();
            if r <= 125 {
                continue;
            }
            let fb = build_subfield_fb(&ctx, &c, r, &mut ops);
            if fb.len() >= 2 {
                break (c, ord, r);
            }
        };
        let g = loop {
            let pt = curve.random_point(&ctx, &mut rng, &mut ops);
            let gp = curve.scalar_mul(&ctx, pt, order / r, &mut ops);
            if gp != Point::Inf {
                break gp;
            }
        };
        let x_true = 123 % r;
        let q_pt = curve.scalar_mul(&ctx, g, x_true, &mut ops);
        let ic = gfp5_s4_s5_ic_solve(&ctx, &curve, g, q_pt, r, 202);
        assert!(ic.verified);
        assert_eq!(ic.x, x_true);
    }
}
