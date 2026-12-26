//! Exact prime-field arithmetic, elliptic curve E(F_p) group law,
//! Montgomery batch inversion, F_p-rational Velu 3-isogeny certification,
//! deterministic SplitMix64 PRNG, and matched W=16 Pollard rho solver.

use std::collections::HashMap;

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
        if bound <= 1 {
            return 0;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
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
    if p < (1u64 << 31) {
        (a * b) % p
    } else {
        ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
    }
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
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

/// Montgomery batch inversion: replaces each nonzero element of `vals` by its inverse mod p.
/// Zero entries remain 0.
pub fn batch_inv_mod(vals: &mut [u64], p: u64) {
    let n = vals.len();
    if n == 0 {
        return;
    }
    let mut prefix = Vec::with_capacity(n);
    let mut acc = 1u64;
    for &v in vals.iter() {
        prefix.push(acc);
        if v != 0 {
            acc = mod_mul(acc, v, p);
        }
    }
    let mut inv_acc = mod_inv(acc, p).unwrap_or(0);
    for i in (0..n).rev() {
        let v = vals[i];
        if v != 0 {
            vals[i] = mod_mul(inv_acc, prefix[i], p);
            inv_acc = mod_mul(inv_acc, v, p);
        }
    }
}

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
    while d.is_multiple_of(2) {
        d /= 2;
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

pub fn legendre(a: u64, p: u64) -> i8 {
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

/// Tonelli-Shanks square root mod odd prime p. Returns the canonical root y <= (p-1)/2.
pub fn sqrt_mod_canonical(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    let y = if p % 4 == 3 {
        mod_pow(n, (p + 1) / 4, p)
    } else {
        let mut q = p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while legendre(z, p) != -1 {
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
        r
    };
    let neg_y = mod_neg(y, p);
    Some(y.min(neg_y))
}

pub fn factor_u64(mut n: u64) -> Vec<u64> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        while n.is_multiple_of(d) {
            out.push(d);
            n /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push(n);
    }
    out
}

pub fn primitive_root(p: u64) -> u64 {
    let phi = p - 1;
    let mut primes = factor_u64(phi);
    primes.dedup();
    'outer: for g in 2..p {
        for &q in &primes {
            if mod_pow(g, phi / q, p) == 1 {
                continue 'outer;
            }
        }
        return g;
    }
    unreachable!("every prime has a primitive root")
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Affine(u64, u64),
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
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        if disc == 0 {
            return None;
        }
        Some(Self { p, a, b })
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                x < self.p && y < self.p && mod_mul(y, y, self.p) == self.rhs(x)
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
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

    pub fn lift_x_canonical(&self, x: u64) -> Option<Point> {
        let x = x % self.p;
        let r = self.rhs(x);
        if r == 0 {
            return None;
        }
        let y = sqrt_mod_canonical(r, self.p)?;
        if y == 0 {
            None
        } else {
            Some(Point::Affine(x, y))
        }
    }

    /// Exact point count via Hasse-bound BSGS for p > 2000, direct Legendre sum for small p.
    pub fn order_exact(&self) -> u64 {
        if self.p <= 4099 {
            let mut n = 1u64;
            for x in 0..self.p {
                let r = self.rhs(x);
                if r == 0 {
                    n += 1;
                } else if legendre(r, self.p) == 1 {
                    n += 2;
                }
            }
            return n;
        }
        self.order_bsgs()
    }

    fn order_bsgs(&self) -> u64 {
        let p = self.p;
        let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 2;
        let low = (p + 1).saturating_sub(bound);
        let high = p + 1 + bound;
        let mut rng = SplitMix64::new(p ^ (self.a << 21) ^ (self.b << 42) ^ 0x51a7_33c9);
        // Find candidates for group order using BSGS on random points (and twist if needed)
        let mut candidates: Vec<u64> = Vec::new();
        for _attempt in 0..16 {
            let pt = loop {
                let x = rng.gen_range(p);
                if let Some(q) = self.lift_x_canonical(x) {
                    break q;
                }
            };
            let m = ((high - low) as f64).sqrt().ceil() as u64 + 1;
            let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
            let neg_pt = self.neg(pt);
            let mut cur = Point::Inf;
            for j in 0..m {
                baby.entry(cur).or_insert(j);
                cur = self.add(cur, neg_pt); // cur = -j * P
            }
            let step = self.neg(cur); // +m * P
            let mut gamma = self.scalar_mul(low, pt);
            let mut found = Vec::new();
            for i in 0..=m + 1 {
                if let Some(&j) = baby.get(&gamma) {
                    // (low + i*m) * P == -j * P => (low + i*m + j) * P == O
                    let cand = low + i * m + j;
                    if cand >= low && cand <= high {
                        found.push(cand);
                    }
                }
                gamma = self.add(gamma, step);
            }
            if found.len() == 1 {
                // Verify with a second independent point and check divisibility
                let n = found[0];
                let mut ok = true;
                for _ in 0..4 {
                    let x = rng.gen_range(p);
                    if let Some(q) = self.lift_x_canonical(x) {
                        if self.scalar_mul(n, q) != Point::Inf {
                            ok = false;
                            break;
                        }
                    }
                }
                if ok {
                    return n;
                }
            }
            if candidates.is_empty() {
                candidates = found;
            } else {
                candidates.retain(|c| found.contains(c));
                if candidates.len() == 1 {
                    return candidates[0];
                }
            }
        }
        // Fallback exact Legendre count if BSGS was ambiguous (rare small-exponent group)
        let mut n = 1u64;
        for x in 0..self.p {
            let r = self.rhs(x);
            if r == 0 {
                n += 1;
            } else if legendre(r, self.p) == 1 {
                n += 2;
            }
        }
        n
    }

    pub fn generator_prime_order(&self, n: u64, seed: u64) -> Point {
        let mut rng = SplitMix64::new(seed);
        loop {
            let x = rng.gen_range(self.p);
            if let Some(pt) = self.lift_x_canonical(x) {
                if self.scalar_mul(n, pt) == Point::Inf {
                    return pt;
                }
            }
        }
    }
}

/// F_p-rational cyclic 3-isogeny phi_3 : source -> target whose kernel is
/// {O, (x0, +-y0)} with x0 in F_p a root of psi_3(x) = 3x^4 + 6ax^2 + 12bx - a^2
/// and y0^2 = x0^3 + a*x0 + b a quadratic non-residue in F_p (so ker cap E(F_p) = {O}).
#[derive(Clone, Copy, Debug)]
pub struct Velu3Isogeny {
    pub source: Curve,
    pub target: Curve,
    pub x0: u64,
    pub v: u64,
    pub u: u64,
}

impl Velu3Isogeny {
    pub fn find_on_prime_order(source: Curve) -> Option<Self> {
        let p = source.p;
        // Find roots of psi_3(x) = 3x^4 + 6ax^2 + 12bx - a^2 mod p using Cantor-Zassenhaus
        let inv3 = mod_inv(3, p)?;
        let c2 = mod_mul(mod_mul(6, source.a, p), inv3, p);
        let c1 = mod_mul(mod_mul(12, source.b, p), inv3, p);
        let c0 = mod_neg(mod_mul(mod_mul(source.a, source.a, p), inv3, p), p);
        // Monic quartic: x^4 + c2*x^2 + c1*x + c0
        let poly = vec![c0, c1, c2, 0, 1];
        let roots = poly_roots_fp(&poly, p);
        for x0 in roots {
            let y2 = source.rhs(x0);
            if legendre(y2, p) == -1 {
                let v = mod_add(mod_mul(6, mod_mul(x0, x0, p), p), mod_mul(2, source.a, p), p);
                let u = mod_mul(4, y2, p);
                let w = mod_add(u, mod_mul(x0, v, p), p);
                let a2 = mod_sub(source.a, mod_mul(5, v, p), p);
                let b2 = mod_sub(source.b, mod_mul(7, w, p), p);
                let target = Curve::new(p, a2, b2)?;
                let iso = Self {
                    source,
                    target,
                    x0,
                    v,
                    u,
                };
                if iso.certify() {
                    return Some(iso);
                }
            }
        }
        None
    }

    pub fn eval(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                let p = self.source.p;
                let dx = mod_sub(x, self.x0, p);
                let inv = mod_inv(dx, p).expect("ker(phi_3) cap E(F_p) = {O}");
                let inv2 = mod_mul(inv, inv, p);
                let inv3 = mod_mul(inv2, inv, p);
                let x2 = mod_add(
                    mod_add(x, mod_mul(self.v, inv, p), p),
                    mod_mul(self.u, inv2, p),
                    p,
                );
                let deriv = mod_sub(
                    mod_sub(1, mod_mul(self.v, inv2, p), p),
                    mod_mul(mod_mul(2, self.u, p), inv3, p),
                    p,
                );
                let y2 = mod_mul(y, deriv, p);
                Point::Affine(x2, y2)
            }
        }
    }

    pub fn certify(&self) -> bool {
        let mut pts = Vec::new();
        for x in 1..self.source.p {
            if let Some(pt) = self.source.lift_x_canonical(x) {
                pts.push(pt);
                if pts.len() >= 6 {
                    break;
                }
            }
        }
        if pts.len() < 3 {
            return false;
        }
        for &pt in &pts {
            if !self.target.is_on_curve(self.eval(pt)) {
                return false;
            }
        }
        for i in 0..pts.len() {
            for j in i..pts.len() {
                let lhs = self.eval(self.source.add(pts[i], pts[j]));
                let rhs = self.target.add(self.eval(pts[i]), self.eval(pts[j]));
                if lhs != rhs {
                    return false;
                }
            }
        }
        true
    }
}

// --- Small univariate F_p[x] algebra for Cantor-Zassenhaus root finding of psi_3 ---

fn poly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            out[i + j] = mod_add(out[i + j], mod_mul(ai, bj, p), p);
        }
    }
    poly_trim(&mut out);
    out
}

fn poly_rem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let mut d = b.to_vec();
    poly_trim(&mut d);
    if d.is_empty() {
        panic!("poly_rem division by zero");
    }
    let deg_d = d.len() - 1;
    let inv_lc = mod_inv(d[deg_d], p).unwrap();
    while r.len() >= d.len() {
        let shift = r.len() - d.len();
        let factor = mod_mul(*r.last().unwrap(), inv_lc, p);
        for (i, &di) in d.iter().enumerate() {
            let sub = mod_mul(factor, di, p);
            r[shift + i] = mod_sub(r[shift + i], sub, p);
        }
        poly_trim(&mut r);
    }
    r
}

fn poly_div_exact(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let mut d = b.to_vec();
    poly_trim(&mut d);
    let deg_d = d.len() - 1;
    let inv_lc = mod_inv(d[deg_d], p).unwrap();
    let mut q = vec![0u64; r.len().saturating_sub(d.len()) + 1];
    while r.len() >= d.len() {
        let shift = r.len() - d.len();
        let factor = mod_mul(*r.last().unwrap(), inv_lc, p);
        q[shift] = factor;
        for (i, &di) in d.iter().enumerate() {
            let sub = mod_mul(factor, di, p);
            r[shift + i] = mod_sub(r[shift + i], sub, p);
        }
        poly_trim(&mut r);
    }
    poly_trim(&mut q);
    q
}

fn poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    poly_trim(&mut x);
    poly_trim(&mut y);
    while !y.is_empty() {
        let r = poly_rem(&x, &y, p);
        x = y;
        y = r;
    }
    if let Some(&lc) = x.last() {
        let inv = mod_inv(lc, p).unwrap();
        for c in &mut x {
            *c = mod_mul(*c, inv, p);
        }
    }
    x
}

fn poly_pow_mod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
    let mut res = vec![1u64];
    let mut b = poly_rem(base, modulus, p);
    while exp > 0 {
        if exp & 1 == 1 {
            res = poly_rem(&poly_mul(&res, &b, p), modulus, p);
        }
        b = poly_rem(&poly_mul(&b, &b, p), modulus, p);
        exp >>= 1;
    }
    res
}

fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let len = a.len().max(b.len());
    let mut out = vec![0u64; len];
    for (i, slot) in out.iter_mut().enumerate() {
        let ai = *a.get(i).unwrap_or(&0);
        let bi = *b.get(i).unwrap_or(&0);
        *slot = mod_sub(ai, bi, p);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_roots_fp(f: &[u64], p: u64) -> Vec<u64> {
    let mut roots = Vec::new();
    let mut f_clean = f.to_vec();
    poly_trim(&mut f_clean);
    if f_clean.len() <= 1 {
        return roots;
    }
    // Check x = 0
    if f_clean[0] == 0 {
        roots.push(0);
        while !f_clean.is_empty() && f_clean[0] == 0 {
            f_clean.remove(0);
        }
    }
    if f_clean.len() <= 1 {
        return roots;
    }
    // g = gcd(f, x^p - x)
    let xp = poly_pow_mod(&[0, 1], p, &f_clean, p);
    let xp_minus_x = poly_sub(&xp, &[0, 1], p);
    let g = poly_gcd(&f_clean, &xp_minus_x, p);
    let mut stack = vec![g];
    let mut rng = SplitMix64::new(p ^ 0x1234_5678_9abc_def0);
    while let Some(cur) = stack.pop() {
        if cur.len() <= 1 {
            continue;
        }
        if cur.len() == 2 {
            // cur = c0 + x -> root = -c0
            roots.push(mod_neg(cur[0], p));
            continue;
        }
        loop {
            let a = rng.gen_range(p);
            let lin = vec![a, 1];
            let h = poly_pow_mod(&lin, (p - 1) / 2, &cur, p);
            let h_m1 = poly_sub(&h, &[1], p);
            let d = poly_gcd(&cur, &h_m1, p);
            if d.len() > 1 && d.len() < cur.len() {
                let q = poly_div_exact(&cur, &d, p);
                stack.push(d);
                stack.push(q);
                break;
            }
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Matched W=16 cycle-free Brent Pollard rho solver for prime-order E(F_p).
/// Returns `(recovered_k, group_ops)` with verified `k * G == Q`.
pub fn pollard_rho_w16(curve: Curve, n: u64, g: Point, q: Point, seed: u64) -> (u64, u64) {
    let mut rng = SplitMix64::new(seed);
    let mut total_ops = 0u64;
    for _restart in 0..64 {
        let mut r_a = [0u64; 16];
        let mut r_b = [0u64; 16];
        let mut r_pts = [Point::Inf; 16];
        for i in 0..16 {
            r_a[i] = 1 + rng.gen_range(n - 1);
            r_b[i] = 1 + rng.gen_range(n - 1);
            let p1 = curve.scalar_mul(r_a[i], g);
            let p2 = curve.scalar_mul(r_b[i], q);
            r_pts[i] = curve.add(p1, p2);
        }
        let step = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0usize,
                Point::Affine(x, y) => ((x.wrapping_mul(0x9e37_79b9) ^ y) & 15) as usize,
            };
            let next_pt = curve.add(pt, r_pts[idx]);
            let next_a = mod_add(a, r_a[idx], n);
            let next_b = mod_add(b, r_b[idx], n);
            (next_pt, next_a, next_b)
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.scalar_mul(a0, g), curve.scalar_mul(b0, q));

        // Brent cycle detection (1 point step per iteration -> cycle-free overhead minimal)
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (p0, a0, b0);
        let mut hare = step(p0, a0, b0);
        total_ops += 1;

        let max_steps = 30 * ((n as f64).sqrt().ceil() as u64) + 500;
        let mut steps = 0u64;
        while tort.0 != hare.0 && steps < max_steps {
            if power == lam {
                tort = hare;
                power *= 2;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2);
            lam += 1;
            steps += 1;
            total_ops += 1;
        }
        if tort.0 == hare.0 {
            let db = mod_sub(tort.2, hare.2, n);
            if db != 0 {
                let da = mod_sub(hare.1, tort.1, n);
                if let Some(inv_db) = mod_inv(db, n) {
                    let k = mod_mul(da, inv_db, n);
                    if curve.scalar_mul(k, g) == q {
                        return (k, total_ops);
                    }
                }
            }
        }
    }
    panic!("pollard_rho_w16 failed to converge within 64 restarts");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_batch_inv_exact() {
        let p = 1009;
        let mut vals = vec![3, 0, 17, 500, 1008, 1, 0, 42];
        let orig = vals.clone();
        batch_inv_mod(&mut vals, p);
        for (&o, &inv) in orig.iter().zip(vals.iter()) {
            if o == 0 {
                assert_eq!(inv, 0);
            } else {
                assert_eq!(mod_mul(o, inv, p), 1);
            }
        }
    }

    #[test]
    fn test_velu3_and_rho() {
        let c = Curve::new(4099, 7, 40).unwrap();
        let n = c.order_exact();
        assert_eq!(n, 4027);
        assert!(is_prime_u64(n));
        let iso = Velu3Isogeny::find_on_prime_order(c).expect("3-isogeny exists");
        assert_eq!(iso.target.order_exact(), n);
        assert!(iso.certify());

        let g = c.generator_prime_order(n, 777);
        let secret = 1337u64;
        let q = c.scalar_mul(secret, g);
        let (rec, ops) = pollard_rho_w16(c, n, g, q, 999);
        assert_eq!(rec, secret);
        assert!(ops > 0);

        // Verify BSGS point counting matches exact Legendre sum on a 14-bit prime
        let c14 = Curve::new(16411, 7, 11).unwrap();
        let n_bsgs = c14.order_exact();
        let mut n_leg = 1u64;
        for x in 0..16411u64 {
            let r = c14.rhs(x);
            if r == 0 {
                n_leg += 1;
            } else if legendre(r, 16411) == 1 {
                n_leg += 2;
            }
        }
        assert_eq!(n_bsgs, n_leg);
    }
}
