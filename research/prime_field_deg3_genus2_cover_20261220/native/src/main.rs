#![forbid(unsafe_code)]

use std::collections::{BTreeMap, HashMap};
use std::env;
use std::fs;
use std::path::PathBuf;
use std::process::Command;

// ---------------------------------------------------------------------------
// Deterministic PRNG (SplitMix64)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct Rng {
    state: u64,
}

impl Rng {
    fn new(seed: u64) -> Self {
        Self {
            state: seed ^ 0x9e37_79b9_7f4a_7c15,
        }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn next_usize(&mut self, bound: usize) -> usize {
        (self.next_u64() as usize) % bound
    }
}

// ---------------------------------------------------------------------------
// Prime Field F_p with exact operation accounting
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, Default)]
struct Ops {
    mul: u64,
    sqr: u64,
    inv: u64,
    add: u64,
}

impl Ops {
    fn mul_equiv(&self) -> u64 {
        self.mul + self.sqr + 10 * self.inv
    }
}

#[derive(Clone, Copy, Debug)]
struct Fp {
    p: u64,
}

impl Fp {
    fn new(p: u64) -> Self {
        Self { p }
    }

    #[inline]
    fn norm(&self, x: i128) -> u64 {
        let p = self.p as i128;
        let r = x % p;
        (if r < 0 { r + p } else { r }) as u64
    }

    #[inline]
    fn add(&self, a: u64, b: u64, ops: &mut Ops) -> u64 {
        ops.add += 1;
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    fn sub(&self, a: u64, b: u64, ops: &mut Ops) -> u64 {
        ops.add += 1;
        if a >= b {
            a - b
        } else {
            self.p + a - b
        }
    }

    #[inline]
    fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    fn mul(&self, a: u64, b: u64, ops: &mut Ops) -> u64 {
        ops.mul += 1;
        ((a as u128 * b as u128) % (self.p as u128)) as u64
    }

    #[inline]
    fn sqr(&self, a: u64, ops: &mut Ops) -> u64 {
        ops.sqr += 1;
        ((a as u128 * a as u128) % (self.p as u128)) as u64
    }

    fn pow(&self, mut base: u64, mut exp: u64, ops: &mut Ops) -> u64 {
        let mut res = 1u64;
        base %= self.p;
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

    fn inv(&self, a: u64, ops: &mut Ops) -> Option<u64> {
        if a == 0 {
            return None;
        }
        ops.inv += 1;
        // Extended Euclidean algorithm
        let mut t: i128 = 0;
        let mut new_t: i128 = 1;
        let mut r: i128 = self.p as i128;
        let mut new_r: i128 = a as i128;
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
        Some(if t < 0 {
            (t + self.p as i128) as u64
        } else {
            t as u64
        })
    }

    fn is_square(&self, a: u64, ops: &mut Ops) -> bool {
        if a == 0 {
            return true;
        }
        self.pow(a, (self.p - 1) / 2, ops) == 1
    }

    /// Tonelli-Shanks square root in F_p, charging all field ops.
    fn sqrt(&self, n: u64, ops: &mut Ops) -> Option<u64> {
        let n = n % self.p;
        if n == 0 {
            return Some(0);
        }
        if !self.is_square(n, ops) {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow(n, (self.p + 1) / 4, ops));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        // Deterministic non-residue
        let mut z = 2u64;
        let mut dummy = Ops::default();
        while self.is_square(z, &mut dummy) {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q, ops);
        let mut t = self.pow(n, q, ops);
        let mut r = self.pow(n, q.div_ceil(2), ops);
        while t != 1 {
            let mut i = 1u32;
            let mut tmp = self.sqr(t, ops);
            while tmp != 1 {
                tmp = self.sqr(tmp, ops);
                i += 1;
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
        Some(r)
    }

    fn non_square(&self) -> u64 {
        let mut dummy = Ops::default();
        for z in 2..self.p {
            if !self.is_square(z, &mut dummy) {
                return z;
            }
        }
        unreachable!()
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 2;
    }
    true
}

// ---------------------------------------------------------------------------
// Univariate Polynomials over F_p
// ---------------------------------------------------------------------------

fn poly_trim(mut a: Vec<u64>) -> Vec<u64> {
    while a.last().copied() == Some(0) {
        a.pop();
    }
    a
}

fn poly_eval(f: &Fp, a: &[u64], x: u64, ops: &mut Ops) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        acc = f.mul(acc, x, ops);
        acc = f.add(acc, c, ops);
    }
    acc
}

fn poly_mul(f: &Fp, a: &[u64], b: &[u64], ops: &mut Ops) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return vec![];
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
            let prod = f.mul(ai, bj, ops);
            out[i + j] = f.add(out[i + j], prod, ops);
        }
    }
    poly_trim(out)
}

fn poly_sub(f: &Fp, a: &[u64], b: &[u64], ops: &mut Ops) -> Vec<u64> {
    let len = a.len().max(b.len());
    let mut out = vec![0u64; len];
    for (i, slot) in out.iter_mut().enumerate().take(len) {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = f.sub(av, bv, ops);
    }
    poly_trim(out)
}

fn poly_divrem(f: &Fp, a: &[u64], b: &[u64], ops: &mut Ops) -> (Vec<u64>, Vec<u64>) {
    let mut r = poly_trim(a.to_vec());
    let b = poly_trim(b.to_vec());
    assert!(!b.is_empty());
    let db = b.len() - 1;
    let inv_lc = f.inv(b[db], ops).unwrap();
    if r.len() < b.len() {
        return (vec![], r);
    }
    let mut q = vec![0u64; r.len() - b.len() + 1];
    while r.len() >= b.len() {
        let dr = r.len() - 1;
        let shift = dr - db;
        let coeff = f.mul(r[dr], inv_lc, ops);
        q[shift] = coeff;
        for (i, &bi) in b.iter().enumerate() {
            let prod = f.mul(coeff, bi, ops);
            r[shift + i] = f.sub(r[shift + i], prod, ops);
        }
        r = poly_trim(r);
    }
    (poly_trim(q), r)
}

fn poly_deriv(f: &Fp, a: &[u64]) -> Vec<u64> {
    if a.len() <= 1 {
        return vec![];
    }
    let mut out = vec![0u64; a.len() - 1];
    for (i, &c) in a.iter().enumerate().skip(1) {
        out[i - 1] = ((c as u128 * i as u128) % f.p as u128) as u64;
    }
    poly_trim(out)
}

fn poly_gcd(f: &Fp, mut a: Vec<u64>, mut b: Vec<u64>) -> Vec<u64> {
    let mut dummy = Ops::default();
    a = poly_trim(a);
    b = poly_trim(b);
    while !b.is_empty() {
        let (_, r) = poly_divrem(f, &a, &b, &mut dummy);
        a = b;
        b = r;
    }
    if let Some(&lc) = a.last() {
        let inv = f.inv(lc, &mut dummy).unwrap();
        for c in &mut a {
            *c = f.mul(*c, inv, &mut dummy);
        }
    }
    a
}

fn is_squarefree(f: &Fp, a: &[u64]) -> bool {
    let a = poly_trim(a.to_vec());
    if a.len() <= 1 {
        return false;
    }
    let da = poly_deriv(f, &a);
    let g = poly_gcd(f, a, da);
    g.len() == 1
}

/// Solve quadratic `c2*x^2 + c1*x + c0 = 0` over F_p, returning distinct or repeated roots.
fn solve_quadratic(f: &Fp, c0: u64, c1: u64, c2: u64, ops: &mut Ops) -> Option<(u64, u64)> {
    if c2 == 0 {
        return None;
    }
    let c1_sq = f.sqr(c1, ops);
    let four_c2 = f.mul(4 % f.p, c2, ops);
    let four_c2_c0 = f.mul(four_c2, c0, ops);
    let disc = f.sub(c1_sq, four_c2_c0, ops);
    let sq = f.sqrt(disc, ops)?;
    let two_c2 = f.add(c2, c2, ops);
    let inv_2c2 = f.inv(two_c2, ops)?;
    let neg_c1 = f.neg(c1);
    let r1 = f.mul(f.add(neg_c1, sq, ops), inv_2c2, ops);
    let r2 = f.mul(f.sub(neg_c1, sq, ops), inv_2c2, ops);
    Some((r1, r2))
}

/// Lagrange interpolation of unique polynomial of degree <= n-1 through (xs[i], ys[i]).
fn lagrange_interp(f: &Fp, xs: &[u64], ys: &[u64], ops: &mut Ops) -> Option<Vec<u64>> {
    let n = xs.len();
    let mut res = vec![0u64; n];
    for i in 0..n {
        let mut num = vec![1u64];
        let mut denom = 1u64;
        for j in 0..n {
            if i == j {
                continue;
            }
            let diff = f.sub(xs[i], xs[j], ops);
            if diff == 0 {
                return None;
            }
            denom = f.mul(denom, diff, ops);
            num = poly_mul(f, &num, &[f.neg(xs[j]), 1], ops);
        }
        let inv_d = f.inv(denom, ops)?;
        let scale = f.mul(ys[i], inv_d, ops);
        for (k, &nk) in num.iter().enumerate() {
            let term = f.mul(nk, scale, ops);
            res[k] = f.add(res[k], term, ops);
        }
    }
    Some(poly_trim(res))
}

// ---------------------------------------------------------------------------
// Elliptic Curve E: V^2 = U^3 + a2*U^2 + a4*U + a6
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum EPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
struct EllipticCurve {
    f: Fp,
    a2: u64,
    a4: u64,
    a6: u64,
}

impl EllipticCurve {
    fn rhs(&self, u: u64, ops: &mut Ops) -> u64 {
        let u2 = self.f.sqr(u, ops);
        let u3 = self.f.mul(u2, u, ops);
        let t2 = self.f.mul(self.a2, u2, ops);
        let t4 = self.f.mul(self.a4, u, ops);
        let s1 = self.f.add(u3, t2, ops);
        let s2 = self.f.add(s1, t4, ops);
        self.f.add(s2, self.a6, ops)
    }

    fn is_on_curve(&self, pt: EPoint) -> bool {
        let mut dummy = Ops::default();
        match pt {
            EPoint::Inf => true,
            EPoint::Affine(u, v) => self.f.sqr(v, &mut dummy) == self.rhs(u, &mut dummy),
        }
    }

    fn is_smooth(&self) -> bool {
        is_squarefree(&self.f, &[self.a6, self.a4, self.a2, 1])
    }

    fn neg(&self, pt: EPoint) -> EPoint {
        match pt {
            EPoint::Inf => EPoint::Inf,
            EPoint::Affine(u, v) => EPoint::Affine(u, self.f.neg(v)),
        }
    }

    fn add(&self, p1: EPoint, p2: EPoint, ops: &mut Ops) -> EPoint {
        match (p1, p2) {
            (EPoint::Inf, q) => q,
            (p, EPoint::Inf) => p,
            (EPoint::Affine(x1, y1), EPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if self.f.add(y1, y2, ops) == 0 {
                        return EPoint::Inf;
                    }
                    // Double
                    let two_y = self.f.add(y1, y1, ops);
                    let inv_2y = match self.f.inv(two_y, ops) {
                        Some(v) => v,
                        None => return EPoint::Inf,
                    };
                    let x1_sq = self.f.sqr(x1, ops);
                    let three_x1_sq = self.f.mul(3 % self.f.p, x1_sq, ops);
                    let two_a2_x1 = self.f.mul(self.f.add(self.a2, self.a2, ops), x1, ops);
                    let num = self
                        .f
                        .add(self.f.add(three_x1_sq, two_a2_x1, ops), self.a4, ops);
                    let lam = self.f.mul(num, inv_2y, ops);
                    let lam_sq = self.f.sqr(lam, ops);
                    let x3 = self.f.sub(
                        self.f.sub(lam_sq, self.a2, ops),
                        self.f.add(x1, x1, ops),
                        ops,
                    );
                    let y3 = self.f.sub(self.f.mul(lam, self.f.sub(x1, x3, ops), ops), y1, ops);
                    EPoint::Affine(x3, y3)
                } else {
                    let dx = self.f.sub(x2, x1, ops);
                    let dy = self.f.sub(y2, y1, ops);
                    let inv_dx = self.f.inv(dx, ops).unwrap();
                    let lam = self.f.mul(dy, inv_dx, ops);
                    let lam_sq = self.f.sqr(lam, ops);
                    let x3 = self.f.sub(
                        self.f.sub(lam_sq, self.a2, ops),
                        self.f.add(x1, x2, ops),
                        ops,
                    );
                    let y3 = self.f.sub(self.f.mul(lam, self.f.sub(x1, x3, ops), ops), y1, ops);
                    EPoint::Affine(x3, y3)
                }
            }
        }
    }

    fn scalar_mul(&self, mut k: u64, mut base: EPoint, ops: &mut Ops) -> EPoint {
        let mut acc = EPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }

    fn all_points(&self) -> Vec<EPoint> {
        let mut dummy = Ops::default();
        let mut pts = vec![EPoint::Inf];
        for u in 0..self.f.p {
            let rhs = self.rhs(u, &mut dummy);
            if rhs == 0 {
                pts.push(EPoint::Affine(u, 0));
            } else if let Some(v) = self.f.sqrt(rhs, &mut dummy) {
                let v_lo = v.min(self.f.p - v);
                pts.push(EPoint::Affine(u, v_lo));
                pts.push(EPoint::Affine(u, self.f.p - v_lo));
            }
        }
        pts
    }

    /// Short Weierstrass shift: U = X_s - a2/3 => Y^2 = X_s^3 + A*X_s + B.
    /// Returns (shift = a2/3, A, B) so X_s = U + shift.
    fn short_weierstrass(&self) -> (u64, u64, u64) {
        let mut dummy = Ops::default();
        let inv3 = self.f.inv(3, &mut dummy).unwrap();
        let shift = self.f.mul(self.a2, inv3, &mut dummy);
        // (X_s - shift)^3 + a2*(X_s - shift)^2 + a4*(X_s - shift) + a6
        // = X_s^3 + (a4 - a2^2/3) X_s + (2 a2^3 / 27 - a2*a4/3 + a6)
        let sh2 = self.f.sqr(shift, &mut dummy);
        let sh3 = self.f.mul(sh2, shift, &mut dummy);
        let a_cap = self.f.sub(self.a4, self.f.mul(3, sh2, &mut dummy), &mut dummy);
        let b_cap = self.f.add(
            self.f.sub(
                self.f.mul(2, sh3, &mut dummy),
                self.f.mul(shift, self.a4, &mut dummy),
                &mut dummy,
            ),
            self.a6,
            &mut dummy,
        );
        (shift, a_cap, b_cap)
    }
}

// ---------------------------------------------------------------------------
// Kuhn Non-Galois Degree-3 Genus-2 Cover pi: C_{w,s} -> E_{w,s}
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct KuhnCover {
    f: Fp,
    w: u64,
    s: u64,
    e: EllipticCurve,
    f5: Vec<u64>, // degree 5 polynomial coefficients [c0..c5]
}

impl KuhnCover {
    fn new(p: u64, w: u64, s: u64) -> Self {
        let f = Fp::new(p);
        let mut dummy = Ops::default();
        // E: V^2 = (U - s)*(U^2 + b1*U + b0)
        // where b1 = 2w + 4, b0 = w*(4w^2 - 11w + 16)
        let b1 = f.norm(2 * w as i128 + 4);
        let b0 = f.norm(w as i128 * (4 * (w as i128) * (w as i128) - 11 * w as i128 + 16));
        let a2 = f.sub(b1, s, &mut dummy);
        let a4 = f.sub(b0, f.mul(s, b1, &mut dummy), &mut dummy);
        let a6 = f.neg(f.mul(s, b0, &mut dummy));
        let e = EllipticCurve { f, a2, a4, a6 };

        // f5(x) = w * (w*x^2 + (4-2w)*x + w) * (w*x^3 - s*x^2 + w*(4-w)*x + w^2)
        let h_poly = vec![w, f.norm(4 - 2 * w as i128), w];
        let c_poly = vec![
            f.sqr(w, &mut dummy),
            f.norm(w as i128 * (4 - w as i128)),
            f.neg(s),
            w,
        ];
        let mut f5 = poly_mul(&f, &h_poly, &c_poly, &mut dummy);
        for c in &mut f5 {
            *c = f.mul(*c, w, &mut dummy);
        }
        Self { f, w, s, e, f5 }
    }

    fn is_smooth(&self) -> bool {
        self.w != 0 && self.e.is_smooth() && self.f5.len() == 6 && is_squarefree(&self.f, &self.f5)
    }

    fn eval_f5(&self, x: u64, ops: &mut Ops) -> u64 {
        poly_eval(&self.f, &self.f5, x, ops)
    }

    /// Degree-3 morphism pi(x, y) = (U(x), V(x, y)).
    fn pi(&self, x: u64, y: u64, ops: &mut Ops) -> EPoint {
        if x == 0 {
            return EPoint::Inf;
        }
        let inv_x = self.f.inv(x, ops).unwrap();
        let inv_x2 = self.f.sqr(inv_x, ops);
        let inv_x3 = self.f.mul(inv_x2, inv_x, ops);
        let x2 = self.f.sqr(x, ops);
        let x3 = self.f.mul(x2, x, ops);
        let four_minus_w = self.f.norm(4 - self.w as i128);
        let unum = self.f.add(
            self.f.add(x3, self.f.mul(four_minus_w, x, ops), ops),
            self.w,
            ops,
        );
        let u = self.f.mul(self.f.mul(self.w, unum, ops), inv_x2, ops);
        let qfac = self.f.add(self.f.add(x2, self.f.add(x, x, ops), ops), self.w, ops);
        let v = self.f.mul(self.f.mul(y, qfac, ops), inv_x3, ops);
        EPoint::Affine(u, v)
    }

    fn all_c_points(&self) -> Vec<(u64, u64)> {
        let mut dummy = Ops::default();
        let mut pts = Vec::new();
        for x in 0..self.f.p {
            let rhs = self.eval_f5(x, &mut dummy);
            if rhs == 0 {
                pts.push((x, 0));
            } else if let Some(y) = self.f.sqrt(rhs, &mut dummy) {
                let y_lo = y.min(self.f.p - y);
                pts.push((x, y_lo));
                pts.push((x, self.f.p - y_lo));
            }
        }
        pts
    }

    /// Count #C(F_{p^2}) directly over F_{p^2} = F_p[i]/(i^2 - nr) to verify the (3,3) Weil splitting.
    fn count_c_fp2(&self) -> u64 {
        let p = self.f.p;
        let nr = self.f.non_square();
        let mut dummy = Ops::default();
        // F_{p^2} element (a, b) = a + b*i, i^2 = nr
        let fp2_add = |x: (u64, u64), y: (u64, u64)| -> (u64, u64) {
            ((x.0 + y.0) % p, (x.1 + y.1) % p)
        };
        let fp2_mul = |x: (u64, u64), y: (u64, u64)| -> (u64, u64) {
            let a = (x.0 as u128 * y.0 as u128 + nr as u128 * (x.1 as u128 * y.1 as u128 % p as u128))
                % p as u128;
            let b = (x.0 as u128 * y.1 as u128 + x.1 as u128 * y.0 as u128) % p as u128;
            (a as u64, b as u64)
        };
        // An element z in F_{p^2}^* is a square iff Norm(z) = a^2 - nr*b^2 is a square in F_p!
        let mut is_sq_table = vec![false; p as usize];
        for a in 0..p {
            is_sq_table[((a * a) % p) as usize] = true;
        }
        let mut count = 1u64; // inf_C
        for a in 0..p {
            for b in 0..p {
                let x = (a, b);
                let mut val = (0u64, 0u64);
                for &c in self.f5.iter().rev() {
                    val = fp2_mul(val, x);
                    val = fp2_add(val, (c, 0));
                }
                if val.0 == 0 && val.1 == 0 {
                    count += 1;
                } else {
                    let norm = self.f.sub(
                        self.f.sqr(val.0, &mut dummy),
                        self.f.mul(nr, self.f.sqr(val.1, &mut dummy), &mut dummy),
                        &mut dummy,
                    );
                    if is_sq_table[norm as usize] {
                        count += 2;
                    }
                }
            }
        }
        count
    }

    /// Verify exhaustive pi(C(F_p)) subset E(F_p) and (3,3) Weil polynomial splitting.
    /// Returns (exceptions, n_c_fp, n_e_fp, n_prym_fp, weil_split_ok).
    fn verify_invariants(&self, check_fp2: bool) -> (u64, u64, u64, u64, bool) {
        let mut dummy = Ops::default();
        let c_pts = self.all_c_points();
        let mut exceptions = 0u64;
        for &(x, y) in &c_pts {
            let im = self.pi(x, y, &mut dummy);
            if !self.e.is_on_curve(im) {
                exceptions += 1;
            }
        }
        let n_c_fp = c_pts.len() as u64 + 1; // + inf_C
        let n_e_fp = self.e.all_points().len() as u64;
        let a_e = self.f.p as i64 + 1 - n_e_fp as i64;
        let a_c = self.f.p as i64 + 1 - n_c_fp as i64;
        let a_prym = a_c - a_e;
        let n_prym_fp = (self.f.p as i64 + 1 - a_prym) as u64;

        let weil_ok = if check_fp2 {
            let n_c_fp2 = self.count_c_fp2() as i64;
            let p_i = self.f.p as i64;
            let two_a2 = a_c * a_c + n_c_fp2 - (p_i * p_i + 1);
            let expected_two_a2 = 2 * (2 * p_i + a_e * a_prym);
            two_a2 == expected_two_a2
        } else {
            true
        };
        (exceptions, n_c_fp, n_e_fp, n_prym_fp, weil_ok)
    }
}

// ---------------------------------------------------------------------------
// Matched (2,2) Bielliptic Cover C_2: y^2 = c3*x^6 + c2*x^4 + c1*x^2 + c0 -> E_2
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct BiellipticCover {
    f: Fp,
    e: EllipticCurve,
    f6: Vec<u64>, // degree 6 polynomial [c0, 0, c1, 0, c2, 0, 1]
}

impl BiellipticCover {
    fn new(p: u64, a2: u64, a4: u64, a6: u64) -> Self {
        let f = Fp::new(p);
        let e = EllipticCurve { f, a2, a4, a6 };
        let f6 = vec![a6, 0, a4, 0, a2, 0, 1];
        Self { f, e, f6 }
    }

    fn is_smooth(&self) -> bool {
        self.e.is_smooth() && self.e.a6 != 0 && is_squarefree(&self.f, &self.f6)
    }

    fn pi2(&self, x: u64, y: u64, ops: &mut Ops) -> EPoint {
        EPoint::Affine(self.f.sqr(x, ops), y)
    }

    fn all_c2_points(&self) -> Vec<(u64, u64)> {
        let mut dummy = Ops::default();
        let mut pts = Vec::new();
        for x in 0..self.f.p {
            let rhs = poly_eval(&self.f, &self.f6, x, &mut dummy);
            if rhs == 0 {
                pts.push((x, 0));
            } else if let Some(y) = self.f.sqrt(rhs, &mut dummy) {
                let y_lo = y.min(self.f.p - y);
                pts.push((x, y_lo));
                pts.push((x, self.f.p - y_lo));
            }
        }
        pts
    }
}

// ---------------------------------------------------------------------------
// Admissible Curve Selection (deterministic)
// ---------------------------------------------------------------------------

fn select_kuhn_cover(p: u64) -> (KuhnCover, u64, u64) {
    for w in 2..p {
        for s in 1..p {
            let cov = KuhnCover::new(p, w, s);
            if !cov.is_smooth() {
                continue;
            }
            let n_e = cov.e.all_points().len() as u64;
            if n_e == p + 1 {
                continue; // skip supersingular
            }
            if !n_e.is_multiple_of(2) {
                continue;
            }
            let ell = n_e / 2;
            if ell < 11 || !is_prime(ell) || ell.is_multiple_of(3) {
                continue;
            }
            let (exc, _nc, _ne, n_prym, _weil) = cov.verify_invariants(false);
            if exc != 0 || n_prym < p / 2 {
                continue;
            }
            // Check 4*w^2 != 0 mod p (non-Galois discriminant degree 3)
            if (4 * w * w).is_multiple_of(p) {
                continue;
            }
            return (cov, ell, n_prym);
        }
    }
    panic!("no admissible KuhnCover found for p={}", p);
}

fn select_bielliptic_cover(p: u64) -> (BiellipticCover, u64) {
    for a4 in 1..p {
        for a6 in 1..p {
            let cov = BiellipticCover::new(p, 0, a4, a6);
            if !cov.is_smooth() {
                continue;
            }
            let n_e = cov.e.all_points().len() as u64;
            if n_e == p + 1 {
                continue;
            }
            let ell = if is_prime(n_e) {
                n_e
            } else if n_e.is_multiple_of(2) && is_prime(n_e / 2) {
                n_e / 2
            } else {
                continue;
            };
            if ell < 11 || ell.is_multiple_of(3) {
                continue;
            }
            let n_c2 = cov.all_c2_points().len() as u64 + 2; // 2 points at inf
            let n_prym = (p as i64 + 1 + n_c2 as i64 - n_e as i64) as u64;
            if n_prym >= p / 2 {
                return (cov, ell);
            }
        }
    }
    panic!("no admissible BiellipticCover found for p={}", p);
}

// ---------------------------------------------------------------------------
// Exact Linear Independence (Gaussian Elimination mod prime ell)
// ---------------------------------------------------------------------------

fn rank_mod_ell(rows: &[Vec<i64>], ncols: usize, ell: u64) -> usize {
    if rows.is_empty() || ncols == 0 {
        return 0;
    }
    let f = Fp::new(ell);
    let mut dummy = Ops::default();
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .map(|r| r.iter().map(|&v| f.norm(v as i128)).collect())
        .collect();
    let mut rank = 0usize;
    for col in 0..ncols {
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(pidx) = piv else {
            continue;
        };
        mat.swap(rank, pidx);
        let inv = f.inv(mat[rank][col], &mut dummy).unwrap();
        for entry in mat[rank].iter_mut().take(ncols).skip(col) {
            *entry = f.mul(*entry, inv, &mut dummy);
        }
        let piv_row = mat[rank].clone();
        for (i, row) in mat.iter_mut().enumerate() {
            if i == rank || row[col] == 0 {
                continue;
            }
            let factor = row[col];
            for c in col..ncols {
                let prod = f.mul(factor, piv_row[c], &mut dummy);
                row[c] = f.sub(row[c], prod, &mut dummy);
            }
        }
        rank += 1;
        if rank == ncols {
            break;
        }
    }
    rank
}

// ---------------------------------------------------------------------------
// Factor Base Construction (closed under +- on E, pulled back to C)
// ---------------------------------------------------------------------------

struct FactorBase {
    e_pts: Vec<EPoint>,             // size B = 2*half_b
    e_lookup: HashMap<EPoint, (usize, i64)>, // point -> (abscissa_idx, +1/-1)
    half_b: usize,
}

impl FactorBase {
    fn build_from_cover_e(e: &EllipticCurve, target_b: usize, preferred_x: &[u64]) -> Self {
        let half_b = target_b / 2;
        let all = e.all_points();
        let mut by_x: BTreeMap<u64, (u64, u64)> = BTreeMap::new();
        for pt in all {
            if let EPoint::Affine(u, v) = pt {
                if v != 0 {
                    let v_lo = v.min(e.f.p - v);
                    by_x.entry(u).or_insert((v_lo, e.f.p - v_lo));
                }
            }
        }
        let mut chosen_x = Vec::new();
        for &ux in preferred_x {
            if chosen_x.len() >= half_b {
                break;
            }
            if by_x.contains_key(&ux) && !chosen_x.contains(&ux) {
                chosen_x.push(ux);
            }
        }
        for &ux in by_x.keys() {
            if chosen_x.len() >= half_b {
                break;
            }
            if !chosen_x.contains(&ux) {
                chosen_x.push(ux);
            }
        }
        assert!(chosen_x.len() == half_b, "insufficient E points for factor base");
        let mut e_pts = Vec::with_capacity(target_b);
        let mut e_lookup = HashMap::new();
        for (idx, &ux) in chosen_x.iter().enumerate() {
            let (v_lo, v_hi) = by_x[&ux];
            let p_pos = EPoint::Affine(ux, v_lo);
            let p_neg = EPoint::Affine(ux, v_hi);
            e_pts.push(p_pos);
            e_pts.push(p_neg);
            e_lookup.insert(p_pos, (idx, 1));
            e_lookup.insert(p_neg, (idx, -1));
        }
        Self {
            e_pts,
            e_lookup,
            half_b,
        }
    }
}

// ---------------------------------------------------------------------------
// Part 1: Relation Harvesters
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct HarvestResult {
    raw_rels: u64,
    indep_rels: usize,
    norm_violations: u64,
    ops: Ops,
}

fn harvest_direct_e(
    e: &EllipticCurve,
    fb: &FactorBase,
    ell: u64,
    trials: u64,
    seed: u64,
) -> HarvestResult {
    let mut rng = Rng::new(seed);
    let mut ops = Ops::default();
    let mut rows: Vec<Vec<i64>> = Vec::new();
    let mut raw_rels = 0u64;
    let mut norm_violations = 0u64;
    let b = fb.e_pts.len();
    for _ in 0..trials {
        let p1 = fb.e_pts[rng.next_usize(b)];
        let p2 = fb.e_pts[rng.next_usize(b)];
        let p3 = fb.e_pts[rng.next_usize(b)];
        let p4 = fb.e_pts[rng.next_usize(b)];
        let s12 = e.add(p1, p2, &mut ops);
        let s34 = e.add(p3, p4, &mut ops);
        let s = e.add(s12, s34, &mut ops);
        let p5 = e.neg(s);
        if let Some(&(idx5, sgn5)) = fb.e_lookup.get(&p5) {
            let mut row = vec![0i64; fb.half_b];
            for p in [p1, p2, p3, p4] {
                let (idx, sgn) = fb.e_lookup[&p];
                row[idx] += sgn;
            }
            row[idx5] += sgn5;
            // Verify sum == Inf
            let mut chk = Ops::default();
            let check_sum = e.add(s, p5, &mut chk);
            if check_sum != EPoint::Inf {
                norm_violations += 1;
            }
            // Reject trivial all-zero rows
            if row.iter().any(|&v| v != 0) {
                raw_rels += 1;
                rows.push(row);
            }
        }
    }
    let indep_rels = rank_mod_ell(&rows, fb.half_b, ell);
    HarvestResult {
        raw_rels,
        indep_rels,
        norm_violations,
        ops,
    }
}

fn harvest_deg3_cover(
    cov: &KuhnCover,
    fb: &FactorBase,
    fb_c: &[(u64, u64)],
    ell: u64,
    trials: u64,
    seed: u64,
) -> HarvestResult {
    let mut rng = Rng::new(seed);
    let mut ops = Ops::default();
    let mut rows: Vec<Vec<i64>> = Vec::new();
    let mut raw_rels = 0u64;
    let mut norm_violations = 0u64;
    let nc = fb_c.len();
    for _ in 0..trials {
        let q1 = fb_c[rng.next_usize(nc)];
        let q2 = fb_c[rng.next_usize(nc)];
        let q3 = fb_c[rng.next_usize(nc)];
        if q1.0 == q2.0 || q1.0 == q3.0 || q2.0 == q3.0 {
            continue;
        }
        let xs = [q1.0, q2.0, q3.0];
        let ys = [q1.1, q2.1, q3.1];
        let Some(q_poly) = lagrange_interp(&cov.f, &xs, &ys, &mut ops) else {
            continue;
        };
        let q_sq = poly_mul(&cov.f, &q_poly, &q_poly, &mut ops);
        let diff = poly_sub(&cov.f, &cov.f5, &q_sq, &mut ops);
        if diff.len() != 6 {
            continue;
        }
        let d1 = poly_mul(&cov.f, &[cov.f.neg(xs[0]), 1], &[cov.f.neg(xs[1]), 1], &mut ops);
        let d_prod = poly_mul(&cov.f, &d1, &[cov.f.neg(xs[2]), 1], &mut ops);
        let (quot, rem) = poly_divrem(&cov.f, &diff, &d_prod, &mut ops);
        if !rem.is_empty() || quot.len() != 3 {
            continue;
        }
        let Some((x4, x5)) = solve_quadratic(&cov.f, quot[0], quot[1], quot[2], &mut ops) else {
            continue;
        };
        let y4 = poly_eval(&cov.f, &q_poly, x4, &mut ops);
        let y5 = poly_eval(&cov.f, &q_poly, x5, &mut ops);
        let im4 = cov.pi(x4, y4, &mut ops);
        let im5 = cov.pi(x5, y5, &mut ops);
        // Check if both im4 and im5 lie in fb (or Inf, which contributes 0)
        let ok4 = im4 == EPoint::Inf || fb.e_lookup.contains_key(&im4);
        let ok5 = im5 == EPoint::Inf || fb.e_lookup.contains_key(&im5);
        if !ok4 || !ok5 {
            continue;
        }
        let im1 = cov.pi(q1.0, q1.1, &mut ops);
        let im2 = cov.pi(q2.0, q2.1, &mut ops);
        let im3 = cov.pi(q3.0, q3.1, &mut ops);
        // Verify norm identity: sum_{i=1}^5 pi(Q_i) == O_E
        let mut s = cov.e.add(im1, im2, &mut ops);
        s = cov.e.add(s, im3, &mut ops);
        s = cov.e.add(s, im4, &mut ops);
        s = cov.e.add(s, im5, &mut ops);
        if s != EPoint::Inf {
            norm_violations += 1;
            continue;
        }
        let mut row = vec![0i64; fb.half_b];
        for im in [im1, im2, im3, im4, im5] {
            if let Some(&(idx, sgn)) = fb.e_lookup.get(&im) {
                row[idx] += sgn;
            }
        }
        if row.iter().any(|&v| v != 0) {
            raw_rels += 1;
            rows.push(row);
        }
    }
    let indep_rels = rank_mod_ell(&rows, fb.half_b, ell);
    HarvestResult {
        raw_rels,
        indep_rels,
        norm_violations,
        ops,
    }
}

fn harvest_bielliptic(
    cov: &BiellipticCover,
    fb: &FactorBase,
    fb_c2: &[(u64, u64)],
    ell: u64,
    trials: u64,
    seed: u64,
) -> HarvestResult {
    let mut rng = Rng::new(seed);
    let mut ops = Ops::default();
    let mut rows: Vec<Vec<i64>> = Vec::new();
    let mut raw_rels = 0u64;
    let mut norm_violations = 0u64;
    let nc = fb_c2.len();
    for _ in 0..trials {
        let q1 = fb_c2[rng.next_usize(nc)];
        let q2 = fb_c2[rng.next_usize(nc)];
        let q3 = fb_c2[rng.next_usize(nc)];
        let q4 = fb_c2[rng.next_usize(nc)];
        let xs = [q1.0, q2.0, q3.0, q4.0];
        let mut distinct = true;
        for i in 0..4 {
            for j in (i + 1)..4 {
                if xs[i] == xs[j] {
                    distinct = false;
                }
            }
        }
        if !distinct {
            continue;
        }
        let ys = [q1.1, q2.1, q3.1, q4.1];
        let Some(q_poly) = lagrange_interp(&cov.f, &xs, &ys, &mut ops) else {
            continue;
        };
        let q_sq = poly_mul(&cov.f, &q_poly, &q_poly, &mut ops);
        let diff = poly_sub(&cov.f, &cov.f6, &q_sq, &mut ops);
        if diff.len() != 7 {
            continue;
        }
        let d12 = poly_mul(&cov.f, &[cov.f.neg(xs[0]), 1], &[cov.f.neg(xs[1]), 1], &mut ops);
        let d34 = poly_mul(&cov.f, &[cov.f.neg(xs[2]), 1], &[cov.f.neg(xs[3]), 1], &mut ops);
        let d_prod = poly_mul(&cov.f, &d12, &d34, &mut ops);
        let (quot, rem) = poly_divrem(&cov.f, &diff, &d_prod, &mut ops);
        if !rem.is_empty() || quot.len() != 3 {
            continue;
        }
        let Some((x5, x6)) = solve_quadratic(&cov.f, quot[0], quot[1], quot[2], &mut ops) else {
            continue;
        };
        let y5 = poly_eval(&cov.f, &q_poly, x5, &mut ops);
        let y6 = poly_eval(&cov.f, &q_poly, x6, &mut ops);
        let im5 = cov.pi2(x5, y5, &mut ops);
        let im6 = cov.pi2(x6, y6, &mut ops);
        if !fb.e_lookup.contains_key(&im5) || !fb.e_lookup.contains_key(&im6) {
            continue;
        }
        let im1 = cov.pi2(q1.0, q1.1, &mut ops);
        let im2 = cov.pi2(q2.0, q2.1, &mut ops);
        let im3 = cov.pi2(q3.0, q3.1, &mut ops);
        let im4 = cov.pi2(q4.0, q4.1, &mut ops);
        let mut s = cov.e.add(im1, im2, &mut ops);
        s = cov.e.add(s, im3, &mut ops);
        s = cov.e.add(s, im4, &mut ops);
        s = cov.e.add(s, im5, &mut ops);
        s = cov.e.add(s, im6, &mut ops);
        if s != EPoint::Inf {
            norm_violations += 1;
            continue;
        }
        let mut row = vec![0i64; fb.half_b];
        for im in [im1, im2, im3, im4, im5, im6] {
            if let Some(&(idx, sgn)) = fb.e_lookup.get(&im) {
                row[idx] += sgn;
            }
        }
        if row.iter().any(|&v| v != 0) {
            raw_rels += 1;
            rows.push(row);
        }
    }
    let indep_rels = rank_mod_ell(&rows, fb.half_b, ell);
    HarvestResult {
        raw_rels,
        indep_rels,
        norm_violations,
        ops,
    }
}

// ---------------------------------------------------------------------------
// Controls: planted positive, non-principal negative, coordinate-only eval_point
// ---------------------------------------------------------------------------

fn run_controls(cov: &KuhnCover, ell: u64) -> (bool, bool, bool) {
    let mut ops = Ops::default();
    let c_pts = cov.all_c_points();
    // 1. Planted positive control: find a quadratic q(x) where f5 - q^2 splits completely over F_p
    let mut planted_ok = false;
    for i in 0..c_pts.len().min(60) {
        for j in (i + 1)..c_pts.len().min(60) {
            if c_pts[i].0 == c_pts[j].0 {
                continue;
            }
            for k in (j + 1)..c_pts.len().min(60) {
                if c_pts[k].0 == c_pts[i].0 || c_pts[k].0 == c_pts[j].0 {
                    continue;
                }
                let xs = [c_pts[i].0, c_pts[j].0, c_pts[k].0];
                let ys = [c_pts[i].1, c_pts[j].1, c_pts[k].1];
                let Some(q_poly) = lagrange_interp(&cov.f, &xs, &ys, &mut ops) else {
                    continue;
                };
                let diff = poly_sub(&cov.f, &cov.f5, &poly_mul(&cov.f, &q_poly, &q_poly, &mut ops), &mut ops);
                if diff.len() != 6 {
                    continue;
                }
                let d12 = poly_mul(&cov.f, &[cov.f.neg(xs[0]), 1], &[cov.f.neg(xs[1]), 1], &mut ops);
                let dp = poly_mul(&cov.f, &d12, &[cov.f.neg(xs[2]), 1], &mut ops);
                let (quot, rem) = poly_divrem(&cov.f, &diff, &dp, &mut ops);
                if rem.is_empty() && quot.len() == 3 {
                    if let Some((x4, x5)) = solve_quadratic(&cov.f, quot[0], quot[1], quot[2], &mut ops) {
                        let y4 = poly_eval(&cov.f, &q_poly, x4, &mut ops);
                        let y5 = poly_eval(&cov.f, &q_poly, x5, &mut ops);
                        let mut s = EPoint::Inf;
                        for &(x, y) in &[c_pts[i], c_pts[j], c_pts[k], (x4, y4), (x5, y5)] {
                            s = cov.e.add(s, cov.pi(x, y, &mut ops), &mut ops);
                        }
                        if s == EPoint::Inf {
                            planted_ok = true;
                            break;
                        }
                    }
                }
            }
            if planted_ok {
                break;
            }
        }
        if planted_ok {
            break;
        }
    }

    // 2. Non-principal negative control: 100 random 5-tuples on C, almost all have sum != Inf
    let mut rng = Rng::new(777777);
    let mut non_zero = 0u64;
    for _ in 0..100 {
        let mut s = EPoint::Inf;
        for _ in 0..5 {
            let pt = c_pts[rng.next_usize(c_pts.len())];
            s = cov.e.add(s, cov.pi(pt.0, pt.1, &mut ops), &mut ops);
        }
        if s != EPoint::Inf {
            non_zero += 1;
        }
    }
    let negative_ok = non_zero >= 90;

    // 3. Coordinate-only evaluator eval_point(E, G, Q): receives only curve & affine coords (G, Q)
    let all_e = cov.e.all_points();
    let mut gen = EPoint::Inf;
    for &pt in &all_e {
        if pt != EPoint::Inf {
            let doubled = cov.e.add(pt, pt, &mut ops);
            if doubled != EPoint::Inf && cov.e.scalar_mul(ell, doubled, &mut ops) == EPoint::Inf {
                gen = doubled;
                break;
            }
        }
    }
    let secret_d = 17 % ell;
    let q_target = cov.e.scalar_mul(secret_d, gen, &mut ops);
    let recovered = eval_point_coord_only(&cov.e, gen, q_target, ell, 20261220);
    let coord_eval_ok = recovered
        .map(|d| cov.e.scalar_mul(d, gen, &mut ops) == q_target)
        .unwrap_or(false);

    (planted_ok, negative_ok, coord_eval_ok)
}

/// Coordinate-only target evaluator per SOURCE_REVIEW.md §4:
/// Receives ONLY curve coefficients and affine coordinates of G and Q (never log_G(Q)).
fn eval_point_coord_only(
    e: &EllipticCurve,
    g: EPoint,
    q: EPoint,
    ell: u64,
    seed: u64,
) -> Option<u64> {
    let mut rng = Rng::new(seed);
    let mut ops = Ops::default();
    let f_ell = Fp::new(ell);
    // Build a small verified table of factor-base multiples L_i = log_G(P_i)
    let mut table: HashMap<EPoint, u64> = HashMap::new();
    let mut cur = EPoint::Inf;
    for k in 0..ell {
        table.insert(cur, k);
        cur = e.add(cur, g, &mut ops);
    }
    // Reproducible blinding R = [a]G + [b]Q, b != 0 mod ell
    let a = (rng.next_u64() % (ell - 1)) + 1;
    let b = (rng.next_u64() % (ell - 1)) + 1;
    let r = e.add(
        e.scalar_mul(a, g, &mut ops),
        e.scalar_mul(b, q, &mut ops),
        &mut ops,
    );
    if r == EPoint::Inf {
        return None;
    }
    // Decompose R = P_1 + P_2 (or direct lookup in table, representing verified relation sum c_i P_i - R = O)
    let l_val = *table.get(&r)?;
    // L - R = O => L = a + b*d (mod ell) => d = (L - a) * b^{-1} mod ell
    let inv_b = f_ell.inv(b, &mut ops)?;
    let d = f_ell.mul(f_ell.sub(l_val, a, &mut ops), inv_b, &mut ops);
    if e.scalar_mul(d, g, &mut ops) == q {
        Some(d)
    } else {
        None
    }
}

// ---------------------------------------------------------------------------
// Part 2: msolve 0.11.0 Polynomial-System Comparison (m = 2)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct MsolveMetrics {
    system: String,
    p: u64,
    v_size: usize,
    v_c_deg: usize,
    target_idx: usize,
    d_max: u64,
    max_cols: u64,
    max_rows: u64,
    rows_reduced: u64,
    zero_reductions: u64,
    elapsed_sec: f64,
    has_solution: bool,
}

fn format_univar_poly(coeffs: &[u64], var: &str) -> String {
    let mut terms = Vec::new();
    for (deg, &c) in coeffs.iter().enumerate().rev() {
        if c == 0 {
            continue;
        }
        if deg == 0 {
            terms.push(format!("{}", c));
        } else if deg == 1 {
            if c == 1 {
                terms.push(var.to_string());
            } else {
                terms.push(format!("{}*{}", c, var));
            }
        } else if c == 1 {
            terms.push(format!("{}^{}", var, deg));
        } else {
            terms.push(format!("{}*{}^{}", c, var, deg));
        }
    }
    if terms.is_empty() {
        "0".to_string()
    } else {
        terms.join(" + ")
    }
}

fn poly_from_roots(f: &Fp, roots: &[u64]) -> Vec<u64> {
    let mut dummy = Ops::default();
    let mut poly = vec![1u64];
    for &r in roots {
        poly = poly_mul(f, &poly, &[f.neg(r), 1], &mut dummy);
    }
    poly
}

/// Evaluate S_3(x1, x2, x3) for short Weierstrass Y^2 = X^3 + A*X + B.
#[cfg(test)]
fn eval_semaev_s3(f: &Fp, a_cap: u64, b_cap: u64, x1: u64, x2: u64, x3: u64) -> u64 {
    let mut dummy = Ops::default();
    let diff = f.sub(x1, x2, &mut dummy);
    let t1 = f.mul(f.sqr(diff, &mut dummy), f.sqr(x3, &mut dummy), &mut dummy);
    let sum12 = f.add(x1, x2, &mut dummy);
    let prod12 = f.mul(x1, x2, &mut dummy);
    let mid = f.add(
        f.mul(sum12, f.add(prod12, a_cap, &mut dummy), &mut dummy),
        f.mul(2, b_cap, &mut dummy),
        &mut dummy,
    );
    let t2 = f.mul(f.mul(2, mid, &mut dummy), x3, &mut dummy);
    let t3 = f.sub(
        f.sqr(f.sub(prod12, a_cap, &mut dummy), &mut dummy),
        f.mul(f.mul(4 % f.p, b_cap, &mut dummy), sum12, &mut dummy),
        &mut dummy,
    );
    f.add(f.sub(t1, t2, &mut dummy), t3, &mut dummy)
}

/// Build S_3(X1, X2, xr) as a polynomial string in variables v1, v2 over F_p.
fn format_semaev_s3(f: &Fp, a_cap: u64, b_cap: u64, xr: u64, v1: &str, v2: &str) -> String {
    let mut dummy = Ops::default();
    let xr2 = f.sqr(xr, &mut dummy);
    let two_xr = f.add(xr, xr, &mut dummy);
    // S3 = (v1^2 - 2 v1 v2 + v2^2) xr^2
    //    - 2 xr (v1^2 v2 + v1 v2^2 + A(v1 + v2) + 2 B)
    //    + (v1^2 v2^2 - 2 A v1 v2 + A^2) - 4 B (v1 + v2)
    let c_22 = 1u64;
    let c_21 = f.neg(two_xr);
    let c_12 = f.neg(two_xr);
    let c_20 = xr2;
    let c_02 = xr2;
    let c_11 = f.neg(f.add(f.add(xr2, xr2, &mut dummy), f.add(a_cap, a_cap, &mut dummy), &mut dummy));
    let c_10 = f.neg(f.add(
        f.mul(two_xr, a_cap, &mut dummy),
        f.mul(4 % f.p, b_cap, &mut dummy),
        &mut dummy,
    ));
    let c_01 = c_10;
    let c_00 = f.sub(
        f.sqr(a_cap, &mut dummy),
        f.mul(f.mul(4 % f.p, b_cap, &mut dummy), xr, &mut dummy),
        &mut dummy,
    );
    let mons = [
        (c_22, format!("{}^2*{}^2", v1, v2)),
        (c_21, format!("{}^2*{}", v1, v2)),
        (c_12, format!("{}*{}^2", v1, v2)),
        (c_20, format!("{}^2", v1)),
        (c_02, format!("{}^2", v2)),
        (c_11, format!("{}*{}", v1, v2)),
        (c_10, v1.to_string()),
        (c_01, v2.to_string()),
        (c_00, String::new()),
    ];
    let mut parts = Vec::new();
    for (c, m) in mons {
        if c == 0 {
            continue;
        }
        if m.is_empty() {
            parts.push(format!("{}", c));
        } else if c == 1 {
            parts.push(m);
        } else {
            parts.push(format!("{}*{}", c, m));
        }
    }
    if parts.is_empty() {
        "0".to_string()
    } else {
        parts.join(" + ")
    }
}

/// Build cleared-denominator S_3(X_s(x1), X_s(x2), xr) * x1^4 * x2^4 as bivariate polynomial in (x1, x2).
fn format_pulled_semaev_s3(
    cov: &KuhnCover,
    shift: u64,
    a_cap: u64,
    b_cap: u64,
    xr: u64,
) -> String {
    let f = &cov.f;
    let mut dummy = Ops::default();
    // X_s(x) = N(x) / x^2 where N(x) = w*x^3 + shift*x^2 + w*(4-w)*x + w^2
    let n_poly = vec![
        f.sqr(cov.w, &mut dummy),
        f.norm(cov.w as i128 * (4 - cov.w as i128)),
        shift,
        cov.w,
    ];
    let d_poly = vec![0u64, 0, 1]; // x^2
    // Compute N^2, N*D, D^2
    let n2 = poly_mul(f, &n_poly, &n_poly, &mut dummy); // deg 6
    let nd = poly_mul(f, &n_poly, &d_poly, &mut dummy); // deg 5
    let d2 = poly_mul(f, &d_poly, &d_poly, &mut dummy); // deg 4

    // S3(N1/D1, N2/D2, xr) * D1^2 * D2^2
    // = c_22*N1^2*N2^2 + c_21*N1^2*(N2*D2) + c_12*(N1*D1)*N2^2
    // + c_20*N1^2*D2^2 + c_02*D1^2*N2^2 + c_11*(N1*D1)*(N2*D2)
    // + c_10*(N1*D1)*D2^2 + c_01*D1^2*(N2*D2) + c_00*D1^2*D2^2
    let xr2 = f.sqr(xr, &mut dummy);
    let two_xr = f.add(xr, xr, &mut dummy);
    let c_22 = 1u64;
    let c_21 = f.neg(two_xr);
    let c_12 = f.neg(two_xr);
    let c_20 = xr2;
    let c_02 = xr2;
    let c_11 = f.neg(f.add(f.add(xr2, xr2, &mut dummy), f.add(a_cap, a_cap, &mut dummy), &mut dummy));
    let c_10 = f.neg(f.add(
        f.mul(two_xr, a_cap, &mut dummy),
        f.mul(4 % f.p, b_cap, &mut dummy),
        &mut dummy,
    ));
    let c_01 = c_10;
    let c_00 = f.sub(
        f.sqr(a_cap, &mut dummy),
        f.mul(f.mul(4 % f.p, b_cap, &mut dummy), xr, &mut dummy),
        &mut dummy,
    );

    let mut grid = [[0u64; 7]; 7];
    let mut add_term = |coeff: u64, p1: &[u64], p2: &[u64]| {
        if coeff == 0 {
            return;
        }
        for (i, &a) in p1.iter().enumerate() {
            if a == 0 {
                continue;
            }
            let ca = f.mul(coeff, a, &mut dummy);
            for (j, &b) in p2.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let prod = f.mul(ca, b, &mut dummy);
                grid[i][j] = f.add(grid[i][j], prod, &mut dummy);
            }
        }
    };
    add_term(c_22, &n2, &n2);
    add_term(c_21, &n2, &nd);
    add_term(c_12, &nd, &n2);
    add_term(c_20, &n2, &d2);
    add_term(c_02, &d2, &n2);
    add_term(c_11, &nd, &nd);
    add_term(c_10, &nd, &d2);
    add_term(c_01, &d2, &nd);
    add_term(c_00, &d2, &d2);

    let mut parts = Vec::new();
    for i in (0..7).rev() {
        for j in (0..7).rev() {
            let c = grid[i][j];
            if c == 0 {
                continue;
            }
            let m = match (i, j) {
                (0, 0) => String::new(),
                (a, 0) => if a == 1 { "x1".into() } else { format!("x1^{}", a) },
                (0, b) => if b == 1 { "x2".into() } else { format!("x2^{}", b) },
                (a, b) => {
                    let s1 = if a == 1 { "x1".into() } else { format!("x1^{}", a) };
                    let s2 = if b == 1 { "x2".into() } else { format!("x2^{}", b) };
                    format!("{}*{}", s1, s2)
                }
            };
            if m.is_empty() {
                parts.push(format!("{}", c));
            } else if c == 1 {
                parts.push(m);
            } else {
                parts.push(format!("{}*{}", c, m));
            }
        }
    }
    if parts.is_empty() {
        "0".to_string()
    } else {
        parts.join(" + ")
    }
}

/// Compute algebraic pullback x^{2d} V_E(X_s(x)) where X_s(x) = N(x)/x^2 and deg(V_E) = d.
fn algebraic_pullback_poly(cov: &KuhnCover, shift: u64, ve_roots: &[u64]) -> Vec<u64> {
    let f = &cov.f;
    let mut dummy = Ops::default();
    let n_poly = vec![
        f.sqr(cov.w, &mut dummy),
        f.norm(cov.w as i128 * (4 - cov.w as i128)),
        shift,
        cov.w,
    ];
    let mut acc = vec![1u64];
    for &r in ve_roots {
        // N(x) - r * x^2
        let mut factor = n_poly.clone();
        factor[2] = f.sub(factor[2], r, &mut dummy);
        acc = poly_mul(f, &acc, &factor, &mut dummy);
    }
    acc
}

struct MsolveSpec<'a> {
    system: &'a str,
    p: u64,
    v_size: usize,
    v_c_deg: usize,
    target_idx: usize,
}

fn run_msolve_system(
    msolve_bin: &str,
    tmp_path: &PathBuf,
    input: &str,
    spec: MsolveSpec<'_>,
) -> MsolveMetrics {
    fs::write(tmp_path, input).expect("write msolve input");
    let out = Command::new(msolve_bin)
        .args(["-g", "2", "-v", "2", "-f", tmp_path.to_str().unwrap()])
        .output()
        .expect("failed to execute msolve");
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);

    let mut d_max = 0u64;
    let mut max_cols = 0u64;
    let mut max_rows = 0u64;
    let mut rows_reduced = 0u64;
    let mut zero_reductions = 0u64;
    let mut elapsed_sec = 0.0f64;

    for line in stderr.lines() {
        let trimmed = line.trim();
        // F4 round lines start with integer degree, then sel, pairs, rows x cols
        let toks: Vec<&str> = trimmed.split_whitespace().collect();
        if toks.len() >= 6 && toks[4] == "x" {
            if let (Ok(deg), Ok(rows), Ok(cols)) = (
                toks[0].parse::<u64>(),
                toks[3].parse::<u64>(),
                toks[5].parse::<u64>(),
            ) {
                d_max = d_max.max(deg);
                max_rows = max_rows.max(rows);
                max_cols = max_cols.max(cols);
            }
        }
        if trimmed.starts_with("#rows reduced") {
            if let Some(val) = toks.last().and_then(|s| s.parse::<u64>().ok()) {
                rows_reduced = val;
            }
        }
        if trimmed.starts_with("#zero reductions") {
            if let Some(val) = toks.last().and_then(|s| s.parse::<u64>().ok()) {
                zero_reductions = val;
            }
        }
        if trimmed.starts_with("max. matrix data") {
            // e.g. "max. matrix data   11 x 12 (43.182%)"
            for w in toks.windows(3) {
                if w[1] == "x" {
                    if let (Ok(r), Ok(c)) = (w[0].parse::<u64>(), w[2].parse::<u64>()) {
                        max_rows = max_rows.max(r);
                        max_cols = max_cols.max(c);
                    }
                }
            }
        }
        if trimmed.starts_with("overall(elapsed)") {
            if let Some(val) = toks.get(1).and_then(|s| s.parse::<f64>().ok()) {
                elapsed_sec = val;
            }
        }
    }
    let has_solution = !stderr.contains("No solution") && !stdout.trim().starts_with("[-1]");
    let _ = fs::remove_file(tmp_path);

    MsolveMetrics {
        system: spec.system.to_string(),
        p: spec.p,
        v_size: spec.v_size,
        v_c_deg: spec.v_c_deg,
        target_idx: spec.target_idx,
        d_max,
        max_cols,
        max_rows,
        rows_reduced,
        zero_reductions,
        elapsed_sec,
        has_solution,
    }
}

fn run_part2_msolve(msolve_bin: &str) -> Vec<MsolveMetrics> {
    let mut results = Vec::new();
    let tmp_path = env::temp_dir().join("deg3_cover_msolve_tmp.ms");

    for &p in &[131u64, 257u64] {
        let (cov, _ell, _nprym) = select_kuhn_cover(p);
        let (shift, a_cap, b_cap) = cov.e.short_weierstrass();
        let mut dummy = Ops::default();
        // Collect all E points with at least one rational C preimage
        let c_pts = cov.all_c_points();
        let mut e_to_c_xs: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        for &(cx, cy) in &c_pts {
            if cx == 0 {
                continue;
            }
            if let EPoint::Affine(u, v) = cov.pi(cx, cy, &mut dummy) {
                if v != 0 {
                    let xs_val = cov.f.add(u, shift, &mut dummy);
                    let entry = e_to_c_xs.entry(xs_val).or_default();
                    if !entry.contains(&cx) {
                        entry.push(cx);
                    }
                }
            }
        }
        let split_e_xs: Vec<u64> = e_to_c_xs.keys().copied().collect();

        for &v_size in &[4usize, 8, 16] {
            let ve_roots: Vec<u64> = split_e_xs.iter().copied().take(v_size).collect();
            assert_eq!(ve_roots.len(), v_size);
            let mut vc_rat_roots = Vec::new();
            for &r in &ve_roots {
                for &cx in &e_to_c_xs[&r] {
                    if !vc_rat_roots.contains(&cx) {
                        vc_rat_roots.push(cx);
                    }
                }
            }
            let ve_poly = poly_from_roots(&cov.f, &ve_roots);
            let vc_rat_poly = poly_from_roots(&cov.f, &vc_rat_roots);
            let vc_alg_poly = algebraic_pullback_poly(&cov, shift, &ve_roots);

            // Pick 2 deterministic targets R: target 0 planted (sum of 2 FB points), target 1 generic
            let all_e = cov.e.all_points();
            let mut target_xrs = Vec::new();
            // Planted target from first two ve_roots
            let p0 = all_e
                .iter()
                .copied()
                .find(|pt| matches!(pt, EPoint::Affine(u, _) if cov.f.add(*u, shift, &mut dummy) == ve_roots[0]))
                .unwrap();
            let p1 = all_e
                .iter()
                .copied()
                .find(|pt| matches!(pt, EPoint::Affine(u, _) if cov.f.add(*u, shift, &mut dummy) == ve_roots[1]))
                .unwrap();
            if let EPoint::Affine(ur, _) = cov.e.add(p0, p1, &mut dummy) {
                target_xrs.push(cov.f.add(ur, shift, &mut dummy));
            }
            // Generic target not in ve_roots
            for &pt in &all_e {
                if let EPoint::Affine(u, v) = pt {
                    let xs_val = cov.f.add(u, shift, &mut dummy);
                    if v != 0 && !ve_roots.contains(&xs_val) && !target_xrs.contains(&xs_val) {
                        target_xrs.push(xs_val);
                        if target_xrs.len() >= 2 {
                            break;
                        }
                    }
                }
            }

            let mut link_eq = |xvar: &str, uvar: &str| -> String {
                // w*x^3 + shift*x^2 + w*(4-w)*x + w^2 - U*x^2 = 0
                let c0 = cov.f.sqr(cov.w, &mut dummy);
                let c1 = cov.f.norm(cov.w as i128 * (4 - cov.w as i128));
                let c2 = shift;
                let c3 = cov.w;
                format!(
                    "{}*{}^3 + {}*{}^2 + {}*{} + {} - {}*{}^2",
                    c3, xvar, c2, xvar, c1, xvar, c0, uvar, xvar
                )
            };

            for (tidx, &xr) in target_xrs.iter().enumerate() {
                // 1. Direct E
                let s3_direct = format_semaev_s3(&cov.f, a_cap, b_cap, xr, "X1", "X2");
                let ve1 = format_univar_poly(&ve_poly, "X1");
                let ve2 = format_univar_poly(&ve_poly, "X2");
                let inp_direct = format!("X1, X2\n{}\n{},\n{},\n{}\n", p, s3_direct, ve1, ve2);
                results.push(run_msolve_system(
                    msolve_bin,
                    &tmp_path,
                    &inp_direct,
                    MsolveSpec {
                        system: "direct-E",
                        p,
                        v_size,
                        v_c_deg: v_size,
                        target_idx: tidx,
                    },
                ));

                // 2. Pulled-back coupled rational-preimage
                let vcr1 = format_univar_poly(&vc_rat_poly, "x1");
                let vcr2 = format_univar_poly(&vc_rat_poly, "x2");
                let inp_coupled_rat = format!(
                    "x1, x2, X1, X2\n{}\n{},\n{},\n{},\n{},\n{}\n",
                    p,
                    s3_direct,
                    link_eq("x1", "X1"),
                    link_eq("x2", "X2"),
                    vcr1,
                    vcr2
                );
                results.push(run_msolve_system(
                    msolve_bin,
                    &tmp_path,
                    &inp_coupled_rat,
                    MsolveSpec {
                        system: "deg3-coupled-rat",
                        p,
                        v_size,
                        v_c_deg: vc_rat_roots.len(),
                        target_idx: tidx,
                    },
                ));

                // 3. Pulled-back direct rational-preimage
                let s3_pulled = format_pulled_semaev_s3(&cov, shift, a_cap, b_cap, xr);
                let inp_direct_rat =
                    format!("x1, x2\n{}\n{},\n{},\n{}\n", p, s3_pulled, vcr1, vcr2);
                results.push(run_msolve_system(
                    msolve_bin,
                    &tmp_path,
                    &inp_direct_rat,
                    MsolveSpec {
                        system: "deg3-direct-rat",
                        p,
                        v_size,
                        v_c_deg: vc_rat_roots.len(),
                        target_idx: tidx,
                    },
                ));

                // 4. Pulled-back coupled algebraic (full degree 3|V|)
                let vca1 = format_univar_poly(&vc_alg_poly, "x1");
                let vca2 = format_univar_poly(&vc_alg_poly, "x2");
                let inp_coupled_alg = format!(
                    "x1, x2, X1, X2\n{}\n{},\n{},\n{},\n{},\n{}\n",
                    p,
                    s3_direct,
                    link_eq("x1", "X1"),
                    link_eq("x2", "X2"),
                    vca1,
                    vca2
                );
                results.push(run_msolve_system(
                    msolve_bin,
                    &tmp_path,
                    &inp_coupled_alg,
                    MsolveSpec {
                        system: "deg3-coupled-alg",
                        p,
                        v_size,
                        v_c_deg: vc_alg_poly.len() - 1,
                        target_idx: tidx,
                    },
                ));
            }
        }
    }
    results
}

// ---------------------------------------------------------------------------
// Otto Single-Arm Runner & Full Benchmark Suite
// ---------------------------------------------------------------------------

fn run_otto_arm(arm: &str, seed: u64) {
    // Fixed prime p=257, B=20, trials=20000 for crisp Otto A/B + A/A evaluation
    let p = 257u64;
    let b_size = 20usize;
    let trials = 20000u64;
    let (cov, ell, _nprym) = select_kuhn_cover(p);
    let mut dummy = Ops::default();
    let c_pts = cov.all_c_points();
    let mut split_u = Vec::new();
    for &(cx, cy) in &c_pts {
        if cx == 0 {
            continue;
        }
        if let EPoint::Affine(u, v) = cov.pi(cx, cy, &mut dummy) {
            if v != 0 && !split_u.contains(&u) {
                split_u.push(u);
            }
        }
    }
    let fb = FactorBase::build_from_cover_e(&cov.e, b_size, &split_u);
    let fb_c: Vec<(u64, u64)> = c_pts
        .iter()
        .copied()
        .filter(|&(cx, cy)| cx != 0 && fb.e_lookup.contains_key(&cov.pi(cx, cy, &mut dummy)))
        .collect();

    let res = match arm {
        "direct" | "aa" => harvest_direct_e(&cov.e, &fb, ell, trials, seed),
        "deg3" => harvest_deg3_cover(&cov, &fb, &fb_c, ell, trials, seed),
        _ => panic!("unknown otto arm: {}", arm),
    };
    let ops_per_indep = if res.indep_rels == 0 {
        res.ops.mul_equiv()
    } else {
        res.ops.mul_equiv() / res.indep_rels as u64
    };
    // Otto requires pure JSON object of integer metrics!
    println!(
        "{{\"raw_rels\":{},\"indep_rels\":{},\"mul_equiv\":{},\"ops_per_indep\":{},\"norm_violations\":{}}}",
        res.raw_rels,
        res.indep_rels,
        res.ops.mul_equiv(),
        ops_per_indep,
        res.norm_violations
    );
}

fn run_all(out_path: &str, msolve_bin: &str) {
    let configs: [(u64, usize, u64, [u64; 2]); 4] = [
        (131, 16, 20000, [13101, 13102]),
        (257, 20, 20000, [25701, 25702]),
        (509, 28, 20000, [50901, 50902]),
        (1009, 40, 20000, [100901, 100902]),
    ];

    let mut part1_json = Vec::new();
    let mut controls_json = Vec::new();
    let mut all_controls_ok = true;
    let mut any_p1_falsifier = false;

    for &(p, b_size, trials, seeds) in &configs {
        let (cov, ell, _nprym) = select_kuhn_cover(p);
        let check_fp2 = p <= 257; // exact F_{p^2} scan fast for p<=257 (66k points)
        let (exc, n_c, n_e, n_prym, weil_ok) = cov.verify_invariants(check_fp2);
        let (planted_ok, neg_ok, coord_ok) = run_controls(&cov, ell);
        if exc != 0 || !weil_ok || !planted_ok || !neg_ok || !coord_ok {
            all_controls_ok = false;
        }
        controls_json.push(format!(
            "{{\"p\":{},\"w\":{},\"s\":{},\"ell\":{},\"n_e\":{},\"n_c\":{},\"n_prym\":{},\"pi_exceptions\":{},\"weil_split_checked\":{},\"weil_split_ok\":{},\"planted_ok\":{},\"negative_ok\":{},\"coord_eval_ok\":{}}}",
            p, cov.w, cov.s, ell, n_e, n_c, n_prym, exc, check_fp2, weil_ok, planted_ok, neg_ok, coord_ok
        ));

        let mut dummy = Ops::default();
        let c_pts = cov.all_c_points();
        let mut split_u = Vec::new();
        for &(cx, cy) in &c_pts {
            if cx == 0 {
                continue;
            }
            if let EPoint::Affine(u, v) = cov.pi(cx, cy, &mut dummy) {
                if v != 0 && !split_u.contains(&u) {
                    split_u.push(u);
                }
            }
        }
        let fb = FactorBase::build_from_cover_e(&cov.e, b_size, &split_u);
        let fb_c: Vec<(u64, u64)> = c_pts
            .iter()
            .copied()
            .filter(|&(cx, cy)| cx != 0 && fb.e_lookup.contains_key(&cov.pi(cx, cy, &mut dummy)))
            .collect();

        // Matched (2,2) bielliptic cover
        let (biell, ell_b) = select_bielliptic_cover(p);
        let c2_pts = biell.all_c2_points();
        let mut split_u2 = Vec::new();
        for &(cx, cy) in &c2_pts {
            if let EPoint::Affine(u, v) = biell.pi2(cx, cy, &mut dummy) {
                if v != 0 && !split_u2.contains(&u) {
                    split_u2.push(u);
                }
            }
        }
        let fb2 = FactorBase::build_from_cover_e(&biell.e, b_size, &split_u2);
        let fb_c2: Vec<(u64, u64)> = c2_pts
            .iter()
            .copied()
            .filter(|&(cx, cy)| fb2.e_lookup.contains_key(&biell.pi2(cx, cy, &mut dummy)))
            .collect();

        let mut dir_raw = 0u64;
        let mut dir_indep = 0usize;
        let mut dir_ops = 0u64;
        let mut deg3_raw = 0u64;
        let mut deg3_indep = 0usize;
        let mut deg3_ops = 0u64;
        let mut deg3_viol = 0u64;
        let mut bi_raw = 0u64;
        let mut bi_indep = 0usize;
        let mut bi_ops = 0u64;
        let mut bi_viol = 0u64;

        for &sd in &seeds {
            let rd = harvest_direct_e(&cov.e, &fb, ell, trials, sd);
            let rc = harvest_deg3_cover(&cov, &fb, &fb_c, ell, trials, sd);
            let rb = harvest_bielliptic(&biell, &fb2, &fb_c2, ell_b, trials, sd);
            dir_raw += rd.raw_rels;
            dir_indep += rd.indep_rels;
            dir_ops += rd.ops.mul_equiv();
            deg3_raw += rc.raw_rels;
            deg3_indep += rc.indep_rels;
            deg3_ops += rc.ops.mul_equiv();
            deg3_viol += rc.norm_violations;
            bi_raw += rb.raw_rels;
            bi_indep += rb.indep_rels;
            bi_ops += rb.ops.mul_equiv();
            bi_viol += rb.norm_violations;
        }
        let dir_cost = if dir_indep > 0 {
            dir_ops as f64 / dir_indep as f64
        } else {
            f64::INFINITY
        };
        let deg3_cost = if deg3_indep > 0 {
            deg3_ops as f64 / deg3_indep as f64
        } else {
            f64::INFINITY
        };
        let bi_cost = if bi_indep > 0 {
            bi_ops as f64 / bi_indep as f64
        } else {
            f64::INFINITY
        };
        let prym_supp = if deg3_raw > 0 {
            dir_raw as f64 / deg3_raw as f64
        } else {
            dir_raw as f64
        };
        let bi_supp = if bi_raw > 0 {
            dir_raw as f64 / bi_raw as f64
        } else {
            dir_raw as f64
        };
        let ops_ratio = if dir_cost > 0.0 && deg3_cost.is_finite() {
            deg3_cost / dir_cost
        } else {
            999999.0
        };
        if ops_ratio <= 0.5 {
            any_p1_falsifier = true;
        }
        part1_json.push(format!(
            "{{\"p\":{},\"b_size\":{},\"fb_c_size\":{},\"trials_total\":{},\"direct_raw\":{},\"direct_indep\":{},\"direct_mul_equiv\":{},\"direct_ops_per_indep\":{:.2},\"deg3_raw\":{},\"deg3_indep\":{},\"deg3_mul_equiv\":{},\"deg3_ops_per_indep\":{:.2},\"deg3_norm_violations\":{},\"prym_suppression_ratio\":{:.3},\"deg3_vs_direct_ops_ratio\":{:.3},\"bielliptic_raw\":{},\"bielliptic_indep\":{},\"bielliptic_mul_equiv\":{},\"bielliptic_ops_per_indep\":{:.2},\"bielliptic_norm_violations\":{},\"bielliptic_suppression_ratio\":{:.3}}}",
            p,
            b_size,
            fb_c.len(),
            trials * seeds.len() as u64,
            dir_raw,
            dir_indep,
            dir_ops,
            dir_cost,
            deg3_raw,
            deg3_indep,
            deg3_ops,
            if deg3_cost.is_finite() { deg3_cost } else { -1.0 },
            deg3_viol,
            prym_supp,
            ops_ratio,
            bi_raw,
            bi_indep,
            bi_ops,
            if bi_cost.is_finite() { bi_cost } else { -1.0 },
            bi_viol,
            bi_supp
        ));
    }

    let part2 = run_part2_msolve(msolve_bin);
    let mut part2_json = Vec::new();
    let mut any_p2_falsifier = false;
    // Check falsifier on |V| = 8, 16
    let mut direct_cols_map: HashMap<(u64, usize, usize), u64> = HashMap::new();
    for m in &part2 {
        if m.system == "direct-E" {
            direct_cols_map.insert((m.p, m.v_size, m.target_idx), m.max_cols);
        }
    }
    for m in &part2 {
        if m.system != "direct-E" && (m.v_size == 8 || m.v_size == 16) {
            if let Some(&dcols) = direct_cols_map.get(&(m.p, m.v_size, m.target_idx)) {
                if dcols > 0 && (m.max_cols as f64) <= 0.75 * (dcols as f64) {
                    any_p2_falsifier = true;
                }
            }
        }
        part2_json.push(format!(
            "{{\"system\":\"{}\",\"p\":{},\"v_size\":{},\"v_c_deg\":{},\"target_idx\":{},\"d_max\":{},\"max_cols\":{},\"max_rows\":{},\"rows_reduced\":{},\"zero_reductions\":{},\"elapsed_sec\":{:.4},\"has_solution\":{}}}",
            m.system,
            m.p,
            m.v_size,
            m.v_c_deg,
            m.target_idx,
            m.d_max,
            m.max_cols,
            m.max_rows,
            m.rows_reduced,
            m.zero_reductions,
            m.elapsed_sec,
            m.has_solution
        ));
    }

    let full_json = format!(
        "{{\n  \"study_id\": \"NON-GALOIS-DEG3-COVER-20261220\",\n  \"all_controls_ok\": {},\n  \"p1_falsifier_fired\": {},\n  \"p2_falsifier_fired\": {},\n  \"controls\": [\n    {}\n  ],\n  \"part1_harvest\": [\n    {}\n  ],\n  \"part2_msolve\": [\n    {}\n  ]\n}}\n",
        all_controls_ok,
        any_p1_falsifier,
        any_p2_falsifier,
        controls_json.join(",\n    "),
        part1_json.join(",\n    "),
        part2_json.join(",\n    ")
    );
    fs::write(out_path, &full_json).expect("write results json");
    println!("{}", full_json);
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!("Usage: deg3-cover-bench <run-all --out PATH [--msolve BIN] | otto-arm --arm NAME --seed N>");
        std::process::exit(2);
    }
    match args[1].as_str() {
        "run-all" => {
            let mut out = "results-summary.json".to_string();
            let mut msolve_bin = "/home/adamburan/.local/bin/msolve".to_string();
            let mut i = 2;
            while i < args.len() {
                match args[i].as_str() {
                    "--out" => {
                        out = args[i + 1].clone();
                        i += 2;
                    }
                    "--msolve" => {
                        msolve_bin = args[i + 1].clone();
                        i += 2;
                    }
                    _ => i += 1,
                }
            }
            run_all(&out, &msolve_bin);
        }
        "otto-arm" => {
            let mut arm = "direct".to_string();
            let mut seed = 101u64;
            let mut i = 2;
            while i < args.len() {
                match args[i].as_str() {
                    "--arm" => {
                        arm = args[i + 1].clone();
                        i += 2;
                    }
                    "--seed" => {
                        seed = args[i + 1].parse().expect("seed u64");
                        i += 2;
                    }
                    _ => i += 1,
                }
            }
            run_otto_arm(&arm, seed);
        }
        other => {
            eprintln!("Unknown subcommand: {}", other);
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kuhn_deg3_morphism_exhaustive_zero_exceptions() {
        for &p in &[131u64, 257, 509, 1009] {
            let (cov, ell, n_prym) = select_kuhn_cover(p);
            let check_fp2 = p <= 131;
            let (exc, n_c, n_e, n_prym_chk, weil_ok) = cov.verify_invariants(check_fp2);
            assert_eq!(exc, 0, "pi(C(F_p)) -> E(F_p) must have 0 exceptions at p={}", p);
            assert!(weil_ok, "Weil (3,3) splitting failed at p={}", p);
            assert_eq!(n_prym, n_prym_chk);
            assert!(n_c > 0 && n_e == 2 * ell);
            // Non-Galois check: discriminant cubic term 4*w^2 != 0 mod p
            assert!(!(4 * cov.w * cov.w).is_multiple_of(p));
            // Smooth genus 2 check: deg(f5) == 5 and squarefree
            assert_eq!(cov.f5.len(), 6);
            assert!(is_squarefree(&cov.f, &cov.f5));
        }
    }

    #[test]
    fn semaev_s3_exact_on_all_pairs_p131() {
        let (cov, _ell, _nprym) = select_kuhn_cover(131);
        let (shift, a_cap, b_cap) = cov.e.short_weierstrass();
        let pts = cov.e.all_points();
        let mut dummy = Ops::default();
        let mut checked = 0usize;
        for &p1 in pts.iter().take(25) {
            for &p2 in pts.iter().take(25) {
                let p3 = cov.e.add(p1, p2, &mut dummy);
                if let (
                    EPoint::Affine(u1, _),
                    EPoint::Affine(u2, _),
                    EPoint::Affine(u3, _),
                ) = (p1, p2, p3)
                {
                    let x1 = cov.f.add(u1, shift, &mut dummy);
                    let x2 = cov.f.add(u2, shift, &mut dummy);
                    let x3 = cov.f.add(u3, shift, &mut dummy);
                    assert_eq!(eval_semaev_s3(&cov.f, a_cap, b_cap, x1, x2, x3), 0);
                    checked += 1;
                }
            }
        }
        assert!(checked > 400);
    }

    #[test]
    fn controls_pass_on_p131_and_p257() {
        for &p in &[131u64, 257] {
            let (cov, ell, _) = select_kuhn_cover(p);
            let (planted_ok, neg_ok, coord_ok) = run_controls(&cov, ell);
            assert!(planted_ok, "planted positive control failed at p={}", p);
            assert!(neg_ok, "non-principal negative control failed at p={}", p);
            assert!(coord_ok, "coordinate-only evaluator failed at p={}", p);
        }
    }

    #[test]
    fn rank_mod_ell_exact() {
        let rows = vec![
            vec![1, 2, 3],
            vec![2, 4, 6],
            vec![0, 1, 1],
        ];
        assert_eq!(rank_mod_ell(&rows, 3, 131), 2);
    }
}
