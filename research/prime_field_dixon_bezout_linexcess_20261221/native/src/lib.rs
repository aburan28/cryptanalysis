#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet};

pub mod msolve;
pub mod part_a;
pub mod part_b;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub adds: u64,
    pub muls: u64,
    pub invs: u64,
}

impl OpCounter {
    pub fn total(&self) -> u64 {
        self.adds + self.muls + self.invs
    }

    pub fn merge(&mut self, other: OpCounter) {
        self.adds += other.adds;
        self.muls += other.muls;
        self.invs += other.invs;
    }
}

#[derive(Clone, Copy, Debug)]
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

    pub fn gen_range(&mut self, upper_excl: u64) -> u64 {
        assert!(upper_excl > 0);
        self.next_u64() % upper_excl
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = (self.next_u64() as usize) % (i + 1);
            slice.swap(i, j);
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp {
    pub p: u64,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        Self { p }
    }

    #[inline]
    pub fn norm(self, x: i128) -> u64 {
        let m = self.p as i128;
        let r = x % m;
        (if r < 0 { r + m } else { r }) as u64
    }

    #[inline]
    pub fn add(self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline]
    pub fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { self.p - (b - a) }
    }

    #[inline]
    pub fn neg(self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }

    #[inline]
    pub fn mul(self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % (self.p as u128)) as u64
    }

    pub fn pow(self, mut base: u64, mut exp: u64) -> u64 {
        let mut acc = 1u64;
        base %= self.p;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    pub fn inv(self, a: u64) -> u64 {
        assert!(!a.is_multiple_of(self.p), "division by zero in F_{}", self.p);
        self.pow(a, self.p - 2)
    }

    #[inline]
    pub fn c_add(self, a: u64, b: u64, ops: &mut OpCounter) -> u64 {
        ops.adds += 1;
        self.add(a, b)
    }

    #[inline]
    pub fn c_sub(self, a: u64, b: u64, ops: &mut OpCounter) -> u64 {
        ops.adds += 1;
        self.sub(a, b)
    }

    #[inline]
    pub fn c_mul(self, a: u64, b: u64, ops: &mut OpCounter) -> u64 {
        ops.muls += 1;
        self.mul(a, b)
    }

    #[inline]
    pub fn c_inv(self, a: u64, ops: &mut OpCounter) -> u64 {
        ops.invs += 1;
        self.inv(a)
    }

    /// Tonelli-Shanks / Euler square root in F_p, returning Some(y) with 0 <= y <= (p-1)/2.
    pub fn sqrt(self, a: u64) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if self.pow(a, (self.p - 1) / 2) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            let r = self.pow(a, (self.p + 1) / 4);
            let y = r.min(self.p - r);
            return Some(y);
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while self.pow(z, (self.p - 1) / 2) != self.p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, q.div_ceil(2));
        while t != 1 {
            let mut i = 1u32;
            let mut tt = self.mul(t, t);
            while tt != 1 {
                tt = self.mul(tt, tt);
                i += 1;
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r.min(self.p - r))
    }
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Pt {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct CurveFp {
    pub fp: Fp,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub valid_x: Vec<u64>,
    pub y_of_x: Vec<Option<u64>>,
}

impl CurveFp {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = self.fp.mul(x, x);
        let x3 = self.fp.mul(x2, x);
        let ax = self.fp.mul(self.a, x);
        self.fp.add(self.fp.add(x3, ax), self.b)
    }

    pub fn on_curve(&self, pt: Pt) -> bool {
        match pt {
            Pt::Inf => true,
            Pt::Aff(x, y) => self.fp.mul(y, y) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: Pt) -> Pt {
        match pt {
            Pt::Inf => Pt::Inf,
            Pt::Aff(x, y) => Pt::Aff(x, self.fp.neg(y)),
        }
    }

    pub fn add(&self, p1: Pt, p2: Pt) -> Pt {
        match (p1, p2) {
            (Pt::Inf, q) => q,
            (p, Pt::Inf) => p,
            (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.fp.add(y1, y2) == 0 {
                        return Pt::Inf;
                    }
                    let num = self.fp.add(self.fp.mul(3, self.fp.mul(x1, x1)), self.a);
                    let den = self.fp.inv(self.fp.mul(2, y1));
                    let lam = self.fp.mul(num, den);
                    let x3 = self.fp.sub(self.fp.sub(self.fp.mul(lam, lam), x1), x2);
                    let y3 = self.fp.sub(self.fp.mul(lam, self.fp.sub(x1, x3)), y1);
                    Pt::Aff(x3, y3)
                } else {
                    let num = self.fp.sub(y2, y1);
                    let den = self.fp.inv(self.fp.sub(x2, x1));
                    let lam = self.fp.mul(num, den);
                    let x3 = self.fp.sub(self.fp.sub(self.fp.mul(lam, lam), x1), x2);
                    let y3 = self.fp.sub(self.fp.mul(lam, self.fp.sub(x1, x3)), y1);
                    Pt::Aff(x3, y3)
                }
            }
        }
    }

    pub fn lift_x(&self, x: u64) -> Option<Pt> {
        self.y_of_x[x as usize].map(|y| Pt::Aff(x, y))
    }

    /// Deterministically select an ordinary non-special (A != 0, B != 0) short-Weierstrass
    /// curve over F_p of prime group order |E(F_p)|.
    pub fn find_prime_order(p: u64, seed: u64) -> Self {
        let fp = Fp::new(p);
        let mut sqrt_tab = vec![None; p as usize];
        sqrt_tab[0] = Some(0);
        for y in 1..=((p - 1) / 2) {
            let sq = fp.mul(y, y) as usize;
            sqrt_tab[sq] = Some(y);
        }
        let mut rng = SplitMix64::new(seed ^ 0xEC01_CAFE_2026_1221);
        loop {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let disc = fp.add(
                fp.mul(4 % p, fp.mul(a, fp.mul(a, a))),
                fp.mul(27 % p, fp.mul(b, b)),
            );
            if disc == 0 {
                continue;
            }
            let mut order = 1u64;
            for x in 0..p {
                let x2 = fp.mul(x, x);
                let rhs = fp.add(fp.add(fp.mul(x2, x), fp.mul(a, x)), b) as usize;
                if let Some(y) = sqrt_tab[rhs] {
                    order += if y == 0 { 1 } else { 2 };
                }
            }
            if is_prime_u64(order) && order != p {
                let mut valid_x = Vec::with_capacity(p as usize / 2);
                let mut y_of_x = vec![None; p as usize];
                for x in 0..p {
                    let x2 = fp.mul(x, x);
                    let rhs = fp.add(fp.add(fp.mul(x2, x), fp.mul(a, x)), b) as usize;
                    if let Some(y) = sqrt_tab[rhs] {
                        if y != 0 {
                            valid_x.push(x);
                            y_of_x[x as usize] = Some(y);
                        }
                    }
                }
                return Self {
                    fp,
                    a,
                    b,
                    order,
                    valid_x,
                    y_of_x,
                };
            }
        }
    }
}

// ---------------- Univariate Polynomials over F_p ----------------

pub fn poly_trim(p: &mut Vec<u64>) {
    while p.last() == Some(&0) {
        p.pop();
    }
}

pub fn poly_eval(coeffs: &[u64], x: u64, fp: Fp, ops: &mut OpCounter) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = fp.c_mul(acc, x, ops);
        acc = fp.c_add(acc, c, ops);
    }
    acc
}

pub fn poly_deriv(coeffs: &[u64], fp: Fp) -> Vec<u64> {
    if coeffs.len() <= 1 {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(coeffs.len() - 1);
    for (i, &c) in coeffs.iter().enumerate().skip(1) {
        out.push(fp.mul(i as u64 % fp.p, c));
    }
    poly_trim(&mut out);
    out
}

pub fn poly_from_roots(roots: &[u64], fp: Fp) -> Vec<u64> {
    let mut coeffs = vec![1u64];
    for &r in roots {
        let mut nxt = vec![0u64; coeffs.len() + 1];
        for (i, &c) in coeffs.iter().enumerate() {
            nxt[i + 1] = fp.add(nxt[i + 1], c);
            nxt[i] = fp.sub(nxt[i], fp.mul(r, c));
        }
        coeffs = nxt;
    }
    poly_trim(&mut coeffs);
    coeffs
}

pub fn poly_add(a: &[u64], b: &[u64], fp: Fp, ops: &mut OpCounter) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = fp.c_add(av, bv, ops);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_sub(a: &[u64], b: &[u64], fp: Fp, ops: &mut OpCounter) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = fp.c_sub(av, bv, ops);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_mul(a: &[u64], b: &[u64], fp: Fp, ops: &mut OpCounter) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ca) in a.iter().enumerate() {
        if ca == 0 {
            continue;
        }
        for (j, &cb) in b.iter().enumerate() {
            if cb == 0 {
                continue;
            }
            let prod = fp.c_mul(ca, cb, ops);
            out[i + j] = fp.c_add(out[i + j], prod, ops);
        }
    }
    poly_trim(&mut out);
    out
}

/// Remainder `a mod b` with exact F_p operation counting.
pub fn poly_rem(a: &[u64], b: &[u64], fp: Fp, ops: &mut OpCounter) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let mut b_clean = b.to_vec();
    poly_trim(&mut b_clean);
    assert!(!b_clean.is_empty(), "polynomial division by zero");
    let db = b_clean.len() - 1;
    let lead_b = b_clean[db];
    let inv_lead_b = if lead_b == 1 {
        1
    } else {
        fp.c_inv(lead_b, ops)
    };
    while r.len() > db && !r.is_empty() {
        let dr = r.len() - 1;
        let shift = dr - db;
        let factor = if inv_lead_b == 1 {
            r[dr]
        } else {
            fp.c_mul(r[dr], inv_lead_b, ops)
        };
        r[dr] = 0;
        for j in 0..db {
            let bj = b_clean[j];
            if bj != 0 {
                let prod = fp.c_mul(factor, bj, ops);
                r[shift + j] = fp.c_sub(r[shift + j], prod, ops);
            }
        }
        poly_trim(&mut r);
    }
    r
}

/// Exact quotient `(q, r)` such that `a = q * b + r`.
pub fn poly_div_rem(a: &[u64], b: &[u64], fp: Fp, ops: &mut OpCounter) -> (Vec<u64>, Vec<u64>) {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let mut b_clean = b.to_vec();
    poly_trim(&mut b_clean);
    assert!(!b_clean.is_empty(), "polynomial division by zero");
    let db = b_clean.len() - 1;
    if r.len() <= db {
        return (Vec::new(), r);
    }
    let mut q = vec![0u64; r.len() - db];
    let lead_b = b_clean[db];
    let inv_lead_b = if lead_b == 1 {
        1
    } else {
        fp.c_inv(lead_b, ops)
    };
    while r.len() > db && !r.is_empty() {
        let dr = r.len() - 1;
        let shift = dr - db;
        let factor = if inv_lead_b == 1 {
            r[dr]
        } else {
            fp.c_mul(r[dr], inv_lead_b, ops)
        };
        q[shift] = factor;
        r[dr] = 0;
        for j in 0..db {
            let bj = b_clean[j];
            if bj != 0 {
                let prod = fp.c_mul(factor, bj, ops);
                r[shift + j] = fp.c_sub(r[shift + j], prod, ops);
            }
        }
        poly_trim(&mut r);
    }
    poly_trim(&mut q);
    (q, r)
}

pub fn poly_make_monic(mut a: Vec<u64>, fp: Fp, ops: &mut OpCounter) -> Vec<u64> {
    poly_trim(&mut a);
    if a.is_empty() {
        return a;
    }
    let lead = *a.last().unwrap();
    if lead != 1 {
        let inv = fp.c_inv(lead, ops);
        for c in &mut a {
            if *c != 0 {
                *c = fp.c_mul(*c, inv, ops);
            }
        }
    }
    a
}

/// Monic Euclidean polynomial GCD with exact F_p operation counting.
pub fn poly_gcd(a: &[u64], b: &[u64], fp: Fp, ops: &mut OpCounter) -> Vec<u64> {
    let mut u = a.to_vec();
    let mut v = b.to_vec();
    poly_trim(&mut u);
    poly_trim(&mut v);
    if u.is_empty() {
        return poly_make_monic(v, fp, ops);
    }
    if v.is_empty() {
        return poly_make_monic(u, fp, ops);
    }
    if u.len() < v.len() {
        std::mem::swap(&mut u, &mut v);
    }
    while !v.is_empty() {
        let r = poly_rem(&u, &v, fp, ops);
        u = v;
        v = r;
    }
    poly_make_monic(u, fp, ops)
}

pub fn poly_pow_mod(
    mut base: Vec<u64>,
    mut exp: u64,
    modulus: &[u64],
    fp: Fp,
    ops: &mut OpCounter,
) -> Vec<u64> {
    let mut acc = vec![1u64];
    base = poly_rem(&base, modulus, fp, ops);
    while exp > 0 {
        if exp & 1 == 1 {
            let prod = poly_mul(&acc, &base, fp, ops);
            acc = poly_rem(&prod, modulus, fp, ops);
        }
        exp >>= 1;
        if exp > 0 {
            let sq = poly_mul(&base, &base, fp, ops);
            base = poly_rem(&sq, modulus, fp, ops);
        }
    }
    acc
}

/// Extract all distinct F_p-rational roots of `f(X) = 0` via `gcd(X^p - X mod f, f)`
/// and Cantor-Zassenhaus equal-degree splitting (exact counted F_p ops).
pub fn poly_roots_fp(f: &[u64], fp: Fp, ops: &mut OpCounter) -> Vec<u64> {
    let mut g = f.to_vec();
    poly_trim(&mut g);
    if g.len() <= 1 {
        return Vec::new();
    }
    g = poly_make_monic(g, fp, ops);
    // Split to squarefree F_p-rational part: gcd(X^p - X mod g, g)
    let xp = poly_pow_mod(vec![0, 1], fp.p, &g, fp, ops);
    let xp_minus_x = poly_sub(&xp, &[0, 1], fp, ops);
    let mut split = poly_gcd(&g, &xp_minus_x, fp, ops);
    let mut roots = Vec::new();
    let mut rng = SplitMix64::new(0xC2A5_5E41_2026_1221 ^ fp.p);
    cz_split_rec(&mut split, fp, ops, &mut rng, &mut roots);
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Fast root extraction when `g(X)` is ALREADY known to split into distinct linear factors over F_p
/// (e.g. `g(X) = gcd(h(X), L_V(X))` where `L_V` splits over F_p!).
pub fn poly_split_known_linear(g_in: &[u64], fp: Fp, ops: &mut OpCounter) -> Vec<u64> {
    let mut g = g_in.to_vec();
    poly_trim(&mut g);
    if g.len() <= 1 {
        return Vec::new();
    }
    g = poly_make_monic(g, fp, ops);
    let mut roots = Vec::new();
    let mut rng = SplitMix64::new(0x517E_FA57_2026_1221 ^ fp.p);
    cz_split_rec(&mut g, fp, ops, &mut rng, &mut roots);
    roots.sort_unstable();
    roots.dedup();
    roots
}

fn cz_split_rec(
    f: &mut Vec<u64>,
    fp: Fp,
    ops: &mut OpCounter,
    rng: &mut SplitMix64,
    out: &mut Vec<u64>,
) {
    poly_trim(f);
    let deg = f.len().saturating_sub(1);
    if deg == 0 {
        return;
    }
    if deg == 1 {
        // f(X) = f[0] + X (monic) -> root = -f[0]
        let inv = if f[1] == 1 { 1 } else { fp.c_inv(f[1], ops) };
        let r = fp.c_mul(fp.neg(f[0]), inv, ops);
        out.push(r);
        return;
    }
    if deg == 2 {
        // X^2 + b X + c = 0 -> disc = b^2 - 4 c
        let a_inv = if f[2] == 1 { 1 } else { fp.c_inv(f[2], ops) };
        let b = fp.c_mul(f[1], a_inv, ops);
        let c = fp.c_mul(f[0], a_inv, ops);
        let b2 = fp.c_mul(b, b, ops);
        let four_c = fp.c_mul(4 % fp.p, c, ops);
        let disc = fp.c_sub(b2, four_c, ops);
        // Count ~log2(p) ops for sqrt
        ops.muls += (64 - fp.p.leading_zeros()) as u64;
        if let Some(s) = fp.sqrt(disc) {
            let inv2 = fp.c_inv(2, ops);
            let r1 = fp.c_mul(fp.c_sub(s, b, ops), inv2, ops);
            let r2 = fp.c_mul(fp.c_sub(fp.neg(s), b, ops), inv2, ops);
            out.push(r1);
            if r2 != r1 {
                out.push(r2);
            }
        }
        return;
    }
    if f[0] == 0 {
        out.push(0);
        let mut q = f[1..].to_vec();
        cz_split_rec(&mut q, fp, ops, rng, out);
        return;
    }
    loop {
        let shift = rng.gen_range(fp.p);
        let lin = vec![shift, 1];
        let half = (fp.p - 1) / 2;
        let pwr = poly_pow_mod(lin, half, f, fp, ops);
        let pwr_m1 = poly_sub(&pwr, &[1], fp, ops);
        let d = poly_gcd(f, &pwr_m1, fp, ops);
        let dd = d.len().saturating_sub(1);
        if dd > 0 && dd < deg {
            let (mut q, _) = poly_div_rem(f, &d, fp, ops);
            let mut d_copy = d;
            cz_split_rec(&mut d_copy, fp, ops, rng, out);
            cz_split_rec(&mut q, fp, ops, rng, out);
            return;
        }
    }
}

// ---------------- Semaev S_3 and S_4 Polynomials ----------------

/// Multivariate polynomial represented sparsely as `BTreeMap<[u8; 3], u64>`.
pub type MultiPoly3 = BTreeMap<[u8; 3], u64>;

pub fn mpoly_add(a: &MultiPoly3, b: &MultiPoly3, sign: i64, fp: Fp) -> MultiPoly3 {
    let mut out = a.clone();
    for (&mon, &c) in b {
        let cur = out.get(&mon).copied().unwrap_or(0);
        let term = if sign >= 0 { c } else { fp.neg(c) };
        let nxt = fp.add(cur, term);
        if nxt == 0 {
            out.remove(&mon);
        } else {
            out.insert(mon, nxt);
        }
    }
    out
}

pub fn mpoly_mul(a: &MultiPoly3, b: &MultiPoly3, fp: Fp) -> MultiPoly3 {
    let mut out = MultiPoly3::new();
    for (&m1, &c1) in a {
        for (&m2, &c2) in b {
            let m = [m1[0] + m2[0], m1[1] + m2[1], m1[2] + m2[2]];
            let prod = fp.mul(c1, c2);
            let cur = out.get(&m).copied().unwrap_or(0);
            let nxt = fp.add(cur, prod);
            if nxt == 0 {
                out.remove(&m);
            } else {
                out.insert(m, nxt);
            }
        }
    }
    out
}

pub fn mpoly_eval(poly: &MultiPoly3, pt: &[u64], fp: Fp) -> u64 {
    let mut acc = 0u64;
    for (&mon, &c) in poly {
        let mut t = c;
        for (j, &e) in mon.iter().enumerate() {
            if e > 0 {
                t = fp.mul(t, fp.pow(pt[j], e as u64));
            }
        }
        acc = fp.add(acc, t);
    }
    acc
}

fn s3_z_coeffs(u: &MultiPoly3, v: &MultiPoly3, curve: &CurveFp) -> (MultiPoly3, MultiPoly3, MultiPoly3) {
    let fp = curve.fp;
    let mut ca = MultiPoly3::new();
    if curve.a != 0 {
        ca.insert([0, 0, 0], curve.a);
    }
    let mut c2b = MultiPoly3::new();
    let two_b = fp.mul(2, curve.b);
    if two_b != 0 {
        c2b.insert([0, 0, 0], two_b);
    }
    let diff = mpoly_add(u, v, -1, fp);
    let a2 = mpoly_mul(&diff, &diff, fp);
    let uv = mpoly_mul(u, v, fp);
    let s = mpoly_add(u, v, 1, fp);
    let t1 = mpoly_add(&mpoly_mul(&s, &mpoly_add(&uv, &ca, 1, fp), fp), &c2b, 1, fp);
    let mut a1 = MultiPoly3::new();
    for (&m, &c) in &t1 {
        let v_c = fp.neg(fp.mul(2, c));
        if v_c != 0 {
            a1.insert(m, v_c);
        }
    }
    let uv_m_a = mpoly_add(&uv, &ca, -1, fp);
    let mut four_b_s = MultiPoly3::new();
    let four_b = fp.mul(4 % fp.p, curve.b);
    for (&m, &c) in &s {
        let vc = fp.mul(four_b, c);
        if vc != 0 {
            four_b_s.insert(m, vc);
        }
    }
    let a0 = mpoly_add(&mpoly_mul(&uv_m_a, &uv_m_a, fp), &four_b_s, -1, fp);
    (a0, a1, a2)
}

/// Build exact bivariate `S_3(x_1, x_2, x_T)` in variables `(x_1, x_2)` (`mon = [e1, e2, 0]`).
pub fn semaev_s3_poly(curve: &CurveFp, xt: u64) -> MultiPoly3 {
    let fp = curve.fp;
    let mut x1 = MultiPoly3::new();
    x1.insert([1, 0, 0], 1);
    let mut x2 = MultiPoly3::new();
    x2.insert([0, 1, 0], 1);
    let (a0, a1, a2) = s3_z_coeffs(&x1, &x2, curve);
    let xt2 = fp.mul(xt, xt);
    let mut out = a0;
    for (&m, &c) in &a1 {
        let mut t = MultiPoly3::new();
        let vc = fp.mul(c, xt);
        if vc != 0 {
            t.insert(m, vc);
            out = mpoly_add(&out, &t, 1, fp);
        }
    }
    for (&m, &c) in &a2 {
        let mut t = MultiPoly3::new();
        let vc = fp.mul(c, xt2);
        if vc != 0 {
            t.insert(m, vc);
            out = mpoly_add(&out, &t, 1, fp);
        }
    }
    out
}

/// Build exact symmetric `tilde{S}_3(e_1, e_2; x_T)` where `e_1 = x_1 + x_2, e_2 = x_1 x_2` (`mon = [deg_e1, deg_e2, 0]`).
pub fn semaev_s3_sym_poly(curve: &CurveFp, xt: u64) -> MultiPoly3 {
    // tilde{S}_3(e1, e2; xT) = xT^2 (e1^2 - 4 e2) - 2 xT (e1 e2 + A e1 + 2 B) + (e2^2 - 2 A e2 + A^2 - 4 B e1)
    let fp = curve.fp;
    let xt2 = fp.mul(xt, xt);
    let mut out = MultiPoly3::new();
    let mut add_term = |m: [u8; 3], val: u64| {
        if val != 0 {
            let cur = out.get(&m).copied().unwrap_or(0);
            let nxt = fp.add(cur, val);
            if nxt == 0 {
                out.remove(&m);
            } else {
                out.insert(m, nxt);
            }
        }
    };
    add_term([2, 0, 0], xt2);
    add_term([0, 1, 0], fp.neg(fp.mul(4 % fp.p, xt2)));
    add_term([1, 1, 0], fp.neg(fp.mul(2, xt)));
    add_term([1, 0, 0], fp.neg(fp.mul(2, fp.mul(xt, curve.a))));
    add_term([0, 0, 0], fp.neg(fp.mul(4 % fp.p, fp.mul(xt, curve.b))));
    add_term([0, 2, 0], 1);
    add_term([0, 1, 0], fp.neg(fp.mul(2, curve.a)));
    add_term([0, 0, 0], fp.mul(curve.a, curve.a));
    add_term([1, 0, 0], fp.neg(fp.mul(4 % fp.p, curve.b)));
    out
}

/// Build exact trivariate `S_4(x_1, x_2, x_3, x_T)` via `Res_Z(S_3(x_1, x_2, Z), S_3(x_3, x_T, Z))`.
pub fn semaev_s4_poly(curve: &CurveFp, xt: u64) -> MultiPoly3 {
    let fp = curve.fp;
    let mut x1 = MultiPoly3::new();
    x1.insert([1, 0, 0], 1);
    let mut x2 = MultiPoly3::new();
    x2.insert([0, 1, 0], 1);
    let mut x3 = MultiPoly3::new();
    x3.insert([0, 0, 1], 1);
    let mut cxt = MultiPoly3::new();
    if xt != 0 {
        cxt.insert([0, 0, 0], xt);
    }
    let (a0, a1, a2) = s3_z_coeffs(&x1, &x2, curve);
    let (b0, b1, b2) = s3_z_coeffs(&x3, &cxt, curve);
    let d20 = mpoly_add(&mpoly_mul(&a2, &b0, fp), &mpoly_mul(&a0, &b2, fp), -1, fp);
    let d21 = mpoly_add(&mpoly_mul(&a2, &b1, fp), &mpoly_mul(&a1, &b2, fp), -1, fp);
    let d10 = mpoly_add(&mpoly_mul(&a1, &b0, fp), &mpoly_mul(&a0, &b1, fp), -1, fp);
    mpoly_add(&mpoly_mul(&d20, &d20, fp), &mpoly_mul(&d21, &d10, fp), -1, fp)
}

/// Evaluate univariate slice `h(X) = S_3(v_1, X, x_T)` of degree <= 2 with exact counted F_p ops.
pub fn semaev_s3_slice(curve: &CurveFp, v1: u64, xt: u64, ops: &mut OpCounter) -> Vec<u64> {
    // S_3(v1, X, xT) == S_3(v1, xT, X) by S_3 symmetry!
    let fp = curve.fp;
    let diff = fp.c_sub(v1, xt, ops);
    let c2 = fp.c_mul(diff, diff, ops);
    let sum = fp.c_add(v1, xt, ops);
    let prod = fp.c_mul(v1, xt, ops);
    let prod_p_a = fp.c_add(prod, curve.a, ops);
    let t1 = fp.c_add(fp.c_mul(sum, prod_p_a, ops), fp.c_mul(2, curve.b, ops), ops);
    let c1 = fp.neg(fp.c_mul(2, t1, ops));
    let prod_m_a = fp.c_sub(prod, curve.a, ops);
    let t0 = fp.c_mul(prod_m_a, prod_m_a, ops);
    let four_b = fp.c_mul(4 % fp.p, curve.b, ops);
    let c0 = fp.c_sub(t0, fp.c_mul(four_b, sum, ops), ops);
    let mut out = vec![c0, c1, c2];
    poly_trim(&mut out);
    out
}

/// Evaluate univariate slice `h(X) = S_4(v_1, v_2, X, x_T)` of degree <= 4 with exact counted F_p ops.
pub fn semaev_s4_slice(
    curve: &CurveFp,
    v1: u64,
    v2: u64,
    xt: u64,
    ops: &mut OpCounter,
) -> Vec<u64> {
    let fp = curve.fp;
    // Scalar coefficients (a0, a1, a2) of S_3(v1, v2, Z)
    let diff12 = fp.c_sub(v1, v2, ops);
    let a2 = fp.c_mul(diff12, diff12, ops);
    let sum12 = fp.c_add(v1, v2, ops);
    let prod12 = fp.c_mul(v1, v2, ops);
    let t1 = fp.c_add(
        fp.c_mul(sum12, fp.c_add(prod12, curve.a, ops), ops),
        fp.c_mul(2, curve.b, ops),
        ops,
    );
    let a1 = fp.neg(fp.c_mul(2, t1, ops));
    let pm_a = fp.c_sub(prod12, curve.a, ops);
    let a0 = fp.c_sub(
        fp.c_mul(pm_a, pm_a, ops),
        fp.c_mul(fp.c_mul(4 % fp.p, curve.b, ops), sum12, ops),
        ops,
    );

    // Degree-2 polynomials in X for (b0(X), b1(X), b2(X)) of S_3(X, xt, Z):
    // b2(X) = (X - xt)^2 = xt^2 - 2*xt*X + X^2
    let xt2 = fp.c_mul(xt, xt, ops);
    let two_xt = fp.c_mul(2, xt, ops);
    let b2 = vec![xt2, fp.neg(two_xt), 1];

    // b1(X) = -2 * ((X + xt)(xt*X + A) + 2B)
    //       = -2 * (xt*X^2 + (xt^2 + A)*X + (xt*A + 2B))
    let xt_a_2b = fp.c_add(fp.c_mul(xt, curve.a, ops), fp.c_mul(2, curve.b, ops), ops);
    let xt2_p_a = fp.c_add(xt2, curve.a, ops);
    let b1 = vec![
        fp.neg(fp.c_mul(2, xt_a_2b, ops)),
        fp.neg(fp.c_mul(2, xt2_p_a, ops)),
        fp.neg(two_xt),
    ];

    // b0(X) = (xt*X - A)^2 - 4B(X + xt)
    //       = xt^2 * X^2 + (-2*A*xt - 4B)*X + (A^2 - 4B*xt)
    let four_b = fp.c_mul(4 % fp.p, curve.b, ops);
    let b0_0 = fp.c_sub(
        fp.c_mul(curve.a, curve.a, ops),
        fp.c_mul(four_b, xt, ops),
        ops,
    );
    let b0_1 = fp.neg(fp.c_add(fp.c_mul(two_xt, curve.a, ops), four_b, ops));
    let b0 = vec![b0_0, b0_1, xt2];

    let lin_comb = |c_p: u64, p_poly: &[u64], c_q: u64, q_poly: &[u64], ops: &mut OpCounter| -> Vec<u64> {
        let mut out = vec![0u64; 3];
        for i in 0..3 {
            let t1 = fp.c_mul(c_p, p_poly[i], ops);
            let t2 = fp.c_mul(c_q, q_poly[i], ops);
            out[i] = fp.c_sub(t1, t2, ops);
        }
        poly_trim(&mut out);
        out
    };
    let d20 = lin_comb(a2, &b0, a0, &b2, ops);
    let d21 = lin_comb(a2, &b1, a1, &b2, ops);
    let d10 = lin_comb(a1, &b0, a0, &b1, ops);
    let sq = poly_mul(&d20, &d20, fp, ops);
    let pr = poly_mul(&d21, &d10, fp, ops);
    poly_sub(&sq, &pr, fp, ops)
}

// ---------------- Dense F_p & GF(2) Linear Algebra ----------------

/// Compute RREF and right nullspace basis of an `nrows x ncols` matrix over `F_p`
/// with exact counted F_p operations. Returns `(rank, basis_vectors)` where each
/// basis vector has length `ncols`.
pub fn dense_rref_and_kernel_fp(
    mat: &[u64],
    nrows: usize,
    ncols: usize,
    fp: Fp,
    ops: &mut OpCounter,
) -> (usize, Vec<Vec<u64>>) {
    let mut a = mat.to_vec();
    let mut piv_cols = Vec::with_capacity(nrows.min(ncols));
    let mut row = 0usize;
    for col in 0..ncols {
        if row >= nrows {
            break;
        }
        let mut sel = None;
        for r in row..nrows {
            if a[r * ncols + col] != 0 {
                sel = Some(r);
                break;
            }
        }
        let Some(piv_r) = sel else {
            continue;
        };
        if piv_r != row {
            for c in col..ncols {
                a.swap(row * ncols + c, piv_r * ncols + c);
            }
        }
        let piv_val = a[row * ncols + col];
        if piv_val != 1 {
            let inv = fp.c_inv(piv_val, ops);
            a[row * ncols + col] = 1;
            for c in (col + 1)..ncols {
                let v = a[row * ncols + c];
                if v != 0 {
                    a[row * ncols + c] = fp.c_mul(v, inv, ops);
                }
            }
        }
        for r in 0..nrows {
            if r == row {
                continue;
            }
            let factor = a[r * ncols + col];
            if factor == 0 {
                continue;
            }
            a[r * ncols + col] = 0;
            for c in (col + 1)..ncols {
                let pv = a[row * ncols + c];
                if pv != 0 {
                    let prod = fp.c_mul(factor, pv, ops);
                    a[r * ncols + c] = fp.c_sub(a[r * ncols + c], prod, ops);
                }
            }
        }
        piv_cols.push(col);
        row += 1;
    }
    let rank = piv_cols.len();
    let piv_set: BTreeSet<usize> = piv_cols.iter().copied().collect();
    let mut basis = Vec::with_capacity(ncols - rank);
    for free_c in 0..ncols {
        if piv_set.contains(&free_c) {
            continue;
        }
        let mut v = vec![0u64; ncols];
        v[free_c] = 1;
        for (r_idx, &pc) in piv_cols.iter().enumerate() {
            let coeff = a[r_idx * ncols + free_c];
            if coeff != 0 {
                v[pc] = fp.neg(coeff);
            }
        }
        basis.push(v);
    }
    (rank, basis)
}

/// Exact rank over `F_p` without full RREF above pivots.
pub fn dense_rank_fp(mat: &[u64], nrows: usize, ncols: usize, fp: Fp) -> usize {
    let mut a = mat.to_vec();
    let mut row = 0usize;
    for col in 0..ncols {
        if row >= nrows {
            break;
        }
        let mut sel = None;
        for r in row..nrows {
            if a[r * ncols + col] != 0 {
                sel = Some(r);
                break;
            }
        }
        let Some(piv_r) = sel else {
            continue;
        };
        if piv_r != row {
            for c in col..ncols {
                a.swap(row * ncols + c, piv_r * ncols + c);
            }
        }
        let inv = fp.inv(a[row * ncols + col]);
        for r in (row + 1)..nrows {
            let factor = a[r * ncols + col];
            if factor == 0 {
                continue;
            }
            let mult = fp.mul(factor, inv);
            a[r * ncols + col] = 0;
            for c in (col + 1)..ncols {
                let pv = a[row * ncols + c];
                if pv != 0 {
                    a[r * ncols + c] = fp.sub(a[r * ncols + c], fp.mul(mult, pv));
                }
            }
        }
        row += 1;
    }
    row
}

/// Exact rank over `GF(2)` on bit-packed rows (`Vec<Vec<u64>>`, `ncols` bits per row).
pub fn gf2_rank(rows: &[Vec<u64>], ncols: usize) -> usize {
    if rows.is_empty() || ncols == 0 {
        return 0;
    }
    let nwords = ncols.div_ceil(64);
    let mut a: Vec<Vec<u64>> = rows.to_vec();
    let mut rank = 0usize;
    for col in 0..ncols {
        if rank >= a.len() {
            break;
        }
        let w = col / 64;
        let bit = 1u64 << (col % 64);
        let mut sel = None;
        for (r, row_words) in a.iter().enumerate().skip(rank) {
            if row_words[w] & bit != 0 {
                sel = Some(r);
                break;
            }
        }
        let Some(piv) = sel else {
            continue;
        };
        a.swap(rank, piv);
        let piv_row = a[rank].clone();
        for row_words in a.iter_mut().skip(rank + 1) {
            if row_words[w] & bit != 0 {
                for k in w..nwords {
                    row_words[k] ^= piv_row[k];
                }
            }
        }
        rank += 1;
    }
    rank
}

pub fn median_u64(vals: &[u64]) -> u64 {
    if vals.is_empty() {
        return 0;
    }
    let mut s = vals.to_vec();
    s.sort_unstable();
    let mid = s.len() / 2;
    if s.len().is_multiple_of(2) {
        (s[mid - 1] + s[mid]) / 2
    } else {
        s[mid]
    }
}

pub fn median_f64(vals: &[f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let mid = s.len() / 2;
    if s.len().is_multiple_of(2) {
        0.5 * (s[mid - 1] + s[mid])
    } else {
        s[mid]
    }
}
