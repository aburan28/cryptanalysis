//! Zero-dependency prime-field `F_p` arithmetic, exact charged operation counters,
//! `W`-lane Montgomery batch inversion, short-Weierstrass elliptic curves `E / F_p`,
//! `SplitMix64` deterministic PRNG, incremental `SparseEchelon` linear algebra mod `r`,
//! and `24`-bit packed `QuadraticPairTable` (`p < 2^24`).

use std::collections::HashMap;

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounters {
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
    pub fr_mul: u64,
    pub fr_inv: u64,
}

impl OpCounters {
    #[inline]
    pub fn ops30(&self) -> u64 {
        (self.fp_mul + self.fr_mul) + self.fp_sqr + 30 * (self.fp_inv + self.fr_inv)
    }
}

/// Fast exact prime-field arithmetic for odd primes `p < 2^31` (`a * b < 2^62` fits in `u64`).
#[derive(Clone, Copy, Debug)]
pub struct Fp {
    pub p: u64,
    barrett_m: u64,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!((5..(1 << 31)).contains(&p));
        let barrett_m = (((1u128) << 64) / (p as u128)) as u64;
        Self { p, barrett_m }
    }

    #[inline(always)]
    pub fn reduce_prod(&self, prod: u64) -> u64 {
        let q = (((prod as u128) * (self.barrett_m as u128)) >> 64) as u64;
        let mut r = prod - q * self.p;
        if r >= self.p {
            r -= self.p;
            if r >= self.p {
                r -= self.p;
            }
        }
        r
    }

    #[inline(always)]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline(always)]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { self.p + a - b }
    }

    #[inline(always)]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }

    #[inline(always)]
    pub fn dbl(&self, a: u64) -> u64 {
        self.add(a, a)
    }

    #[inline(always)]
    pub fn mul(&self, a: u64, b: u64, c: &mut OpCounters) -> u64 {
        c.fp_mul += 1;
        self.reduce_prod(a * b)
    }

    #[inline(always)]
    pub fn sqr(&self, a: u64, c: &mut OpCounters) -> u64 {
        c.fp_sqr += 1;
        self.reduce_prod(a * a)
    }

    #[inline]
    pub fn inv(&self, a: u64, c: &mut OpCounters) -> u64 {
        assert!(a != 0, "Fp::inv(0)");
        c.fp_inv += 1;
        mod_inv_raw(a, self.p)
    }

    pub fn pow(&self, mut base: u64, mut exp: u64, c: &mut OpCounters) -> u64 {
        let mut acc = 1u64;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base, c);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, c);
            }
        }
        acc
    }

    pub fn legendre(&self, a: u64, c: &mut OpCounters) -> i32 {
        if a == 0 {
            return 0;
        }
        let r = self.pow(a, (self.p - 1) / 2, c);
        if r == 1 { 1 } else { -1 }
    }

    /// Canonical square root `y in [0, (p-1)/2]` if `a` is a quadratic residue mod `p`.
    pub fn sqrt(&self, a: u64, c: &mut OpCounters) -> Option<u64> {
        if a == 0 {
            return Some(0);
        }
        if self.legendre(a, c) != 1 {
            return None;
        }
        if (self.p & 3) == 3 {
            let r = self.pow(a, (self.p + 1) / 4, c);
            let nr = self.neg(r);
            return Some(r.min(nr));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while (q & 1) == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z, c) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut cc = self.pow(z, q, c);
        let mut t = self.pow(a, q, c);
        let mut r = self.pow(a, q.div_ceil(2), c);
        while t != 1 {
            let mut i = 1u32;
            let mut tt = self.sqr(t, c);
            while tt != 1 {
                tt = self.sqr(tt, c);
                i += 1;
            }
            let mut b = cc;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b, c);
            }
            m = i;
            cc = self.sqr(b, c);
            t = self.mul(t, cc, c);
            r = self.mul(r, b, c);
        }
        let nr = self.neg(r);
        Some(r.min(nr))
    }
}

#[inline]
pub fn mod_inv_raw(a: u64, m: u64) -> u64 {
    let mut t: i64 = 0;
    let mut new_t: i64 = 1;
    let mut r: i64 = m as i64;
    let mut new_r: i64 = (a % m) as i64;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    debug_assert_eq!(r, 1);
    if t < 0 { (t + m as i64) as u64 } else { t as u64 }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m { s - m } else { s }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { m + a - b }
}

#[inline]
pub fn mod_neg(a: u64, m: u64) -> u64 {
    if a == 0 { 0 } else { m - a }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

/// Montgomery batch inversion over `F_p`, skipping zero entries gracefully (`inv[i] = 0`).
pub fn batch_inv_fp(
    fp: &Fp,
    vals: &[u64],
    prefix: &mut Vec<u64>,
    invs: &mut Vec<u64>,
    c: &mut OpCounters,
) {
    let n = vals.len();
    prefix.resize(n, 0);
    invs.resize(n, 0);
    let mut acc = 1u64;
    let mut nz = 0usize;
    for i in 0..n {
        prefix[i] = acc;
        if vals[i] != 0 {
            acc = if nz == 0 { vals[i] } else { fp.mul(acc, vals[i], c) };
            nz += 1;
        }
    }
    if nz == 0 {
        return;
    }
    let mut inv_acc = fp.inv(acc, c);
    let mut seen_nz = 0usize;
    for i in (0..n).rev() {
        if vals[i] == 0 {
            invs[i] = 0;
        } else {
            seen_nz += 1;
            if seen_nz == nz {
                invs[i] = inv_acc;
            } else {
                invs[i] = fp.mul(inv_acc, prefix[i], c);
                inv_acc = fp.mul(inv_acc, vals[i], c);
            }
        }
    }
}

pub type EcPoint = Option<(u64, u64)>;

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub fp: Fp,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self {
            fp: Fp::new(p),
            a: a % p,
            b: b % p,
        }
    }

    #[inline]
    pub fn eval_rhs(&self, x: u64, c: &mut OpCounters) -> u64 {
        let x2 = self.fp.sqr(x, c);
        let x3 = self.fp.mul(x2, x, c);
        let ax = self.fp.mul(self.a, x, c);
        self.fp.add(self.fp.add(x3, ax), self.b)
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            None => true,
            Some((x, y)) => {
                let mut c = OpCounters::default();
                self.fp.sqr(y, &mut c) == self.eval_rhs(x, &mut c)
            }
        }
    }

    pub fn double(&self, pt: EcPoint, c: &mut OpCounters) -> EcPoint {
        let (x, y) = pt?;
        if y == 0 {
            return None;
        }
        let x2 = self.fp.sqr(x, c);
        let three_x2 = self.fp.add(self.fp.add(x2, x2), x2);
        let num = self.fp.add(three_x2, self.a);
        let den = self.fp.add(y, y);
        let lam = self.fp.mul(num, self.fp.inv(den, c), c);
        let x3 = self.fp.sub(self.fp.sqr(lam, c), self.fp.add(x, x));
        let y3 = self.fp.sub(self.fp.mul(lam, self.fp.sub(x, x3), c), y);
        Some((x3, y3))
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint, c: &mut OpCounters) -> EcPoint {
        match (p1, p2) {
            (None, q) => q,
            (p, None) => p,
            (Some((x1, y1)), Some((x2, y2))) => {
                if x1 == x2 {
                    if y1 == y2 {
                        self.double(Some((x1, y1)), c)
                    } else {
                        None
                    }
                } else {
                    let num = self.fp.sub(y2, y1);
                    let den = self.fp.sub(x2, x1);
                    let lam = self.fp.mul(num, self.fp.inv(den, c), c);
                    let x3 = self.fp.sub(self.fp.sub(self.fp.sqr(lam, c), x1), x2);
                    let y3 = self.fp.sub(self.fp.mul(lam, self.fp.sub(x1, x3), c), y1);
                    Some((x3, y3))
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: EcPoint, c: &mut OpCounters) -> EcPoint {
        let mut acc: EcPoint = None;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, c);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base, c);
            }
        }
        acc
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

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn next_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        lo + (self.next_u64() % (hi_excl - lo))
    }
}

/// Linear relation `\sum_j c_j * col_j + a + b * x == 0 (mod r)`.
#[derive(Clone, Debug)]
pub struct Relation {
    pub coeffs: Vec<(usize, u64)>,
    pub a: u64,
    pub b: u64,
}

impl Relation {
    /// Builds `\sum_k sgn_k * col_k + a + b * x == 0 (mod r)`.
    pub fn from_signed_terms(terms: &[(usize, i64)], a: u64, b: u64, r: u64) -> Self {
        let mut sorted: Vec<(usize, i64)> = terms.to_vec();
        sorted.sort_unstable_by_key(|t| t.0);
        let mut coeffs: Vec<(usize, u64)> = Vec::with_capacity(sorted.len());
        for (col, sgn) in sorted {
            let v = if sgn >= 0 {
                (sgn as u64) % r
            } else {
                let abs = ((-sgn) as u64) % r;
                mod_neg(abs, r)
            };
            if v == 0 {
                continue;
            }
            if let Some(last) = coeffs.last_mut() {
                if last.0 == col {
                    last.1 = mod_add(last.1, v, r);
                    if last.1 == 0 {
                        coeffs.pop();
                    }
                    continue;
                }
            }
            coeffs.push((col, v));
        }
        Self {
            coeffs,
            a: a % r,
            b: b % r,
        }
    }

    pub fn combine(
        r1: &Self,
        s1: u64,
        r2: &Self,
        s2: u64,
        r: u64,
        c: &mut OpCounters,
    ) -> Self {
        let mut out = Vec::with_capacity(r1.coeffs.len() + r2.coeffs.len());
        let (mut i, mut j) = (0usize, 0usize);
        while i < r1.coeffs.len() && j < r2.coeffs.len() {
            let (i1, c1) = r1.coeffs[i];
            let (i2, c2) = r2.coeffs[j];
            if i1 < i2 {
                c.fr_mul += 1;
                let v = mod_mul(c1, s1, r);
                if v != 0 {
                    out.push((i1, v));
                }
                i += 1;
            } else if i2 < i1 {
                c.fr_mul += 1;
                let v = mod_mul(c2, s2, r);
                if v != 0 {
                    out.push((i2, v));
                }
                j += 1;
            } else {
                c.fr_mul += 2;
                let v = mod_add(mod_mul(c1, s1, r), mod_mul(c2, s2, r), r);
                if v != 0 {
                    out.push((i1, v));
                }
                i += 1;
                j += 1;
            }
        }
        while i < r1.coeffs.len() {
            let (i1, c1) = r1.coeffs[i];
            c.fr_mul += 1;
            let v = mod_mul(c1, s1, r);
            if v != 0 {
                out.push((i1, v));
            }
            i += 1;
        }
        while j < r2.coeffs.len() {
            let (i2, c2) = r2.coeffs[j];
            c.fr_mul += 1;
            let v = mod_mul(c2, s2, r);
            if v != 0 {
                out.push((i2, v));
            }
            j += 1;
        }
        c.fr_mul += 4;
        let a = mod_add(mod_mul(r1.a, s1, r), mod_mul(r2.a, s2, r), r);
        let b = mod_add(mod_mul(r1.b, s1, r), mod_mul(r2.b, s2, r), r);
        Self { coeffs: out, a, b }
    }
}

pub struct SparseEchelon {
    pub r: u64,
    pivots: HashMap<usize, Relation>,
}

impl SparseEchelon {
    pub fn new(r: u64) -> Self {
        Self {
            r,
            pivots: HashMap::new(),
        }
    }

    pub fn insert(&mut self, mut row: Relation, c: &mut OpCounters) -> Option<u64> {
        let r = self.r;
        loop {
            let Some(&(col, coeff)) = row.coeffs.first() else {
                if row.b != 0 {
                    c.fr_inv += 1;
                    c.fr_mul += 1;
                    let inv_b = mod_inv_raw(row.b, r);
                    return Some(mod_mul(mod_neg(row.a, r), inv_b, r));
                }
                return None;
            };
            if let Some(piv) = self.pivots.get(&col) {
                let neg_c = mod_neg(coeff, r);
                row = Relation::combine(&row, 1, piv, neg_c, r, c);
                continue;
            }
            c.fr_inv += 1;
            let inv_c = mod_inv_raw(coeff, r);
            for (_, v) in &mut row.coeffs {
                c.fr_mul += 1;
                *v = mod_mul(*v, inv_c, r);
            }
            c.fr_mul += 2;
            row.a = mod_mul(row.a, inv_c, r);
            row.b = mod_mul(row.b, inv_c, r);
            self.pivots.insert(col, row);
            return None;
        }
    }
}

/// Compact open-addressed linear-probing pair table mapping `(s = x1 + x2, prod = x1 * x2)`
/// (`p < 2^24`, packed into `key = (s << 24) | prod`) to `(x1, x2)` over `F_p`.
pub struct QuadraticPairTable {
    mask: usize,
    keys: Vec<u64>,
    vals: Vec<(u32, u32)>,
}

const EMPTY_KEY: u64 = u64::MAX;

impl QuadraticPairTable {
    pub fn build(fp: &Fp, xs: &[u64], c: &mut OpCounters) -> Self {
        assert!(fp.p < (1 << 24));
        let m = xs.len();
        let n_pairs = m * (m + 1) / 2;
        let cap = (n_pairs * 2 + 16).next_power_of_two();
        let mask = cap - 1;
        let mut keys = vec![EMPTY_KEY; cap];
        let mut vals = vec![(0u32, 0u32); cap];
        for i in 0..m {
            let xi = xs[i];
            for &xj in &xs[i..] {
                let s = fp.add(xi, xj);
                let pr = fp.mul(xi, xj, c);
                let key = (s << 24) | pr;
                let mut idx = ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 32) as usize & mask;
                while keys[idx] != EMPTY_KEY {
                    idx = (idx + 1) & mask;
                }
                keys[idx] = key;
                vals[idx] = (xi as u32, xj as u32);
            }
        }
        Self { mask, keys, vals }
    }

    #[inline]
    pub fn contains_pair(&self, s: u64, pr: u64) -> bool {
        let key = (s << 24) | pr;
        let mut idx = ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 32) as usize & self.mask;
        loop {
            let k = self.keys[idx];
            if k == EMPTY_KEY {
                return false;
            }
            if k == key {
                return true;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline]
    pub fn for_each_match<F: FnMut(u64, u64) -> bool>(&self, s: u64, pr: u64, mut f: F) {
        let key = (s << 24) | pr;
        let mut idx = ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 32) as usize & self.mask;
        loop {
            let k = self.keys[idx];
            if k == EMPTY_KEY {
                break;
            }
            if k == key {
                let (x1, x2) = self.vals[idx];
                if f(x1 as u64, x2 as u64) {
                    break;
                }
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// Shared per-solve metrics across all cold DLP solver arms.
#[derive(Clone, Copy, Debug)]
pub struct SolveOutcome {
    pub x: u64,
    pub ops30: u64,
    pub wall_ns: u64,
    pub trials: u64,
    pub smooth_hits: u64,
    pub relations: u64,
    pub fb_cols: usize,
}
