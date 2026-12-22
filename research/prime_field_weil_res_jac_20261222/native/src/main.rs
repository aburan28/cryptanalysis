#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Deterministic PRNG: SplitMix64
// ---------------------------------------------------------------------------

#[derive(Clone)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn next_mod(&mut self, m: u64) -> u64 {
        self.next_u64() % m
    }
}

// ---------------------------------------------------------------------------
// Prime field F_p arithmetic (p in {2, 3, 5, 7})
// ---------------------------------------------------------------------------

#[inline]
fn fp_add(a: u8, b: u8, p: u8) -> u8 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
fn fp_sub(a: u8, b: u8, p: u8) -> u8 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
fn fp_mul(a: u8, b: u8, p: u8) -> u8 {
    (a * b) % p
}

#[inline]
fn fp_pow(mut base: u8, mut exp: u32, p: u8) -> u8 {
    let mut acc = 1u8;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

fn fp_inv(a: u8, p: u8) -> u8 {
    debug_assert!(a != 0);
    fp_pow(a, (p - 2) as u32, p)
}

fn non_residue(p: u8) -> u8 {
    match p {
        3 => 2,
        5 => 2,
        7 => 3,
        _ => panic!("non_residue only defined for odd p in {{3,5,7}}"),
    }
}

// Legendre symbol table: 0 -> 0, QR -> +1, QNR -> -1
fn legendre_table(p: u8) -> [i8; 8] {
    let mut tbl = [0i8; 8];
    for x in 1..p {
        let sq = fp_mul(x, x, p) as usize;
        tbl[sq] = 1;
    }
    for item in tbl.iter_mut().take(p as usize).skip(1) {
        if *item == 0 {
            *item = -1;
        }
    }
    tbl
}

// ---------------------------------------------------------------------------
// Extension field F_{p^d} (d in {1, 2, 3, 4}), monic irreducible modulus
// f(x) = x^d + mod_coeffs[0] + mod_coeffs[1]*x + ... + mod_coeffs[d-1]*x^{d-1}
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct ExtField {
    p: u8,
    d: usize,
    /// modulus lower coefficients: x^d == -sum_{i=0}^{d-1} mod_c[i] * x^i (stored as neg!)
    /// So x^d = sum_{i=0}^{d-1} red[i] * x^i.
    red: [u8; 4],
}

impl ExtField {
    fn new(p: u8, d: usize) -> Self {
        let red = match (p, d) {
            (2, 1) | (3, 1) | (5, 1) | (7, 1) => [0, 0, 0, 0],
            // p=2: x^2 + x + 1 -> x^2 = x + 1
            (2, 2) => [1, 1, 0, 0],
            // p=3: x^2 + 1 -> x^2 = 2
            (3, 2) => [2, 0, 0, 0],
            // p=5: x^2 + 3 -> x^2 = 2
            (5, 2) => [2, 0, 0, 0],
            // p=7: x^2 + 1 -> x^2 = 6
            (7, 2) => [6, 0, 0, 0],
            // p=2: x^3 + x + 1 -> x^3 = x + 1
            (2, 3) => [1, 1, 0, 0],
            // p=3: x^3 + 2x + 1 -> x^3 = x + 2
            (3, 3) => [2, 1, 0, 0],
            // p=5: x^3 + x + 1 -> x^3 = 4x + 4
            (5, 3) => [4, 4, 0, 0],
            // p=7: x^3 + x + 1 -> x^3 = 6x + 6
            (7, 3) => [6, 6, 0, 0],
            // p=2: x^4 + x + 1 -> x^4 = x + 1
            (2, 4) => [1, 1, 0, 0],
            // p=3: x^4 + x + 2 -> x^4 = 2x + 1
            (3, 4) => [1, 2, 0, 0],
            // p=5: x^4 + 2 -> x^4 = 3
            (5, 4) => [3, 0, 0, 0],
            // p=7: x^4 + x + 1 -> x^4 = 6x + 6
            (7, 4) => [6, 6, 0, 0],
            _ => panic!("unsupported ExtField ({}, {})", p, d),
        };
        Self { p, d, red }
    }

    #[inline]
    fn zero(&self) -> [u8; 4] {
        [0, 0, 0, 0]
    }

    #[inline]
    fn one(&self) -> [u8; 4] {
        [1, 0, 0, 0]
    }

    #[inline]
    fn is_zero(&self, a: &[u8; 4]) -> bool {
        let mut i = 0;
        while i < self.d {
            if a[i] != 0 {
                return false;
            }
            i += 1;
        }
        true
    }

    #[inline]
    fn add(&self, a: [u8; 4], b: [u8; 4]) -> [u8; 4] {
        let mut out = [0u8; 4];
        let p = self.p;
        let mut i = 0;
        while i < self.d {
            out[i] = fp_add(a[i], b[i], p);
            i += 1;
        }
        out
    }

    #[cfg(test)]
    #[inline]
    fn sub(&self, a: [u8; 4], b: [u8; 4]) -> [u8; 4] {
        let mut out = [0u8; 4];
        let p = self.p;
        let mut i = 0;
        while i < self.d {
            out[i] = fp_sub(a[i], b[i], p);
            i += 1;
        }
        out
    }

    #[inline]
    fn mul(&self, a: [u8; 4], b: [u8; 4]) -> [u8; 4] {
        let d = self.d;
        let p = self.p;
        let mut prod = [0u8; 8];
        let mut i = 0;
        while i < d {
            if a[i] != 0 {
                let mut j = 0;
                while j < d {
                    prod[i + j] = (prod[i + j] + a[i] * b[j]) % p;
                    j += 1;
                }
            }
            i += 1;
        }
        let mut k = 2 * d - 2;
        while k >= d {
            let c = prod[k];
            if c != 0 {
                let shift = k - d;
                let mut j = 0;
                while j < d {
                    prod[shift + j] = (prod[shift + j] + c * self.red[j]) % p;
                    j += 1;
                }
            }
            if k == 0 {
                break;
            }
            k -= 1;
        }
        let mut out = [0u8; 4];
        let mut i = 0;
        while i < d {
            out[i] = prod[i];
            i += 1;
        }
        out
    }

    #[inline]
    fn square(&self, a: [u8; 4]) -> [u8; 4] {
        self.mul(a, a)
    }

    fn pow(&self, mut base: [u8; 4], mut exp: u32) -> [u8; 4] {
        let mut acc = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.square(base);
            exp >>= 1;
        }
        acc
    }

    fn inv(&self, a: [u8; 4]) -> [u8; 4] {
        debug_assert!(!self.is_zero(&a));
        let q = (self.p as u32).pow(self.d as u32);
        self.pow(a, q - 2)
    }

    /// Order q = p^d
    fn order(&self) -> u32 {
        (self.p as u32).pow(self.d as u32)
    }

    /// Enumerate all elements of F_{p^d}.
    fn elements(&self) -> Vec<[u8; 4]> {
        let q = self.order() as usize;
        let p = self.p;
        let mut out = Vec::with_capacity(q);
        for idx in 0..q {
            let mut v = [0u8; 4];
            let mut x = idx;
            for coeff in v.iter_mut().take(self.d) {
                *coeff = (x % p as usize) as u8;
                x /= p as usize;
            }
            out.push(v);
        }
        out
    }

    /// Frobenius x -> x^p
    fn frob(&self, a: [u8; 4]) -> [u8; 4] {
        self.pow(a, self.p as u32)
    }

    /// Trace to F_2 (only valid when p == 2): sum_{i=0}^{d-1} a^{2^i}
    fn trace_f2(&self, a: [u8; 4]) -> u8 {
        debug_assert_eq!(self.p, 2);
        let mut acc = [0u8; 4];
        let mut cur = a;
        for _ in 0..self.d {
            acc = self.add(acc, cur);
            cur = self.square(cur);
        }
        debug_assert!(acc[1] == 0 && acc[2] == 0 && acc[3] == 0);
        acc[0]
    }

    /// Quadratic character over F_{p^d} (odd p): 0 if zero, +1 if square, -1 if non-square.
    fn is_square_odd(&self, a: [u8; 4]) -> i8 {
        if self.is_zero(&a) {
            return 0;
        }
        let q = self.order();
        let r = self.pow(a, (q - 1) / 2);
        if r == self.one() {
            1
        } else {
            -1
        }
    }

    /// Embed base field F_p element c into F_{p^d}.
    #[inline]
    fn from_fp(c: u8) -> [u8; 4] {
        [c, 0, 0, 0]
    }

    /// Build a fast integer index for any element of F_{p^d}.
    fn elem_to_idx(&self, a: &[u8; 4]) -> usize {
        let p = self.p as usize;
        let mut idx = 0usize;
        let mut mult = 1usize;
        for coeff in a.iter().take(self.d) {
            idx += (*coeff as usize) * mult;
            mult *= p;
        }
        idx
    }

    /// Build a lookup table of quadratic character for all elements of F_{p^d} (odd p).
    fn quad_char_table(&self) -> Vec<i8> {
        let elems = self.elements();
        let mut tbl = vec![0i8; elems.len()];
        for (i, e) in elems.iter().enumerate() {
            tbl[i] = self.is_square_odd(*e);
        }
        tbl
    }

    /// Build a lookup table of F_2 trace for all elements of F_{2^d}.
    fn trace_f2_table(&self) -> Vec<u8> {
        let elems = self.elements();
        let mut tbl = vec![0u8; elems.len()];
        for (i, e) in elems.iter().enumerate() {
            tbl[i] = self.trace_f2(*e);
        }
        tbl
    }
}

// ---------------------------------------------------------------------------
// Polynomial helpers over F_p (small degree <= 16)
// ---------------------------------------------------------------------------

fn poly_trim(a: &mut Vec<u8>) {
    while let Some(&0) = a.last() {
        a.pop();
    }
}

fn poly_deriv(a: &[u8], p: u8) -> Vec<u8> {
    if a.len() <= 1 {
        return Vec::new();
    }
    let mut d = Vec::with_capacity(a.len() - 1);
    for (i, &c) in a.iter().enumerate().skip(1) {
        d.push(((i as u8) * c) % p);
    }
    poly_trim(&mut d);
    d
}

fn poly_add(a: &[u8], b: &[u8], p: u8) -> Vec<u8> {
    let n = a.len().max(b.len());
    let mut out = vec![0u8; n];
    for i in 0..n {
        let x = if i < a.len() { a[i] } else { 0 };
        let y = if i < b.len() { b[i] } else { 0 };
        out[i] = fp_add(x, y, p);
    }
    poly_trim(&mut out);
    out
}

fn poly_mul(a: &[u8], b: &[u8], p: u8) -> Vec<u8> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u8; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            out[i + j] = (out[i + j] + x * y) % p;
        }
    }
    poly_trim(&mut out);
    out
}

fn poly_rem(mut a: Vec<u8>, b: &[u8], p: u8) -> Vec<u8> {
    poly_trim(&mut a);
    let mut bb = b.to_vec();
    poly_trim(&mut bb);
    if bb.is_empty() {
        panic!("polynomial division by zero");
    }
    let db = bb.len() - 1;
    let inv_lc = fp_inv(bb[db], p);
    while a.len() >= bb.len() {
        let da = a.len() - 1;
        let factor = fp_mul(a[da], inv_lc, p);
        let shift = da - db;
        for i in 0..=db {
            let sub = fp_mul(factor, bb[i], p);
            a[shift + i] = fp_sub(a[shift + i], sub, p);
        }
        poly_trim(&mut a);
    }
    a
}

fn poly_gcd_is_one(mut a: Vec<u8>, mut b: Vec<u8>, p: u8) -> bool {
    poly_trim(&mut a);
    poly_trim(&mut b);
    while !b.is_empty() {
        let r = poly_rem(a, &b, p);
        a = b;
        b = r;
    }
    a.len() == 1
}

fn is_squarefree(f: &[u8], p: u8) -> bool {
    let df = poly_deriv(f, p);
    if df.is_empty() {
        return false;
    }
    poly_gcd_is_one(f.to_vec(), df, p)
}

/// Evaluate polynomial with F_p coeffs at an element x of F_{p^d}.
#[inline]
fn eval_poly_ext(f: &[u8], x: [u8; 4], ext: &ExtField) -> [u8; 4] {
    let mut acc = ext.zero();
    for &c in f.iter().rev() {
        acc = ext.mul(acc, x);
        if c != 0 {
            acc[0] = fp_add(acc[0], c, ext.p);
        }
    }
    acc
}

// ---------------------------------------------------------------------------
// Target set T(q, n) of ordinary non-subfield Weil traces over F_{q^n}
// ---------------------------------------------------------------------------

fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1) * (x + 1) <= n {
        x += 1;
    }
    while x * x > n {
        x -= 1;
    }
    x
}

fn subfield_traces(q: u8, n: usize) -> BTreeSet<i64> {
    let q64 = q as i64;
    let bound0 = isqrt_u64(4 * (q64 as u64)) as i64;
    let mut set = BTreeSet::new();
    for t0 in -bound0..=bound0 {
        let tn = match n {
            2 => t0 * t0 - 2 * q64,
            3 => t0 * t0 * t0 - 3 * q64 * t0,
            _ => panic!("unsupported n"),
        };
        set.insert(tn);
    }
    set
}

fn target_traces(q: u8, n: usize) -> (Vec<i64>, Vec<i64>, Vec<i64>) {
    let qn = (q as i64).pow(n as u32);
    let bound = isqrt_u64(4 * (qn as u64)) as i64;
    let sub = subfield_traces(q, n);
    let mut all_ord = Vec::new();
    let mut sub_ord = Vec::new();
    let mut target = Vec::new();
    for t in -bound..=bound {
        if t % (q as i64) != 0 {
            all_ord.push(t);
            if sub.contains(&t) {
                sub_ord.push(t);
            } else {
                target.push(t);
            }
        }
    }
    (all_ord, sub_ord, target)
}

/// Verify every trace t in `target` is realized by an explicit smooth elliptic curve E / F_{q^n}.
fn verify_elliptic_realizations(q: u8, n: usize, target: &[i64]) -> BTreeMap<i64, String> {
    let ext = ExtField::new(q, n);
    let elems = ext.elements();
    let qn = ext.order() as i64;
    let want: BTreeSet<i64> = target.iter().copied().collect();
    let mut found = BTreeMap::new();

    if q == 2 {
        let tr_tbl = ext.trace_f2_table();
        // Ordinary curves over F_{2^n}: y^2 + xy = x^3 + a2*x^2 + a6, a6 != 0
        for &a2 in &elems {
            for &a6 in &elems {
                if ext.is_zero(&a6) {
                    continue;
                }
                // Count affine points + 1 at infinity
                let mut pts = 1i64;
                for &x in &elems {
                    if ext.is_zero(&x) {
                        // y^2 = a6 -> 1 solution
                        pts += 1;
                    } else {
                        let x2 = ext.square(x);
                        let x3 = ext.mul(x2, x);
                        let rhs = ext.add(ext.add(x3, ext.mul(a2, x2)), a6);
                        let c = ext.mul(rhs, ext.inv(x2));
                        if tr_tbl[ext.elem_to_idx(&c)] == 0 {
                            pts += 2;
                        }
                    }
                }
                let t = qn + 1 - pts;
                if want.contains(&t) && !found.contains_key(&t) {
                    found.insert(t, format!("y^2+xy=x^3+({:?})x^2+({:?})", a2, a6));
                    if found.len() == want.len() {
                        return found;
                    }
                }
            }
        }
    } else {
        let qchar = ext.quad_char_table();
        // Short Weierstrass y^2 = x^3 + a*x + b (valid for p >= 5; for p = 3 use y^2 = x^3 + a2*x^2 + a4*x + a6)
        if q == 3 {
            let mut rng = SplitMix64::new(0xEC_0003_0000 + n as u64);
            // Try structured then random curves over F_{3^n}
            let e = elems.len() as u64;
            let mut attempts = 0usize;
            while found.len() < want.len() && attempts < 200_000 {
                attempts += 1;
                let a2 = elems[rng.next_mod(e) as usize];
                let a4 = elems[rng.next_mod(e) as usize];
                let a6 = elems[rng.next_mod(e) as usize];
                // Smoothness for y^2 = f(x) in char 3: gcd(f, f') = 1
                // f'(x) = 2*a2*x + a4
                let two_a2 = ext.add(a2, a2);
                let disc_ok = if ext.is_zero(&two_a2) {
                    !ext.is_zero(&a4)
                } else {
                    let r = ext.mul([3 - a4[0] % 3, 3 - a4[1] % 3, 3 - a4[2] % 3, 3 - a4[3] % 3], ext.inv(two_a2));
                    let r = [r[0] % 3, r[1] % 3, r[2] % 3, r[3] % 3];
                    let r2 = ext.square(r);
                    let r3 = ext.mul(r2, r);
                    let val = ext.add(ext.add(r3, ext.mul(a2, r2)), ext.add(ext.mul(a4, r), a6));
                    !ext.is_zero(&val)
                };
                if !disc_ok {
                    continue;
                }
                let mut pts = 1i64;
                for &x in &elems {
                    let x2 = ext.square(x);
                    let x3 = ext.mul(x2, x);
                    let y2 = ext.add(ext.add(x3, ext.mul(a2, x2)), ext.add(ext.mul(a4, x), a6));
                    pts += 1 + qchar[ext.elem_to_idx(&y2)] as i64;
                }
                let t = qn + 1 - pts;
                if want.contains(&t) && !found.contains_key(&t) {
                    found.insert(
                        t,
                        format!("y^2=x^3+({:?})x^2+({:?})x+({:?})", a2, a4, a6),
                    );
                }
            }
        } else {
            let mut rng = SplitMix64::new(0xEC_0000_0000 + (q as u64) * 100 + n as u64);
            let e = elems.len() as u64;
            let four = ExtField::from_fp(4 % q);
            let twenty_seven = ExtField::from_fp(27 % q);
            let mut attempts = 0usize;
            while found.len() < want.len() && attempts < 500_000 {
                attempts += 1;
                let a = elems[rng.next_mod(e) as usize];
                let b = elems[rng.next_mod(e) as usize];
                // 4 a^3 + 27 b^2 != 0
                let a3 = ext.mul(ext.square(a), a);
                let b2 = ext.square(b);
                let disc = ext.add(ext.mul(four, a3), ext.mul(twenty_seven, b2));
                if ext.is_zero(&disc) {
                    continue;
                }
                let mut pts = 1i64;
                for &x in &elems {
                    let x2 = ext.square(x);
                    let x3 = ext.mul(x2, x);
                    let y2 = ext.add(ext.add(x3, ext.mul(a, x)), b);
                    pts += 1 + qchar[ext.elem_to_idx(&y2)] as i64;
                }
                let t = qn + 1 - pts;
                if want.contains(&t) && !found.contains_key(&t) {
                    found.insert(t, format!("y^2=x^3+({:?})x+({:?})", a, b));
                }
            }
        }
    }
    found
}

// ---------------------------------------------------------------------------
// Genus-2 & Genus-3 Hyperelliptic Curve Enumeration
// ---------------------------------------------------------------------------

struct CensusResult {
    q: u8,
    n: usize,
    family: &'static str,
    mode: &'static str,
    trials: u64,
    smooth_curves: u64,
    distinct_lpolys: usize,
    slice_a1_zero_curves: u64,
    slice_a1_a2_zero_curves: u64,
    slice_a1_a2_zero_distinct_a3: usize,
    matched_target_traces: BTreeSet<i64>,
    matched_subfield_traces: BTreeSet<i64>,
    matched_target_curve_count: u64,
    elapsed_ms: u64,
    example_witness: Option<String>,
}

/// For q = 2, check smoothness of y^2 + h(x)y = f(x) in weighted projective space P(1, g+1, 1)
fn as_is_smooth_f2(h: &[u8], f: &[u8], g: usize) -> bool {
    let hp = poly_deriv(h, 2);
    let fp = poly_deriv(f, 2);
    // Affine: gcd(h, h'^2 * f + f'^2) == 1
    let hp2 = poly_mul(&hp, &hp, 2);
    let hp2f = poly_mul(&hp2, f, 2);
    let fp2 = poly_mul(&fp, &fp, 2);
    let comb = poly_add(&hp2f, &fp2, 2);
    if !poly_gcd_is_one(h.to_vec(), comb, 2) {
        return false;
    }
    // Infinity: H(X) = X^{g+1} h(1/X), F(X) = X^{2g+2} f(1/X)
    // H(0) = h[g+1], H'(0) = h[g], F(0) = f[2g+2], F'(0) = f[2g+1]
    let coeff = |poly: &[u8], idx: usize| if idx < poly.len() { poly[idx] } else { 0 };
    let h0 = coeff(h, g + 1);
    if h0 != 0 {
        return true;
    }
    let h1 = coeff(h, g);
    let f0 = coeff(f, 2 * g + 2);
    let f1 = coeff(f, 2 * g + 1);
    ((h1 & f0) ^ f1) != 0
}

fn count_as_f2(h: &[u8], f: &[u8], g: usize, ext: &ExtField, elems: &[[u8; 4]], tr_tbl: &[u8]) -> i64 {
    let mut pts = 0i64;
    for &x in elems {
        let hx = eval_poly_ext(h, x, ext);
        let fx = eval_poly_ext(f, x, ext);
        if ext.is_zero(&hx) {
            pts += 1;
        } else {
            let h2 = ext.square(hx);
            let c = ext.mul(fx, ext.inv(h2));
            if tr_tbl[ext.elem_to_idx(&c)] == 0 {
                pts += 2;
            }
        }
    }
    let h_top = if g + 1 < h.len() { h[g + 1] } else { 0 };
    pts += if h_top == 0 { 1 } else { 2 };
    pts
}

fn run_hyp_f2(g: usize, target: &BTreeSet<i64>, sub: &BTreeSet<i64>) -> CensusResult {
    let t0 = Instant::now();
    let max_h_deg = g + 1;
    let max_f_deg = 2 * g + 2;

    let ext1 = ExtField::new(2, 1);
    let ext2 = ExtField::new(2, 2);
    let ext3 = ExtField::new(2, 3);
    let e1 = ext1.elements();
    let e2 = ext2.elements();
    let e3 = ext3.elements();
    let tr1 = ext1.trace_f2_table();
    let tr2 = ext2.trace_f2_table();
    let tr3 = ext3.trace_f2_table();

    let mut trials = 0u64;
    let mut smooth = 0u64;
    let mut lpolys = BTreeSet::<(i64, i64, i64)>::new();
    let mut a1_zero = 0u64;
    let mut a1_a2_zero = 0u64;
    let mut a3_set = BTreeSet::<i64>::new();
    let mut matched_target = BTreeSet::<i64>::new();
    let mut matched_sub = BTreeSet::<i64>::new();
    let mut matched_count = 0u64;
    let mut witness = None;

    for dh in 0..=max_h_deg {
        let h_count = 1usize << dh;
        for h_low in 0..h_count {
            let mut h = Vec::with_capacity(dh + 1);
            for b in 0..dh {
                h.push(((h_low >> b) & 1) as u8);
            }
            h.push(1);
            let f_count = 1usize << (max_f_deg + 1);
            for f_bits in 0..f_count {
                trials += 1;
                let mut f = Vec::with_capacity(max_f_deg + 1);
                for b in 0..=max_f_deg {
                    f.push(((f_bits >> b) & 1) as u8);
                }
                poly_trim(&mut f);
                if !as_is_smooth_f2(&h, &f, g) {
                    continue;
                }
                smooth += 1;
                let n1 = count_as_f2(&h, &f, g, &ext1, &e1, &tr1);
                let n2 = count_as_f2(&h, &f, g, &ext2, &e2, &tr2);
                let s1 = 3 - n1;
                let s2 = 5 - n2;
                let a1 = -s1;
                debug_assert_eq!((s1 * s1 - s2) % 2, 0);
                let a2 = (s1 * s1 - s2) / 2;
                if a1 == 0 {
                    a1_zero += 1;
                }
                if g == 2 {
                    lpolys.insert((a1, a2, 0));
                    if a1 == 0 {
                        let te = -a2;
                        if target.contains(&te) {
                            matched_target.insert(te);
                            matched_count += 1;
                            if witness.is_none() {
                                witness = Some(format!("y^2+({:?})y=({:?})", h, f));
                            }
                        } else if sub.contains(&te) {
                            matched_sub.insert(te);
                        }
                    }
                } else {
                    let n3 = count_as_f2(&h, &f, g, &ext3, &e3, &tr3);
                    let s3 = 9 - n3;
                    let num = -s1 * s1 * s1 + 3 * s1 * s2 - 2 * s3;
                    debug_assert_eq!(num % 6, 0);
                    let a3 = num / 6;
                    lpolys.insert((a1, a2, a3));
                    if a1 == 0 && a2 == 0 {
                        a1_a2_zero += 1;
                        a3_set.insert(a3);
                        let te = -a3;
                        if target.contains(&te) {
                            matched_target.insert(te);
                            matched_count += 1;
                            if witness.is_none() {
                                witness = Some(format!("y^2+({:?})y=({:?})", h, f));
                            }
                        } else if sub.contains(&te) {
                            matched_sub.insert(te);
                        }
                    }
                }
            }
        }
    }

    CensusResult {
        q: 2,
        n: g,
        family: "hyperelliptic",
        mode: "exhaustive",
        trials,
        smooth_curves: smooth,
        distinct_lpolys: lpolys.len(),
        slice_a1_zero_curves: a1_zero,
        slice_a1_a2_zero_curves: if g == 2 { a1_zero } else { a1_a2_zero },
        slice_a1_a2_zero_distinct_a3: a3_set.len(),
        matched_target_traces: matched_target,
        matched_subfield_traces: matched_sub,
        matched_target_curve_count: matched_count,
        elapsed_ms: t0.elapsed().as_millis() as u64,
        example_witness: witness,
    }
}

struct HypOddCtx {
    q: u8,
    g: usize,
    leg: [i8; 8],
    ext2: ExtField,
    /// Flat power table for F_{q^2}: pow2[pt_idx][k] = x^k
    pow2: Vec<[[u8; 4]; 9]>,
    qchar2: Vec<i8>,
    ext3: Option<ExtField>,
    /// Flat power table for F_{q^3}: pow3[pt_idx][k] = x^k
    pow3: Vec<[[u8; 4]; 9]>,
    qchar3: Vec<i8>,
}

impl HypOddCtx {
    fn new(q: u8, g: usize) -> Self {
        let ext2 = ExtField::new(q, 2);
        let e2 = ext2.elements();
        let qchar2 = ext2.quad_char_table();
        let pow2 = e2
            .iter()
            .map(|&x| {
                let mut p = [ext2.one(); 9];
                for k in 1..9 {
                    p[k] = ext2.mul(p[k - 1], x);
                }
                p
            })
            .collect();
        let (ext3, pow3, qchar3) = if g == 3 {
            let e3x = ExtField::new(q, 3);
            let e3 = e3x.elements();
            let qc3 = e3x.quad_char_table();
            let p3 = e3
                .iter()
                .map(|&x| {
                    let mut p = [e3x.one(); 9];
                    for k in 1..9 {
                        p[k] = e3x.mul(p[k - 1], x);
                    }
                    p
                })
                .collect();
            (Some(e3x), p3, qc3)
        } else {
            (None, Vec::new(), Vec::new())
        };
        Self {
            q,
            g,
            leg: legendre_table(q),
            ext2,
            pow2,
            qchar2,
            ext3,
            pow3,
            qchar3,
        }
    }

    fn eval_counts(&self, f: &[u8]) -> (i64, i64, i64) {
        let deg = f.len() - 1;
        let lc = f[deg];
        let q = self.q;
        let q16 = q as u16;
        let mut n1 = if deg == 2 * self.g + 1 {
            1i64
        } else {
            1 + self.leg[lc as usize] as i64
        };
        for x in 0..q {
            let mut val = 0u8;
            for &c in f.iter().rev() {
                val = (val * x + c) % q;
            }
            n1 += 1 + self.leg[val as usize] as i64;
        }
        let mut n2 = if deg == 2 * self.g + 1 { 1i64 } else { 2i64 };
        let p2 = q as usize;
        for pw in &self.pow2 {
            let mut s0 = 0u16;
            let mut s1 = 0u16;
            for (k, &c) in f.iter().enumerate() {
                if c != 0 {
                    let cu = c as u16;
                    s0 += cu * pw[k][0] as u16;
                    s1 += cu * pw[k][1] as u16;
                }
            }
            let idx = (s0 % q16) as usize + (s1 % q16) as usize * p2;
            n2 += 1 + self.qchar2[idx] as i64;
        }
        let n3 = if let Some(_e3x) = self.ext3.as_ref() {
            let mut c3 = if deg == 2 * self.g + 1 {
                1i64
            } else {
                1 + self.leg[lc as usize] as i64
            };
            let p2sq = p2 * p2;
            for pw in &self.pow3 {
                let mut s0 = 0u16;
                let mut s1 = 0u16;
                let mut s2 = 0u16;
                for (k, &c) in f.iter().enumerate() {
                    if c != 0 {
                        let cu = c as u16;
                        s0 += cu * pw[k][0] as u16;
                        s1 += cu * pw[k][1] as u16;
                        s2 += cu * pw[k][2] as u16;
                    }
                }
                let idx = (s0 % q16) as usize
                    + (s1 % q16) as usize * p2
                    + (s2 % q16) as usize * p2sq;
                c3 += 1 + self.qchar3[idx] as i64;
            }
            c3
        } else {
            0
        };
        let _ = &self.ext2;
        (n1, n2, n3)
    }
}

fn run_hyp_odd_exhaustive(
    q: u8,
    g: usize,
    target: &BTreeSet<i64>,
    sub: &BTreeSet<i64>,
) -> CensusResult {
    let t0 = Instant::now();
    let ctx = HypOddCtx::new(q, g);
    let q64 = q as i64;
    let nr = non_residue(q);

    let mut trials = 0u64;
    let mut smooth = 0u64;
    let mut lpolys = BTreeSet::<(i64, i64, i64)>::new();
    let mut a1_zero = 0u64;
    let mut a1_a2_zero = 0u64;
    let mut a3_set = BTreeSet::<i64>::new();
    let mut matched_target = BTreeSet::<i64>::new();
    let mut matched_sub = BTreeSet::<i64>::new();
    let mut matched_count = 0u64;
    let mut witness = None;

    let mut process = |f: &[u8]| {
        trials += 1;
        if !is_squarefree(f, q) {
            return;
        }
        smooth += 1;
        let (n1, n2, n3) = ctx.eval_counts(f);
        let s1 = (q64 + 1) - n1;
        let s2 = (q64 * q64 + 1) - n2;
        let a1 = -s1;
        debug_assert_eq!((s1 * s1 - s2) % 2, 0);
        let a2 = (s1 * s1 - s2) / 2;
        if a1 == 0 {
            a1_zero += 1;
        }
        if g == 2 {
            lpolys.insert((a1, a2, 0));
            if a1 == 0 {
                let te = -a2;
                if target.contains(&te) {
                    matched_target.insert(te);
                    matched_count += 1;
                    if witness.is_none() {
                        witness = Some(format!("y^2=({:?})", f));
                    }
                } else if sub.contains(&te) {
                    matched_sub.insert(te);
                }
            }
        } else {
            let s3 = (q64 * q64 * q64 + 1) - n3;
            let num = -s1 * s1 * s1 + 3 * s1 * s2 - 2 * s3;
            debug_assert_eq!(num % 6, 0);
            let a3 = num / 6;
            lpolys.insert((a1, a2, a3));
            if a1 == 0 && a2 == 0 {
                a1_a2_zero += 1;
                a3_set.insert(a3);
                let te = -a3;
                if target.contains(&te) {
                    matched_target.insert(te);
                    matched_count += 1;
                    if witness.is_none() {
                        witness = Some(format!("y^2=({:?})", f));
                    }
                } else if sub.contains(&te) {
                    matched_sub.insert(te);
                }
            }
        }
    };

    // Odd degree: 2g+1, monic
    let odd_deg = 2 * g + 1;
    let odd_total = (q as u64).pow(odd_deg as u32);
    let mut f = vec![0u8; odd_deg + 1];
    f[odd_deg] = 1;
    for idx in 0..odd_total {
        let mut x = idx;
        for c in f.iter_mut().take(odd_deg) {
            *c = (x % q as u64) as u8;
            x /= q as u64;
        }
        process(&f);
    }

    // Even degree: 2g+2, lc in {1, nr}
    let even_deg = 2 * g + 2;
    let even_total = (q as u64).pow(even_deg as u32);
    let mut f = vec![0u8; even_deg + 1];
    for lc in [1u8, nr] {
        f[even_deg] = lc;
        for idx in 0..even_total {
            let mut x = idx;
            for c in f.iter_mut().take(even_deg) {
                *c = (x % q as u64) as u8;
                x /= q as u64;
            }
            process(&f);
        }
    }

    CensusResult {
        q,
        n: g,
        family: "hyperelliptic",
        mode: "exhaustive",
        trials,
        smooth_curves: smooth,
        distinct_lpolys: lpolys.len(),
        slice_a1_zero_curves: a1_zero,
        slice_a1_a2_zero_curves: if g == 2 { a1_zero } else { a1_a2_zero },
        slice_a1_a2_zero_distinct_a3: a3_set.len(),
        matched_target_traces: matched_target,
        matched_subfield_traces: matched_sub,
        matched_target_curve_count: matched_count,
        elapsed_ms: t0.elapsed().as_millis() as u64,
        example_witness: witness,
    }
}

fn run_hyp_odd_sampled(
    q: u8,
    g: usize,
    seed: u64,
    num_trials: u64,
    target: &BTreeSet<i64>,
    sub: &BTreeSet<i64>,
) -> CensusResult {
    let t0 = Instant::now();
    let ctx = HypOddCtx::new(q, g);
    let q64 = q as i64;
    let nr = non_residue(q);
    let mut rng = SplitMix64::new(seed);

    let mut smooth = 0u64;
    let mut lpolys = BTreeSet::<(i64, i64, i64)>::new();
    let mut a1_zero = 0u64;
    let mut a1_a2_zero = 0u64;
    let mut a3_set = BTreeSet::<i64>::new();
    let mut matched_target = BTreeSet::<i64>::new();
    let mut matched_sub = BTreeSet::<i64>::new();
    let mut matched_count = 0u64;
    let mut witness = None;

    let mut f = vec![0u8; 2 * g + 3];
    for _ in 0..num_trials {
        // Sample degree 2g+1 (prob ~1/(2q+1)) or 2g+2 (remaining) proportional to space size
        // Total odd = q^{2g+1}, even = 2 q^{2g+2} -> ratio 1 : 2q
        let pick_odd = rng.next_mod((2 * q + 1) as u64) == 0;
        let deg = if pick_odd { 2 * g + 1 } else { 2 * g + 2 };
        let poly = &mut f[..=deg];
        for c in poly.iter_mut().take(deg) {
            *c = rng.next_mod(q as u64) as u8;
        }
        poly[deg] = if pick_odd || rng.next_mod(2) == 0 {
            1
        } else {
            nr
        };
        if !is_squarefree(poly, q) {
            continue;
        }
        smooth += 1;
        let (n1, n2, n3) = ctx.eval_counts(poly);
        let s1 = (q64 + 1) - n1;
        let s2 = (q64 * q64 + 1) - n2;
        let s3 = (q64 * q64 * q64 + 1) - n3;
        let a1 = -s1;
        let a2 = (s1 * s1 - s2) / 2;
        let a3 = (-s1 * s1 * s1 + 3 * s1 * s2 - 2 * s3) / 6;
        lpolys.insert((a1, a2, a3));
        if a1 == 0 {
            a1_zero += 1;
        }
        if a1 == 0 && a2 == 0 {
            a1_a2_zero += 1;
            a3_set.insert(a3);
            let te = -a3;
            if target.contains(&te) {
                matched_target.insert(te);
                matched_count += 1;
                if witness.is_none() {
                    witness = Some(format!("y^2=({:?})", poly));
                }
            } else if sub.contains(&te) {
                matched_sub.insert(te);
            }
        }
    }

    CensusResult {
        q,
        n: g,
        family: "hyperelliptic",
        mode: "sampled",
        trials: num_trials,
        smooth_curves: smooth,
        distinct_lpolys: lpolys.len(),
        slice_a1_zero_curves: a1_zero,
        slice_a1_a2_zero_curves: a1_a2_zero,
        slice_a1_a2_zero_distinct_a3: a3_set.len(),
        matched_target_traces: matched_target,
        matched_subfield_traces: matched_sub,
        matched_target_curve_count: matched_count,
        elapsed_ms: t0.elapsed().as_millis() as u64,
        example_witness: witness,
    }
}

// ---------------------------------------------------------------------------
// Genus-3 Smooth Plane Quartics F(X, Y, Z) = 0
// ---------------------------------------------------------------------------

/// Fixed ordering of the 15 degree-4 monomials (ex, ey, ez) with ex+ey+ez=4.
const QUARTIC_MONOMS: [(u8, u8, u8); 15] = [
    (4, 0, 0),
    (3, 1, 0),
    (3, 0, 1),
    (2, 2, 0),
    (2, 1, 1),
    (2, 0, 2),
    (1, 3, 0),
    (1, 2, 1),
    (1, 1, 2),
    (1, 0, 3),
    (0, 4, 0),
    (0, 3, 1),
    (0, 2, 2),
    (0, 1, 3),
    (0, 0, 4),
];

type P2Point = ([u8; 4], [u8; 4], [u8; 4]);
type P2Orbit = (P2Point, i64);

/// Enumerate all points of P^2(F_{p^d}).
fn p2_points(ext: &ExtField) -> Vec<P2Point> {
    let elems = ext.elements();
    let one = ext.one();
    let zero = ext.zero();
    let mut pts = Vec::new();
    // (x : y : 1)
    for &x in &elems {
        for &y in &elems {
            pts.push((x, y, one));
        }
    }
    // (x : 1 : 0)
    for &x in &elems {
        pts.push((x, one, zero));
    }
    // (1 : 0 : 0)
    pts.push((one, zero, zero));
    pts
}

/// Partition P^2(F_{p^d}) into Frobenius orbits (returns one representative and orbit size).
fn p2_orbits(ext: &ExtField) -> Vec<P2Orbit> {
    let normalize = |mut x: [u8; 4], mut y: [u8; 4], mut z: [u8; 4]| {
        if !ext.is_zero(&z) {
            let iz = ext.inv(z);
            x = ext.mul(x, iz);
            y = ext.mul(y, iz);
            z = ext.one();
        } else if !ext.is_zero(&y) {
            let iy = ext.inv(y);
            x = ext.mul(x, iy);
            y = ext.one();
        } else {
            x = ext.one();
        }
        (x, y, z)
    };
    let mut seen = BTreeSet::new();
    let mut orbits = Vec::new();
    for pt in p2_points(ext) {
        if seen.contains(&pt) {
            continue;
        }
        let mut cur = pt;
        let mut size = 0i64;
        loop {
            if !seen.insert(cur) {
                break;
            }
            size += 1;
            let fx = ext.frob(cur.0);
            let fy = ext.frob(cur.1);
            let fz = ext.frob(cur.2);
            cur = normalize(fx, fy, fz);
        }
        orbits.push((pt, size));
    }
    orbits
}

/// Precomputed evaluation table for a point P in P^2(F_{p^d}):
/// m[i] = monomial_i(P), dx[i], dy[i], dz[i] = partial derivatives of monomial_i at P.
#[derive(Clone)]
struct PointJet {
    m: [[u8; 4]; 15],
    dx: [[u8; 4]; 15],
    dy: [[u8; 4]; 15],
    dz: [[u8; 4]; 15],
    orbit_size: i64,
}

fn pow_ext(ext: &ExtField, base: [u8; 4], e: u8) -> [u8; 4] {
    let mut r = ext.one();
    for _ in 0..e {
        r = ext.mul(r, base);
    }
    r
}

fn scale_fp(ext: &ExtField, a: [u8; 4], c: u8) -> [u8; 4] {
    if c == 0 {
        return ext.zero();
    }
    if c == 1 {
        return a;
    }
    let p = ext.p;
    [
        (a[0] * c) % p,
        (a[1] * c) % p,
        (a[2] * c) % p,
        (a[3] * c) % p,
    ]
}

fn build_jets(ext: &ExtField, use_orbits: bool) -> Vec<PointJet> {
    let p = ext.p;
    let list: Vec<P2Orbit> = if use_orbits {
        p2_orbits(ext)
    } else {
        p2_points(ext).into_iter().map(|pt| (pt, 1)).collect()
    };
    list.into_iter()
        .map(|((x, y, z), orbit_size)| {
            let mut m = [ext.zero(); 15];
            let mut dx = [ext.zero(); 15];
            let mut dy = [ext.zero(); 15];
            let mut dz = [ext.zero(); 15];
            for (i, &(ex, ey, ez)) in QUARTIC_MONOMS.iter().enumerate() {
                let px = pow_ext(ext, x, ex);
                let py = pow_ext(ext, y, ey);
                let pz = pow_ext(ext, z, ez);
                m[i] = ext.mul(ext.mul(px, py), pz);
                if ex > 0 {
                    let t = ext.mul(ext.mul(pow_ext(ext, x, ex - 1), py), pz);
                    dx[i] = scale_fp(ext, t, ex % p);
                }
                if ey > 0 {
                    let t = ext.mul(ext.mul(px, pow_ext(ext, y, ey - 1)), pz);
                    dy[i] = scale_fp(ext, t, ey % p);
                }
                if ez > 0 {
                    let t = ext.mul(ext.mul(px, py), pow_ext(ext, z, ez - 1));
                    dz[i] = scale_fp(ext, t, ez % p);
                }
            }
            PointJet {
                m,
                dx,
                dy,
                dz,
                orbit_size,
            }
        })
        .collect()
}

/// Evaluate F and (F_X, F_Y, F_Z) at a jet; returns None if singular at this point,
/// otherwise Some(true) if F(P) == 0, Some(false) if F(P) != 0.
#[inline]
fn eval_jet_is_zero_check_smooth(c: &[u8; 15], jet: &PointJet, ext: &ExtField) -> Option<bool> {
    let p = ext.p;
    let d = ext.d;
    let mut fv = [0u16; 4];
    for (i, &ci_u8) in c.iter().enumerate() {
        let ci = ci_u8 as u16;
        if ci != 0 {
            for (k, slot) in fv.iter_mut().enumerate().take(d) {
                *slot += ci * jet.m[i][k] as u16;
            }
        }
    }
    let pm = p as u16;
    if fv.iter().take(d).any(|val| !val.is_multiple_of(pm)) {
        return Some(false);
    }
    // Check partial derivatives only at roots!
    let mut vx = [0u16; 4];
    let mut vy = [0u16; 4];
    let mut vz = [0u16; 4];
    for (i, &ci_u8) in c.iter().enumerate() {
        let ci = ci_u8 as u16;
        if ci != 0 {
            for k in 0..d {
                vx[k] += ci * jet.dx[i][k] as u16;
                vy[k] += ci * jet.dy[i][k] as u16;
                vz[k] += ci * jet.dz[i][k] as u16;
            }
        }
    }
    let sing = (0..d)
        .all(|k| vx[k].is_multiple_of(pm) && vy[k].is_multiple_of(pm) && vz[k].is_multiple_of(pm));
    if sing {
        None
    } else {
        Some(true)
    }
}

/// Fast specialized evaluator for F_p (d == 1).
struct JetF1 {
    m: [u8; 15],
    dx: [u8; 15],
    dy: [u8; 15],
    dz: [u8; 15],
}

fn build_jets_f1(p: u8) -> Vec<JetF1> {
    let ext = ExtField::new(p, 1);
    build_jets(&ext, false)
        .into_iter()
        .map(|j| {
            let mut m = [0u8; 15];
            let mut dx = [0u8; 15];
            let mut dy = [0u8; 15];
            let mut dz = [0u8; 15];
            for i in 0..15 {
                m[i] = j.m[i][0];
                dx[i] = j.dx[i][0];
                dy[i] = j.dy[i][0];
                dz[i] = j.dz[i][0];
            }
            JetF1 { m, dx, dy, dz }
        })
        .collect()
}

#[inline]
fn check_f1(c: &[u8; 15], jets1: &[JetF1], p: u8) -> Option<i64> {
    let pm = p as u16;
    let mut n1 = 0i64;
    for j in jets1 {
        let mut fv = 0u16;
        for (i, &ci_u8) in c.iter().enumerate() {
            fv += (ci_u8 as u16) * (j.m[i] as u16);
        }
        if fv.is_multiple_of(pm) {
            let mut vx = 0u16;
            let mut vy = 0u16;
            let mut vz = 0u16;
            for (i, &ci_u8) in c.iter().enumerate() {
                let ci = ci_u8 as u16;
                vx += ci * (j.dx[i] as u16);
                vy += ci * (j.dy[i] as u16);
                vz += ci * (j.dz[i] as u16);
            }
            if vx.is_multiple_of(pm) && vy.is_multiple_of(pm) && vz.is_multiple_of(pm) {
                return None;
            }
            n1 += 1;
        }
    }
    Some(n1)
}

fn check_jets_smooth_and_count(c: &[u8; 15], jets: &[PointJet], ext: &ExtField) -> Option<i64> {
    let mut cnt = 0i64;
    for j in jets {
        match eval_jet_is_zero_check_smooth(c, j, ext) {
            None => return None,
            Some(true) => cnt += j.orbit_size,
            Some(false) => {}
        }
    }
    Some(cnt)
}

fn check_quartic_smooth_d4(c: &[u8; 15], p: u8, jets4: &[PointJet], ext4: &ExtField) -> bool {
    let _ = p;
    for j in jets4 {
        if eval_jet_is_zero_check_smooth(c, j, ext4).is_none() {
            return false;
        }
    }
    true
}

fn format_quartic(c: &[u8; 15]) -> String {
    let mut terms = Vec::new();
    for (i, &(ex, ey, ez)) in QUARTIC_MONOMS.iter().enumerate() {
        if c[i] == 0 {
            continue;
        }
        let mut t = String::new();
        if c[i] != 1 {
            t.push_str(&format!("{}", c[i]));
        }
        if ex > 0 {
            t.push_str(&if ex == 1 { "X".to_string() } else { format!("X^{}", ex) });
        }
        if ey > 0 {
            t.push_str(&if ey == 1 { "Y".to_string() } else { format!("Y^{}", ey) });
        }
        if ez > 0 {
            t.push_str(&if ez == 1 { "Z".to_string() } else { format!("Z^{}", ez) });
        }
        terms.push(t);
    }
    terms.join("+")
}

struct QuarticContext {
    ext2: ExtField,
    ext3: ExtField,
    ext4: ExtField,
    jets1: Vec<JetF1>,
    jets2: Vec<PointJet>,
    jets3: Vec<PointJet>,
    jets4: Option<Vec<PointJet>>,
}

impl QuarticContext {
    fn new(q: u8, eager_d4: bool) -> Self {
        let ext2 = ExtField::new(q, 2);
        let ext3 = ExtField::new(q, 3);
        let ext4 = ExtField::new(q, 4);
        let jets1 = build_jets_f1(q);
        let jets2 = build_jets(&ext2, true);
        let jets3 = build_jets(&ext3, true);
        let jets4 = if eager_d4 {
            Some(build_jets(&ext4, true))
        } else {
            None
        };
        Self {
            ext2,
            ext3,
            ext4,
            jets1,
            jets2,
            jets3,
            jets4,
        }
    }

    fn ensure_d4(&mut self) -> &[PointJet] {
        if self.jets4.is_none() {
            self.jets4 = Some(build_jets(&self.ext4, true));
        }
        self.jets4.as_deref().unwrap()
    }
}

fn run_quartic_exhaustive(
    q: u8,
    target: &BTreeSet<i64>,
    sub: &BTreeSet<i64>,
) -> CensusResult {
    let t0 = Instant::now();
    let mut ctx = QuarticContext::new(q, q == 2);
    let q64 = q as i64;

    let mut trials = 0u64;
    let mut smooth = 0u64;
    let mut lpolys = BTreeSet::<(i64, i64, i64)>::new();
    let mut a1_zero = 0u64;
    let mut a1_a2_zero = 0u64;
    let mut a3_set = BTreeSet::<i64>::new();
    let mut matched_target = BTreeSet::<i64>::new();
    let mut matched_sub = BTreeSet::<i64>::new();
    let mut matched_count = 0u64;
    let mut witness = None;

    // Iterate over normalized monic coefficient vectors (first non-zero coeff is 1)
    for lead in 0..15 {
        let mut c = [0u8; 15];
        c[lead] = 1;
        let tail = 14 - lead;
        let count = (q as u64).pow(tail as u32);
        for idx in 0..count {
            let mut x = idx;
            for coeff in c.iter_mut().skip(lead + 1) {
                *coeff = (x % q as u64) as u8;
                x /= q as u64;
            }
            trials += 1;
            let Some(n1) = check_f1(&c, &ctx.jets1, q) else {
                continue;
            };
            let Some(n2) = check_jets_smooth_and_count(&c, &ctx.jets2, &ctx.ext2) else {
                continue;
            };
            // Conjugate-conic pair Q1*Q2 with no d<=3 singular points must have N_1 = N_2 = 0.
            // Skip N_1 = N_2 = 0 for odd q unless verified via d=4.
            if n1 == 0 && n2 == 0 {
                let ext4 = ctx.ext4;
                let d4_ok = check_quartic_smooth_d4(&c, q, ctx.ensure_d4(), &ext4);
                if !d4_ok {
                    continue;
                }
            } else if q == 2 {
                // At q = 2, exhaustively verify d=4 for every survivor.
                if !check_quartic_smooth_d4(&c, q, ctx.jets4.as_deref().unwrap(), &ctx.ext4) {
                    continue;
                }
            }
            let Some(n3) = check_jets_smooth_and_count(&c, &ctx.jets3, &ctx.ext3) else {
                continue;
            };
            let s1 = (q64 + 1) - n1;
            let s2 = (q64 * q64 + 1) - n2;
            let s3 = (q64 * q64 * q64 + 1) - n3;
            let a1 = -s1;
            debug_assert_eq!((s1 * s1 - s2) % 2, 0);
            let a2 = (s1 * s1 - s2) / 2;
            let num = -s1 * s1 * s1 + 3 * s1 * s2 - 2 * s3;
            debug_assert_eq!(num % 6, 0);
            let a3 = num / 6;

            smooth += 1;
            lpolys.insert((a1, a2, a3));
            if a1 == 0 {
                a1_zero += 1;
            }
            if a1 == 0 && a2 == 0 {
                a1_a2_zero += 1;
                a3_set.insert(a3);
                let te = -a3;
                if target.contains(&te) {
                    matched_target.insert(te);
                    matched_count += 1;
                    if witness.is_none() {
                        witness = Some(format_quartic(&c));
                    }
                } else if sub.contains(&te) {
                    matched_sub.insert(te);
                }
            }
        }
    }

    CensusResult {
        q,
        n: 3,
        family: "plane_quartic",
        mode: "exhaustive",
        trials,
        smooth_curves: smooth,
        distinct_lpolys: lpolys.len(),
        slice_a1_zero_curves: a1_zero,
        slice_a1_a2_zero_curves: a1_a2_zero,
        slice_a1_a2_zero_distinct_a3: a3_set.len(),
        matched_target_traces: matched_target,
        matched_subfield_traces: matched_sub,
        matched_target_curve_count: matched_count,
        elapsed_ms: t0.elapsed().as_millis() as u64,
        example_witness: witness,
    }
}

fn run_quartic_sampled(
    q: u8,
    seed: u64,
    num_trials: u64,
    target: &BTreeSet<i64>,
    sub: &BTreeSet<i64>,
) -> CensusResult {
    let t0 = Instant::now();
    let ctx = QuarticContext::new(q, false);
    let q64 = q as i64;
    let mut rng = SplitMix64::new(seed);

    let mut smooth = 0u64;
    let mut lpolys = BTreeSet::<(i64, i64, i64)>::new();
    let mut a1_zero = 0u64;
    let mut a1_a2_zero = 0u64;
    let mut a3_set = BTreeSet::<i64>::new();
    let mut matched_target = BTreeSet::<i64>::new();
    let mut matched_sub = BTreeSet::<i64>::new();
    let mut matched_count = 0u64;
    let mut witness = None;

    let mut c = [0u8; 15];
    for _ in 0..num_trials {
        let mut nonzero = false;
        for coeff in &mut c {
            *coeff = rng.next_mod(q as u64) as u8;
            if *coeff != 0 {
                nonzero = true;
            }
        }
        if !nonzero {
            continue;
        }
        let Some(n1) = check_f1(&c, &ctx.jets1, q) else {
            continue;
        };
        let Some(n2) = check_jets_smooth_and_count(&c, &ctx.jets2, &ctx.ext2) else {
            continue;
        };
        if n1 == 0 && n2 == 0 {
            continue;
        }
        let Some(n3) = check_jets_smooth_and_count(&c, &ctx.jets3, &ctx.ext3) else {
            continue;
        };
        let s1 = (q64 + 1) - n1;
        let s2 = (q64 * q64 + 1) - n2;
        let s3 = (q64 * q64 * q64 + 1) - n3;
        let a1 = -s1;
        let a2 = (s1 * s1 - s2) / 2;
        let a3 = (-s1 * s1 * s1 + 3 * s1 * s2 - 2 * s3) / 6;

        smooth += 1;
        lpolys.insert((a1, a2, a3));
        if a1 == 0 {
            a1_zero += 1;
        }
        if a1 == 0 && a2 == 0 {
            a1_a2_zero += 1;
            a3_set.insert(a3);
            let te = -a3;
            if target.contains(&te) {
                matched_target.insert(te);
                matched_count += 1;
                if witness.is_none() {
                    witness = Some(format_quartic(&c));
                }
            } else if sub.contains(&te) {
                matched_sub.insert(te);
            }
        }
    }

    CensusResult {
        q,
        n: 3,
        family: "plane_quartic",
        mode: "sampled",
        trials: num_trials,
        smooth_curves: smooth,
        distinct_lpolys: lpolys.len(),
        slice_a1_zero_curves: a1_zero,
        slice_a1_a2_zero_curves: a1_a2_zero,
        slice_a1_a2_zero_distinct_a3: a3_set.len(),
        matched_target_traces: matched_target,
        matched_subfield_traces: matched_sub,
        matched_target_curve_count: matched_count,
        elapsed_ms: t0.elapsed().as_millis() as u64,
        example_witness: witness,
    }
}

// ---------------------------------------------------------------------------
// Planted Positive Control: Bielliptic genus-2 curve H: y^2 = x^6 + a x^4 + b x^2 + c
// Jac(H) ~ E_1 x E_2 where E_1: y^2 = x^3 + a x^2 + b x + c, E_2: y^2 = c x^3 + b x^2 + a x + 1
// ---------------------------------------------------------------------------

fn check_bielliptic_control(q: u8) -> (bool, String) {
    let ctx = HypOddCtx::new(q, 2);
    let q64 = q as i64;

    // Pick a smooth bielliptic curve with t(E1) = -t(E2) != 0, so a1 = 0 and Jac(H) ~ Res(E)
    let mut y1;
    let mut y2;
    for a in 0..q {
        for b in 0..q {
            for c in 1..q {
                let f = [c, 0, b, 0, a, 0, 1];
                if !is_squarefree(&f, q) {
                    continue;
                }
                // Count E1: y^2 = x^3 + a x^2 + b x + c, E2: y^2 = c x^3 + b x^2 + a x + 1
                let mut n_e1 = 1i64;
                let mut n_e2 = 1i64;
                let (au, bu, cu, qu) = (a as u32, b as u32, c as u32, q as u32);
                for x in 0..q {
                    let xu = x as u32;
                    y1 = ((xu * xu * xu + au * xu * xu + bu * xu + cu) % qu) as usize;
                    y2 = ((cu * xu * xu * xu + bu * xu * xu + au * xu + 1) % qu) as usize;
                    n_e1 += 1 + ctx.leg[y1] as i64;
                    n_e2 += 1 + ctx.leg[y2] as i64;
                }
                let t1 = q64 + 1 - n_e1;
                let t2 = q64 + 1 - n_e2;
                if t1 + t2 != 0 || t1 == 0 {
                    continue;
                }
                let (n1, n2, _) = ctx.eval_counts(&f);
                let s1 = q64 + 1 - n1;
                let s2 = q64 * q64 + 1 - n2;
                let a1 = -s1;
                let a2 = (s1 * s1 - s2) / 2;
                let te = t1 * t1 - 2 * q64;
                let ok = a1 == 0 && a2 == -te && (1 + a2 + q64 * q64) == (q64 * q64 + 1 - te);
                return (
                    ok,
                    format!(
                        "q={}: y^2=x^6+{}x^4+{}x^2+{}, t1={}, t2={}, a1={}, a2={}, t_E={}",
                        q, a, b, c, t1, t2, a1, a2, te
                    ),
                );
            }
        }
    }
    (false, format!("q={}: no bielliptic witness found", q))
}

// ---------------------------------------------------------------------------
// JSON Serialization (zero dependencies)
// ---------------------------------------------------------------------------

fn json_set(s: &BTreeSet<i64>) -> String {
    let inner: Vec<String> = s.iter().map(|v| v.to_string()).collect();
    format!("[{}]", inner.join(", "))
}

fn json_vec(v: &[i64]) -> String {
    let inner: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", inner.join(", "))
}

fn json_esc(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn print_census_json(r: &CensusResult, target_len: usize, sub_len: usize) {
    let frac = if target_len == 0 {
        0.0
    } else {
        r.matched_target_traces.len() as f64 / target_len as f64
    };
    let witness_json = match &r.example_witness {
        Some(w) => format!("\"{}\"", json_esc(w)),
        None => "null".to_string(),
    };
    println!(
        "    {{\"q\": {}, \"n\": {}, \"family\": \"{}\", \"mode\": \"{}\", \"trials\": {}, \"smooth_curves\": {}, \"distinct_lpolys\": {}, \"slice_a1_zero_curves\": {}, \"slice_a1_a2_zero_curves\": {}, \"slice_a1_a2_zero_distinct_a3\": {}, \"target_trace_count\": {}, \"matched_target_count\": {}, \"matched_target_fraction\": {:.6}, \"matched_target_traces\": {}, \"subfield_trace_count\": {}, \"matched_subfield_count\": {}, \"matched_subfield_traces\": {}, \"matched_target_curve_count\": {}, \"elapsed_ms\": {}, \"example_witness\": {}}}",
        r.q,
        r.n,
        r.family,
        r.mode,
        r.trials,
        r.smooth_curves,
        r.distinct_lpolys,
        r.slice_a1_zero_curves,
        r.slice_a1_a2_zero_curves,
        r.slice_a1_a2_zero_distinct_a3,
        target_len,
        r.matched_target_traces.len(),
        frac,
        json_set(&r.matched_target_traces),
        sub_len,
        r.matched_subfield_traces.len(),
        json_set(&r.matched_subfield_traces),
        r.matched_target_curve_count,
        r.elapsed_ms,
        witness_json
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("full");

    if mode == "aa-q5" {
        let seed_q = args
            .get(2)
            .and_then(|s| s.parse::<u64>().ok())
            .unwrap_or(20261222058);
        let trials = args
            .get(3)
            .and_then(|s| s.parse::<u64>().ok())
            .unwrap_or(2_000_000);
        let (_, sub_ord, target) = target_traces(5, 3);
        let tset: BTreeSet<i64> = target.iter().copied().collect();
        let sset: BTreeSet<i64> = sub_ord.iter().copied().collect();
        let r = run_quartic_sampled(5, seed_q, trials, &tset, &sset);
        println!("{{");
        println!("  \"experiment_id\": \"WEIL-RESTRICTION-JACOBIAN-CLASS-20261222\",");
        println!("  \"mode\": \"aa-q5\",");
        println!("  \"seed\": {},", seed_q);
        println!("  \"results\": [");
        print_census_json(&r, target.len(), sub_ord.len());
        println!("  ]");
        println!("}}");
        return;
    }

    // Target trace sets + explicit elliptic-curve verification
    let mut target_info = Vec::new();
    let mut ec_verified_all = true;
    for &n in &[2usize, 3usize] {
        for &q in &[2u8, 3u8, 5u8, 7u8] {
            let (all_ord, sub_ord, target) = target_traces(q, n);
            let realized = verify_elliptic_realizations(q, n, &target);
            if realized.len() != target.len() {
                ec_verified_all = false;
            }
            target_info.push((q, n, all_ord, sub_ord, target, realized.len()));
        }
    }

    // Controls
    let (bi3_ok, bi3_msg) = check_bielliptic_control(3);
    let (bi5_ok, bi5_msg) = check_bielliptic_control(5);

    // Run census cells
    let mut results: Vec<(CensusResult, usize, usize)> = Vec::new();
    let get_sets = |q: u8, n: usize| -> (BTreeSet<i64>, BTreeSet<i64>, usize, usize) {
        let row = target_info.iter().find(|r| r.0 == q && r.1 == n).unwrap();
        (
            row.4.iter().copied().collect(),
            row.3.iter().copied().collect(),
            row.4.len(),
            row.3.len(),
        )
    };

    // n = 2 control (exhaustive q in {2, 3, 5, 7})
    for &q in &[2u8, 3u8, 5u8, 7u8] {
        let (tset, sset, tlen, slen) = get_sets(q, 2);
        let r = if q == 2 {
            run_hyp_f2(2, &tset, &sset)
        } else {
            run_hyp_odd_exhaustive(q, 2, &tset, &sset)
        };
        eprintln!(
            "[done] n=2 hyp q={} smooth={} matched={}/{} ({} ms)",
            q, r.smooth_curves, r.matched_target_traces.len(), tlen, r.elapsed_ms
        );
        results.push((r, tlen, slen));
    }

    // n = 3 hyperelliptic (exhaustive q in {2, 3, 5}, sampled q = 7)
    for &q in &[2u8, 3u8, 5u8, 7u8] {
        let (tset, sset, tlen, slen) = get_sets(q, 3);
        let r = match q {
            2 => run_hyp_f2(3, &tset, &sset),
            3 | 5 => run_hyp_odd_exhaustive(q, 3, &tset, &sset),
            7 => run_hyp_odd_sampled(7, 3, 20261222071, 1_000_000, &tset, &sset),
            _ => unreachable!(),
        };
        eprintln!(
            "[done] n=3 hyp q={} ({}) smooth={} matched={}/{} ({} ms)",
            q, r.mode, r.smooth_curves, r.matched_target_traces.len(), tlen, r.elapsed_ms
        );
        results.push((r, tlen, slen));
    }

    // n = 3 plane quartics (exhaustive q in {2, 3}, sampled q in {5, 7})
    for &q in &[2u8, 3u8, 5u8, 7u8] {
        let (tset, sset, tlen, slen) = get_sets(q, 3);
        let r = match q {
            2 | 3 => run_quartic_exhaustive(q, &tset, &sset),
            5 => run_quartic_sampled(5, 20261222051, 2_000_000, &tset, &sset),
            7 => run_quartic_sampled(7, 20261222072, 1_000_000, &tset, &sset),
            _ => unreachable!(),
        };
        eprintln!(
            "[done] n=3 quartic q={} ({}) smooth={} matched={}/{} ({} ms)",
            q, r.mode, r.smooth_curves, r.matched_target_traces.len(), tlen, r.elapsed_ms
        );
        results.push((r, tlen, slen));
    }

    // Compute union realization fractions for n = 3 and falsifier verdict
    let mut union_fracs = BTreeMap::<u8, (usize, usize, f64)>::new();
    for &q in &[2u8, 3u8, 5u8, 7u8] {
        let (tset, _, tlen, _) = get_sets(q, 3);
        let _ = tset;
        let mut union = BTreeSet::<i64>::new();
        for (r, _, _) in &results {
            if r.n == 3 && r.q == q {
                union.extend(r.matched_target_traces.iter().copied());
            }
        }
        let frac = if tlen == 0 {
            0.0
        } else {
            union.len() as f64 / tlen as f64
        };
        union_fracs.insert(q, (union.len(), tlen, frac));
    }
    let falsifier_triggered = [2u8, 3u8, 5u8]
        .iter()
        .all(|q| union_fracs[q].2 >= 0.10);

    // Emit JSON
    println!("{{");
    println!("  \"experiment_id\": \"WEIL-RESTRICTION-JACOBIAN-CLASS-20261222\",");
    println!("  \"ec_all_targets_verified\": {},", ec_verified_all);
    println!(
        "  \"controls\": {{\"bielliptic_q3_ok\": {}, \"bielliptic_q3\": \"{}\", \"bielliptic_q5_ok\": {}, \"bielliptic_q5\": \"{}\"}},",
        bi3_ok,
        json_esc(&bi3_msg),
        bi5_ok,
        json_esc(&bi5_msg)
    );
    println!("  \"target_sets\": [");
    for (idx, (q, n, all_ord, sub_ord, target, real_cnt)) in target_info.iter().enumerate() {
        let comma = if idx + 1 == target_info.len() { "" } else { "," };
        println!(
            "    {{\"q\": {}, \"n\": {}, \"all_ordinary_count\": {}, \"subfield_ordinary_count\": {}, \"target_count\": {}, \"ec_realized_count\": {}, \"target_traces\": {}, \"subfield_traces\": {}}}{}",
            q,
            n,
            all_ord.len(),
            sub_ord.len(),
            target.len(),
            real_cnt,
            json_vec(target),
            json_vec(sub_ord),
            comma
        );
    }
    println!("  ],");
    println!("  \"census\": [");
    for (idx, (r, tlen, slen)) in results.iter().enumerate() {
        let comma = if idx + 1 == results.len() { "" } else { "," };
        // Print inline with comma
        let frac = if *tlen == 0 {
            0.0
        } else {
            r.matched_target_traces.len() as f64 / *tlen as f64
        };
        let witness_json = match &r.example_witness {
            Some(w) => format!("\"{}\"", json_esc(w)),
            None => "null".to_string(),
        };
        println!(
            "    {{\"q\": {}, \"n\": {}, \"family\": \"{}\", \"mode\": \"{}\", \"trials\": {}, \"smooth_curves\": {}, \"distinct_lpolys\": {}, \"slice_a1_zero_curves\": {}, \"slice_a1_a2_zero_curves\": {}, \"slice_a1_a2_zero_distinct_a3\": {}, \"target_trace_count\": {}, \"matched_target_count\": {}, \"matched_target_fraction\": {:.6}, \"matched_target_traces\": {}, \"subfield_trace_count\": {}, \"matched_subfield_count\": {}, \"matched_subfield_traces\": {}, \"matched_target_curve_count\": {}, \"elapsed_ms\": {}, \"example_witness\": {}}}{}",
            r.q,
            r.n,
            r.family,
            r.mode,
            r.trials,
            r.smooth_curves,
            r.distinct_lpolys,
            r.slice_a1_zero_curves,
            r.slice_a1_a2_zero_curves,
            r.slice_a1_a2_zero_distinct_a3,
            tlen,
            r.matched_target_traces.len(),
            frac,
            json_set(&r.matched_target_traces),
            slen,
            r.matched_subfield_traces.len(),
            json_set(&r.matched_subfield_traces),
            r.matched_target_curve_count,
            r.elapsed_ms,
            witness_json,
            comma
        );
    }
    println!("  ],");
    println!("  \"n3_union\": [");
    for (idx, &q) in [2u8, 3u8, 5u8, 7u8].iter().enumerate() {
        let (matched, total, frac) = union_fracs[&q];
        let comma = if idx + 1 == 4 { "" } else { "," };
        println!(
            "    {{\"q\": {}, \"matched\": {}, \"total\": {}, \"fraction\": {:.6}}}{}",
            q, matched, total, frac, comma
        );
    }
    println!("  ],");
    println!("  \"falsifier_threshold\": 0.10,");
    println!("  \"falsifier_triggered\": {}", falsifier_triggered);
    println!("}}");
}

// ---------------------------------------------------------------------------
// Unit Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    fn is_irreducible_mod(ext: &ExtField) -> bool {
        // Test x^{p^k} != x mod f(x) for all proper divisors k of d, and x^{p^d} == x.
        if ext.d == 1 {
            return true;
        }
        let x = [0, 1, 0, 0];
        let p = ext.p as u32;
        let q = ext.order();
        // Verify multiplicative group order of F_{p^d} via field check:
        // Every non-zero element must have a valid inverse a * a^{q-2} == 1,
        // and for every divisor k < d of d, there must exist a non-zero element with a^{p^k} != a.
        // Even stronger and exact: verify mod poly has no factor of degree <= d/2 by evaluating
        // if d <= 3: no roots in F_p. If d == 4: no roots in F_{p^2}.
        let deg_check = match ext.d {
            2 | 3 => 1,
            4 => 2,
            _ => panic!("unexpected d"),
        };
        let sub = ExtField::new(ext.p, deg_check);
        for a in sub.elements() {
            // Compute a^d - sum_{i=0}^{d-1} red[i] * a^i in sub
            let mut val = pow_ext(&sub, a, ext.d as u8);
            for i in 0..ext.d {
                let term = scale_fp(&sub, pow_ext(&sub, a, i as u8), ext.red[i]);
                val = sub.sub(val, term);
            }
            if sub.is_zero(&val) {
                return false;
            }
        }
        // Check inverse on generator x
        let inv_x = ext.inv(x);
        ext.mul(x, inv_x) == ext.one() && ext.pow(x, q) == x && ext.pow(x, p) != x
    }

    #[test]
    fn test_all_extension_fields_irreducible() {
        for &p in &[2u8, 3u8, 5u8, 7u8] {
            for &d in &[2usize, 3usize, 4usize] {
                let ext = ExtField::new(p, d);
                assert!(
                    is_irreducible_mod(&ext),
                    "ExtField({}, {}) modulus is NOT irreducible!",
                    p,
                    d
                );
            }
        }
    }

    #[test]
    fn test_field_axioms_small() {
        for &p in &[2u8, 3u8, 5u8, 7u8] {
            for &d in &[2usize, 3usize] {
                let ext = ExtField::new(p, d);
                let a = [1 % p, 1 % p, 0, 0];
                let b = [if p > 2 { 2 } else { 1 }, 1 % p, if d == 3 { 1 } else { 0 }, 0];
                let c = [1 % p, 0, if d == 3 { 1 } else { 0 }, 0];
                // Distributivity
                assert_eq!(
                    ext.mul(a, ext.add(b, c)),
                    ext.add(ext.mul(a, b), ext.mul(a, c))
                );
                // Inverse
                if !ext.is_zero(&b) {
                    assert_eq!(ext.mul(b, ext.inv(b)), ext.one());
                }
                // Frobenius fixes F_p
                let fp = ExtField::from_fp(1 % p);
                assert_eq!(ext.frob(fp), fp);
            }
        }
    }

    #[test]
    fn test_klein_and_fermat_quartics() {
        // Klein quartic: X^3 Y + Y^3 Z + Z^3 X = 0
        // Monomials: (3,1,0)=1, (0,3,1)=11, (1,0,3)=9
        let mut klein = [0u8; 15];
        klein[1] = 1;
        klein[9] = 1;
        klein[11] = 1;

        // Smooth over F_2 (in fact famous unique curve of genus 3 over F_2 with 24 points over F_8? Wait: over F_2, N_1=3, N_2=5, N_3=24)
        let ctx2 = QuarticContext::new(2, true);
        let n1 = check_f1(&klein, &ctx2.jets1, 2).expect("Klein quartic smooth over F_2");
        let n2 = check_jets_smooth_and_count(&klein, &ctx2.jets2, &ctx2.ext2)
            .expect("Klein quartic smooth over F_4");
        let n3 = check_jets_smooth_and_count(&klein, &ctx2.jets3, &ctx2.ext3)
            .expect("Klein quartic smooth over F_8");
        assert!(check_quartic_smooth_d4(&klein, 2, ctx2.jets4.as_deref().unwrap(), &ctx2.ext4));
        assert_eq!((n1, n2, n3), (3, 5, 24));

        // Fermat quartic: X^4 + Y^4 + Z^4 = 0 is smooth for odd p (3, 5, 7)
        let mut fermat = [0u8; 15];
        fermat[0] = 1;
        fermat[10] = 1;
        fermat[14] = 1;
        for &p in &[3u8, 5u8] {
            let ctx = QuarticContext::new(p, false);
            assert!(check_f1(&fermat, &ctx.jets1, p).is_some());
            assert!(check_jets_smooth_and_count(&fermat, &ctx.jets2, &ctx.ext2).is_some());
            assert!(check_jets_smooth_and_count(&fermat, &ctx.jets3, &ctx.ext3).is_some());
        }
        // Fermat quartic is singular in char 2: (X+Y+Z)^4
        assert!(check_f1(&fermat, &ctx2.jets1, 2).is_none());
    }

    #[test]
    fn test_bielliptic_positive_control() {
        let (ok3, msg3) = check_bielliptic_control(3);
        assert!(ok3, "q=3 bielliptic failed: {}", msg3);
        let (ok5, msg5) = check_bielliptic_control(5);
        assert!(ok5, "q=5 bielliptic failed: {}", msg5);
    }
}
