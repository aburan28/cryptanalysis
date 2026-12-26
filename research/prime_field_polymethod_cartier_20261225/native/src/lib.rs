#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

// ============================================================================
// 1. PRNG (splitmix64-v1) & Exact Modular / Field Arithmetic
// ============================================================================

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
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        if n <= 1 {
            return;
        }
        for i in (1..n).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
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
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (p as i128, a as i128);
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
        t += p as i128;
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    let witnesses = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'outer: for &a in &witnesses {
        let a_mod = a % n;
        if a_mod == 0 {
            continue;
        }
        let mut x = mod_pow(a_mod, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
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

pub fn build_qr_table(p: u64) -> Vec<i8> {
    let mut leg = vec![-1i8; p as usize];
    leg[0] = 0;
    let half = (p - 1) / 2;
    for y in 1..=half {
        let sq = ((y * y) % p) as usize;
        leg[sq] = 1;
    }
    leg
}

pub fn linear_mod_inv_table(p: u64) -> Vec<u64> {
    let n = p as usize;
    let mut inv = vec![0u64; n];
    inv[1] = 1;
    for i in 2..n {
        let q = p / (i as u64);
        let r = (p % (i as u64)) as usize;
        inv[i] = p - mod_mul(q, inv[r], p);
    }
    inv
}

// ============================================================================
// 2. Elliptic Curve Arithmetic (Short Weierstrass y^2 = x^3 + ax + b)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub subgroup_order: u64,
    pub cofactor: u64,
    pub trace: i64,
    pub j_inv: u64,
    pub family: String,
    pub bits: u32,
    pub gen: Point,
}

impl Curve {
    #[inline]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Double
                    let num = mod_add(
                        mod_mul(3, mod_mul(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = mod_add(y1, y1, self.p);
                    let inv = mod_inv(den, self.p).expect("nonzero 2y");
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = mod_inv(den, self.p).expect("nonzero dx");
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(
                        mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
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

    pub fn eval_rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        mod_add(
            mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
            self.b,
            self.p,
        )
    }

    pub fn all_canonical_points(&self) -> Vec<(u64, u64)> {
        let half = (self.p - 1) / 2;
        let mut out = Vec::with_capacity((self.p / 2) as usize);
        for x in 0..self.p {
            let rhs = self.eval_rhs(x);
            if rhs == 0 {
                continue; // omit 2-torsion for distinct-x canonical bases
            }
            if let Some(y) = tonelli_shanks(rhs, self.p) {
                let yc = if y <= half { y } else { self.p - y };
                out.push((x, yc));
            }
        }
        out
    }

    pub fn first_b_canonical_points(&self, b_dim: usize) -> Vec<(u64, u64)> {
        let half = (self.p - 1) / 2;
        let mut out = Vec::with_capacity(b_dim);
        for x in 0..self.p {
            let rhs = self.eval_rhs(x);
            if rhs == 0 {
                continue;
            }
            if let Some(y) = tonelli_shanks(rhs, self.p) {
                let yc = if y <= half { y } else { self.p - y };
                out.push((x, yc));
                if out.len() == b_dim {
                    break;
                }
            }
        }
        out
    }

    pub fn sample_b_canonical_points(&self, b_dim: usize, rng: &mut SplitMix64) -> Vec<(u64, u64)> {
        let half = (self.p - 1) / 2;
        let mut seen = HashSet::with_capacity(b_dim * 2);
        let mut out = Vec::with_capacity(b_dim);
        while out.len() < b_dim {
            let x = rng.gen_range(self.p);
            if seen.contains(&x) {
                continue;
            }
            let rhs = self.eval_rhs(x);
            if rhs == 0 {
                continue;
            }
            if let Some(y) = tonelli_shanks(rhs, self.p) {
                let yc = if y <= half { y } else { self.p - y };
                seen.insert(x);
                out.push((x, yc));
            }
        }
        out
    }
}

pub fn count_curve_points_fast(p: u64, a: u64, b: u64, qr_table: &[i8]) -> u64 {
    let mut sum: i64 = 1 + (p as i64);
    for x in 0..p {
        let x2 = (x * x) % p;
        let rhs = ((x2 * x) + a * x + b) % p;
        sum += qr_table[rhs as usize] as i64;
    }
    sum as u64
}

pub fn j_invariant(p: u64, a: u64, b: u64) -> Option<u64> {
    let a3 = mod_mul(mod_mul(a, a, p), a, p);
    let b2 = mod_mul(b, b, p);
    let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
    if disc == 0 {
        return None;
    }
    let num = mod_mul(1728 % p, mod_mul(4, a3, p), p);
    let inv = mod_inv(disc, p)?;
    Some(mod_mul(num, inv, p))
}

fn find_subgroup_generator(
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    subgroup_order: u64,
    cofactor: u64,
) -> Point {
    let tmp = Curve {
        p,
        a,
        b,
        order,
        subgroup_order,
        cofactor,
        trace: (p as i64) + 1 - (order as i64),
        j_inv: j_invariant(p, a, b).unwrap_or(0),
        family: String::new(),
        bits: 0,
        gen: Point::Inf,
    };
    for x in 1..p {
        let rhs = tmp.eval_rhs(x);
        if let Some(y) = tonelli_shanks(rhs, p) {
            if y == 0 {
                continue;
            }
            let pt = Point::Aff(x, y);
            let g = tmp.mul(cofactor, pt);
            if g != Point::Inf && tmp.mul(subgroup_order, g) == Point::Inf {
                return g;
            }
        }
    }
    panic!("no subgroup generator found for p={p}, a={a}, b={b}");
}

fn sample_prime_with_mod(
    bits: u32,
    rem_mod: u64,
    rem_val: u64,
    rng: &mut SplitMix64,
    used_primes: &HashSet<u64>,
) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand >= 5
            && (rem_mod == 1 || cand % rem_mod == rem_val)
            && !used_primes.contains(&cand)
            && is_prime_u64(cand)
        {
            return cand;
        }
    }
}

pub fn generate_curve_j0(bits: u32, rng: &mut SplitMix64, used_primes: &mut HashSet<u64>) -> Curve {
    loop {
        let p = sample_prime_with_mod(bits, 3, 1, rng, used_primes);
        let qr = build_qr_table(p);
        for _ in 0..48 {
            let b = 1 + rng.gen_range(p - 1);
            let ord = count_curve_points_fast(p, 0, b, &qr);
            if is_prime_u64(ord) {
                used_primes.insert(p);
                let gen = find_subgroup_generator(p, 0, b, ord, ord, 1);
                return Curve {
                    p,
                    a: 0,
                    b,
                    order: ord,
                    subgroup_order: ord,
                    cofactor: 1,
                    trace: (p as i64) + 1 - (ord as i64),
                    j_inv: 0,
                    family: "j0".to_string(),
                    bits,
                    gen,
                };
            }
        }
    }
}

pub fn generate_curve_j1728(
    bits: u32,
    rng: &mut SplitMix64,
    used_primes: &mut HashSet<u64>,
) -> Curve {
    loop {
        let p = sample_prime_with_mod(bits, 4, 1, rng, used_primes);
        let qr = build_qr_table(p);
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p - 1);
            let ord = count_curve_points_fast(p, a, 0, &qr);
            if ord.is_multiple_of(2) && is_prime_u64(ord / 2) {
                used_primes.insert(p);
                let n = ord / 2;
                let gen = find_subgroup_generator(p, a, 0, ord, n, 2);
                return Curve {
                    p,
                    a,
                    b: 0,
                    order: ord,
                    subgroup_order: n,
                    cofactor: 2,
                    trace: (p as i64) + 1 - (ord as i64),
                    j_inv: 1728 % p,
                    family: "j1728".to_string(),
                    bits,
                    gen,
                };
            }
        }
    }
}

pub fn generate_curve_generic(
    bits: u32,
    trace_stratum: Option<u8>,
    rng: &mut SplitMix64,
    used_primes: &mut HashSet<u64>,
) -> Curve {
    loop {
        let p = sample_prime_with_mod(bits, 1, 0, rng, used_primes);
        let qr = build_qr_table(p);
        let hasse_max = 2.0 * (p as f64).sqrt();
        for _ in 0..160 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let Some(j) = j_invariant(p, a, b) else {
                continue;
            };
            if j == 0 || j == 1728 % p {
                continue;
            }
            let ord = count_curve_points_fast(p, a, b, &qr);
            if !is_prime_u64(ord) {
                continue;
            }
            let tr = (p as i64) + 1 - (ord as i64);
            let rel = (tr.unsigned_abs() as f64) / hasse_max;
            let stratum_ok = match trace_stratum {
                None => true,
                Some(0) => rel < 0.25,
                Some(1) => (0.25..=0.65).contains(&rel),
                Some(_) => rel > 0.65,
            };
            if !stratum_ok {
                continue;
            }
            used_primes.insert(p);
            let gen = find_subgroup_generator(p, a, b, ord, ord, 1);
            return Curve {
                p,
                a,
                b,
                order: ord,
                subgroup_order: ord,
                cofactor: 1,
                trace: tr,
                j_inv: j,
                family: "generic".to_string(),
                bits,
                gen,
            };
        }
    }
}

pub fn generate_curve_supersingular(
    bits: u32,
    rng: &mut SplitMix64,
    used_primes: &mut HashSet<u64>,
) -> Curve {
    let p = sample_prime_with_mod(bits, 4, 3, rng, used_primes);
    used_primes.insert(p);
    let qr = build_qr_table(p);
    let ord = count_curve_points_fast(p, 1, 0, &qr);
    assert_eq!(ord, p + 1, "supersingular y^2 = x^3 + x over p=3 mod 4 must have order p+1");
    Curve {
        p,
        a: 1,
        b: 0,
        order: ord,
        subgroup_order: ord,
        cofactor: 1,
        trace: 0,
        j_inv: 1728 % p,
        family: "supersingular_j1728".to_string(),
        bits,
        gen: Point::Inf,
    }
}

// ============================================================================
// 3. Exact Polynomial Arithmetic over F_p[x] & Modular Linear Algebra
// ============================================================================

pub fn poly_trim(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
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

pub fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let ai = a.get(i).copied().unwrap_or(0);
        let bi = b.get(i).copied().unwrap_or(0);
        *slot = mod_sub(ai, bi, p);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_eval(poly: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in poly.iter().rev() {
        acc = mod_add(mod_mul(acc, x, p), c, p);
    }
    acc
}

pub fn poly_from_roots(roots: &[u64], p: u64) -> Vec<u64> {
    let mut poly = vec![1u64];
    for &r in roots {
        let neg_r = if r == 0 { 0 } else { p - r };
        poly = poly_mul(&poly, &[neg_r, 1], p);
    }
    poly
}

pub fn poly_div_rem(dividend: &[u64], divisor: &[u64], p: u64) -> (Vec<u64>, Vec<u64>) {
    let mut rem = dividend.to_vec();
    poly_trim(&mut rem);
    let mut div = divisor.to_vec();
    poly_trim(&mut div);
    assert!(!div.is_empty(), "division by zero polynomial");
    let d_deg = div.len() - 1;
    let lead_inv = mod_inv(div[d_deg], p).expect("invertible leading coeff");
    if rem.len() < div.len() {
        return (Vec::new(), rem);
    }
    let mut quot = vec![0u64; rem.len() - div.len() + 1];
    while rem.len() >= div.len() {
        let shift = rem.len() - div.len();
        let coeff = mod_mul(*rem.last().unwrap(), lead_inv, p);
        quot[shift] = coeff;
        for (i, &di) in div.iter().enumerate() {
            rem[shift + i] = mod_sub(rem[shift + i], mod_mul(coeff, di, p), p);
        }
        poly_trim(&mut rem);
    }
    poly_trim(&mut quot);
    (quot, rem)
}

/// Exact RREF over F_p returning `(rank, kernel_basis)`.
pub fn gauss_nullspace_fp(rows: &[Vec<u64>], cols: usize, p: u64) -> (usize, Vec<Vec<u64>>) {
    let m = rows.len();
    let mut a = rows.to_vec();
    let mut pivot_cols = Vec::new();
    let mut pivot_row = 0usize;

    for col in 0..cols {
        if pivot_row >= m {
            break;
        }
        let mut sel = None;
        for (r, row) in a.iter().enumerate().skip(pivot_row) {
            if row[col] != 0 {
                sel = Some(r);
                break;
            }
        }
        let Some(r_idx) = sel else {
            continue;
        };
        a.swap(pivot_row, r_idx);
        let inv = mod_inv(a[pivot_row][col], p).expect("pivot nonzero");
        for entry in a[pivot_row].iter_mut().skip(col) {
            *entry = mod_mul(*entry, inv, p);
        }
        let piv_slice: Vec<u64> = a[pivot_row][col..cols].to_vec();
        for (r, row) in a.iter_mut().enumerate() {
            if r == pivot_row {
                continue;
            }
            let factor = row[col];
            if factor == 0 {
                continue;
            }
            for (rc, &pc) in row[col..cols].iter_mut().zip(piv_slice.iter()) {
                let sub = mod_mul(factor, pc, p);
                *rc = mod_sub(*rc, sub, p);
            }
        }
        pivot_cols.push(col);
        pivot_row += 1;
    }

    let rank = pivot_cols.len();
    let pivot_set: HashSet<usize> = pivot_cols.iter().copied().collect();
    let mut basis = Vec::with_capacity(cols - rank);
    for free_col in 0..cols {
        if pivot_set.contains(&free_col) {
            continue;
        }
        let mut vec_k = vec![0u64; cols];
        vec_k[free_col] = 1;
        for (r, &pcol) in pivot_cols.iter().enumerate() {
            let v = a[r][free_col];
            vec_k[pcol] = if v == 0 { 0 } else { p - v };
        }
        basis.push(vec_k);
    }
    (rank, basis)
}

/// Evaluate the canonical pole-order basis of L(m O) at affine point `(x, y)`.
/// Ordering: index 0 -> 1 (order 0); index k >= 1 -> pole order d = k + 1:
///   if d = 2r (even): x^r; if d = 2r + 3 (odd): x^r * y.
pub fn eval_rr_basis(pt: (u64, u64), m: usize, p: u64) -> Vec<u64> {
    let (x, y) = pt;
    let max_x_pow = m / 2 + 1;
    let mut x_pows = vec![1u64; max_x_pow + 1];
    for i in 1..=max_x_pow {
        x_pows[i] = mod_mul(x_pows[i - 1], x, p);
    }
    let mut row = vec![0u64; m];
    if m == 0 {
        return row;
    }
    row[0] = 1;
    for (k, slot) in row.iter_mut().enumerate().skip(1) {
        let d = k + 1;
        if d % 2 == 0 {
            *slot = x_pows[d / 2];
        } else {
            let r = (d - 3) / 2;
            *slot = mod_mul(x_pows[r], y, p);
        }
    }
    row
}

pub fn split_rr_coeffs_to_uv(coeffs: &[u64]) -> (Vec<u64>, Vec<u64>) {
    let m = coeffs.len();
    let mut u = vec![0u64; m / 2 + 1];
    let mut v = vec![0u64; if m >= 3 { (m - 3) / 2 + 1 } else { 0 }];
    if m > 0 {
        u[0] = coeffs[0];
    }
    for (k, &c) in coeffs.iter().enumerate().skip(1) {
        let d = k + 1;
        if d % 2 == 0 {
            u[d / 2] = c;
        } else {
            v[(d - 3) / 2] = c;
        }
    }
    poly_trim(&mut u);
    poly_trim(&mut v);
    (u, v)
}

pub fn eval_rr_fn(u: &[u64], v: &[u64], pt: (u64, u64), p: u64) -> u64 {
    let (x, y) = pt;
    let ux = poly_eval(u, x, p);
    let vx = poly_eval(v, x, p);
    mod_add(ux, mod_mul(y, vx, p), p)
}

pub fn rr_norm_poly(u: &[u64], v: &[u64], curve: &Curve) -> Vec<u64> {
    let p = curve.p;
    let u2 = poly_mul(u, u, p);
    let v2 = poly_mul(v, v, p);
    let f_poly = [curve.b, curve.a, 0, 1];
    let fv2 = poly_mul(&f_poly, &v2, p);
    poly_sub(&u2, &fv2, p)
}

// ============================================================================
// 4. Panel 1(a): Forced-Interpolation Regime (m = B + 1 vs m = B)
// ============================================================================

#[derive(Clone, Debug)]
pub struct ForcedInterpCell {
    pub curve_idx: usize,
    pub bits: u32,
    pub family: String,
    pub p: u64,
    pub n_order: u64,
    pub b_size: usize,
    pub m_forced: usize,
    pub rank_forced: usize,
    pub nullity_forced: usize,
    pub norm_degree: usize,
    pub div_rem_zero: bool,
    pub residual_is_inf: bool,
    pub residual_on_curve: bool,
    pub residual_vanishes: bool,
    pub group_law_verified: bool,
    pub m_eq_b_nullity: usize,
    pub sum_is_inf: bool,
}

pub fn run_forced_interp_cell(
    curve_idx: usize,
    curve: &Curve,
    pts: &[(u64, u64)],
) -> ForcedInterpCell {
    let p = curve.p;
    let b_size = pts.len();
    let m_forced = b_size + 1;

    // Exact sum P_1 + ... + P_B
    let mut sum_pt = Point::Inf;
    for &(x, y) in pts {
        sum_pt = curve.add(sum_pt, Point::Aff(x, y));
    }
    let expected_res = curve.neg(sum_pt);
    let sum_is_inf = sum_pt == Point::Inf;

    // Evaluate B x (B + 1) matrix in L((B+1) O)
    let mat_forced: Vec<Vec<u64>> = pts.iter().map(|&pt| eval_rr_basis(pt, m_forced, p)).collect();
    let (rank_forced, ker_forced) = gauss_nullspace_fp(&mat_forced, m_forced, p);
    let nullity_forced = ker_forced.len();

    let (u, v) = split_rr_coeffs_to_uv(&ker_forced[0]);
    let norm = rr_norm_poly(&u, &v, curve);
    let norm_degree = if norm.is_empty() { 0 } else { norm.len() - 1 };

    let xs: Vec<u64> = pts.iter().map(|&(x, _)| x).collect();
    let q_a = poly_from_roots(&xs, p);
    let (quot, rem) = poly_div_rem(&norm, &q_a, p);
    let div_rem_zero = rem.is_empty();

    let (residual_is_inf, residual_on_curve, residual_vanishes, group_law_verified) =
        if quot.len() == 1 {
            // Degree B norm -> residual zero is O (sum_pt == O)
            let ok = expected_res == Point::Inf;
            (true, true, true, ok)
        } else if quot.len() == 2 {
            // Linear quotient c0 + c1*x -> root x_R = -c0 / c1
            let x_r = mod_mul(
                if quot[0] == 0 { 0 } else { p - quot[0] },
                mod_inv(quot[1], p).expect("nonzero c1"),
                p,
            );
            let ux = poly_eval(&u, x_r, p);
            let vx = poly_eval(&v, x_r, p);
            let y_r = if vx != 0 {
                mod_mul(if ux == 0 { 0 } else { p - ux }, mod_inv(vx, p).unwrap(), p)
            } else {
                0
            };
            let r_pt = Point::Aff(x_r, y_r);
            let on_c = curve.is_on_curve(r_pt);
            let van = eval_rr_fn(&u, &v, (x_r, y_r), p) == 0;
            let grp = curve.add(sum_pt, r_pt) == Point::Inf && r_pt == expected_res;
            (false, on_c, van, grp)
        } else {
            (false, false, false, false)
        };

    // Also test m = B (must have nullity 0 iff sum_pt != Inf, 1 iff sum_pt == Inf)
    let mat_b: Vec<Vec<u64>> = pts.iter().map(|&pt| eval_rr_basis(pt, b_size, p)).collect();
    let (_, ker_b) = gauss_nullspace_fp(&mat_b, b_size, p);
    let m_eq_b_nullity = ker_b.len();

    ForcedInterpCell {
        curve_idx,
        bits: curve.bits,
        family: curve.family.clone(),
        p,
        n_order: curve.subgroup_order,
        b_size,
        m_forced,
        rank_forced,
        nullity_forced,
        norm_degree,
        div_rem_zero,
        residual_is_inf,
        residual_on_curve,
        residual_vanishes,
        group_law_verified,
        m_eq_b_nullity,
        sum_is_inf,
    }
}

// ============================================================================
// 5. Panel 1(b): Small-m Complete-Splitting Locus (m in {3, 4, 5})
// ============================================================================

pub fn binom_f64(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    let k = k.min(n - k);
    let mut res = 1.0f64;
    for i in 1..=k {
        res = res * ((n - k + i) as f64) / (i as f64);
    }
    res
}

pub fn proj_space_size_f64(p: u64, m: usize) -> f64 {
    let pf = p as f64;
    let mut acc = 0.0f64;
    let mut cur = 1.0f64;
    for _ in 0..m {
        acc += cur;
        cur *= pf;
    }
    acc
}

/// Exact count of unordered m-subsets of `pts` summing to O on `curve`,
/// returning `(count, up_to_max_witnesses)` for m in {3, 4, 5}.
pub fn count_zero_sum_subsets(
    curve: &Curve,
    pts: &[(u64, u64)],
    m: usize,
    max_witnesses: usize,
) -> (u64, Vec<Vec<usize>>) {
    let b = pts.len();
    let mut witnesses: Vec<Vec<usize>> = Vec::new();
    match m {
        3 => {
            let mut idx_map: HashMap<Point, usize> = HashMap::with_capacity(b * 2);
            for (i, &(x, y)) in pts.iter().enumerate() {
                idx_map.insert(Point::Aff(x, y), i);
            }
            let mut count = 0u64;
            for (i, &(xi, yi)) in pts.iter().enumerate() {
                let pi = Point::Aff(xi, yi);
                for (j, &(xj, yj)) in pts.iter().enumerate().skip(i + 1) {
                    let pj = Point::Aff(xj, yj);
                    let target = curve.neg(curve.add(pi, pj));
                    if let Some(&k) = idx_map.get(&target) {
                        if k > j {
                            count += 1;
                            if witnesses.len() < max_witnesses {
                                witnesses.push(vec![i, j, k]);
                            }
                        }
                    }
                }
            }
            (count, witnesses)
        }
        4 => {
            let mut pair_map: HashMap<Point, Vec<(usize, usize)>> =
                HashMap::with_capacity(b * b / 2);
            for (i, &(xi, yi)) in pts.iter().enumerate() {
                let pi = Point::Aff(xi, yi);
                for (j, &(xj, yj)) in pts.iter().enumerate().skip(i + 1) {
                    let s = curve.add(pi, Point::Aff(xj, yj));
                    pair_map.entry(s).or_default().push((i, j));
                }
            }
            for vec_p in pair_map.values_mut() {
                vec_p.sort_unstable_by_key(|&(_, j)| j);
            }
            let mut count = 0u64;
            for (k, &(xk, yk)) in pts.iter().enumerate() {
                let pk = Point::Aff(xk, yk);
                for (l, &(xl, yl)) in pts.iter().enumerate().skip(k + 1) {
                    let target = curve.neg(curve.add(pk, Point::Aff(xl, yl)));
                    if let Some(pairs) = pair_map.get(&target) {
                        let valid = pairs.partition_point(|&(_, j)| j < k);
                        count += valid as u64;
                        if witnesses.len() < max_witnesses && valid > 0 {
                            for &(i, j) in &pairs[..valid] {
                                if witnesses.len() >= max_witnesses {
                                    break;
                                }
                                witnesses.push(vec![i, j, k, l]);
                            }
                        }
                    }
                }
            }
            (count, witnesses)
        }
        5 => {
            let mut pair_map: HashMap<Point, Vec<(usize, usize)>> =
                HashMap::with_capacity(b * b / 2);
            for (a, &(xa, ya)) in pts.iter().enumerate() {
                let pa = Point::Aff(xa, ya);
                for (c, &(xc, yc)) in pts.iter().enumerate().skip(a + 1) {
                    let s = curve.add(pa, Point::Aff(xc, yc));
                    pair_map.entry(s).or_default().push((a, c));
                }
            }
            for vec_p in pair_map.values_mut() {
                vec_p.sort_unstable_by_key(|&(a, _)| a);
            }
            let mut count = 0u64;
            for (i, &(xi, yi)) in pts.iter().enumerate() {
                let pi = Point::Aff(xi, yi);
                for (j, &(xj, yj)) in pts.iter().enumerate().skip(i + 1) {
                    let pij = curve.add(pi, Point::Aff(xj, yj));
                    for (k, &(xk, yk)) in pts.iter().enumerate().skip(j + 1) {
                        let pijk = curve.add(pij, Point::Aff(xk, yk));
                        let target = curve.neg(pijk);
                        if let Some(pairs) = pair_map.get(&target) {
                            let start = pairs.partition_point(|&(a, _)| a <= k);
                            let valid = pairs.len() - start;
                            count += valid as u64;
                            if witnesses.len() < max_witnesses && valid > 0 {
                                for &(a, c) in &pairs[start..] {
                                    if witnesses.len() >= max_witnesses {
                                        break;
                                    }
                                    witnesses.push(vec![i, j, k, a, c]);
                                }
                            }
                        }
                    }
                }
            }
            (count, witnesses)
        }
        _ => panic!("unsupported m={m}"),
    }
}

/// Verify that a zero-sum m-tuple `idxs` with distinct x-coordinates defines a unique
/// projective function `[f] in P(L(m O))` whose norm polynomial divides exactly by
/// `prod_{P in S} (x - x(P))` with degree `m`.
pub fn verify_splitting_witness(curve: &Curve, pts: &[(u64, u64)], idxs: &[usize]) -> bool {
    let p = curve.p;
    let m = idxs.len();
    let sub_pts: Vec<(u64, u64)> = idxs.iter().map(|&i| pts[i]).collect();
    // Check distinct x-coordinates
    let xs: Vec<u64> = sub_pts.iter().map(|&(x, _)| x).collect();
    let x_set: HashSet<u64> = xs.iter().copied().collect();
    if x_set.len() != m {
        // Contains an opposite pair {Q, -Q}; verify group sum == O directly
        let mut s = Point::Inf;
        for &(x, y) in &sub_pts {
            s = curve.add(s, Point::Aff(x, y));
        }
        return s == Point::Inf;
    }
    let mat: Vec<Vec<u64>> = sub_pts.iter().map(|&pt| eval_rr_basis(pt, m, p)).collect();
    let (_, ker) = gauss_nullspace_fp(&mat, m, p);
    if ker.len() != 1 {
        return false;
    }
    let (u, v) = split_rr_coeffs_to_uv(&ker[0]);
    for &pt in &sub_pts {
        if eval_rr_fn(&u, &v, pt, p) != 0 {
            return false;
        }
    }
    let norm = rr_norm_poly(&u, &v, curve);
    let q_s = poly_from_roots(&xs, p);
    let (quot, rem) = poly_div_rem(&norm, &q_s, p);
    rem.is_empty() && quot.len() == 1 && quot[0] != 0
}

/// Direct random projective sampling of `samples` functions `[f] in P(L(m O))`
/// (exact pole order m stratum), returning how many vanish on >= m points of `pts`.
pub fn sample_proj_splitting_hits(
    curve: &Curve,
    pts: &[(u64, u64)],
    m: usize,
    samples: usize,
    rng: &mut SplitMix64,
) -> u64 {
    let p = curve.p;
    let basis_rows: Vec<Vec<u64>> = pts.iter().map(|&pt| eval_rr_basis(pt, m, p)).collect();
    let mut hits = 0u64;
    let mut coeffs = vec![0u64; m];
    for _ in 0..samples {
        for slot in coeffs.iter_mut().take(m - 1) {
            *slot = rng.gen_range(p);
        }
        coeffs[m - 1] = 1; // monic top pole-order stratum
        let mut zeros = 0usize;
        for row in &basis_rows {
            let mut val = 0u64;
            for (c, r) in coeffs.iter().zip(row.iter()) {
                val = mod_add(val, mod_mul(*c, *r, p), p);
            }
            if val == 0 {
                zeros += 1;
                if zeros >= m {
                    break;
                }
            }
        }
        if zeros >= m {
            hits += 1;
        }
    }
    hits
}

pub fn build_planted_collinear_bundle(curve: &Curve, b_size: usize) -> Vec<(u64, u64)> {
    assert!(b_size.is_multiple_of(2), "planted symmetric AP requires even B");
    let half = b_size / 2;
    let mut pts = Vec::with_capacity(b_size);
    let mut cur = Point::Inf;
    for _ in 1..=half {
        cur = curve.add(cur, curve.gen);
        if let Point::Aff(x, y) = cur {
            pts.push((x, y));
            pts.push((x, curve.p - y));
        }
    }
    pts
}

#[derive(Clone, Debug)]
pub struct SplittingCell {
    pub curve_idx: usize,
    pub bits: u32,
    pub family: String,
    pub p: u64,
    pub n_order: u64,
    pub m_deg: usize,
    pub b_size: usize,
    pub n_split_natural: u64,
    pub expected_n_order: f64,
    pub expected_p_heuristic: f64,
    pub proj_space_size: f64,
    pub empirical_density: f64,
    pub heuristic_density_pm: f64,
    pub z_score_natural: f64,
    pub witnesses_checked: usize,
    pub witnesses_verified: usize,
    pub proj_sample_hits: u64,
    pub n_split_planted: u64,
    pub planted_excess_ratio: f64,
    pub planted_witnesses_verified: usize,
}

// ============================================================================
// 6. Panel 1(c): Guth-Katz / Szemeredi-Trotter Algebraic Incidence Partitioning
// ============================================================================

#[derive(Clone, Debug)]
pub struct BivariatePoly {
    pub deg: usize,
    /// Terms `(i, j, coeff)` with `i + j <= deg`.
    pub terms: Vec<(usize, usize, u64)>,
}

impl BivariatePoly {
    pub fn random(deg: usize, p: u64, rng: &mut SplitMix64) -> Self {
        let mut terms = Vec::new();
        for i in 0..=deg {
            for j in 0..=(deg - i) {
                let c = rng.gen_range(p);
                if c != 0 {
                    terms.push((i, j, c));
                }
            }
        }
        // Ensure non-constant top-degree term
        let top_c = 1 + rng.gen_range(p - 1);
        terms.push((deg, 0, top_c));
        Self { deg, terms }
    }

    pub fn eval(&self, x: u64, y: u64, p: u64) -> u64 {
        let mut xp = [1u64; 6];
        let mut yp = [1u64; 6];
        for k in 1..=self.deg {
            xp[k] = mod_mul(xp[k - 1], x, p);
            yp[k] = mod_mul(yp[k - 1], y, p);
        }
        let mut acc = 0u64;
        for &(i, j, c) in &self.terms {
            let term = mod_mul(c, mod_mul(xp[i], yp[j], p), p);
            acc = mod_add(acc, term, p);
        }
        acc
    }
}

/// Exact structured degree-d algebraic curve family `h_{d, delta}(X, Y) = 0`:
///   d = 2: 2Y - X^2 - delta^2 = 0
///   d = 3: 4Y - X^3 - 3*delta^2*X = 0
///   d = 4: 8Y - X^4 - 6*delta^2*X^2 - delta^4 = 0
pub fn eval_struct_incidence_curve(deg: usize, delta: u64, x: u64, y: u64, p: u64) -> u64 {
    let d2 = mod_mul(delta, delta, p);
    let x2 = mod_mul(x, x, p);
    match deg {
        2 => {
            let lhs = mod_mul(2, y, p);
            let rhs = mod_add(x2, d2, p);
            mod_sub(lhs, rhs, p)
        }
        3 => {
            let lhs = mod_mul(4, y, p);
            let x3 = mod_mul(x2, x, p);
            let t2 = mod_mul(mod_mul(3, d2, p), x, p);
            mod_sub(lhs, mod_add(x3, t2, p), p)
        }
        4 => {
            let lhs = mod_mul(8, y, p);
            let x4 = mod_mul(x2, x2, p);
            let d4 = mod_mul(d2, d2, p);
            let t2 = mod_mul(mod_mul(6, d2, p), x2, p);
            mod_sub(lhs, mod_add(mod_add(x4, t2, p), d4, p), p)
        }
        _ => panic!("unsupported degree {deg}"),
    }
}

type PointVec = Vec<(u64, u64)>;

fn partition_by_curve(
    pts: &[(u64, u64)],
    g: &BivariatePoly,
    p: u64,
    qr_table: &[i8],
) -> (PointVec, PointVec) {
    let mut c_pos = Vec::new();
    let mut c_neg = Vec::new();
    for &(x, y) in pts {
        let v = g.eval(x, y, p);
        let leg = qr_table[v as usize];
        if leg >= 0 {
            c_pos.push((x, y));
        } else {
            c_neg.push((x, y));
        }
    }
    (c_pos, c_neg)
}

fn elliptic_cell_sums_and_energy(curve: &Curve, cell: &[(u64, u64)]) -> (Vec<(u64, u64)>, u64) {
    let n = cell.len();
    let mut sums = Vec::with_capacity(n * n / 2);
    let mut mults: HashMap<Point, u64> = HashMap::with_capacity(n * n / 2);
    for i in 0..n {
        let pi = Point::Aff(cell[i].0, cell[i].1);
        for &(xj, yj) in cell.iter().skip(i + 1) {
            let s = curve.add(pi, Point::Aff(xj, yj));
            *mults.entry(s).or_insert(0) += 1;
            if let Point::Aff(sx, sy) = s {
                sums.push((sx, sy));
            }
        }
    }
    let mut collisions = 0u64;
    for &c in mults.values() {
        if c >= 2 {
            collisions += c * (c - 1) / 2;
        }
    }
    (sums, collisions)
}

fn count_incidences(
    sums: &[(u64, u64)],
    deg: usize,
    n_struct: usize,
    rand_curves: &[BivariatePoly],
    p: u64,
) -> (u64, u64) {
    let mut inc_struct = 0u64;
    let mut inc_rand = 0u64;
    for &(x, y) in sums {
        for delta in 1..=(n_struct as u64) {
            if eval_struct_incidence_curve(deg, delta, x, y, p) == 0 {
                inc_struct += 1;
            }
        }
        for h in rand_curves {
            if h.eval(x, y, p) == 0 {
                inc_rand += 1;
            }
        }
    }
    (inc_struct, inc_rand)
}

#[derive(Clone, Debug)]
pub struct GuthKatzCell {
    pub curve_idx: usize,
    pub bits: u32,
    pub family: String,
    pub p: u64,
    pub degree: usize,
    pub interval_sum_count: usize,
    pub interval_inc_struct: u64,
    pub interval_inc_rand: u64,
    pub interval_collisions: u64,
    pub random_sum_count: usize,
    pub random_inc_struct: u64,
    pub random_inc_rand: u64,
    pub random_collisions: u64,
    pub expected_inc_interval: f64,
    pub expected_inc_random: f64,
    pub pos_ctrl_sum_count: usize,
    pub pos_ctrl_inc_struct: u64,
    pub pos_ctrl_expected: f64,
    pub pos_ctrl_excess_ratio: f64,
}

#[allow(clippy::too_many_arguments)]
pub fn run_guth_katz_cell(
    curve_idx: usize,
    curve: &Curve,
    qr_table: &[i8],
    interval_pts: &[(u64, u64)],
    random_pts: &[(u64, u64)],
    degree: usize,
    n_struct: usize,
    n_rand: usize,
    rng_part: &mut SplitMix64,
    rng_curves: &mut SplitMix64,
) -> GuthKatzCell {
    let p = curve.p;
    let g_part = BivariatePoly::random(degree, p, rng_part);
    let rand_curves: Vec<BivariatePoly> = (0..n_rand)
        .map(|_| BivariatePoly::random(degree, p, rng_curves))
        .collect();

    let (int_pos, int_neg) = partition_by_curve(interval_pts, &g_part, p, qr_table);
    let (mut int_sums, mut int_coll) = elliptic_cell_sums_and_energy(curve, &int_pos);
    let (int_sums_neg, int_coll_neg) = elliptic_cell_sums_and_energy(curve, &int_neg);
    int_sums.extend(int_sums_neg);
    int_coll += int_coll_neg;
    let (interval_inc_struct, interval_inc_rand) =
        count_incidences(&int_sums, degree, n_struct, &rand_curves, p);

    let (rnd_pos, rnd_neg) = partition_by_curve(random_pts, &g_part, p, qr_table);
    let (mut rnd_sums, mut rnd_coll) = elliptic_cell_sums_and_energy(curve, &rnd_pos);
    let (rnd_sums_neg, rnd_coll_neg) = elliptic_cell_sums_and_energy(curve, &rnd_neg);
    rnd_sums.extend(rnd_sums_neg);
    rnd_coll += rnd_coll_neg;
    let (random_inc_struct, random_inc_rand) =
        count_incidences(&rnd_sums, degree, n_struct, &rand_curves, p);

    // Positive control: parabolic/cubic/quartic family A_pos = {(t, t^d mod p) : 1 <= t <= B}
    // partitioned through the exact same g_part curve, with affine vector sums in F_p^2.
    let b_size = interval_pts.len();
    let pos_pts: Vec<(u64, u64)> = (1..=(b_size as u64))
        .map(|t| (t % p, mod_pow(t, degree as u64, p)))
        .collect();
    let (pos_c1, pos_c2) = partition_by_curve(&pos_pts, &g_part, p, qr_table);
    let mut pos_sums = Vec::new();
    for cell in [&pos_c1, &pos_c2] {
        for i in 0..cell.len() {
            for j in (i + 1)..cell.len() {
                pos_sums.push((
                    mod_add(cell[i].0, cell[j].0, p),
                    mod_add(cell[i].1, cell[j].1, p),
                ));
            }
        }
    }
    let (pos_ctrl_inc_struct, _) = count_incidences(&pos_sums, degree, n_struct, &[], p);
    let pos_ctrl_expected = (pos_sums.len() as f64) * (n_struct as f64) / (p as f64);
    let pos_ctrl_excess_ratio = (pos_ctrl_inc_struct as f64) / pos_ctrl_expected.max(1e-12);

    let total_curves = (n_struct + n_rand) as f64;
    GuthKatzCell {
        curve_idx,
        bits: curve.bits,
        family: curve.family.clone(),
        p,
        degree,
        interval_sum_count: int_sums.len(),
        interval_inc_struct,
        interval_inc_rand,
        interval_collisions: int_coll,
        random_sum_count: rnd_sums.len(),
        random_inc_struct,
        random_inc_rand,
        random_collisions: rnd_coll,
        expected_inc_interval: (int_sums.len() as f64) * total_curves / (p as f64),
        expected_inc_random: (rnd_sums.len() as f64) * total_curves / (p as f64),
        pos_ctrl_sum_count: pos_sums.len(),
        pos_ctrl_inc_struct,
        pos_ctrl_expected,
        pos_ctrl_excess_ratio,
    }
}

// ============================================================================
// 7. Panel 2: Exact O(p) Hasse-Witt / Cartier-Manin Operator & MI Audit
// ============================================================================

/// Compute exact coefficients `c_0, c_1, ..., c_{p-1}` of
/// `F(x) = (x^3 + a x + b)^{(p-1)/2} mod p` in O(p) time.
pub fn hasse_witt_coeffs(p: u64, a: u64, b: u64) -> Vec<u64> {
    let m = (p - 1) / 2;
    let inv = linear_mod_inv_table(p);
    let mut c = vec![0u64; p as usize];

    if b.is_multiple_of(p) {
        // (x^3 + a x)^m = sum_{j=0}^m binom(m, j) * a^{m-j} * x^{m + 2j}
        let a = a % p;
        let mut binom = 1u64;
        let max_j = (p - 1 - m) / 2; // = m / 2
        // Precompute powers of a from a^{m - max_j} up to a^m
        let mut a_pow = mod_pow(a, m, p);
        let a_inv = if a != 0 { mod_inv(a, p).unwrap() } else { 0 };
        for j in 0..=max_j {
            let deg = (m + 2 * j) as usize;
            if deg < p as usize {
                c[deg] = mod_mul(binom, a_pow, p);
            }
            if j < max_j {
                binom = mod_mul(mod_mul(binom, m - j, p), inv[(j + 1) as usize], p);
                a_pow = mod_mul(a_pow, a_inv, p);
            }
        }
        return c;
    }

    // General O(p) logarithmic-derivative recurrence:
    // B * n * c_n = A * (m - n + 1) * c_{n-1} + (3m - n + 3) * c_{n-3} (mod p)
    let a = a % p;
    let b = b % p;
    let b_inv = mod_inv(b, p).expect("b != 0");
    c[0] = mod_pow(b, m, p);
    for n in 1..(p as usize) {
        let nu = n as u64;
        let mut rhs = 0u64;
        if a != 0 {
            let k1 = (m + 1 + p - nu) % p;
            rhs = mod_add(rhs, mod_mul(mod_mul(a, k1, p), c[n - 1], p), p);
        }
        if n >= 3 {
            let k3 = (3 * m + 3 - nu) % p;
            rhs = mod_add(rhs, mod_mul(k3, c[n - 3], p), p);
        }
        c[n] = mod_mul(rhs, mod_mul(b_inv, inv[n], p), p);
    }
    c
}

/// Fast exact Horner evaluation of `sum_{j=0}^{p-1} c_j * x^j mod p` for `p < 2^31`.
#[inline]
pub fn fast_horner_mod(coeffs: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &cj in coeffs.iter().rev() {
        acc = (acc * x + cj) % p;
    }
    acc
}

/// Exact discrete mutual information in bits (log2).
pub fn mutual_information_bits(xs: &[usize], nx: usize, ys: &[usize], ny: usize) -> f64 {
    let n = xs.len();
    debug_assert_eq!(n, ys.len());
    if n == 0 {
        return 0.0;
    }
    let mut joint = vec![0usize; nx * ny];
    let mut px = vec![0usize; nx];
    let mut py = vec![0usize; ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * ny + y] += 1;
        px[x] += 1;
        py[y] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0f64;
    for i in 0..nx {
        if px[i] == 0 {
            continue;
        }
        for j in 0..ny {
            let c = joint[i * ny + j];
            if c == 0 {
                continue;
            }
            let pxy = (c as f64) / nf;
            let p_x = (px[i] as f64) / nf;
            let p_y = (py[j] as f64) / nf;
            mi += pxy * (pxy / (p_x * p_y)).log2();
        }
    }
    mi.max(0.0)
}

pub fn mi_with_perm_null(
    xs: &[usize],
    nx: usize,
    ys: &[usize],
    ny: usize,
    replicates: usize,
    rng: &mut SplitMix64,
) -> (f64, f64, f64, f64) {
    let obs = mutual_information_bits(xs, nx, ys, ny);
    let mut perm_ys = ys.to_vec();
    let mut vals = Vec::with_capacity(replicates);
    for _ in 0..replicates {
        rng.shuffle(&mut perm_ys);
        vals.push(mutual_information_bits(xs, nx, &perm_ys, ny));
    }
    let mean = vals.iter().sum::<f64>() / (replicates as f64);
    let var = vals.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / (replicates as f64);
    let std = var.sqrt().max(1e-12);
    let z = (obs - mean) / std;
    (obs, mean, std, z)
}

// ============================================================================
// 8. Matched W = 16 Cycle-Free Pollard Rho (Teske 16-adding + Brent)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub steps: u64,
    pub restarts: u32,
    pub verified: bool,
}

pub fn solve_pollard_rho_w16(
    curve: &Curve,
    target_q: Point,
    rng: &mut SplitMix64,
) -> RhoSolveResult {
    let n = curve.subgroup_order;
    let p_gen = curve.gen;
    let w = 16usize;
    let mut total_steps = 0u64;
    let mut restarts = 0u32;

    loop {
        let mut add_a = [0u64; 16];
        let mut add_b = [0u64; 16];
        let mut add_pt = [Point::Inf; 16];
        for i in 0..w {
            let a = 1 + rng.gen_range(n - 1);
            let b = 1 + rng.gen_range(n - 1);
            let pt = curve.add(curve.mul(a, p_gen), curve.mul(b, target_q));
            add_a[i] = a;
            add_b[i] = b;
            add_pt[i] = pt;
        }

        let step = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0usize,
                Point::Aff(x, y) => {
                    let h = x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ y.wrapping_mul(0xbf58_476d_1ce4_e5b9);
                    ((h >> 32) ^ h) as usize & 15
                }
            };
            let next_pt = curve.add(pt, add_pt[idx]);
            let next_a = mod_add(a, add_a[idx], n);
            let next_b = mod_add(b, add_b[idx], n);
            (next_pt, next_a, next_b)
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.mul(a0, p_gen), curve.mul(b0, target_q));

        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tort_p, mut tort_a, mut tort_b) = (p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = step(p0, a0, b0);
        total_steps += 1;

        while tort_p != hare_p {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let nxt = step(hare_p, hare_a, hare_b);
            hare_p = nxt.0;
            hare_a = nxt.1;
            hare_b = nxt.2;
            lam += 1;
            total_steps += 1;
        }

        let db = mod_sub(hare_b, tort_b, n);
        if db != 0 {
            let da = mod_sub(tort_a, hare_a, n);
            if let Some(inv_db) = mod_inv(db, n) {
                let x_rec = mod_mul(da, inv_db, n);
                let ok = curve.mul(x_rec, p_gen) == target_q;
                return RhoSolveResult {
                    steps: total_steps,
                    restarts,
                    verified: ok,
                };
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// 9. Correlation Statistics (Pearson r, Spearman rho, Permutation Z)
// ============================================================================

pub fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0f64;
    let mut dx2 = 0.0f64;
    let mut dy2 = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    let den = (dx2 * dy2).sqrt();
    if den <= 1e-15 { 0.0 } else { num / den }
}

pub fn rank_transform(xs: &[f64]) -> Vec<f64> {
    let n = xs.len();
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| xs[a].total_cmp(&xs[b]));
    let mut ranks = vec![0.0f64; n];
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && (xs[idx[j]] - xs[idx[i]]).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + j - 1) as f64) + 1.0;
        for k in i..j {
            ranks[idx[k]] = avg_rank;
        }
        i = j;
    }
    ranks
}

pub fn spearman_rho(xs: &[f64], ys: &[f64]) -> f64 {
    let rx = rank_transform(xs);
    let ry = rank_transform(ys);
    pearson_r(&rx, &ry)
}

pub fn corr_perm_z(xs: &[f64], ys: &[f64], reps: usize, rng: &mut SplitMix64) -> (f64, f64, f64) {
    let r_obs = pearson_r(xs, ys);
    let sp_obs = spearman_rho(xs, ys);
    let mut py = ys.to_vec();
    let mut vals = Vec::with_capacity(reps);
    for _ in 0..reps {
        rng.shuffle(&mut py);
        vals.push(pearson_r(xs, &py));
    }
    let mean = vals.iter().sum::<f64>() / (reps as f64);
    let var = vals.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / (reps as f64);
    let z = (r_obs - mean) / var.sqrt().max(1e-12);
    (r_obs, sp_obs, z)
}

// ============================================================================
// 10. Unit Tests (Exact Algebraic Cross-Checks)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    fn naive_hasse_witt_poly(p: u64, a: u64, b: u64) -> Vec<u64> {
        // Compute (x^3 + a x + b)^((p-1)/2) mod x^p by direct binary polynomial exponentiation
        let mut base = vec![b % p, a % p, 0, 1];
        poly_trim(&mut base);
        let mut res = vec![1u64];
        let mut exp = (p - 1) / 2;
        let trunc = |v: &mut Vec<u64>| {
            if v.len() > p as usize {
                v.truncate(p as usize);
            }
            poly_trim(v);
        };
        while exp > 0 {
            if exp & 1 == 1 {
                res = poly_mul(&res, &base, p);
                trunc(&mut res);
            }
            base = poly_mul(&base, &base, p);
            trunc(&mut base);
            exp >>= 1;
        }
        res.resize(p as usize, 0);
        res
    }

    #[test]
    fn test_hasse_witt_recurrence_matches_naive_poly_power() {
        for &p in &[5u64, 7, 11, 13, 17, 23, 31, 61, 97, 101] {
            let qr = build_qr_table(p);
            for &(a, b) in &[(1, 1), (2, 3), (0, 2), (1, 0), (3, 0), (p - 1, p - 2)] {
                if j_invariant(p, a, b).is_none() {
                    continue;
                }
                let fast = hasse_witt_coeffs(p, a, b);
                let naive = naive_hasse_witt_poly(p, a, b);
                assert_eq!(fast, naive, "coeff mismatch at p={p}, a={a}, b={b}");
                let ord = count_curve_points_fast(p, a, b, &qr);
                let tr = ((p as i64) + 1 - (ord as i64)).rem_euclid(p as i64) as u64;
                assert_eq!(fast[(p - 1) as usize], tr, "Hasse-Witt != trace at p={p}, a={a}, b={b}");
            }
        }
    }

    #[test]
    fn test_supersingular_j1728_vanishes() {
        for &p in &[7u64, 11, 19, 23, 31, 43, 67, 103, 251] {
            let c = hasse_witt_coeffs(p, 1, 0);
            assert_eq!(c[(p - 1) as usize], 0);
        }
    }

    #[test]
    fn test_forced_interpolation_exact_residual_and_planted_sum_zero() {
        let mut rng = SplitMix64::new(1234567);
        let mut used = HashSet::new();
        let curve = generate_curve_generic(12, None, &mut rng, &mut used);
        let pts = curve.sample_b_canonical_points(16, &mut rng);
        let cell = run_forced_interp_cell(0, &curve, &pts);
        assert_eq!(cell.rank_forced, 16);
        assert_eq!(cell.nullity_forced, 1);
        assert!(cell.div_rem_zero);
        assert!(cell.group_law_verified);
        assert!(cell.residual_on_curve);
        assert!(cell.residual_vanishes);
        if !cell.sum_is_inf {
            assert_eq!(cell.m_eq_b_nullity, 0);
        }

        // Planted zero-sum B-subset: m = B must give nullity 1
        let mut pts15 = curve.sample_b_canonical_points(15, &mut rng);
        let mut s = Point::Inf;
        for &(x, y) in &pts15 {
            s = curve.add(s, Point::Aff(x, y));
        }
        if let Point::Aff(rx, ry) = curve.neg(s) {
            if !pts15.iter().any(|&(x, _)| x == rx) {
                pts15.push((rx, ry));
                let cell_z = run_forced_interp_cell(0, &curve, &pts15);
                assert!(cell_z.sum_is_inf);
                assert_eq!(cell_z.m_eq_b_nullity, 1);
                assert!(cell_z.residual_is_inf);
                assert!(cell_z.group_law_verified);
            }
        }
    }

    #[test]
    fn test_exhaustive_proj_enumeration_matches_abel_jacobi_m3() {
        // Exhaustively enumerate ALL p^2 + p + 1 projective lines in P(L(3 O)) on a small prime p=61
        let p = 61u64;
        let qr = build_qr_table(p);
        let mut curve = None;
        for b in 1..p {
            let ord = count_curve_points_fast(p, 1, b, &qr);
            if j_invariant(p, 1, b).is_some() && is_prime_u64(ord) {
                let gen = find_subgroup_generator(p, 1, b, ord, ord, 1);
                curve = Some(Curve {
                    p,
                    a: 1,
                    b,
                    order: ord,
                    subgroup_order: ord,
                    cofactor: 1,
                    trace: (p as i64) + 1 - (ord as i64),
                    j_inv: j_invariant(p, 1, b).unwrap(),
                    family: "generic".to_string(),
                    bits: 6,
                    gen,
                });
                break;
            }
        }
        let curve = curve.expect("found 6-bit prime-order curve");
        let pts = curve.first_b_canonical_points(18);
        let (aj_count, witnesses) = count_zero_sum_subsets(&curve, &pts, 3, 16);
        for w in &witnesses {
            assert!(verify_splitting_witness(&curve, &pts, w));
        }

        // Direct exhaustive enumeration over all [c0 : c1 : c2] in P^2(F_p)
        let mut enum_count = 0u64;
        // Stratum 1: c2 = 1
        for c0 in 0..p {
            for c1 in 0..p {
                let mut z = 0usize;
                for &(x, y) in &pts {
                    if (c0 + c1 * x + y) % p == 0 {
                        z += 1;
                    }
                }
                if z == 3 {
                    enum_count += 1;
                }
            }
        }
        // Stratum 2: c2 = 0, c1 = 1 (vertical lines x + c0 = 0; max 1 pt in canonical y <= (p-1)/2)
        // Stratum 3: c2 = 0, c1 = 0, c0 = 1 (no zeros)
        assert_eq!(enum_count, aj_count, "exhaustive P(L(3 O)) count must equal Abel-Jacobi count");
    }

    #[test]
    fn test_parabolic_cubic_quartic_identities() {
        let p = 4099u64;
        for deg in [2usize, 3, 4] {
            for s in 1..=32u64 {
                for delta in 1..=8u64 {
                    let t = s + delta;
                    let x = mod_add(s, t, p);
                    let y = mod_add(mod_pow(s, deg as u64, p), mod_pow(t, deg as u64, p), p);
                    assert_eq!(eval_struct_incidence_curve(deg, delta, x, y, p), 0);
                }
            }
        }
    }

    #[test]
    fn test_pollard_rho_w16_exact_solve() {
        let mut rng = SplitMix64::new(9876543);
        let mut used = HashSet::new();
        let curve = generate_curve_generic(12, None, &mut rng, &mut used);
        for _ in 0..4 {
            let k = 1 + rng.gen_range(curve.subgroup_order - 1);
            let q = curve.mul(k, curve.gen);
            let res = solve_pollard_rho_w16(&curve, q, &mut rng);
            assert!(res.verified);
        }
    }
}
