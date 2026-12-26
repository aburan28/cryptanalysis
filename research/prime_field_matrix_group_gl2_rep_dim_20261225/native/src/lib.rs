#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// Deterministic SplitMix64 PRNG (splitmix64-v1)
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
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        assert!(lo < hi_excl);
        lo + (self.next_u64() % (hi_excl - lo))
    }
}

// ============================================================================
// Counted Field-Arithmetic Cost Model
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounter {
    pub fn new() -> Self {
        Self { fmul: 0, finv: 0 }
    }

    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

// ============================================================================
// Exact u64/u128 Prime-Field & Number-Theoretic Primitives
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % p as u128) as u64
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
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
pub fn mod_mul_c(a: u64, b: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.fmul += 1;
    mod_mul(a, b, p)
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

pub fn mod_pow_c(mut base: u64, mut exp: u64, p: u64, c: &mut OpCounter) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul_c(res, base, p, c);
        }
        if exp > 1 {
            base = mod_mul_c(base, base, p, c);
        }
        exp >>= 1;
    }
    res
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t = 0i128;
    let mut new_t = 1i128;
    let mut r = m as i128;
    let mut new_r = a as i128;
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

#[inline]
pub fn mod_inv_c(a: u64, p: u64, c: &mut OpCounter) -> Option<u64> {
    c.finv += 1;
    mod_inv(a, p)
}

pub fn is_prime(n: u64) -> bool {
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
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    'witness: for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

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
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = mod_pow(a, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn mod_sqrt_p3mod4(a: u64, p: u64, c: &mut OpCounter) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    let r = mod_pow_c(a, (p + 1) / 4, p, c);
    if mod_mul_c(r, r, p, c) == a {
        Some(r)
    } else {
        None
    }
}

pub fn multiplicative_order(base: u64, modulus: u64) -> u64 {
    let b = base % modulus;
    assert!(b != 0 && is_prime(modulus));
    let mut ord = modulus - 1;
    let fac = factor_u64(ord);
    for (q, e) in fac {
        for _ in 0..e {
            if mod_pow(b, ord / q, modulus) == 1 {
                ord /= q;
            } else {
                break;
            }
        }
    }
    ord
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

// ============================================================================
// Quadratic Extension F_{p^2} = F_p[i] / (i^2 + 1) for p == 3 mod 4
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub u: u64,
    pub v: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { u: 0, v: 0 };
    pub const ONE: Self = Self { u: 1, v: 0 };

    pub fn new(u: u64, v: u64, p: u64) -> Self {
        Self { u: u % p, v: v % p }
    }

    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            u: mod_add(self.u, o.u, p),
            v: mod_add(self.v, o.v, p),
        }
    }

    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            u: mod_sub(self.u, o.u, p),
            v: mod_sub(self.v, o.v, p),
        }
    }

    pub fn conj(self, p: u64) -> Self {
        Self {
            u: self.u,
            v: if self.v == 0 { 0 } else { p - self.v },
        }
    }

    pub fn norm(self, p: u64) -> u64 {
        mod_add(mod_mul(self.u, self.u, p), mod_mul(self.v, self.v, p), p)
    }

    pub fn mul(self, o: Self, p: u64) -> Self {
        let u = mod_sub(mod_mul(self.u, o.u, p), mod_mul(self.v, o.v, p), p);
        let v = mod_add(mod_mul(self.u, o.v, p), mod_mul(self.v, o.u, p), p);
        Self { u, v }
    }

    pub fn mul_c(self, o: Self, p: u64, c: &mut OpCounter) -> Self {
        // Karatsuba: 3 F_p muls
        let m1 = mod_mul_c(self.u, o.u, p, c);
        let m2 = mod_mul_c(self.v, o.v, p, c);
        let s1 = mod_add(self.u, self.v, p);
        let s2 = mod_add(o.u, o.v, p);
        let m3 = mod_mul_c(s1, s2, p, c);
        let u = mod_sub(m1, m2, p);
        let v = mod_sub(mod_sub(m3, m1, p), m2, p);
        Self { u, v }
    }

    pub fn sqr_c(self, p: u64, c: &mut OpCounter) -> Self {
        // 2 F_p muls: (u+v)(u-v) and 2*u*v
        let s = mod_add(self.u, self.v, p);
        let d = mod_sub(self.u, self.v, p);
        let u = mod_mul_c(s, d, p, c);
        let uv = mod_mul_c(self.u, self.v, p, c);
        let v = mod_add(uv, uv, p);
        Self { u, v }
    }

    pub fn inv_c(self, p: u64, c: &mut OpCounter) -> Option<Self> {
        let n = mod_add(
            mod_mul_c(self.u, self.u, p, c),
            mod_mul_c(self.v, self.v, p, c),
            p,
        );
        let ni = mod_inv_c(n, p, c)?;
        let cj = self.conj(p);
        Some(Self {
            u: mod_mul_c(cj.u, ni, p, c),
            v: mod_mul_c(cj.v, ni, p, c),
        })
    }

    pub fn pow(mut self, mut exp: u64, p: u64) -> Self {
        let mut res = Self::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(self, p);
            }
            self = self.mul(self, p);
            exp >>= 1;
        }
        res
    }

    pub fn pow_c(mut self, mut exp: u64, p: u64, c: &mut OpCounter) -> Self {
        let mut res = Self::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul_c(self, p, c);
            }
            if exp > 1 {
                self = self.sqr_c(p, c);
            }
            exp >>= 1;
        }
        res
    }
}

// ============================================================================
// Exact 2x2 Matrix Arithmetic over F_p and F_{p^2}
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Mat2 {
    pub a: u64,
    pub b: u64,
    pub c: u64,
    pub d: u64,
}

impl Mat2 {
    pub const ID: Self = Self {
        a: 1,
        b: 0,
        c: 0,
        d: 1,
    };

    pub fn new(a: u64, b: u64, c: u64, d: u64, p: u64) -> Self {
        Self {
            a: a % p,
            b: b % p,
            c: c % p,
            d: d % p,
        }
    }

    pub fn rot(u: u64, v: u64, p: u64) -> Self {
        let u = u % p;
        let v = v % p;
        let nv = if v == 0 { 0 } else { p - v };
        Self {
            a: u,
            b: nv,
            c: v,
            d: u,
        }
    }

    pub fn det(self, p: u64) -> u64 {
        mod_sub(mod_mul(self.a, self.d, p), mod_mul(self.b, self.c, p), p)
    }

    pub fn det_c(self, p: u64, ctr: &mut OpCounter) -> u64 {
        mod_sub(
            mod_mul_c(self.a, self.d, p, ctr),
            mod_mul_c(self.b, self.c, p, ctr),
            p,
        )
    }

    pub fn trace(self, p: u64) -> u64 {
        mod_add(self.a, self.d, p)
    }

    pub fn mul(self, o: Self, p: u64) -> Self {
        Self {
            a: mod_add(mod_mul(self.a, o.a, p), mod_mul(self.b, o.c, p), p),
            b: mod_add(mod_mul(self.a, o.b, p), mod_mul(self.b, o.d, p), p),
            c: mod_add(mod_mul(self.c, o.a, p), mod_mul(self.d, o.c, p), p),
            d: mod_add(mod_mul(self.c, o.b, p), mod_mul(self.d, o.d, p), p),
        }
    }

    pub fn mul_c(self, o: Self, p: u64, ctr: &mut OpCounter) -> Self {
        Self {
            a: mod_add(
                mod_mul_c(self.a, o.a, p, ctr),
                mod_mul_c(self.b, o.c, p, ctr),
                p,
            ),
            b: mod_add(
                mod_mul_c(self.a, o.b, p, ctr),
                mod_mul_c(self.b, o.d, p, ctr),
                p,
            ),
            c: mod_add(
                mod_mul_c(self.c, o.a, p, ctr),
                mod_mul_c(self.d, o.c, p, ctr),
                p,
            ),
            d: mod_add(
                mod_mul_c(self.c, o.b, p, ctr),
                mod_mul_c(self.d, o.d, p, ctr),
                p,
            ),
        }
    }

    pub fn inv(self, p: u64) -> Option<Self> {
        let dt = self.det(p);
        let di = mod_inv(dt, p)?;
        let nb = if self.b == 0 { 0 } else { p - self.b };
        let nc = if self.c == 0 { 0 } else { p - self.c };
        Some(Self {
            a: mod_mul(self.d, di, p),
            b: mod_mul(nb, di, p),
            c: mod_mul(nc, di, p),
            d: mod_mul(self.a, di, p),
        })
    }

    pub fn inv_c(self, p: u64, ctr: &mut OpCounter) -> Option<Self> {
        let dt = self.det_c(p, ctr);
        let di = mod_inv_c(dt, p, ctr)?;
        let nb = if self.b == 0 { 0 } else { p - self.b };
        let nc = if self.c == 0 { 0 } else { p - self.c };
        Some(Self {
            a: mod_mul_c(self.d, di, p, ctr),
            b: mod_mul_c(nb, di, p, ctr),
            c: mod_mul_c(nc, di, p, ctr),
            d: mod_mul_c(self.a, di, p, ctr),
        })
    }

    pub fn pow(mut self, mut exp: u64, p: u64) -> Self {
        let mut res = Self::ID;
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(self, p);
            }
            self = self.mul(self, p);
            exp >>= 1;
        }
        res
    }

    pub fn hash_u64(self) -> u64 {
        let mut h = self.a.wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ self.b.wrapping_mul(0xBF58_476D_1CE4_E5B9)
            ^ self.c.wrapping_mul(0x94D0_49BB_1331_11EB)
            ^ self.d.wrapping_mul(0xD6E8_FEB8_6659_FD93);
        h ^= h >> 33;
        h = h.wrapping_mul(0xFF51_AFD7_ED55_8CCD);
        h ^= h >> 33;
        h
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Mat2Fp2 {
    pub a: Fp2,
    pub b: Fp2,
    pub c: Fp2,
    pub d: Fp2,
}

impl Mat2Fp2 {
    pub fn from_fp(m: Mat2) -> Self {
        Self {
            a: Fp2 { u: m.a, v: 0 },
            b: Fp2 { u: m.b, v: 0 },
            c: Fp2 { u: m.c, v: 0 },
            d: Fp2 { u: m.d, v: 0 },
        }
    }

    pub fn mul_c(self, o: Self, p: u64, ctr: &mut OpCounter) -> Self {
        Self {
            a: self.a.mul_c(o.a, p, ctr).add(self.b.mul_c(o.c, p, ctr), p),
            b: self.a.mul_c(o.b, p, ctr).add(self.b.mul_c(o.d, p, ctr), p),
            c: self.c.mul_c(o.a, p, ctr).add(self.d.mul_c(o.c, p, ctr), p),
            d: self.c.mul_c(o.b, p, ctr).add(self.d.mul_c(o.d, p, ctr), p),
        }
    }

    pub fn inv_c(self, p: u64, ctr: &mut OpCounter) -> Option<Self> {
        let dt = self.a.mul_c(self.d, p, ctr).sub(self.b.mul_c(self.c, p, ctr), p);
        let di = dt.inv_c(p, ctr)?;
        let nb = Fp2::ZERO.sub(self.b, p);
        let nc = Fp2::ZERO.sub(self.c, p);
        Some(Self {
            a: self.d.mul_c(di, p, ctr),
            b: nb.mul_c(di, p, ctr),
            c: nc.mul_c(di, p, ctr),
            d: self.a.mul_c(di, p, ctr),
        })
    }
}

// 3x3 matrix over F_p for Panel 3B coordinate lift audit
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Mat3 {
    pub m: [[u64; 3]; 3],
}

impl Mat3 {
    pub fn mul(self, o: Self, p: u64) -> Self {
        let mut r = [[0u64; 3]; 3];
        for (i, row) in r.iter_mut().enumerate() {
            for (j, cell) in row.iter_mut().enumerate() {
                let mut acc = 0u128;
                for k in 0..3 {
                    acc += (self.m[i][k] as u128) * (o.m[k][j] as u128);
                }
                *cell = (acc % p as u128) as u64;
            }
        }
        Self { m: r }
    }

    pub fn trace(self, p: u64) -> u64 {
        mod_add(mod_add(self.m[0][0], self.m[1][1], p), self.m[2][2], p)
    }

    pub fn det(self, p: u64) -> u64 {
        let m = self.m;
        let t0 = mod_mul(
            m[0][0],
            mod_sub(mod_mul(m[1][1], m[2][2], p), mod_mul(m[1][2], m[2][1], p), p),
            p,
        );
        let t1 = mod_mul(
            m[0][1],
            mod_sub(mod_mul(m[1][0], m[2][2], p), mod_mul(m[1][2], m[2][0], p), p),
            p,
        );
        let t2 = mod_mul(
            m[0][2],
            mod_sub(mod_mul(m[1][0], m[2][1], p), mod_mul(m[1][1], m[2][0], p), p),
            p,
        );
        mod_add(mod_sub(t0, t1, p), t2, p)
    }
}

// ============================================================================
// Sparse-Aware RREF Linear System Solver mod prime r
// Returns Some(log) for every column uniquely determined by the linear system.
// ============================================================================

fn solve_rref_known_mod_r(
    rows: &[(Vec<(usize, u64)>, u64)],
    n_cols: usize,
    r: u64,
    ctr: &mut OpCounter,
) -> (Vec<Option<u64>>, usize) {
    let mut active_cols = Vec::new();
    let mut used = vec![false; n_cols];
    for (entries, _) in rows {
        for &(c, v) in entries {
            if v % r != 0 {
                used[c] = true;
            }
        }
    }
    let mut col_map = vec![usize::MAX; n_cols];
    for (orig, &is_u) in used.iter().enumerate() {
        if is_u {
            col_map[orig] = active_cols.len();
            active_cols.push(orig);
        }
    }
    let nc = active_cols.len();
    if nc == 0 || rows.is_empty() {
        return (vec![None; n_cols], 0);
    }

    let m = rows.len();
    let mut a = vec![vec![0u64; nc + 1]; m];
    for (i, (entries, rhs)) in rows.iter().enumerate() {
        for &(orig_col, val) in entries {
            let c = col_map[orig_col];
            if c != usize::MAX {
                a[i][c] = mod_add(a[i][c], val % r, r);
            }
        }
        a[i][nc] = rhs % r;
    }

    let mut pivot_row = 0usize;
    let mut pivot_cols = Vec::with_capacity(nc);
    for col in 0..nc {
        if pivot_row >= m {
            break;
        }
        let mut best = None;
        let mut best_w = usize::MAX;
        for (i, row_i) in a.iter().enumerate().skip(pivot_row) {
            if row_i[col] != 0 {
                let w = row_i[col..nc].iter().filter(|&&x| x != 0).count();
                if w < best_w {
                    best_w = w;
                    best = Some(i);
                }
            }
        }
        let Some(p_i) = best else {
            continue;
        };
        a.swap(pivot_row, p_i);
        let Some(inv) = mod_inv_c(a[pivot_row][col], r, ctr) else {
            continue;
        };
        if a[pivot_row][col] != 1 {
            for cell in a[pivot_row].iter_mut().skip(col) {
                if *cell != 0 {
                    *cell = mod_mul_c(*cell, inv, r, ctr);
                }
            }
        }
        let piv_nz: Vec<(usize, u64)> = (col..=nc)
            .filter_map(|j| {
                let v = a[pivot_row][j];
                if v != 0 { Some((j, v)) } else { None }
            })
            .collect();
        for row_i in a.iter_mut().skip(pivot_row + 1) {
            let factor = row_i[col];
            if factor == 0 {
                continue;
            }
            for &(j, pv) in &piv_nz {
                let prod = mod_mul_c(factor, pv, r, ctr);
                row_i[j] = mod_sub(row_i[j], prod, r);
            }
        }
        pivot_cols.push((pivot_row, col));
        pivot_row += 1;
    }

    // Back-eliminate above each pivot to get RREF
    for &(row_idx, col) in pivot_cols.iter().rev() {
        let piv_nz: Vec<(usize, u64)> = ((col + 1)..=nc)
            .filter_map(|j| {
                let v = a[row_idx][j];
                if v != 0 { Some((j, v)) } else { None }
            })
            .collect();
        for upper in a.iter_mut().take(row_idx) {
            let factor = upper[col];
            if factor == 0 {
                continue;
            }
            upper[col] = 0;
            for &(j, pv) in &piv_nz {
                let prod = mod_mul_c(factor, pv, r, ctr);
                upper[j] = mod_sub(upper[j], prod, r);
            }
        }
    }

    let mut known = vec![None; n_cols];
    let mut known_count = 0usize;
    for &(row_idx, col) in &pivot_cols {
        let has_other_nz = a[row_idx][(col + 1)..nc].iter().any(|&v| v != 0);
        if !has_other_nz {
            known[active_cols[col]] = Some(a[row_idx][nc]);
            known_count += 1;
        }
    }
    (known, known_count)
}

// ============================================================================
// Euclidean 2D Rational Reconstruction: find (t, r) with t*y == r (mod p),
// |t|, |r| <= sqrt(p)
// ============================================================================

fn rational_reconstruct_candidates(y: u64, p: u64, ctr: &mut OpCounter) -> Vec<(i64, i64)> {
    let bound = isqrt_u64(p) as i128;
    let mut r0 = p as i128;
    let mut r1 = y as i128;
    let mut t0 = 0i128;
    let mut t1 = 1i128;
    let mut out = Vec::with_capacity(3);
    while r1 > 0 {
        if r1 <= bound && t1.abs() <= bound && t1 != 0 {
            out.push((t1 as i64, r1 as i64));
            if out.len() >= 2 {
                break;
            }
        }
        let q = r0 / r1;
        ctr.fmul += 1;
        let r2 = r0 - q * r1;
        let t2 = t0 - q * t1;
        r0 = r1;
        r1 = r2;
        t0 = t1;
        t1 = t2;
    }
    out
}

// ============================================================================
// Panel 1: Exact Menezes-Wu GL_2(F_p) / SL_2(F_p) Solvers + Matched Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct MatrixDlpSolve {
    pub k_rec: u64,
    pub verified: bool,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub wall_ms: f64,
    pub fb_size: usize,
    pub relations: usize,
    pub trials: u64,
}

/// Class 1: Blind O(1) Unipotent Menezes-Wu solver given only (A, B, p).
pub fn solve_gl2_unipotent_o1(a: Mat2, b: Mat2, p: u64) -> MatrixDlpSolve {
    let t0 = Instant::now();
    let mut ctr = OpCounter::new();
    let na = [
        mod_sub(a.a, 1, p),
        a.b,
        a.c,
        mod_sub(a.d, 1, p),
    ];
    let nb = [
        mod_sub(b.a, 1, p),
        b.b,
        b.c,
        mod_sub(b.d, 1, p),
    ];
    let mut k_rec = 0u64;
    for i in 0..4 {
        if na[i] != 0 {
            let inv = mod_inv_c(na[i], p, &mut ctr).expect("nonzero mod prime");
            k_rec = mod_mul_c(nb[i], inv, p, &mut ctr);
            break;
        }
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let verified = a.pow(k_rec, p) == b;
    MatrixDlpSolve {
        k_rec,
        verified,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        wall_ms,
        fb_size: 0,
        relations: 0,
        trials: 1,
    }
}

fn small_primes(count: usize) -> Vec<u64> {
    let mut ps = Vec::with_capacity(count);
    let mut n = 2u64;
    while ps.len() < count {
        if is_prime(n) {
            ps.push(n);
        }
        n += if n == 2 { 1 } else { 2 };
    }
    ps
}

fn factor_over_fb(mut val: u64, fb: &[u64], ctr: &mut OpCounter) -> Option<Vec<(usize, u32)>> {
    if val == 0 {
        return None;
    }
    let mut exps = Vec::new();
    for (idx, &q) in fb.iter().enumerate() {
        ctr.fmul += 1;
        if val.is_multiple_of(q) {
            let mut e = 0u32;
            while val.is_multiple_of(q) {
                val /= q;
                e += 1;
            }
            exps.push((idx, e));
            if val == 1 {
                return Some(exps);
            }
        }
    }
    if val == 1 {
        Some(exps)
    } else {
        None
    }
}

/// Live F_p^* smooth-factor-base index calculus using Euclidean 2D rational
/// reconstruction for g^k == h (mod p) in prime-order subgroup r | (p-1).
pub fn solve_fp_index_calculus(
    g: u64,
    h: u64,
    p: u64,
    r: u64,
    rng: &mut SplitMix64,
    ctr: &mut OpCounter,
) -> (u64, usize, usize, u64) {
    let ln_p = (p as f64).ln();
    let l_val = (0.5 * (ln_p * ln_p.ln()).sqrt()).exp();
    let fb_size = (0.75 * l_val).round().clamp(5.0, 22.0) as usize;
    let fb = small_primes(fb_size);

    let mut rows: Vec<(Vec<(usize, u64)>, u64)> = Vec::new();
    let mut trials = 0u64;
    let mut distinct_scanned = 0u64;
    let mut cur_a = rng.gen_range(1, r);
    let mut cur_val = mod_pow_c(g, cur_a, p, ctr);

    let mut target_rows = fb_size + 5;
    let known = loop {
        while rows.len() < target_rows && distinct_scanned + 1 < r {
            trials += 1;
            distinct_scanned += 1;
            cur_a = (cur_a + 1) % r;
            if cur_a == 0 {
                cur_a = 1;
                cur_val = g;
            } else {
                cur_val = mod_mul_c(cur_val, g, p, ctr);
            }
            if cur_val <= 1 {
                continue;
            }
            let cands = rational_reconstruct_candidates(cur_val, p, ctr);
            for (t_s, r_s) in cands {
                let ta = t_s.unsigned_abs();
                let ra = r_s.unsigned_abs();
                if ta == 0 || ra == 0 || ta == ra {
                    continue;
                }
                let gg = gcd_u64(ta, ra);
                let tn = ta / gg;
                let rn = ra / gg;
                if let Some(er) = factor_over_fb(rn, &fb, ctr) {
                    if let Some(et) = factor_over_fb(tn, &fb, ctr) {
                        let mut comb: Vec<(usize, u64)> = Vec::new();
                        for (idx, e) in er {
                            comb.push((idx, (e as u64) % r));
                        }
                        for (idx, e) in et {
                            let neg = (r - ((e as u64) % r)) % r;
                            comb.push((idx, neg));
                        }
                        if !comb.is_empty() {
                            rows.push((comb, cur_a));
                            break;
                        }
                    }
                }
            }
        }
        let (kvec, kcnt) = solve_rref_known_mod_r(&rows, fb_size, r, ctr);
        let min_needed = (fb_size * 3 / 4).max(3);
        if kcnt >= min_needed || distinct_scanned + 1 >= r {
            break kvec;
        }
        target_rows += 4;
    };

    // Descent: find s such that h * g^s has smooth rational reconstruction over known primes
    let mut s = rng.gen_range(1, r);
    let mut cur = mod_mul_c(h, mod_pow_c(g, s, p, ctr), p, ctr);
    loop {
        trials += 1;
        if cur > 1 {
            let cands = rational_reconstruct_candidates(cur, p, ctr);
            for (t_s, r_s) in cands {
                let ta = t_s.unsigned_abs();
                let ra = r_s.unsigned_abs();
                if ta == 0 || ra == 0 {
                    continue;
                }
                let gg = gcd_u64(ta, ra);
                let tn = ta / gg;
                let rn = ra / gg;
                if let Some(er) = factor_over_fb(rn, &fb, ctr) {
                    if let Some(et) = factor_over_fb(tn, &fb, ctr) {
                        if er.iter().all(|&(idx, _)| known[idx].is_some())
                            && et.iter().all(|&(idx, _)| known[idx].is_some())
                        {
                            let mut sum_log = 0u64;
                            for (idx, e) in er {
                                let lv = known[idx].unwrap();
                                sum_log = mod_add(sum_log, mod_mul_c(e as u64, lv, r, ctr), r);
                            }
                            for (idx, e) in et {
                                let lv = known[idx].unwrap();
                                sum_log = mod_sub(sum_log, mod_mul_c(e as u64, lv, r, ctr), r);
                            }
                            let k_rec = mod_sub(sum_log, s, r);
                            return (k_rec, fb_size, rows.len(), trials);
                        }
                    }
                }
            }
        }
        s = (s + 1) % r;
        cur = mod_mul_c(cur, g, p, ctr);
    }
}

/// Class 2: Blind Menezes-Wu split diagonalizable GL_2(F_p) solver -> F_p^* IC.
pub fn solve_gl2_split_mw_ic(
    a: Mat2,
    b: Mat2,
    p: u64,
    r: u64,
    rng: &mut SplitMix64,
) -> MatrixDlpSolve {
    let t0 = Instant::now();
    let mut ctr = OpCounter::new();

    // 1. Characteristic polynomial T^2 - tr*T + det = 0
    let tr = a.trace(p);
    let dt = a.det_c(p, &mut ctr);
    let tr2 = mod_mul_c(tr, tr, p, &mut ctr);
    let four_dt = mod_mul_c(4 % p, dt, p, &mut ctr);
    let disc = mod_sub(tr2, four_dt, p);
    let sq = mod_sqrt_p3mod4(disc, p, &mut ctr).expect("split GL_2 must have square disc");
    let inv2 = p.div_ceil(2);
    let l1 = mod_mul_c(mod_add(tr, sq, p), inv2, p, &mut ctr);
    let l2 = mod_mul_c(mod_sub(tr, sq, p), inv2, p, &mut ctr);

    // 2. Eigenvectors for l1 and l2
    let eigenvec = |lam: u64| -> (u64, u64) {
        let a00 = mod_sub(a.a, lam, p);
        if a.b != 0 || a00 != 0 {
            let nb = if a.b == 0 { 0 } else { p - a.b };
            (nb, a00)
        } else {
            let a11 = mod_sub(a.d, lam, p);
            let nc = if a.c == 0 { 0 } else { p - a.c };
            (a11, nc)
        }
    };
    let (v1x, v1y) = eigenvec(l1);
    let (v2x, v2y) = eigenvec(l2);
    let p_mat = Mat2::new(v1x, v2x, v1y, v2y, p);
    let p_inv = p_mat.inv_c(p, &mut ctr).expect("distinct eigenvalues -> invertible eigenbasis");
    let db = p_inv.mul_c(b, p, &mut ctr).mul_c(p_mat, p, &mut ctr);
    let mu1 = db.a;

    // 3. Solve l1^k == mu1 (mod p) via live F_p^* smooth-factor-base IC
    let (k_rec, fb_size, relations, trials) = solve_fp_index_calculus(l1, mu1, p, r, rng, &mut ctr);
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let verified = a.pow(k_rec, p) == b;
    MatrixDlpSolve {
        k_rec,
        verified,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        wall_ms,
        fb_size,
        relations,
        trials,
    }
}

#[derive(Clone, Copy, Debug)]
struct GaussPrime {
    q: u64,
    a: u64, // a > b > 0, a^2 + b^2 = q
    b: u64,
}

fn small_gaussian_primes(count: usize) -> Vec<GaussPrime> {
    let mut out = Vec::with_capacity(count);
    let mut q = 5u64;
    while out.len() < count {
        if q % 4 == 1 && is_prime(q) {
            let mut b = 1u64;
            loop {
                let rem = q - b * b;
                let a = isqrt_u64(rem);
                if a * a == rem && a > b {
                    out.push(GaussPrime { q, a, b });
                    break;
                }
                b += 1;
            }
        }
        q += 4;
    }
    out
}

/// Live Z[i] smooth-norm index calculus for alpha^k == beta in T_2(F_p) subset F_{p^2}^*
/// of odd prime order r | (p+1) (p == 3 mod 4).
pub fn solve_t2_zi_index_calculus(
    alpha: Fp2,
    beta: Fp2,
    p: u64,
    r: u64,
    rng: &mut SplitMix64,
    ctr: &mut OpCounter,
) -> (u64, usize, usize, u64) {
    let ln_p = (p as f64).ln();
    let l_val = (0.55 * (ln_p * ln_p.ln()).sqrt()).exp();
    let fb_size = (0.68 * l_val).round().clamp(5.0, 28.0) as usize;
    let fb = small_gaussian_primes(fb_size);

    let extract_zi_relation = |elem: Fp2, ctr: &mut OpCounter| -> Option<Vec<(usize, u64)>> {
        if elem.u == 0 || elem.v == 0 {
            return None;
        }
        let u_inv = mod_inv_c(elem.u, p, ctr)?;
        let rho = mod_mul_c(elem.v, u_inv, p, ctr);
        let cands = rational_reconstruct_candidates(rho, p, ctr);
        for (x0, y0) in cands {
            if x0 == 0 || y0 == 0 {
                continue;
            }
            let gg = gcd_u64(x0.unsigned_abs(), y0.unsigned_abs()) as i64;
            let x = x0 / gg;
            let y = y0 / gg;
            let mut norm = ((x as i128) * (x as i128) + (y as i128) * (y as i128)) as u64;
            while norm.is_multiple_of(2) {
                norm /= 2;
            }
            if norm == 1 {
                continue;
            }
            let mut exps = Vec::new();
            for (idx, gp) in fb.iter().enumerate() {
                ctr.fmul += 1;
                if norm.is_multiple_of(gp.q) {
                    let mut e = 0u64;
                    while norm.is_multiple_of(gp.q) {
                        norm /= gp.q;
                        e += 1;
                    }
                    // Determine whether pi_q = a + b*i or conj(pi_q) = a - b*i divides x + y*i
                    let chk = ((gp.a as i128) * (y as i128) - (gp.b as i128) * (x as i128))
                        .rem_euclid(gp.q as i128);
                    let coeff = if chk == 0 {
                        e % r
                    } else {
                        (r - (e % r)) % r
                    };
                    if coeff != 0 {
                        exps.push((idx, coeff));
                    }
                    if norm == 1 {
                        return Some(exps);
                    }
                }
            }
        }
        None
    };

    let mut rows: Vec<(Vec<(usize, u64)>, u64)> = Vec::new();
    let mut trials = 0u64;
    let mut distinct_scanned = 0u64;
    let mut cur_a = rng.gen_range(1, r);
    let mut cur_elem = alpha.pow_c(cur_a, p, ctr);

    let mut target_rows = fb_size + 5;
    let known = loop {
        while rows.len() < target_rows && distinct_scanned + 1 < r {
            trials += 1;
            distinct_scanned += 1;
            cur_a = (cur_a + 1) % r;
            if cur_a == 0 {
                cur_a = 1;
                cur_elem = alpha;
            } else {
                cur_elem = cur_elem.mul_c(alpha, p, ctr);
            }
            if let Some(rel) = extract_zi_relation(cur_elem, ctr) {
                if !rel.is_empty() {
                    rows.push((rel, cur_a));
                }
            }
        }
        let (kvec, kcnt) = solve_rref_known_mod_r(&rows, fb_size, r, ctr);
        let min_needed = (fb_size * 3 / 4).max(3);
        if kcnt >= min_needed || distinct_scanned + 1 >= r {
            break kvec;
        }
        target_rows += 4;
    };

    // Descent: beta * alpha^s over known Gaussian primes
    let mut s = rng.gen_range(1, r);
    let mut cur = beta.mul_c(alpha.pow_c(s, p, ctr), p, ctr);
    loop {
        trials += 1;
        if let Some(rel) = extract_zi_relation(cur, ctr) {
            if rel.iter().all(|&(idx, _)| known[idx].is_some()) {
                let mut sum_log = 0u64;
                for (idx, coeff) in rel {
                    let lv = known[idx].unwrap();
                    sum_log = mod_add(sum_log, mod_mul_c(coeff, lv, r, ctr), r);
                }
                let k_rec = mod_sub(sum_log, s, r);
                return (k_rec, fb_size, rows.len(), trials);
            }
        }
        s = (s + 1) % r;
        cur = cur.mul_c(alpha, p, ctr);
    }
}

/// Class 3: Blind Menezes-Wu nonsplit irreducible SL_2(F_p) solver -> Z[i] T_2(F_p) IC.
pub fn solve_sl2_nonsplit_mw_ic_with_counter(
    a: Mat2,
    b: Mat2,
    p: u64,
    r: u64,
    rng: &mut SplitMix64,
    ctr: &mut OpCounter,
) -> (u64, bool, usize, usize, u64) {
    // 1. Characteristic polynomial T^2 - tr*T + 1 = 0, disc = tr^2 - 4 is non-square mod p
    let tr = a.trace(p);
    let tr2 = mod_mul_c(tr, tr, p, ctr);
    let disc = mod_sub(tr2, 4 % p, p);
    let neg_disc = mod_sub(0, disc, p);
    let w = mod_sqrt_p3mod4(neg_disc, p, ctr).expect("nonsplit SL_2 has -disc square mod p");
    let inv2 = p.div_ceil(2);
    let half_tr = mod_mul_c(tr, inv2, p, ctr);
    let half_w = mod_mul_c(w, inv2, p, ctr);
    let l1 = Fp2::new(half_tr, half_w, p);
    let l2 = l1.conj(p);

    // 2. Eigenvectors over F_{p^2}
    let af = Mat2Fp2::from_fp(a);
    let bf = Mat2Fp2::from_fp(b);
    let eigenvec = |lam: Fp2| -> (Fp2, Fp2) {
        let a00 = af.a.sub(lam, p);
        if af.b != Fp2::ZERO || a00 != Fp2::ZERO {
            (Fp2::ZERO.sub(af.b, p), a00)
        } else {
            (af.d.sub(lam, p), Fp2::ZERO.sub(af.c, p))
        }
    };
    let (v1x, v1y) = eigenvec(l1);
    let (v2x, v2y) = eigenvec(l2);
    let p_mat = Mat2Fp2 {
        a: v1x,
        b: v2x,
        c: v1y,
        d: v2y,
    };
    let p_inv = p_mat
        .inv_c(p, ctr)
        .expect("conjugate eigenvalues -> invertible eigenbasis over F_{p^2}");
    let db = p_inv.mul_c(bf, p, ctr).mul_c(p_mat, p, ctr);
    let mu1 = db.a;

    // 3. Solve l1^k == mu1 in T_2(F_p) via live Z[i] smooth-norm IC
    let (k_rec, fb_size, relations, trials) = solve_t2_zi_index_calculus(l1, mu1, p, r, rng, ctr);
    let verified = a.pow(k_rec, p) == b;
    (k_rec, verified, fb_size, relations, trials)
}

pub fn solve_sl2_nonsplit_mw_ic(
    a: Mat2,
    b: Mat2,
    p: u64,
    r: u64,
    rng: &mut SplitMix64,
) -> MatrixDlpSolve {
    let t0 = Instant::now();
    let mut ctr = OpCounter::new();
    let (k_rec, verified, fb_size, relations, trials) =
        solve_sl2_nonsplit_mw_ic_with_counter(a, b, p, r, rng, &mut ctr);
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    MatrixDlpSolve {
        k_rec,
        verified,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        wall_ms,
        fb_size,
        relations,
        trials,
    }
}

/// Matched W=16 Brent Pollard rho directly in <A> subset GL_2(F_p) / SL_2(F_p).
pub fn solve_mat2_pollard_rho_w16(
    g: Mat2,
    h: Mat2,
    p: u64,
    r: u64,
    rng: &mut SplitMix64,
) -> MatrixDlpSolve {
    let t0 = Instant::now();
    let mut ctr = OpCounter::new();
    let mut total_steps = 0u64;

    loop {
        let mut step_m = [Mat2::ID; 16];
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        // Strictly increasing O(W) Teske W=16 walk table (zero duplicate steps)
        let g2 = g.mul_c(g, p, &mut ctr);
        let h2 = h.mul_c(h, p, &mut ctr);
        step_m[0] = g.mul_c(h, p, &mut ctr);
        step_a[0] = 1;
        step_b[0] = 1;
        step_m[1] = g2.mul_c(h, p, &mut ctr);
        step_a[1] = 2;
        step_b[1] = 1;
        step_m[2] = g.mul_c(h2, p, &mut ctr);
        step_a[2] = 1;
        step_b[2] = 2;
        for i in 3..16 {
            let i1 = i - 1;
            let i2 = (rng.next_u64() as usize) % (i - 1);
            step_m[i] = step_m[i1].mul_c(step_m[i2], p, &mut ctr);
            step_a[i] = mod_add(step_a[i1], step_a[i2], r);
            step_b[i] = mod_add(step_b[i1], step_b[i2], r);
        }
        let step_fn = |x: Mat2, a: u64, b: u64, ctr: &mut OpCounter| -> (Mat2, u64, u64) {
            let idx = (x.hash_u64() & 15) as usize;
            let nx = x.mul_c(step_m[idx], p, ctr);
            let na = mod_add(a, step_a[idx], r);
            let nb = mod_add(b, step_b[idx], r);
            (nx, na, nb)
        };

        let i0 = 2 + ((rng.next_u64() as usize) % 14);
        let a0 = step_a[i0];
        let b0 = step_b[i0];
        let x0 = step_m[i0];
        let (mut tx, mut ta, mut tb) = (x0, a0, b0);
        let (mut hx, mut ha, mut hb) = step_fn(x0, a0, b0, &mut ctr);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        while tx != hx {
            if power == lam {
                tx = hx;
                ta = ha;
                tb = hb;
                power *= 2;
                lam = 0;
            }
            let next = step_fn(hx, ha, hb, &mut ctr);
            hx = next.0;
            ha = next.1;
            hb = next.2;
            lam += 1;
            total_steps += 1;
        }

        let db = mod_sub(hb, tb, r);
        if db == 0 {
            continue;
        }
        let da = mod_sub(ta, ha, r);
        if let Some(inv_db) = mod_inv_c(db, r, &mut ctr) {
            let k_rec = mod_mul_c(da, inv_db, r, &mut ctr);
            if g.pow(k_rec, p) == h {
                let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
                return MatrixDlpSolve {
                    k_rec,
                    verified: true,
                    fmul: ctr.fmul,
                    finv: ctr.finv,
                    ops30: ctr.ops30(),
                    wall_ms,
                    fb_size: 16,
                    relations: 0,
                    trials: total_steps,
                };
            }
        }
    }
}

// ============================================================================
// Elliptic Curves E(F_p): y^2 = x^3 + A*x + B
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl CurveFp {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Aff(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Aff(x, y) => EcPoint::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let mut dummy = OpCounter::new();
        self.add_c(p1, p2, &mut dummy)
    }

    pub fn add_c(&self, p1: EcPoint, p2: EcPoint, ctr: &mut OpCounter) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) | (q, EcPoint::Inf) => q,
            (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return EcPoint::Inf;
                    }
                    // Double
                    let x1_sq = mod_mul_c(x1, x1, p, ctr);
                    let num = mod_add(mod_add(x1_sq, mod_add(x1_sq, x1_sq, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = mod_inv_c(den, p, ctr).expect("nonzero tangent den");
                    let lam = mod_mul_c(num, inv, p, ctr);
                    let x3 = mod_sub(mod_mul_c(lam, lam, p, ctr), mod_add(x1, x1, p), p);
                    let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, p), p, ctr), y1, p);
                    EcPoint::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = mod_inv_c(den, p, ctr).expect("x1 != x2");
                    let lam = mod_mul_c(num, inv, p, ctr);
                    let x3 = mod_sub(mod_mul_c(lam, lam, p, ctr), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, p), p, ctr), y1, p);
                    EcPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, pt: EcPoint, mut k: u64) -> EcPoint {
        let mut res = EcPoint::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        res
    }

    pub fn mul_c(&self, pt: EcPoint, mut k: u64, ctr: &mut OpCounter) -> EcPoint {
        let mut res = EcPoint::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add_c(res, base, ctr);
            }
            if k > 1 {
                base = self.add_c(base, base, ctr);
            }
            k >>= 1;
        }
        res
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> EcPoint {
        let p = self.p;
        loop {
            let x = rng.gen_range(0, p);
            let rhs = mod_add(
                mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if rhs == 0 {
                return EcPoint::Aff(x, 0);
            }
            if legendre_symbol(rhs, p) == 1 {
                let y = tonelli_shanks(rhs, p).expect("QR has sqrt");
                let y = if rng.next_u64() & 1 == 0 { y } else { p - y };
                return EcPoint::Aff(x, y);
            }
        }
    }
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p % 4 == 3 {
        let r = mod_pow(n, (p + 1) / 4, p);
        return if mod_mul(r, r, p) == n { Some(r) } else { None };
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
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
    Some(r)
}

/// Fast exact prime-order check via Shanks-Mestre BSGS on Hasse interval.
/// Returns Some(N) iff #E(F_p) == N is strictly prime (guaranteed for p >= 37).
pub fn exact_prime_order_if_prime(curve: &CurveFp, rng: &mut SplitMix64) -> Option<u64> {
    let p = curve.p;
    let pt = curve.random_point(rng);
    let h = 2 * isqrt_u64(p) + 1;
    let m = isqrt_u64(2 * h) + 1;

    // Baby steps: j*pt for j in 0..=m
    let mut baby: HashMap<u64, Vec<u64>> = HashMap::with_capacity((m + 1) as usize);
    let mut cur = EcPoint::Inf;
    for j in 0..=m {
        let key = match cur {
            EcPoint::Inf => u64::MAX,
            EcPoint::Aff(x, _) => x,
        };
        baby.entry(key).or_default().push(j);
        cur = curve.add(cur, pt);
    }

    let m_pt = curve.mul(pt, m);
    let neg_m_pt = curve.neg(m_pt);
    let base = curve.mul(pt, p + 1);
    let max_i = (h / m) + 2;

    let mut candidates = Vec::new();
    let mut pos = base;
    let mut neg = base;
    for i in 0..=max_i {
        for &(dir, q_pt) in &[(1i64, pos), (-1i64, neg)] {
            if i == 0 && dir == -1 {
                continue;
            }
            let key = match q_pt {
                EcPoint::Inf => u64::MAX,
                EcPoint::Aff(x, _) => x,
            };
            if let Some(js) = baby.get(&key) {
                for &j in js {
                    for &sgn in &[1i64, -1i64] {
                        let order_i = (p as i64 + 1) + dir * (i as i64) * (m as i64) + sgn * (j as i64);
                        if order_i > 0 {
                            let cand = order_i as u64;
                            let diff = cand.abs_diff(p + 1);
                            if diff <= h && curve.mul(pt, cand) == EcPoint::Inf {
                                candidates.push(cand);
                            }
                        }
                    }
                }
            }
        }
        pos = curve.add(pos, m_pt);
        neg = curve.add(neg, neg_m_pt);
    }

    candidates.sort_unstable();
    candidates.dedup();
    // Filter strictly prime candidates > 4*sqrt(p) (unique in Hasse interval!)
    let mut prime_cands: Vec<u64> = candidates
        .into_iter()
        .filter(|&n| n > 2 * h && is_prime(n))
        .collect();
    if prime_cands.len() != 1 {
        return None;
    }
    let n = prime_cands.pop().unwrap();
    // Double check on 3 independent random points
    for _ in 0..3 {
        let q = curve.random_point(rng);
        if curve.mul(q, n) != EcPoint::Inf {
            return None;
        }
    }
    Some(n)
}

// ============================================================================
// Panel 2: Reduced Tate Pairing Regular-Rep Embedding E(F_p) -> SL_2(F_p)
// for Supersingular k = 2 Curve y^2 = x^3 + x (p == 3 mod 4)
// ============================================================================

/// Computes e_N(P, phi(G)) = f_{N, P}((-x_G, i*y_G))^{(p^2 - 1)/N} in T_2(F_p)
/// and maps u + v*i |-> M(P) = [[u, -v], [v, u]] in SL_2(F_p).
pub fn k2_tate_sl2_embed_c(
    curve: &CurveFp,
    n: u64,
    p_pt: EcPoint,
    g_pt: EcPoint,
    ctr: &mut OpCounter,
) -> (Fp2, Mat2) {
    let p = curve.p;
    if p_pt == EcPoint::Inf {
        return (Fp2::ONE, Mat2::ID);
    }
    let EcPoint::Aff(px, py) = p_pt else { unreachable!() };
    let EcPoint::Aff(gx, gy) = g_pt else { unreachable!() };
    // P_2 = phi(G) = (-x_G, i * y_G) in E(F_{p^2})
    let qx = if gx == 0 { 0 } else { p - gx };
    let qy_im = gy; // y_Q = 0 + gy * i

    let mut t_pt = p_pt;
    let mut f = Fp2::ONE;
    let bits = 64 - n.leading_zeros();

    for bit_idx in (0..(bits - 1)).rev() {
        // 1. Doubling step on T
        if let EcPoint::Aff(tx, ty) = t_pt {
            let tx2 = mod_mul_c(tx, tx, p, ctr);
            let num = mod_add(mod_add(tx2, mod_add(tx2, tx2, p), p), 1, p);
            let den = mod_add(ty, ty, p);
            let inv = mod_inv_c(den, p, ctr).expect("odd order -> ty != 0");
            let lam = mod_mul_c(num, inv, p, ctr);
            let nx = mod_sub(mod_mul_c(lam, lam, p, ctr), mod_add(tx, tx, p), p);
            let ny = mod_sub(mod_mul_c(lam, mod_sub(tx, nx, p), p, ctr), ty, p);

            // l(P_2) = (i*qy_im - ty) - lam*(qx - tx)
            // real part: -ty - lam*(qx - tx); imag part: qy_im
            let dx = mod_sub(qx, tx, p);
            let l_re = mod_sub(0, mod_add(ty, mod_mul_c(lam, dx, p, ctr), p), p);
            let l_val = Fp2 { u: l_re, v: qy_im };

            f = f.sqr_c(p, ctr).mul_c(l_val, p, ctr);
            t_pt = EcPoint::Aff(nx, ny);
        }

        // 2. Addition step if bit is 1
        if (n >> bit_idx) & 1 == 1 {
            if let EcPoint::Aff(tx, ty) = t_pt {
                if tx == px {
                    // T = -P at the final step => vertical line (in F_p^*, vanishes on final exp)
                    t_pt = EcPoint::Inf;
                } else {
                    let num = mod_sub(py, ty, p);
                    let den = mod_sub(px, tx, p);
                    let inv = mod_inv_c(den, p, ctr).expect("tx != px");
                    let lam = mod_mul_c(num, inv, p, ctr);
                    let nx = mod_sub(mod_mul_c(lam, lam, p, ctr), mod_add(tx, px, p), p);
                    let ny = mod_sub(mod_mul_c(lam, mod_sub(tx, nx, p), p, ctr), ty, p);

                    let dx = mod_sub(qx, tx, p);
                    let l_re = mod_sub(0, mod_add(ty, mod_mul_c(lam, dx, p, ctr), p), p);
                    let l_val = Fp2 { u: l_re, v: qy_im };

                    f = f.mul_c(l_val, p, ctr);
                    t_pt = EcPoint::Aff(nx, ny);
                }
            }
        }
    }

    // Final exponentiation: f^{(p^2 - 1)/N} = (conj(f) * f^{-1})^{(p+1)/N}
    let f_inv = f.inv_c(p, ctr).expect("Miller output nonzero");
    let f_p_minus_1 = f.conj(p).mul_c(f_inv, p, ctr);
    let cofactor = (p + 1) / n;
    let e = f_p_minus_1.pow_c(cofactor, p, ctr);
    let mat = Mat2::rot(e.u, e.v, p);
    (e, mat)
}

/// Matched W=16 Brent Pollard rho on E(F_p) of prime order N (O(1) RAM: 608 B).
#[derive(Clone, Debug)]
pub struct EcRhoSolve {
    pub k_rec: u64,
    pub verified: bool,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub steps: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
}

pub fn solve_ec_pollard_rho_w16(
    curve: &CurveFp,
    g: EcPoint,
    q: EcPoint,
    n: u64,
    rng: &mut SplitMix64,
) -> EcRhoSolve {
    let t0 = Instant::now();
    let mut ctr = OpCounter::new();
    let mut total_steps = 0u64;
    // Working set: 16 table entries * (16B point + 16B coeffs) + 96B state = 608 B
    let peak_bytes = 16 * 32 + 96;

    loop {
        let mut step_p = [EcPoint::Inf; 16];
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        // Strictly increasing O(W) Teske W=16 walk table (zero duplicate steps)
        let g2 = curve.add_c(g, g, &mut ctr);
        let q2 = curve.add_c(q, q, &mut ctr);
        step_p[0] = curve.add_c(g, q, &mut ctr);
        step_a[0] = 1;
        step_b[0] = 1;
        step_p[1] = curve.add_c(g2, q, &mut ctr);
        step_a[1] = 2;
        step_b[1] = 1;
        step_p[2] = curve.add_c(g, q2, &mut ctr);
        step_a[2] = 1;
        step_b[2] = 2;
        for i in 3..16 {
            let i1 = i - 1;
            let i2 = (rng.next_u64() as usize) % (i - 1);
            step_p[i] = curve.add_c(step_p[i1], step_p[i2], &mut ctr);
            step_a[i] = mod_add(step_a[i1], step_a[i2], n);
            step_b[i] = mod_add(step_b[i1], step_b[i2], n);
        }

        let step_fn = |pt: EcPoint, a: u64, b: u64, ctr: &mut OpCounter| -> (EcPoint, u64, u64) {
            let key = match pt {
                EcPoint::Inf => 0u64,
                EcPoint::Aff(x, y) => x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ y,
            };
            let idx = ((key ^ (key >> 17)) & 15) as usize;
            let npt = curve.add_c(pt, step_p[idx], ctr);
            (npt, mod_add(a, step_a[idx], n), mod_add(b, step_b[idx], n))
        };

        let i0 = 2 + ((rng.next_u64() as usize) % 14);
        let a0 = step_a[i0];
        let b0 = step_b[i0];
        let x0 = step_p[i0];
        let (mut tx, mut ta, mut tb) = (x0, a0, b0);
        let (mut hx, mut ha, mut hb) = step_fn(x0, a0, b0, &mut ctr);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        while tx != hx {
            if power == lam {
                tx = hx;
                ta = ha;
                tb = hb;
                power *= 2;
                lam = 0;
            }
            let nxt = step_fn(hx, ha, hb, &mut ctr);
            hx = nxt.0;
            ha = nxt.1;
            hb = nxt.2;
            lam += 1;
            total_steps += 1;
        }

        let db = mod_sub(hb, tb, n);
        if db == 0 {
            continue;
        }
        let da = mod_sub(ta, ha, n);
        if let Some(inv_db) = mod_inv_c(db, n, &mut ctr) {
            let k_rec = mod_mul_c(da, inv_db, n, &mut ctr);
            if curve.mul(g, k_rec) == q {
                let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
                return EcRhoSolve {
                    k_rec,
                    verified: true,
                    fmul: ctr.fmul,
                    finv: ctr.finv,
                    ops30: ctr.ops30(),
                    steps: total_steps,
                    wall_ms,
                    peak_bytes,
                };
            }
        }
    }
}

// ============================================================================
// Panel 3B: Explicit Polynomial Coordinate-to-Matrix Lifts & Statistical Audit
// ============================================================================

pub fn lift_gl2_rot(x: u64, y: u64, p: u64) -> Mat2 {
    Mat2::rot(x, y, p)
}

pub fn lift_gl2_aff(x: u64, y: u64, p: u64) -> Mat2 {
    Mat2::new(x, y, 1, mod_add(x, 1, p), p)
}

pub fn lift_gl3_weier(x: u64, y: u64, a_coeff: u64, p: u64) -> Mat3 {
    let x2a = mod_add(mod_mul(x, x, p), a_coeff, p);
    Mat3 {
        m: [
            [x, y, 1],
            [y, x2a, x],
            [1, x, mod_add(y, 1, p)],
        ],
    }
}

/// Exact ROC AUC via Mann-Whitney U statistic with tie averaging.
pub fn roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(f64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut n_pos = 0u64;
    let mut n_neg = 0u64;
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for item in &pairs[i..j] {
            if item.1 == 1 {
                n_pos += 1;
                rank_sum_pos += avg_rank;
            } else {
                n_neg += 1;
            }
        }
        i = j;
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    (rank_sum_pos - (n_pos as f64) * ((n_pos + 1) as f64) * 0.5) / ((n_pos as f64) * (n_neg as f64))
}

/// Miller-Madow bias-corrected mutual information MI_bc (in bits) between
/// binned feature values in 0..n_bins and binary labels in {0, 1}.
pub fn miller_madow_mi_bits(bins: &[usize], labels: &[u8], n_bins: usize) -> f64 {
    let n = bins.len() as f64;
    assert_eq!(bins.len(), labels.len());
    let mut c_xy = vec![[0u64; 2]; n_bins];
    let mut c_x = vec![0u64; n_bins];
    let mut c_y = [0u64; 2];
    for (&b, &y) in bins.iter().zip(labels.iter()) {
        let bi = b % n_bins;
        let yi = (y & 1) as usize;
        c_xy[bi][yi] += 1;
        c_x[bi] += 1;
        c_y[yi] += 1;
    }
    let mut mi_raw = 0.0f64;
    let mut k_x = 0usize;
    let mut k_xy = 0usize;
    for b in 0..n_bins {
        if c_x[b] > 0 {
            k_x += 1;
        }
        for y in 0..2 {
            let nxy = c_xy[b][y];
            if nxy > 0 {
                k_xy += 1;
                let pxy = (nxy as f64) / n;
                let px = (c_x[b] as f64) / n;
                let py = (c_y[y] as f64) / n;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let k_y = usize::from(c_y[0] > 0) + usize::from(c_y[1] > 0);
    // Miller-Madow bias correction: (K_xy - K_x - K_y + 1) / (2 * N * ln 2)
    let df = (k_xy as isize - k_x as isize - k_y as isize + 1).max(0) as f64;
    let bias = df / (2.0 * n * std::f64::consts::LN_2);
    (mi_raw - bias).max(0.0)
}

// ============================================================================
// OLS Log-Log Regression with Exact 95% Student-t CI
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11 => 2.201,
        12 => 2.179,
        13 => 2.160,
        14 => 2.145,
        15 => 2.131,
        16 => 2.120,
        17 => 2.110,
        18 => 2.101,
        19 => 2.093,
        20 => 2.086,
        21 => 2.080,
        22 => 2.074,
        23 => 2.069,
        24 => 2.064,
        25 => 2.060,
        26 => 2.056,
        27 => 2.052,
        28 => 2.048,
        29 => 2.045,
        30 => 2.042,
        _ => 1.960 + 2.4 / (df as f64),
    }
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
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
        let res = y - (intercept + slope * x);
        sse += res * res;
    }
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let df = n - 2;
    let se_slope = if sxx > 0.0 && df > 0 {
        ((sse / (df as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    let t = t_crit_95(df);
    OlsFit {
        slope,
        intercept,
        r2,
        se_slope,
        ci95_lo: slope - t * se_slope,
        ci95_hi: slope + t * se_slope,
        n,
    }
}

// ============================================================================
// Corpus Generators (Deterministic from SEEDS.json)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1Prime {
    pub bits: u32,
    pub p: u64,
    pub r_split: u64,
    pub r_ns: u64,
}

/// Find prime p == 3 mod 4 of exact bit-length `bits` with large prime factors
/// r_split | (p-1) (>= p/10) and r_ns | (p+1) (>= p/12), squarefree cofactors.
pub fn sample_panel1_prime(bits: u32, rng: &mut SplitMix64, used: &[u64]) -> Panel1Prime {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut p = rng.gen_range(lo, hi);
        p = (p & !3) | 3;
        if p < lo || p >= hi || used.contains(&p) || !is_prime(p) {
            continue;
        }
        let f_minus = factor_u64(p - 1);
        let Some(&(r_split, e_s)) = f_minus.last() else {
            continue;
        };
        if e_s != 1 || r_split < p / 10 || gcd_u64(r_split, (p - 1) / r_split) != 1 {
            continue;
        }
        let f_plus = factor_u64(p + 1);
        let Some(&(r_ns, e_n)) = f_plus.last() else {
            continue;
        };
        if e_n != 1 || r_ns < p / 12 || gcd_u64(r_ns, (p + 1) / r_ns) != 1 {
            continue;
        }
        return Panel1Prime {
            bits,
            p,
            r_split,
            r_ns,
        };
    }
}

pub fn find_fp_subgroup_generator(p: u64, r: u64) -> u64 {
    let cof = (p - 1) / r;
    for base in 2..p {
        let g = mod_pow(base, cof, p);
        if g != 1 && mod_pow(g, r, p) == 1 {
            return g;
        }
    }
    panic!("no subgroup generator found");
}

pub fn find_t2_subgroup_generator(p: u64, r: u64, rng: &mut SplitMix64) -> Fp2 {
    let cof = (p + 1) / r;
    loop {
        let u = rng.gen_range(2, p - 1);
        let v = rng.gen_range(1, p - 1);
        let z = Fp2::new(u, v, p);
        let mut dummy = OpCounter::new();
        let Some(zi) = z.inv_c(p, &mut dummy) else {
            continue;
        };
        let t = z.conj(p).mul(zi, p); // z^{p-1} in T_2(F_p)
        let alpha = t.pow(cof, p);
        if alpha != Fp2::ONE && alpha.v != 0 && alpha.pow(r, p) == Fp2::ONE {
            return alpha;
        }
    }
}

pub fn random_gl2(p: u64, rng: &mut SplitMix64) -> Mat2 {
    loop {
        let m = Mat2::new(
            rng.gen_range(0, p),
            rng.gen_range(0, p),
            rng.gen_range(0, p),
            rng.gen_range(0, p),
            p,
        );
        if m.det(p) != 0 {
            return m;
        }
    }
}

#[derive(Clone, Debug)]
pub struct K2Curve {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub curve: CurveFp,
    pub g: EcPoint,
}

pub fn sample_k2_supersingular_curve(bits: u32, rng: &mut SplitMix64, used: &[u64]) -> K2Curve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut p = rng.gen_range(lo, hi);
        p = (p & !3) | 3;
        if p < lo || p >= hi || used.contains(&p) || !is_prime(p) {
            continue;
        }
        let f_plus = factor_u64(p + 1);
        let Some(&(n, e_n)) = f_plus.last() else {
            continue;
        };
        if e_n != 1 || n < (p + 1) / 12 || gcd_u64(n, (p + 1) / n) != 1 {
            continue;
        }
        let curve = CurveFp { p, a: 1, b: 0 };
        let cof = (p + 1) / n;
        let g = loop {
            let pt = curve.random_point(rng);
            let cand = curve.mul(pt, cof);
            if cand != EcPoint::Inf && curve.mul(cand, n) == EcPoint::Inf {
                break cand;
            }
        };
        return K2Curve {
            bits,
            p,
            n,
            curve,
            g,
        };
    }
}

#[derive(Clone, Debug)]
pub struct ColdCurve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: EcPoint,
}

pub fn sample_cold_prime_order_curve(bits: u32, rng: &mut SplitMix64, used_p: &[u64]) -> ColdCurve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let p = rng.gen_range(lo, hi) | 1;
        if p < lo || p >= hi || used_p.contains(&p) || !is_prime(p) {
            continue;
        }
        for _ in 0..48 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let curve = CurveFp { p, a, b };
            let mut local_rng = SplitMix64::new(
                p ^ a.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ b.wrapping_mul(0xBF58_476D_1CE4_E5B9),
            );
            if let Some(n) = exact_prime_order_if_prime(&curve, &mut local_rng) {
                if n == p || n == p + 1 {
                    continue; // exclude anomalous and supersingular
                }
                let g = loop {
                    let pt = curve.random_point(&mut local_rng);
                    if pt != EcPoint::Inf && curve.mul(pt, n) == EcPoint::Inf {
                        break pt;
                    }
                };
                return ColdCurve { p, a, b, n, g, bits };
            }
        }
    }
}

/// Directly check whether prime N divides |GL_d(F_p)| = p^{d(d-1)/2} * prod_{i=1}^d (p^i - 1).
/// Since N is prime and N != p, N | |GL_d(F_p)| iff exists i in 1..=d with p^i == 1 (mod N).
pub fn prime_divides_gl_order(n: u64, q: u64, d: u64) -> bool {
    if n == q {
        return true;
    }
    let mut cur = q % n;
    for _ in 1..=d {
        if cur == 1 {
            return true;
        }
        cur = mod_mul(cur, q % n, n);
    }
    false
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gl2_unipotent_o1_exact() {
        let mut rng = SplitMix64::new(1001);
        for bits in [12u32, 16, 20, 22] {
            let pr = sample_panel1_prime(bits, &mut rng, &[]);
            let p = pr.p;
            let p_mat = random_gl2(p, &mut rng);
            let p_inv = p_mat.inv(p).unwrap();
            let a_val = rng.gen_range(1, p);
            let u = Mat2::new(1, a_val, 0, 1, p);
            let a = p_mat.mul(u, p).mul(p_inv, p);
            let k = rng.gen_range(2, p - 1);
            let b = a.pow(k, p);
            let sol = solve_gl2_unipotent_o1(a, b, p);
            assert!(sol.verified);
            assert_eq!(sol.k_rec, k);
            assert_eq!(sol.fmul, 1);
            assert_eq!(sol.finv, 1);
        }
    }

    #[test]
    fn test_gl2_split_mw_ic_and_rho_exact() {
        let mut rng = SplitMix64::new(2002);
        for bits in [12u32, 15, 18] {
            let pr = sample_panel1_prime(bits, &mut rng, &[]);
            let p = pr.p;
            let r = pr.r_split;
            let l1 = find_fp_subgroup_generator(p, r);
            let l2 = mod_pow(l1, rng.gen_range(2, r - 1), p);
            let p_mat = random_gl2(p, &mut rng);
            let p_inv = p_mat.inv(p).unwrap();
            let diag = Mat2::new(l1, 0, 0, l2, p);
            let a = p_mat.mul(diag, p).mul(p_inv, p);
            let k = rng.gen_range(2, r - 1);
            let b = a.pow(k, p);

            let sol_ic = solve_gl2_split_mw_ic(a, b, p, r, &mut rng);
            assert!(sol_ic.verified);
            assert_eq!(sol_ic.k_rec, k);

            let sol_rho = solve_mat2_pollard_rho_w16(a, b, p, r, &mut rng);
            assert!(sol_rho.verified);
            assert_eq!(sol_rho.k_rec, k);
        }
    }

    #[test]
    fn test_sl2_nonsplit_mw_zi_ic_and_rho_exact() {
        let mut rng = SplitMix64::new(3003);
        for bits in [12u32, 15, 18] {
            let pr = sample_panel1_prime(bits, &mut rng, &[]);
            let p = pr.p;
            let r = pr.r_ns;
            let alpha = find_t2_subgroup_generator(p, r, &mut rng);
            assert_eq!(alpha.norm(p), 1);
            let rot = Mat2::rot(alpha.u, alpha.v, p);
            assert_eq!(rot.det(p), 1);
            let p_mat = random_gl2(p, &mut rng);
            let p_inv = p_mat.inv(p).unwrap();
            let a = p_mat.mul(rot, p).mul(p_inv, p);
            let k = rng.gen_range(2, r - 1);
            let b = a.pow(k, p);

            let sol_ic = solve_sl2_nonsplit_mw_ic(a, b, p, r, &mut rng);
            assert!(sol_ic.verified);
            assert_eq!(sol_ic.k_rec, k);

            let sol_rho = solve_mat2_pollard_rho_w16(a, b, p, r, &mut rng);
            assert!(sol_rho.verified);
            assert_eq!(sol_rho.k_rec, k);
        }
    }

    #[test]
    fn test_k2_tate_sl2_embedding_homomorphism_and_solve() {
        let mut rng = SplitMix64::new(4004);
        for bits in [12u32, 16] {
            let kc = sample_k2_supersingular_curve(bits, &mut rng, &[]);
            let mut ctr = OpCounter::new();
            let (_, mg) = k2_tate_sl2_embed_c(&kc.curve, kc.n, kc.g, kc.g, &mut ctr);
            assert_ne!(mg, Mat2::ID);
            assert_eq!(mg.det(kc.p), 1);
            assert_eq!(mg.pow(kc.n, kc.p), Mat2::ID);

            for _ in 0..25 {
                let s1 = rng.gen_range(1, kc.n);
                let s2 = rng.gen_range(1, kc.n);
                let p1 = kc.curve.mul(kc.g, s1);
                let p2 = kc.curve.mul(kc.g, s2);
                let p12 = kc.curve.add(p1, p2);
                let (_, m1) = k2_tate_sl2_embed_c(&kc.curve, kc.n, p1, kc.g, &mut ctr);
                let (_, m2) = k2_tate_sl2_embed_c(&kc.curve, kc.n, p2, kc.g, &mut ctr);
                let (_, m12) = k2_tate_sl2_embed_c(&kc.curve, kc.n, p12, kc.g, &mut ctr);
                assert_eq!(m1.det(kc.p), 1);
                assert_eq!(m12, m1.mul(m2, kc.p));
            }

            let k = rng.gen_range(2, kc.n - 1);
            let q = kc.curve.mul(kc.g, k);
            let (_, mq) = k2_tate_sl2_embed_c(&kc.curve, kc.n, q, kc.g, &mut ctr);
            let sol = solve_sl2_nonsplit_mw_ic(mg, mq, kc.p, kc.n, &mut rng);
            assert!(sol.verified);
            assert_eq!(sol.k_rec, k);
            assert_eq!(kc.curve.mul(kc.g, sol.k_rec), q);
        }
    }

    #[test]
    fn test_cold_curve_rep_dim_and_pollard_rho() {
        let mut rng = SplitMix64::new(5005);
        let cc = sample_cold_prime_order_curve(14, &mut rng, &[]);
        let d_min = multiplicative_order(cc.p, cc.n);
        assert!(d_min > 32);
        assert!(!prime_divides_gl_order(cc.n, cc.p, 32));
        assert!(prime_divides_gl_order(cc.n, cc.p, d_min));

        let curve = CurveFp {
            p: cc.p,
            a: cc.a,
            b: cc.b,
        };
        let k = rng.gen_range(2, cc.n - 1);
        let q = curve.mul(cc.g, k);
        let rho = solve_ec_pollard_rho_w16(&curve, cc.g, q, cc.n, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.k_rec, k);
        assert!(rho.peak_bytes < 1024);
    }

    #[test]
    fn test_auc_and_mi_sanity() {
        let scores = vec![0.1, 0.2, 0.8, 0.9];
        let labels = vec![0, 0, 1, 1];
        assert!((roc_auc(&scores, &labels) - 1.0).abs() < 1e-12);
        let bins = vec![0, 0, 1, 1];
        assert!(miller_madow_mi_bits(&bins, &labels, 2) > 0.5);
    }
}
