//! Ordinary binary elliptic curves, exact closed-form characteristic-2 Velu
//! isogenies (forward + algebraic dual), and extension-field torsion kernel builders
//! for Panel 1 (`m in {29, 37, 41, 51}`) and Panel 2 (`m in {131, 163, 233, 283}`).

use crate::bigint::{sha256_hex, BigUint};
use crate::gf2m::{Gf320Ctx, Gf64Ctx, F320};
use std::collections::HashSet;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SplitMix64(pub u64);

impl SplitMix64 {
    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
}

/* ==================== Panel 1: 64-bit Binary Curves (m <= 63) ==================== */

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Pt64 {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Pt64 {
    pub const INF: Self = Self {
        x: 0,
        y: 0,
        inf: true,
    };
    #[inline]
    pub fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Ec64 {
    pub f: Gf64Ctx,
    pub a: u64,
    pub b: u64,
}

impl Ec64 {
    pub fn new(f: Gf64Ctx, a: u64, b: u64) -> Self {
        Self { f, a, b }
    }

    #[inline]
    pub fn on_curve(&self, p: Pt64) -> bool {
        if p.inf {
            return true;
        }
        let x2 = self.f.sqr(p.x);
        let lhs = self.f.sqr(p.y) ^ self.f.mul(p.x, p.y);
        let rhs = self.f.mul(x2, p.x) ^ self.f.mul(self.a, x2) ^ self.b;
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, p: Pt64) -> Pt64 {
        if p.inf {
            p
        } else {
            Pt64::new(p.x, p.y ^ p.x)
        }
    }

    #[inline]
    pub fn tau(&self, p: Pt64) -> Pt64 {
        if p.inf {
            p
        } else {
            Pt64::new(self.f.sqr(p.x), self.f.sqr(p.y))
        }
    }

    #[inline]
    pub fn add(&self, p: Pt64, q: Pt64) -> Pt64 {
        if p.inf {
            return q;
        }
        if q.inf {
            return p;
        }
        if p.x == q.x {
            if p.y != q.y || p.x == 0 {
                return Pt64::INF;
            }
            let lam = p.x ^ self.f.mul(p.y, self.f.inv(p.x));
            let x3 = self.f.sqr(lam) ^ lam ^ self.a;
            let y3 = self.f.sqr(p.x) ^ self.f.mul(lam ^ 1, x3);
            return Pt64::new(x3, y3);
        }
        let lam = self.f.mul(p.y ^ q.y, self.f.inv(p.x ^ q.x));
        let x3 = self.f.sqr(lam) ^ lam ^ p.x ^ q.x ^ self.a;
        let y3 = self.f.mul(lam, p.x ^ x3) ^ x3 ^ p.y;
        Pt64::new(x3, y3)
    }

    /// Fast x-only Lopez-Dahab Montgomery ladder: returns true iff `[k] P == O`.
    pub fn x_ladder_is_inf(&self, x_in: u64, k: u64) -> bool {
        if k == 0 {
            return true;
        }
        if k == 1 {
            return false;
        }
        let mut x1 = x_in;
        let mut z1 = 1u64;
        let z2_init = self.f.sqr(x_in);
        let mut x2 = self.f.sqr(z2_init) ^ self.b;
        let mut z2 = z2_init;
        let top = 63 - k.leading_zeros();
        for bit in (0..top).rev() {
            let t1 = self.f.mul(x1, z2);
            let t2 = self.f.mul(x2, z1);
            let z_add = self.f.sqr(t1 ^ t2);
            let x_add = self.f.mul(x_in, z_add) ^ self.f.mul(t1, t2);
            if ((k >> bit) & 1) != 0 {
                x1 = x_add;
                z1 = z_add;
                let a = self.f.sqr(x2);
                let b = self.f.sqr(z2);
                z2 = self.f.mul(a, b);
                x2 = self.f.sqr(a) ^ self.f.mul(self.b, self.f.sqr(b));
            } else {
                x2 = x_add;
                z2 = z_add;
                let a = self.f.sqr(x1);
                let b = self.f.sqr(z1);
                z1 = self.f.mul(a, b);
                x1 = self.f.sqr(a) ^ self.f.mul(self.b, self.f.sqr(b));
            }
        }
        z1 == 0
    }

    pub fn smul(&self, mut k: u64, mut base: Pt64) -> Pt64 {
        let mut acc = Pt64::INF;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn lift_x(&self, x: u64) -> Option<Pt64> {
        if x == 0 {
            return None;
        }
        let inv_x2 = self.f.inv(self.f.sqr(x));
        let rhs = x ^ self.a ^ self.f.mul(self.b, inv_x2);
        if self.f.trace(rhs) != 0 {
            return None;
        }
        let t = self.f.half_trace(rhs);
        let y = self.f.mul(x, t);
        Some(Pt64::new(x, y))
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Pt64 {
        loop {
            let x = rng.next_u64() & self.f.mask;
            if let Some(p) = self.lift_x(x) {
                return if (rng.next_u64() & 1) != 0 {
                    self.neg(p)
                } else {
                    p
                };
            }
        }
    }

    pub fn random_subgroup_point(&self, rng: &mut SplitMix64, cofactor: u64, r: u64) -> Pt64 {
        loop {
            let p = self.random_point(rng);
            let q = self.smul(cofactor, p);
            if !q.inf && self.smul(r, q).inf {
                return q;
            }
        }
    }

    /// Fast randomized order check: verifies `[n] P == O` on `trials` random points.
    pub fn check_order_prob(&self, n: u64, rng: &mut SplitMix64, trials: usize) -> bool {
        for _ in 0..trials {
            let p = self.random_point(rng);
            if !self.x_ladder_is_inf(p.x, n) {
                return false;
            }
        }
        true
    }
}

/// Exact closed-form characteristic-2 Velu isogeny over `F_{2^m}` (`m <= 63`).
#[derive(Clone, Debug)]
pub struct VeluMap64 {
    pub a: u64,
    pub b_dom: u64,
    pub b_cod: u64,
    pub ell: u64,
    pub s1: u64,
    pub negate_y: bool,
    /// Monic kernel polynomial `h(X) = sum h[k] X^k` of degree `s = (ell - 1)/2`.
    pub h: Vec<u64>,
}

impl VeluMap64 {
    pub fn from_kernel(f: &Gf64Ctx, a: u64, b_dom: u64, ell: u64, h: Vec<u64>) -> Self {
        let s = ((ell - 1) / 2) as usize;
        assert_eq!(h.len(), s + 1);
        assert_eq!(h[s], 1);
        let s1 = h[s - 1];
        let b_cod = b_dom ^ s1 ^ f.sqr(s1);
        Self {
            a,
            b_dom,
            b_cod,
            ell,
            s1,
            negate_y: false,
            h,
        }
    }

    /// Fast Lucas mod-4 Horner evaluation of Hasse derivatives `h0, h1, h2, h3` (1 mul/coeff!).
    pub fn eval(&self, f: &Gf64Ctx, p: Pt64) -> Pt64 {
        if p.inf {
            return Pt64::INF;
        }
        let x = p.x;
        let y = p.y;
        let x2 = f.sqr(x);
        let x3 = f.mul(x2, x);
        let x4 = f.sqr(x2);
        let mut s0 = 0u64;
        let mut s1 = 0u64;
        let mut s2 = 0u64;
        let mut s3 = 0u64;
        let max_q = (self.h.len() - 1) / 4;
        for q in (0..=max_q).rev() {
            let base = 4 * q;
            s0 = f.mul(s0, x4) ^ self.h[base];
            if base + 1 < self.h.len() {
                s1 = f.mul(s1, x4) ^ self.h[base + 1];
            } else {
                s1 = f.mul(s1, x4);
            }
            if base + 2 < self.h.len() {
                s2 = f.mul(s2, x4) ^ self.h[base + 2];
            } else {
                s2 = f.mul(s2, x4);
            }
            if base + 3 < self.h.len() {
                s3 = f.mul(s3, x4) ^ self.h[base + 3];
            } else {
                s3 = f.mul(s3, x4);
            }
        }
        let h0 = s0 ^ f.mul(x, s1) ^ f.mul(x2, s2) ^ f.mul(x3, s3);
        if h0 == 0 {
            return Pt64::INF;
        }
        let h1 = s1 ^ f.mul(x2, s3);
        let h2 = s2 ^ f.mul(x, s3);
        let h3 = s3;
        let inv0 = f.inv(h0);
        let e1 = f.mul(h1, inv0);
        let e2 = f.mul(h2, inv0);
        let e3 = f.mul(h3, inv0);
        let xe1 = f.mul(x, e1);
        let x_out = x ^ xe1 ^ f.sqr(xe1);
        let e1_2 = f.sqr(e1);
        let e1_3 = f.mul(e1_2, e1);
        let p3 = e1_3 ^ f.mul(e1, e2) ^ e3;
        let y_out = y
            ^ f.mul(y, e1 ^ f.mul(x, e1_2))
            ^ f.mul(x2, e1 ^ e1_2)
            ^ f.mul(x3, e1_2 ^ p3);
        let y_out = if self.negate_y {
            y_out ^ x_out
        } else {
            y_out
        };
        Pt64::new(x_out, y_out)
    }

    pub fn kernel_sha256(&self) -> String {
        let mut buf = Vec::with_capacity(self.h.len() * 8);
        for &c in &self.h {
            buf.extend_from_slice(&c.to_le_bytes());
        }
        sha256_hex(&buf)
    }
}

/* ==================== Extension Tower over Gf64Ctx (`F_{(2^m)^d}`) ==================== */

/// Extension field `L = F_{2^m}[Y] / (Y^d + sum_{t in taps} c_t Y^t)`.
#[derive(Clone, Debug)]
pub struct Tower64 {
    pub f: Gf64Ctx,
    pub d: usize,
    /// Sparse low terms `(degree, coeff_in_F2m)`.
    pub g_terms: Vec<(usize, u64)>,
}

impl Tower64 {
    pub fn new(f: Gf64Ctx, d: usize, g_terms: Vec<(usize, u64)>) -> Self {
        Self { f, d, g_terms }
    }

    pub fn zero(&self) -> Vec<u64> {
        vec![0u64; self.d]
    }
    pub fn one(&self) -> Vec<u64> {
        let mut v = vec![0u64; self.d];
        v[0] = 1;
        v
    }
    pub fn is_zero(&self, a: &[u64]) -> bool {
        a.iter().all(|&x| x == 0)
    }

    pub fn add(&self, a: &[u64], b: &[u64]) -> Vec<u64> {
        a.iter().zip(b.iter()).map(|(&x, &y)| x ^ y).collect()
    }

    fn kara_rec(&self, out: &mut [u64], a: &[u64], b: &[u64], scratch: &mut [u64]) {
        let n = a.len();
        if n <= 16 {
            let mut acc = [0u128; 32];
            for (i, &ai) in a.iter().enumerate() {
                if ai == 0 {
                    continue;
                }
                let a1 = ai as u128;
                let a2 = a1 << 1;
                let a4 = a1 << 2;
                let a8 = a1 << 3;
                let tbl: [u128; 16] = [
                    0,
                    a1,
                    a2,
                    a2 ^ a1,
                    a4,
                    a4 ^ a1,
                    a4 ^ a2,
                    a4 ^ a2 ^ a1,
                    a8,
                    a8 ^ a1,
                    a8 ^ a2,
                    a8 ^ a2 ^ a1,
                    a8 ^ a4,
                    a8 ^ a4 ^ a1,
                    a8 ^ a4 ^ a2,
                    a8 ^ a4 ^ a2 ^ a1,
                ];
                for (j, &bj) in b.iter().enumerate() {
                    if bj == 0 {
                        continue;
                    }
                    let mut p = tbl[(bj & 0xF) as usize]
                        ^ (tbl[((bj >> 4) & 0xF) as usize] << 4)
                        ^ (tbl[((bj >> 8) & 0xF) as usize] << 8)
                        ^ (tbl[((bj >> 12) & 0xF) as usize] << 12)
                        ^ (tbl[((bj >> 16) & 0xF) as usize] << 16)
                        ^ (tbl[((bj >> 20) & 0xF) as usize] << 20)
                        ^ (tbl[((bj >> 24) & 0xF) as usize] << 24)
                        ^ (tbl[((bj >> 28) & 0xF) as usize] << 28);
                    let hi = bj >> 32;
                    if hi != 0 {
                        p ^= (tbl[(hi & 0xF) as usize] << 32)
                            ^ (tbl[((hi >> 4) & 0xF) as usize] << 36)
                            ^ (tbl[((hi >> 8) & 0xF) as usize] << 40)
                            ^ (tbl[((hi >> 12) & 0xF) as usize] << 44)
                            ^ (tbl[((hi >> 16) & 0xF) as usize] << 48);
                    }
                    acc[i + j] ^= p;
                }
            }
            for k in 0..(2 * n) {
                out[k] = self.f.reduce(acc[k]);
            }
            return;
        }
        let h = n / 2;
        let big = n - h;
        let (sa, rest) = scratch.split_at_mut(big);
        let (sb, rest) = rest.split_at_mut(big);
        let (mid, next_scr) = rest.split_at_mut(2 * big);
        for i in 0..big {
            sa[i] = a[h + i] ^ if i < h { a[i] } else { 0 };
            sb[i] = b[h + i] ^ if i < h { b[i] } else { 0 };
        }
        self.kara_rec(&mut out[..2 * h], &a[..h], &b[..h], next_scr);
        self.kara_rec(&mut out[2 * h..2 * n], &a[h..], &b[h..], next_scr);
        self.kara_rec(mid, sa, sb, next_scr);
        for i in 0..2 * h {
            mid[i] ^= out[i];
        }
        for i in 0..2 * big {
            mid[i] ^= out[2 * h + i];
        }
        for i in 0..2 * big {
            out[h + i] ^= mid[i];
        }
    }

    fn reduce_poly_into(&self, tmp: &mut [u64], out: &mut [u64]) {
        let d = self.d;
        for k in (d..2 * d).rev() {
            let v = tmp[k];
            if v != 0 {
                let sh = k - d;
                for &(t, coeff) in &self.g_terms {
                    let term = if coeff == 1 { v } else { self.f.mul(v, coeff) };
                    tmp[sh + t] ^= term;
                }
            }
        }
        out[..d].copy_from_slice(&tmp[..d]);
    }

    pub fn mul(&self, a: &[u64], b: &[u64]) -> Vec<u64> {
        let mut prod = vec![0u64; 2 * self.d];
        let mut scratch = vec![0u64; 8 * self.d + 64];
        self.kara_rec(&mut prod, a, b, &mut scratch);
        let mut out = vec![0u64; self.d];
        self.reduce_poly_into(&mut prod, &mut out);
        out
    }

    pub fn sqr(&self, a: &[u64]) -> Vec<u64> {
        let mut tmp = vec![0u64; 2 * self.d];
        for (i, &v) in a.iter().enumerate() {
            if v != 0 {
                tmp[2 * i] = self.f.sqr(v);
            }
        }
        let mut out = vec![0u64; self.d];
        self.reduce_poly_into(&mut tmp, &mut out);
        out
    }

    pub fn mul_scalar(&self, a: &[u64], s: u64) -> Vec<u64> {
        a.iter().map(|&x| self.f.mul(x, s)).collect()
    }

    /// Extended Euclidean inverse in `F_{2^m}[Y]/(g(Y))` (`O(d^2)` in base field, super fast!).
    pub fn inv(&self, a: &[u64]) -> Vec<u64> {
        let deg_of = |p: &[u64]| -> isize {
            for i in (0..p.len()).rev() {
                if p[i] != 0 {
                    return i as isize;
                }
            }
            -1
        };
        let mut u = a.to_vec();
        let mut v = vec![0u64; self.d + 1];
        v[self.d] = 1;
        for &(t, c) in &self.g_terms {
            v[t] ^= c;
        }
        let mut g1 = vec![0u64; self.d + 1];
        g1[0] = 1;
        let mut g2 = vec![0u64; self.d + 1];
        while deg_of(&u) > 0 {
            let du = deg_of(&u);
            let dv = deg_of(&v);
            if du < dv {
                std::mem::swap(&mut u, &mut v);
                std::mem::swap(&mut g1, &mut g2);
                continue;
            }
            let diff = (du - dv) as usize;
            let coef = self.f.mul(u[du as usize], self.f.inv(v[dv as usize]));
            for i in 0..=(dv as usize) {
                if v[i] != 0 {
                    u[i + diff] ^= self.f.mul(coef, v[i]);
                }
            }
            for i in 0..self.d {
                if g2[i] != 0 && i + diff <= self.d {
                    g1[i + diff] ^= self.f.mul(coef, g2[i]);
                }
            }
        }
        assert_eq!(deg_of(&u), 0, "Tower64::inv non-invertible");
        let inv_c = self.f.inv(u[0]);
        g1[..self.d].iter().map(|&x| self.f.mul(x, inv_c)).collect()
    }

    /// Frobenius `x -> x^{2^m}` (q-power map in `L/F_{2^m}`).
    pub fn frob_q(&self, a: &[u64]) -> Vec<u64> {
        let mut cur = a.to_vec();
        for _ in 0..self.f.m {
            cur = self.sqr(&cur);
        }
        cur
    }

    /// Precompute matrix `Y^{i * q}` (`i = 0..d-1`) so `frob_q_fast` takes `O(d^2)` base ops!
    pub fn build_frob_q_table(&self) -> Vec<Vec<u64>> {
        let mut y = self.zero();
        y[1] = 1;
        let yq = self.frob_q(&y);
        let mut tbl = Vec::with_capacity(self.d);
        tbl.push(self.one());
        if self.d > 1 {
            tbl.push(yq.clone());
        }
        for i in 2..self.d {
            let prev = &tbl[i - 1];
            tbl.push(self.mul(prev, &yq));
        }
        tbl
    }

    pub fn frob_q_fast(&self, a: &[u64], tbl: &[Vec<u64>]) -> Vec<u64> {
        let mut out = self.zero();
        for (i, &ai) in a.iter().enumerate() {
            if ai != 0 {
                let row = &tbl[i];
                for j in 0..self.d {
                    if row[j] != 0 {
                        out[j] ^= self.f.mul(ai, row[j]);
                    }
                }
            }
        }
        out
    }

    pub fn mul_into(&self, out: &mut [u64], a: &[u64], b: &[u64], prod: &mut [u64], scratch: &mut [u64]) {
        self.kara_rec(prod, a, b, scratch);
        self.reduce_poly_into(prod, out);
    }

    pub fn sqr_into(&self, out: &mut [u64], a: &[u64], tmp: &mut [u64]) {
        tmp[..2 * self.d].fill(0);
        for (i, &v) in a.iter().enumerate() {
            if v != 0 {
                tmp[2 * i] = self.f.sqr(v);
            }
        }
        self.reduce_poly_into(tmp, out);
    }

    /// x-only Montgomery ladder on `y^2 + x y = x^3 + a x^2 + b` (`b in F_{2^m}`), zero-alloc inner loop!
    pub fn x_ladder(&self, x_in: &[u64], b: u64, k: &BigUint) -> Option<Vec<u64>> {
        if k.is_zero() {
            return None;
        }
        if k.is_one() {
            return Some(x_in.to_vec());
        }
        let d = self.d;
        let mut x1 = x_in.to_vec();
        let mut z1 = self.one();
        let mut z2 = self.sqr(x_in);
        let mut x2 = self.sqr(&z2);
        x2[0] ^= b;
        let mut t1 = vec![0u64; d];
        let mut t2 = vec![0u64; d];
        let mut s12 = vec![0u64; d];
        let mut z_add = vec![0u64; d];
        let mut x_add = vec![0u64; d];
        let mut t12 = vec![0u64; d];
        let mut a = vec![0u64; d];
        let mut bb = vec![0u64; d];
        let mut a2 = vec![0u64; d];
        let mut b2 = vec![0u64; d];
        let mut prod = vec![0u64; 2 * d];
        let mut scratch = vec![0u64; 8 * d + 64];

        for bit in (0..k.bit_len() - 1).rev() {
            self.mul_into(&mut t1, &x1, &z2, &mut prod, &mut scratch);
            self.mul_into(&mut t2, &x2, &z1, &mut prod, &mut scratch);
            for i in 0..d {
                s12[i] = t1[i] ^ t2[i];
            }
            self.sqr_into(&mut z_add, &s12, &mut prod);
            self.mul_into(&mut x_add, x_in, &z_add, &mut prod, &mut scratch);
            self.mul_into(&mut t12, &t1, &t2, &mut prod, &mut scratch);
            for i in 0..d {
                x_add[i] ^= t12[i];
            }
            if k.bit(bit) {
                x1.copy_from_slice(&x_add);
                z1.copy_from_slice(&z_add);
                self.sqr_into(&mut a, &x2, &mut prod);
                self.sqr_into(&mut bb, &z2, &mut prod);
                self.mul_into(&mut z2, &a, &bb, &mut prod, &mut scratch);
                self.sqr_into(&mut a2, &a, &mut prod);
                self.sqr_into(&mut b2, &bb, &mut prod);
                if b == 1 {
                    for i in 0..d {
                        x2[i] = a2[i] ^ b2[i];
                    }
                } else {
                    for i in 0..d {
                        x2[i] = a2[i] ^ self.f.mul(b2[i], b);
                    }
                }
            } else {
                x2.copy_from_slice(&x_add);
                z2.copy_from_slice(&z_add);
                self.sqr_into(&mut a, &x1, &mut prod);
                self.sqr_into(&mut bb, &z1, &mut prod);
                self.mul_into(&mut z1, &a, &bb, &mut prod, &mut scratch);
                self.sqr_into(&mut a2, &a, &mut prod);
                self.sqr_into(&mut b2, &bb, &mut prod);
                if b == 1 {
                    for i in 0..d {
                        x1[i] = a2[i] ^ b2[i];
                    }
                } else {
                    for i in 0..d {
                        x1[i] = a2[i] ^ self.f.mul(b2[i], b);
                    }
                }
            }
        }
        if self.is_zero(&z1) {
            None
        } else {
            let iz = self.inv(&z1);
            Some(self.mul(&x1, &iz))
        }
    }

    /// Evaluate Velu x-map `X'(x) = x + x*(h'(x)/h(x)) + (x*h'(x)/h(x))^2` in `L`.
    pub fn eval_velu_x(&self, x: &[u64], h: &[u64]) -> Vec<u64> {
        let deg = h.len() - 1;
        let mut h0 = self.zero();
        for k in (0..=deg).rev() {
            h0 = self.mul(&h0, x);
            h0[0] ^= h[k];
        }
        let x2 = self.sqr(x);
        let mut h1 = self.zero();
        let top_odd = if (deg & 1) == 1 { deg } else { deg - 1 };
        let mut k = top_odd as isize;
        while k >= 1 {
            h1 = self.mul(&h1, &x2);
            h1[0] ^= h[k as usize];
            k -= 2;
        }
        let inv0 = self.inv(&h0);
        let e1 = self.mul(&h1, &inv0);
        let xe1 = self.mul(x, &e1);
        let xe1_2 = self.sqr(&xe1);
        self.add(&self.add(x, &xe1), &xe1_2)
    }

    /// Exact `O(d^2)` trace vector `tr_vec[k] = Tr_{L/K}(Y^k)` (`k = 0..d-1`) via Newton's identities
    /// for `g(Y) = Y^d + sum_{(t, c)} c Y^t` in characteristic 2.
    pub fn build_trace_vec(&self) -> Vec<u64> {
        let d = self.d;
        let mut c = vec![0u64; d];
        for &(t, coeff) in &self.g_terms {
            c[t] ^= coeff;
        }
        // Elementary symmetric polynomials e_j = c[d - j] (for j = 1..=d)
        let mut p = vec![0u64; d];
        p[0] = (d & 1) as u64;
        for k in 1..d {
            let mut acc = if (k & 1) == 1 { c[d - k] } else { 0 };
            for j in 1..k {
                let ej = c[d - j];
                if ej != 0 && p[k - j] != 0 {
                    acc ^= self.f.mul(ej, p[k - j]);
                }
            }
            p[k] = acc;
        }
        p
    }

    /// Minimal polynomial over `F_{2^m}` of `x` (degree `d`).
    pub fn minpoly_of(&self, x: &[u64], frob_tbl: &[Vec<u64>], tr_vec: &[u64]) -> Vec<u64> {
        if self.d > 24 {
            let trace_k = |v: &[u64]| -> u64 {
                let mut acc = 0u64;
                for i in 0..self.d {
                    if v[i] != 0 && tr_vec[i] != 0 {
                        acc ^= self.f.mul(v[i], tr_vec[i]);
                    }
                }
                acc
            };
            let n = 2 * self.d;
            let mut s = vec![0u64; n];
            let mut p = self.one();
            for item in &mut s {
                *item = trace_k(&p);
                p = self.mul(&p, x);
            }
            return bm_gf64(&self.f, &s, self.d);
        }
        let mut conjs = Vec::with_capacity(self.d);
        let mut cur = x.to_vec();
        for _ in 0..self.d {
            conjs.push(cur.clone());
            cur = self.frob_q_fast(&cur, frob_tbl);
        }
        let mut poly: Vec<Vec<u64>> = vec![self.one()];
        for c in &conjs {
            let mut next = vec![self.zero(); poly.len() + 1];
            for (i, coeff) in poly.iter().enumerate() {
                next[i] = self.add(&next[i], &self.mul(coeff, c));
                next[i + 1] = self.add(&next[i + 1], coeff);
            }
            poly = next;
        }
        poly.into_iter().map(|v| v[0]).collect()
    }
}

/// Berlekamp-Massey over `Gf64Ctx`, returning reversed monic polynomial of degree `L`.
pub fn bm_gf64(f: &Gf64Ctx, s: &[u64], expected_deg: usize) -> Vec<u64> {
    let n = s.len();
    let mut c = vec![0u64; n + 1];
    let mut b = vec![0u64; n + 1];
    c[0] = 1;
    b[0] = 1;
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;
    for i in 0..n {
        let mut d = s[i];
        for j in 1..=l {
            if c[j] != 0 && s[i - j] != 0 {
                d ^= f.mul(c[j], s[i - j]);
            }
        }
        if d == 0 {
            m += 1;
        } else if 2 * l <= i {
            let t = c.clone();
            let coef = f.mul(d, f.inv(bb));
            for j in 0..=(n - m) {
                if b[j] != 0 {
                    c[j + m] ^= f.mul(coef, b[j]);
                }
            }
            l = i + 1 - l;
            b = t;
            bb = d;
            m = 1;
        } else {
            let coef = f.mul(d, f.inv(bb));
            for j in 0..=(n - m) {
                if b[j] != 0 {
                    c[j + m] ^= f.mul(coef, b[j]);
                }
            }
            m += 1;
        }
    }
    assert_eq!(l, expected_deg, "BM degree mismatch");
    (0..=l).map(|k| c[l - k]).collect()
}

/// Multiply a list of polynomials over `Gf64Ctx` via balanced product tree.
pub fn poly_product_tree_gf64(f: &Gf64Ctx, polys: &[Vec<u64>]) -> Vec<u64> {
    if polys.is_empty() {
        return vec![1];
    }
    if polys.len() == 1 {
        return polys[0].clone();
    }
    let mid = polys.len() / 2;
    let left = poly_product_tree_gf64(f, &polys[..mid]);
    let right = poly_product_tree_gf64(f, &polys[mid..]);
    let mut out = vec![0u64; left.len() + right.len() - 1];
    for (i, &a) in left.iter().enumerate() {
        if a == 0 {
            continue;
        }
        for (j, &b) in right.iter().enumerate() {
            if b != 0 {
                out[i + j] ^= f.mul(a, b);
            }
        }
    }
    out
}

/// Find the Frobenius orbit representatives of `{1..=(ell-1)/2}` under `k -> +- lam * k mod ell`.
pub fn half_kernel_orbit_reps(ell: u64, lam: u64) -> Vec<u64> {
    let s = ((ell - 1) / 2) as usize;
    let mut seen = vec![false; s + 1];
    let mut reps = Vec::new();
    for k in 1..=s {
        if seen[k] {
            continue;
        }
        reps.push(k as u64);
        let mut cur = k as u64;
        loop {
            let canon = cur.min(ell - cur) as usize;
            if seen[canon] {
                break;
            }
            seen[canon] = true;
            cur = (cur * lam) % ell;
        }
    }
    reps
}

/// Construct an exact descending (or ascending, if `require_b_ne_1 == false`) degree-`ell`
/// Velu isogeny on `Ec64` using `Tower64` of degree `d = ord_x(lam)`.
/// Returns `(forward_map, x_torsion_generator_in_L)`.
pub fn construct_velu64_in_tower(
    ec: &Ec64,
    tower: &Tower64,
    ell: u64,
    lam: u64,
    cofactor_ext: &BigUint,
    seed: u64,
    require_cod_ne_b: Option<u64>,
) -> (VeluMap64, Vec<u64>) {
    let frob_tbl = if tower.d <= 24 {
        tower.build_frob_q_table()
    } else {
        Vec::new()
    };
    let tr_vec = if tower.d > 24 {
        tower.build_trace_vec()
    } else {
        Vec::new()
    };
    let reps = half_kernel_orbit_reps(ell, lam);
    let mut rng = SplitMix64(seed);
    let ell_big = BigUint::from_u64(ell);
    for _attempt in 0..64 {
        let mut x_rand = tower.zero();
        for slot in &mut x_rand {
            *slot = rng.next_u64() & ec.f.mask;
        }
        let Some(mut x_p) = tower.x_ladder(&x_rand, ec.b, cofactor_ext) else {
            continue;
        };
        // On a floor curve (ell | f_E), E[ell^inf] over the extension is cyclic of order ell^2,
        // so [cofactor]R has order ell^2 and [ell]*([cofactor]R) generates the unique ascending ell-kernel!
        if let Some(x_sub) = tower.x_ladder(&x_p, ec.b, &ell_big) {
            if tower.x_ladder(&x_sub, ec.b, &ell_big).is_some() {
                continue;
            }
            x_p = x_sub;
        }
        // Build kernel polynomial h(X) = prod_{rep in reps} minpoly(x([rep] P))
        let mut factors = Vec::with_capacity(reps.len());
        for &rep in &reps {
            let x_k = if rep == 1 {
                x_p.clone()
            } else {
                tower
                    .x_ladder(&x_p, ec.b, &BigUint::from_u64(rep))
                    .expect("nonzero multiple of ell-torsion")
            };
            factors.push(tower.minpoly_of(&x_k, &frob_tbl, &tr_vec));
        }
        let h = poly_product_tree_gf64(&ec.f, &factors);
        let map = VeluMap64::from_kernel(&ec.f, ec.a, ec.b, ell, h);
        if let Some(forbid) = require_cod_ne_b {
            if map.b_cod == forbid {
                continue; // skip horizontal or excluded child
            }
        }
        return (map, x_p);
    }
    panic!("Failed to construct Velu64 map for ell={}", ell);
}

/// Construct the algebraic dual `dual(phi)` from the forward map `phi` and its kernel
/// generator `x_p in L` on the crater `b = 1` using `x_dual = phi_x(x_p^2)` (zero extra ladder!).
pub fn construct_dual_velu64_from_crater(
    f: &Gf64Ctx,
    tower: &Tower64,
    fwd: &VeluMap64,
    x_p: &[u64],
    lam: u64,
) -> VeluMap64 {
    let frob_tbl = if tower.d <= 24 {
        tower.build_frob_q_table()
    } else {
        Vec::new()
    };
    let tr_vec = if tower.d > 24 {
        tower.build_trace_vec()
    } else {
        Vec::new()
    };
    let x_taup = tower.sqr(x_p);
    let x_dual = tower.eval_velu_x(&x_taup, &fwd.h);
    let reps = half_kernel_orbit_reps(fwd.ell, lam);
    let mut factors = Vec::with_capacity(reps.len());
    for &rep in &reps {
        let x_k = if rep == 1 {
            x_dual.clone()
        } else {
            tower
                .x_ladder(&x_dual, fwd.b_cod, &BigUint::from_u64(rep))
                .expect("dual torsion multiple")
        };
        factors.push(tower.minpoly_of(&x_k, &frob_tbl, &tr_vec));
    }
    let h_dual = poly_product_tree_gf64(f, &factors);
    let mut dual = VeluMap64::from_kernel(f, fwd.a, fwd.b_cod, fwd.ell, h_dual);
    assert_eq!(dual.b_cod, fwd.b_dom, "Dual must map back to domain curve");
    // Align char-2 sign (+1 vs -1) so dual(fwd(P)) == +[ell] P identically!
    let e_dom = Ec64::new(*f, fwd.a, fwd.b_dom);
    let mut rng = SplitMix64(0x5160_0001 ^ fwd.ell);
    for _ in 0..16 {
        let p = e_dom.random_point(&mut rng);
        let fp = fwd.eval(f, p);
        if !fp.inf {
            let back = dual.eval(f, fp);
            let target = e_dom.smul(fwd.ell, p);
            if back == e_dom.neg(target) && back != target {
                dual.negate_y = true;
            }
            break;
        }
    }
    dual
}

/// Compute `#E^t(F_{2^{m*d}}) / ell^2` (where `twist` chooses sign of `t_{m*d}` so `ell^2` divides it).
pub fn koblitz_ext_cofactor(m: usize, a: u8, d: usize, ell: u64) -> BigUint {
    let (t_ext, _v_ext, n_main) = crate::bigint::koblitz_trace_conductor(m * d, a);
    let ell2 = BigUint::from_u128((ell as u128) * (ell as u128));
    let (q_main, r_main) = n_main.div_rem(&ell2);
    if r_main.is_zero() {
        return q_main;
    }
    // Twist order = 2^(m*d) + 1 + t_{m*d}
    let n_twist = BigUint::pow2(m * d)
        .add(&BigUint::from_u64(1))
        .mul_u64(2)
        .sub_checked(&n_main)
        .unwrap();
    let _ = t_ext;
    let (q_tw, r_tw) = n_twist.div_rem(&ell2);
    assert!(
        r_tw.is_zero(),
        "ell^2={} does not divide E or E^t over F_2^({})",
        ell,
        m * d
    );
    q_tw
}

/* ==================== Panel 2: 320-bit Binary Curves (m in {131, 163, 233, 283}) ==================== */

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Pt320 {
    pub x: F320,
    pub y: F320,
    pub inf: bool,
}

impl Pt320 {
    pub const INF: Self = Self {
        x: F320::ZERO,
        y: F320::ZERO,
        inf: true,
    };
    #[inline]
    pub fn new(x: F320, y: F320) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Ec320 {
    pub f: Gf320Ctx,
    pub a: F320,
    pub b: F320,
}

impl Ec320 {
    pub fn new(f: Gf320Ctx, a: F320, b: F320) -> Self {
        Self { f, a, b }
    }

    pub fn on_curve(&self, p: Pt320) -> bool {
        if p.inf {
            return true;
        }
        let x2 = self.f.sqr(p.x);
        let lhs = self.f.sqr(p.y).add(&self.f.mul(p.x, p.y));
        let rhs = self
            .f
            .mul(x2, p.x)
            .add(&self.f.mul(self.a, x2))
            .add(&self.b);
        lhs == rhs
    }

    pub fn neg(&self, p: Pt320) -> Pt320 {
        if p.inf {
            p
        } else {
            Pt320::new(p.x, p.y.add(&p.x))
        }
    }

    pub fn tau(&self, p: Pt320) -> Pt320 {
        if p.inf {
            p
        } else {
            Pt320::new(self.f.sqr(p.x), self.f.sqr(p.y))
        }
    }

    pub fn add(&self, p: Pt320, q: Pt320) -> Pt320 {
        if p.inf {
            return q;
        }
        if q.inf {
            return p;
        }
        if p.x == q.x {
            if p.y != q.y || p.x.is_zero() {
                return Pt320::INF;
            }
            let lam = p.x.add(&self.f.mul(p.y, self.f.inv(p.x)));
            let x3 = self.f.sqr(lam).add(&lam).add(&self.a);
            let y3 = self.f.sqr(p.x).add(&self.f.mul(lam.add(&F320::ONE), x3));
            return Pt320::new(x3, y3);
        }
        let lam = self.f.mul(p.y.add(&q.y), self.f.inv(p.x.add(&q.x)));
        let x3 = self
            .f
            .sqr(lam)
            .add(&lam)
            .add(&p.x)
            .add(&q.x)
            .add(&self.a);
        let y3 = self.f.mul(lam, p.x.add(&x3)).add(&x3).add(&p.y);
        Pt320::new(x3, y3)
    }

    pub fn smul_u64(&self, mut k: u64, mut base: Pt320) -> Pt320 {
        let mut acc = Pt320::INF;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn smul_big(&self, k: &BigUint, base: Pt320) -> Pt320 {
        let mut acc = Pt320::INF;
        let mut cur = base;
        for bit in 0..k.bit_len() {
            if k.bit(bit) {
                acc = self.add(acc, cur);
            }
            cur = self.add(cur, cur);
        }
        acc
    }

    pub fn lift_x(&self, x: F320) -> Option<Pt320> {
        if x.is_zero() {
            return None;
        }
        let inv_x2 = self.f.inv(self.f.sqr(x));
        let rhs = x.add(&self.a).add(&self.f.mul(self.b, inv_x2));
        if self.f.trace(rhs) != 0 {
            return None;
        }
        let t = self.f.half_trace(rhs);
        let y = self.f.mul(x, t);
        Some(Pt320::new(x, y))
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Pt320 {
        loop {
            let mut x = F320::ZERO;
            for i in 0..self.f.nwords {
                x.w[i] = rng.next_u64();
            }
            x.w[self.f.nwords - 1] &= self.f.top_mask;
            if let Some(p) = self.lift_x(x) {
                return if (rng.next_u64() & 1) != 0 {
                    self.neg(p)
                } else {
                    p
                };
            }
        }
    }

    pub fn random_subgroup_point(&self, rng: &mut SplitMix64, cofactor: u64, r: &BigUint) -> Pt320 {
        loop {
            let p = self.random_point(rng);
            let q = self.smul_u64(cofactor, p);
            if !q.inf && self.smul_big(r, q).inf {
                return q;
            }
        }
    }
}

/// Exact closed-form characteristic-2 Velu isogeny over `F_{2^m}` (`m <= 320`).
#[derive(Clone, Debug)]
pub struct VeluMap320 {
    pub a: F320,
    pub b_dom: F320,
    pub b_cod: F320,
    pub ell: u64,
    pub s1: F320,
    pub negate_y: bool,
    pub h: Vec<F320>,
}

impl VeluMap320 {
    pub fn from_kernel(f: &Gf320Ctx, a: F320, b_dom: F320, ell: u64, h: Vec<F320>) -> Self {
        let s = ((ell - 1) / 2) as usize;
        assert_eq!(h.len(), s + 1);
        assert_eq!(h[s], F320::ONE);
        let s1 = h[s - 1];
        let b_cod = b_dom.add(&s1).add(&f.sqr(s1));
        Self {
            a,
            b_dom,
            b_cod,
            ell,
            s1,
            negate_y: false,
            h,
        }
    }

    /// Fast Lucas mod-4 Horner evaluation of Hasse derivatives `h0, h1, h2, h3` (1 mul/coeff!).
    pub fn eval(&self, f: &Gf320Ctx, p: Pt320) -> Pt320 {
        if p.inf {
            return Pt320::INF;
        }
        let x = p.x;
        let y = p.y;
        let x2 = f.sqr(x);
        let x3 = f.mul(x2, x);
        let x4 = f.sqr(x2);
        let mut s0 = F320::ZERO;
        let mut s1 = F320::ZERO;
        let mut s2 = F320::ZERO;
        let mut s3 = F320::ZERO;
        let len = self.h.len();
        let max_q = (len - 1) / 4;
        for q in (0..=max_q).rev() {
            let base = 4 * q;
            s0 = f.mul(s0, x4).add(&self.h[base]);
            s1 = if base + 1 < len {
                f.mul(s1, x4).add(&self.h[base + 1])
            } else {
                f.mul(s1, x4)
            };
            s2 = if base + 2 < len {
                f.mul(s2, x4).add(&self.h[base + 2])
            } else {
                f.mul(s2, x4)
            };
            s3 = if base + 3 < len {
                f.mul(s3, x4).add(&self.h[base + 3])
            } else {
                f.mul(s3, x4)
            };
        }
        let h0 = s0
            .add(&f.mul(x, s1))
            .add(&f.mul(x2, s2))
            .add(&f.mul(x3, s3));
        if h0.is_zero() {
            return Pt320::INF;
        }
        let h1 = s1.add(&f.mul(x2, s3));
        let h2 = s2.add(&f.mul(x, s3));
        let h3 = s3;
        let inv0 = f.inv(h0);
        let e1 = f.mul(h1, inv0);
        let e2 = f.mul(h2, inv0);
        let e3 = f.mul(h3, inv0);
        let xe1 = f.mul(x, e1);
        let x_out = x.add(&xe1).add(&f.sqr(xe1));
        let e1_2 = f.sqr(e1);
        let e1_3 = f.mul(e1_2, e1);
        let p3 = e1_3.add(&f.mul(e1, e2)).add(&e3);
        let y_out = y
            .add(&f.mul(y, e1.add(&f.mul(x, e1_2))))
            .add(&f.mul(x2, e1.add(&e1_2)))
            .add(&f.mul(x3, e1_2.add(&p3)));
        let y_out = if self.negate_y {
            y_out.add(&x_out)
        } else {
            y_out
        };
        Pt320::new(x_out, y_out)
    }

    pub fn kernel_sha256(&self) -> String {
        let mut buf = Vec::with_capacity(self.h.len() * 40);
        for c in &self.h {
            for &w in &c.w {
                buf.extend_from_slice(&w.to_le_bytes());
            }
        }
        sha256_hex(&buf)
    }
}

/* ==================== Polynomial Karatsuba Product Tree over F320 ==================== */

fn poly_mul_f320_kara(f: &Gf320Ctx, a: &[F320], b: &[F320]) -> Vec<F320> {
    let na = a.len();
    let nb = b.len();
    if na == 0 || nb == 0 {
        return Vec::new();
    }
    if na.min(nb) <= 16 {
        let mut out = vec![F320::ZERO; na + nb - 1];
        for (i, &ai) in a.iter().enumerate() {
            if ai.is_zero() {
                continue;
            }
            for (j, &bj) in b.iter().enumerate() {
                if !bj.is_zero() {
                    out[i + j] = out[i + j].add(&f.mul(ai, bj));
                }
            }
        }
        return out;
    }
    let n = na.max(nb);
    let h = n / 2;
    let a0 = &a[..h.min(na)];
    let a1 = if na > h { &a[h..] } else { &[] };
    let b0 = &b[..h.min(nb)];
    let b1 = if nb > h { &b[h..] } else { &[] };
    let sa_len = a0.len().max(a1.len());
    let sb_len = b0.len().max(b1.len());
    let mut sa = vec![F320::ZERO; sa_len];
    let mut sb = vec![F320::ZERO; sb_len];
    for i in 0..a0.len() {
        sa[i] = sa[i].add(&a0[i]);
    }
    for i in 0..a1.len() {
        sa[i] = sa[i].add(&a1[i]);
    }
    for i in 0..b0.len() {
        sb[i] = sb[i].add(&b0[i]);
    }
    for i in 0..b1.len() {
        sb[i] = sb[i].add(&b1[i]);
    }
    let z0 = poly_mul_f320_kara(f, a0, b0);
    let z2 = poly_mul_f320_kara(f, a1, b1);
    let mut z1 = poly_mul_f320_kara(f, &sa, &sb);
    let mut out = vec![F320::ZERO; na + nb - 1];
    for (i, &v) in z0.iter().enumerate() {
        out[i] = out[i].add(&v);
        if i < z1.len() {
            z1[i] = z1[i].add(&v);
        }
    }
    for (i, &v) in z2.iter().enumerate() {
        if 2 * h + i < out.len() {
            out[2 * h + i] = out[2 * h + i].add(&v);
        }
        if i < z1.len() {
            z1[i] = z1[i].add(&v);
        }
    }
    for (i, &v) in z1.iter().enumerate() {
        if h + i < out.len() {
            out[h + i] = out[h + i].add(&v);
        }
    }
    out
}

fn poly_product_tree_f320_par(f: &Gf320Ctx, polys: &[Vec<F320>], depth: usize) -> Vec<F320> {
    if polys.is_empty() {
        return vec![F320::ONE];
    }
    if polys.len() == 1 {
        return polys[0].clone();
    }
    let mid = polys.len() / 2;
    let (left, right) = if depth < 4 && polys.len() >= 16 {
        std::thread::scope(|s| {
            let h = s.spawn(|| poly_product_tree_f320_par(f, &polys[..mid], depth + 1));
            let r = poly_product_tree_f320_par(f, &polys[mid..], depth + 1);
            (h.join().unwrap(), r)
        })
    } else {
        (
            poly_product_tree_f320_par(f, &polys[..mid], depth + 1),
            poly_product_tree_f320_par(f, &polys[mid..], depth + 1),
        )
    };
    poly_mul_f320_kara(f, &left, &right)
}

pub fn poly_product_tree_f320(f: &Gf320Ctx, polys: &[Vec<F320>]) -> Vec<F320> {
    poly_product_tree_f320_par(f, polys, 0)
}

/* ==================== Live ECC2K-130 (ell=263, d=1) Constructor ==================== */

/// Live pure-Rust constructor for `ECC2K-130` (`m=131`, `ell=263`, `ord_x=1`) forward + dual!
pub fn construct_ecc2k130_263_maps(seed: u64) -> (VeluMap320, VeluMap320) {
    let f = Gf320Ctx::ecc2k130();
    // On the quadratic twist E_1 (a=1, b=1), 263^2 | #E_1(F_{2^131})!
    let (_t, _v, n_e1) = crate::bigint::koblitz_trace_conductor(131, 1);
    let ell = 263u64;
    let ell2 = BigUint::from_u64(ell * ell);
    let (cof, rem) = n_e1.div_rem(&ell2);
    assert!(rem.is_zero());
    let e1 = Ec320::new(f, F320::ONE, F320::ONE);
    let mut rng = SplitMix64(seed);
    let mut p_tor = Pt320::INF;
    let mut h_fwd = Vec::new();
    for _ in 0..64 {
        let r = e1.random_point(&mut rng);
        let p = e1.smul_big(&cof, r);
        if p.inf || !e1.smul_u64(ell, p).inf {
            continue;
        }
        // Half-kernel x-coords {x([k] P) : k = 1..=131}
        let mut factors = Vec::with_capacity(131);
        let mut cur = p;
        for _ in 1..=131 {
            factors.push(vec![cur.x, F320::ONE]);
            cur = e1.add(cur, p);
        }
        let h = poly_product_tree_f320(&f, &factors);
        let s1 = h[130];
        let b_cod = F320::ONE.add(&s1).add(&f.sqr(s1));
        if b_cod != F320::ONE {
            p_tor = p;
            h_fwd = h;
            break;
        }
    }
    assert!(!p_tor.inf);
    let fwd = VeluMap320::from_kernel(&f, F320::ZERO, F320::ONE, ell, h_fwd);
    // Dual kernel on E_floor (twist E_floor^t has a=1, b=b_cod, same 263^2 torsion!)
    let e1_fwd = VeluMap320::from_kernel(&f, F320::ONE, F320::ONE, ell, fwd.h.clone());
    let q_dual = e1_fwd.eval(&f, e1.tau(p_tor));
    assert!(!q_dual.inf);
    let e1_floor = Ec320::new(f, F320::ONE, fwd.b_cod);
    let mut dual_factors = Vec::with_capacity(131);
    let mut cur = q_dual;
    for _ in 1..=131 {
        dual_factors.push(vec![cur.x, F320::ONE]);
        cur = e1_floor.add(cur, q_dual);
    }
    let h_dual = poly_product_tree_f320(&f, &dual_factors);
    let mut dual = VeluMap320::from_kernel(&f, F320::ZERO, fwd.b_cod, ell, h_dual);
    assert_eq!(dual.b_cod, F320::ONE);
    align_dual320_sign(&f, &fwd, &mut dual);
    (fwd, dual)
}

fn align_dual320_sign(f: &Gf320Ctx, fwd: &VeluMap320, dual: &mut VeluMap320) {
    let e_dom = Ec320::new(*f, fwd.a, fwd.b_dom);
    let mut rng = SplitMix64(0x5160_0320 ^ fwd.ell);
    for _ in 0..16 {
        let p = e_dom.random_point(&mut rng);
        let fp = fwd.eval(f, p);
        if !fp.inf {
            let back = dual.eval(f, fp);
            let target = e_dom.smul_u64(fwd.ell, p);
            if back == e_dom.neg(target) && back != target {
                dual.negate_y = true;
            }
            break;
        }
    }
}

/* ==================== Live K-163 (ell=45641, d=20) Constructor ==================== */

/// Degree-20 extension `L = F_{2^163}[Y] / (Y^20 + Y^3 + 1)` for `K-163` (`sect163k1`).
#[derive(Clone, Copy, Debug)]
struct F163Ext20 {
    c: [F320; 20],
}

impl F163Ext20 {
    const ZERO: Self = Self {
        c: [F320::ZERO; 20],
    };

    fn one() -> Self {
        let mut r = Self::ZERO;
        r.c[0] = F320::ONE;
        r
    }

    fn is_zero(&self) -> bool {
        self.c.iter().all(|x| x.is_zero())
    }

    fn add(&self, rhs: &Self) -> Self {
        let mut r = Self::ZERO;
        for i in 0..20 {
            r.c[i] = self.c[i].add(&rhs.c[i]);
        }
        r
    }

    fn sqr(&self, f: &Gf320Ctx) -> Self {
        let mut tmp = [F320::ZERO; 40];
        for i in 0..20 {
            if !self.c[i].is_zero() {
                tmp[2 * i] = f.sqr(self.c[i]);
            }
        }
        for k in (20..39).rev() {
            let v = tmp[k];
            if !v.is_zero() {
                tmp[k - 20] = tmp[k - 20].add(&v);
                tmp[k - 17] = tmp[k - 17].add(&v);
            }
        }
        let mut out = Self::ZERO;
        out.c.copy_from_slice(&tmp[..20]);
        out
    }

    fn mul(&self, rhs: &Self, f: &Gf320Ctx) -> Self {
        // 1-level Karatsuba split 10 + 10 (300 f163 muls instead of 400!)
        let mut z0 = [F320::ZERO; 19];
        let mut z2 = [F320::ZERO; 19];
        let mut z1 = [F320::ZERO; 19];
        let mut sa = [F320::ZERO; 10];
        let mut sb = [F320::ZERO; 10];
        for i in 0..10 {
            sa[i] = self.c[i].add(&self.c[10 + i]);
            sb[i] = rhs.c[i].add(&rhs.c[10 + i]);
        }
        for i in 0..10 {
            let a0 = self.c[i];
            let a1 = self.c[10 + i];
            let am = sa[i];
            for j in 0..10 {
                if !a0.is_zero() && !rhs.c[j].is_zero() {
                    z0[i + j] = z0[i + j].add(&f.mul(a0, rhs.c[j]));
                }
                if !a1.is_zero() && !rhs.c[10 + j].is_zero() {
                    z2[i + j] = z2[i + j].add(&f.mul(a1, rhs.c[10 + j]));
                }
                if !am.is_zero() && !sb[j].is_zero() {
                    z1[i + j] = z1[i + j].add(&f.mul(am, sb[j]));
                }
            }
        }
        let mut tmp = [F320::ZERO; 39];
        for i in 0..19 {
            tmp[i] = tmp[i].add(&z0[i]);
            tmp[20 + i] = tmp[20 + i].add(&z2[i]);
            tmp[10 + i] = tmp[10 + i].add(&z1[i].add(&z0[i]).add(&z2[i]));
        }
        for k in (20..39).rev() {
            let v = tmp[k];
            if !v.is_zero() {
                tmp[k - 20] = tmp[k - 20].add(&v);
                tmp[k - 17] = tmp[k - 17].add(&v);
            }
        }
        let mut out = Self::ZERO;
        out.c.copy_from_slice(&tmp[..20]);
        out
    }

    fn mul_scalar(&self, s: F320, f: &Gf320Ctx) -> Self {
        let mut out = Self::ZERO;
        for i in 0..20 {
            out.c[i] = f.mul(self.c[i], s);
        }
        out
    }

    fn inv(&self, f: &Gf320Ctx) -> Self {
        // Extended Euclidean algorithm over F_{2^163}[Y] / (Y^20 + Y^3 + 1)
        let deg_of = |p: &[F320]| -> isize {
            for i in (0..p.len()).rev() {
                if !p[i].is_zero() {
                    return i as isize;
                }
            }
            -1
        };
        let mut u = [F320::ZERO; 21];
        u[..20].copy_from_slice(&self.c);
        let mut v = [F320::ZERO; 21];
        v[20] = F320::ONE;
        v[3] = F320::ONE;
        v[0] = F320::ONE;
        let mut g1 = [F320::ZERO; 21];
        g1[0] = F320::ONE;
        let mut g2 = [F320::ZERO; 21];
        while deg_of(&u) > 0 {
            let du = deg_of(&u);
            let dv = deg_of(&v);
            if du < dv {
                std::mem::swap(&mut u, &mut v);
                std::mem::swap(&mut g1, &mut g2);
                continue;
            }
            let diff = (du - dv) as usize;
            let coef = f.mul(u[du as usize], f.inv(v[dv as usize]));
            for i in 0..=(dv as usize) {
                if !v[i].is_zero() {
                    u[i + diff] = u[i + diff].add(&f.mul(coef, v[i]));
                }
            }
            for i in 0..20 {
                if !g2[i].is_zero() && i + diff <= 20 {
                    g1[i + diff] = g1[i + diff].add(&f.mul(coef, g2[i]));
                }
            }
        }
        let inv_c = f.inv(u[0]);
        let mut out = Self::ZERO;
        for (slot, &g_val) in out.c.iter_mut().zip(g1.iter()) {
            *slot = f.mul(g_val, inv_c);
        }
        out
    }

    fn x_ladder(&self, b: F320, k: &BigUint, f: &Gf320Ctx) -> Option<Self> {
        if k.is_zero() {
            return None;
        }
        if k.is_one() {
            return Some(*self);
        }
        let mut x1 = *self;
        let mut z1 = Self::one();
        let z2_init = self.sqr(f);
        let mut x2 = z2_init.sqr(f);
        x2.c[0] = x2.c[0].add(&b);
        let mut z2 = z2_init;
        for bit in (0..k.bit_len() - 1).rev() {
            let t1 = x1.mul(&z2, f);
            let t2 = x2.mul(&z1, f);
            let z_add = t1.add(&t2).sqr(f);
            let x_add = self.mul(&z_add, f).add(&t1.mul(&t2, f));
            if k.bit(bit) {
                x1 = x_add;
                z1 = z_add;
                let a = x2.sqr(f);
                let bb = z2.sqr(f);
                z2 = a.mul(&bb, f);
                let b4 = bb.sqr(f);
                let bb4 = if b == F320::ONE {
                    b4
                } else {
                    b4.mul_scalar(b, f)
                };
                x2 = a.sqr(f).add(&bb4);
            } else {
                x2 = x_add;
                z2 = z_add;
                let a = x1.sqr(f);
                let bb = z1.sqr(f);
                z1 = a.mul(&bb, f);
                let b4 = bb.sqr(f);
                let bb4 = if b == F320::ONE {
                    b4
                } else {
                    b4.mul_scalar(b, f)
                };
                x1 = a.sqr(f).add(&bb4);
            }
        }
        if z1.is_zero() {
            None
        } else {
            Some(x1.mul(&z1.inv(f), f))
        }
    }

    fn x_double(xp: &Self, zp: &Self, b: F320, f: &Gf320Ctx) -> (Self, Self) {
        let a = xp.sqr(f);
        let bb = zp.sqr(f);
        let z_out = a.mul(&bb, f);
        let b4 = bb.sqr(f);
        let bb4 = if b == F320::ONE {
            b4
        } else {
            b4.mul_scalar(b, f)
        };
        (a.sqr(f).add(&bb4), z_out)
    }
}

/// Berlekamp-Massey over `Gf320Ctx`, returning monic minimal polynomial of degree `expected_deg`.
fn bm_f320(f: &Gf320Ctx, s: &[F320], expected_deg: usize) -> Vec<F320> {
    let n = s.len();
    let mut c = vec![F320::ZERO; n + 1];
    let mut b = vec![F320::ZERO; n + 1];
    c[0] = F320::ONE;
    b[0] = F320::ONE;
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = F320::ONE;
    for i in 0..n {
        let mut d = s[i];
        for j in 1..=l {
            if !c[j].is_zero() && !s[i - j].is_zero() {
                d = d.add(&f.mul(c[j], s[i - j]));
            }
        }
        if d.is_zero() {
            m += 1;
        } else if 2 * l <= i {
            let t = c.clone();
            let coef = f.mul(d, f.inv(bb));
            for j in 0..=(n - m) {
                if !b[j].is_zero() {
                    c[j + m] = c[j + m].add(&f.mul(coef, b[j]));
                }
            }
            l = i + 1 - l;
            b = t;
            bb = d;
            m = 1;
        } else {
            let coef = f.mul(d, f.inv(bb));
            for j in 0..=(n - m) {
                if !b[j].is_zero() {
                    c[j + m] = c[j + m].add(&f.mul(coef, b[j]));
                }
            }
            m += 1;
        }
    }
    assert_eq!(l, expected_deg, "BM F320 degree mismatch");
    (0..=l).map(|k| c[l - k]).collect()
}

/// Fast degree-20 minimal polynomial over `F_{2^163}` via Berlekamp-Massey on `Tr(x^i) = (x^i).c[17]`
/// (for `g(Y) = Y^20 + Y^3 + 1`, Newton identities give `Tr(Y^k) = 1 iff k == 17`!).
fn minpoly_20(x: &F163Ext20, f: &Gf320Ctx) -> Vec<F320> {
    let mut s = [F320::ZERO; 40];
    let mut p = F163Ext20::one();
    for slot in &mut s {
        *slot = p.c[17];
        p = p.mul(x, f);
    }
    bm_f320(f, &s, 20)
}

/// Build the full degree-22,820 kernel polynomial over `F_{2^163}` from a 45,641-torsion
/// x-coordinate `x_p in F_{(2^163)^20}` using batch inversion on the differential chain!
fn k163_kernel_from_point(x_p: &F163Ext20, b: F320, f: &Gf320Ctx) -> Vec<F320> {
    const ELL: u64 = 45641;
    const LAM: u64 = 7196;
    let reps = half_kernel_orbit_reps(ELL, LAM);
    let max_rep = *reps.iter().max().unwrap() as usize;
    let rep_set: HashSet<usize> = reps.iter().map(|&r| r as usize).collect();

    // Walk x([k] P) sequentially for k = 1..=max_rep (storing projective (X, Z) only for reps!)
    let mut rep_x = Vec::with_capacity(reps.len());
    let mut rep_z = Vec::with_capacity(reps.len());
    let mut prev_x = *x_p;
    let mut prev_z = F163Ext20::one();
    if rep_set.contains(&1) {
        rep_x.push(prev_x);
        rep_z.push(prev_z);
    }
    let (mut cur_x, mut cur_z) = F163Ext20::x_double(&prev_x, &prev_z, b, f);
    if rep_set.contains(&2) {
        rep_x.push(cur_x);
        rep_z.push(cur_z);
    }
    for k in 3..=max_rep {
        // Compute (k)*P = (k-1)*P + P with diff (k-2)*P? No: (k-1)*P + P has diff (k-2)*P!
        // Standard differential addition: X(A+B), Z(A+B) given A=(k-1)P, B=P, A-B=(k-2)P!
        // Wait: x_diff_add takes affine x(A-B)! Use projective differential addition:
        // Given (X_a, Z_a), (X_b, Z_b) with B = P affine (Z_b = 1) and diff (X_d, Z_d):
        // Z_{a+b} = Z_d * (X_a + x_p * Z_a)^2? Wait: exact projective diff add in char 2:
        //   t1 = X_a * Z_b, t2 = X_b * Z_a -> u = (t1 + t2)^2, v = t1 * t2
        //   Z_{a+b} = Z_d * u
        //   X_{a+b} = X_d * u + Z_d * v  (ONLY 5 muls, ZERO inversions!!)
        let t1 = cur_x; // Z_b = 1
        let t2 = x_p.mul(&cur_z, f);
        let u = t1.add(&t2).sqr(f);
        let v = t1.mul(&t2, f);
        let next_z = prev_z.mul(&u, f);
        let next_x = prev_x.mul(&u, f).add(&prev_z.mul(&v, f));
        prev_x = cur_x;
        prev_z = cur_z;
        cur_x = next_x;
        cur_z = next_z;
        if rep_set.contains(&k) {
            rep_x.push(cur_x);
            rep_z.push(cur_z);
        }
    }
    // Batch invert all rep_z in F163Ext20!
    let n = rep_z.len();
    let mut pre = vec![F163Ext20::one(); n];
    let mut acc = F163Ext20::one();
    for i in 0..n {
        pre[i] = acc;
        acc = acc.mul(&rep_z[i], f);
    }
    let mut inv_acc = acc.inv(f);
    let mut aff_reps = vec![F163Ext20::ZERO; n];
    for i in (0..n).rev() {
        let iz = inv_acc.mul(&pre[i], f);
        inv_acc = inv_acc.mul(&rep_z[i], f);
        aff_reps[i] = rep_x[i].mul(&iz, f);
    }
    // Compute 1,141 degree-20 minimal polynomials (parallel across threads via std::thread::scope!)
    let nthreads = std::thread::available_parallelism()
        .map(|v| v.get().min(16))
        .unwrap_or(4);
    let chunk = n.div_ceil(nthreads);
    let mut factors: Vec<Vec<F320>> = Vec::with_capacity(n);
    std::thread::scope(|s| {
        let mut handles = Vec::new();
        for ch in aff_reps.chunks(chunk) {
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(ch.len());
                for x in ch {
                    local.push(minpoly_20(x, f));
                }
                local
            }));
        }
        for h in handles {
            factors.extend(h.join().unwrap());
        }
    });
    // Parallel top-level Karatsuba product tree
    poly_product_tree_f320(f, &factors)
}

/// Evaluate `X'(x) = x + x*(h'(x)/h(x)) + (x*h'(x)/h(x))^2` in `F163Ext20` for `h in F_{2^163}[X]`.
fn eval_velu_x_163ext20(x: &F163Ext20, h: &[F320], f: &Gf320Ctx) -> F163Ext20 {
    let deg = h.len() - 1;
    let mut h0 = F163Ext20::ZERO;
    for k in (0..=deg).rev() {
        h0 = h0.mul(x, f);
        h0.c[0] = h0.c[0].add(&h[k]);
    }
    let x2 = x.sqr(f);
    let mut h1 = F163Ext20::ZERO;
    let mut k = if (deg & 1) == 1 { deg } else { deg - 1 } as isize;
    while k >= 1 {
        h1 = h1.mul(&x2, f);
        h1.c[0] = h1.c[0].add(&h[k as usize]);
        k -= 2;
    }
    let e1 = h1.mul(&h0.inv(f), f);
    let xe1 = x.mul(&e1, f);
    x.add(&xe1).add(&xe1.sqr(f))
}

/// Live pure-Rust constructor for `K-163` (`sect163k1`, `ell=45,641`, `d=20`) forward + dual!
pub fn construct_k163_45641_maps(seed: u64) -> (VeluMap320, VeluMap320) {
    let f = Gf320Ctx::k163();
    let ell = 45641u64;
    let cof = koblitz_ext_cofactor(163, 1, 20, ell);
    let ell_big = BigUint::from_u64(ell);
    let mut rng = SplitMix64(seed);

    let mut x_p = F163Ext20::ZERO;
    let mut fwd_opt = None;
    for _attempt in 0..32 {
        let mut x_rand = F163Ext20::ZERO;
        for slot in &mut x_rand.c {
            for w in 0..f.nwords {
                slot.w[w] = rng.next_u64();
            }
            slot.w[f.nwords - 1] &= f.top_mask;
        }
        let Some(xp) = x_rand.x_ladder(F320::ONE, &cof, &f) else {
            continue;
        };
        if xp.x_ladder(F320::ONE, &ell_big, &f).is_some() {
            continue;
        }
        let h_fwd = k163_kernel_from_point(&xp, F320::ONE, &f);
        let map = VeluMap320::from_kernel(&f, F320::ONE, F320::ONE, ell, h_fwd);
        if map.b_cod == F320::ONE {
            continue; // skip the 2 horizontal tau-eigenlines
        }
        x_p = xp;
        fwd_opt = Some(map);
        break;
    }
    let fwd = fwd_opt.expect("Failed to construct K-163 degree-45641 map");
    // Algebraic dual via X_dual = phi_fwd(x_p^2) (zero extra 3260-bit ladder!)
    let x_taup = x_p.sqr(&f);
    let x_dual = eval_velu_x_163ext20(&x_taup, &fwd.h, &f);
    let h_dual = k163_kernel_from_point(&x_dual, fwd.b_cod, &f);
    let mut dual = VeluMap320::from_kernel(&f, F320::ONE, fwd.b_cod, ell, h_dual);
    assert_eq!(dual.b_cod, F320::ONE, "K-163 dual codomain must equal crater");
    align_dual320_sign(&f, &fwd, &mut dual);
    (fwd, dual)
}

/// Load committed `m = 41` (`ell = 409`) forward + dual kernel polynomials and deep volcano endpoints.
pub fn load_m41_409_maps(path: &str) -> (VeluMap64, VeluMap64, u64, u64) {
    let f = Gf64Ctx::k41();
    let content = std::fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("failed to read m=41 kernel file {}: {}", path, e));
    let mut b_l1a = 0u64;
    let mut b_l1b = 0u64;
    let mut b_floor = 0u64;
    let mut neg_dual = false;
    let mut h_fwd = Vec::with_capacity(205);
    let mut h_dual = Vec::with_capacity(205);
    let mut mode = 0u8;
    for line in content.lines() {
        let s = line.trim();
        if s.is_empty() {
            continue;
        }
        if let Some(rest) = s.strip_prefix("b_l1a=") {
            b_l1a = u64::from_str_radix(rest, 16).unwrap();
        } else if let Some(rest) = s.strip_prefix("b_l1b=") {
            b_l1b = u64::from_str_radix(rest, 16).unwrap();
        } else if let Some(rest) = s.strip_prefix("b_floor=") {
            b_floor = u64::from_str_radix(rest, 16).unwrap();
        } else if let Some(rest) = s.strip_prefix("negate_y_dual=") {
            neg_dual = rest == "1";
        } else if s == "h_fwd_start" {
            mode = 1;
        } else if s == "h_dual_start" {
            mode = 2;
        } else if mode == 1 {
            h_fwd.push(u64::from_str_radix(s, 16).unwrap());
        } else if mode == 2 {
            h_dual.push(u64::from_str_radix(s, 16).unwrap());
        }
    }
    let fwd = VeluMap64::from_kernel(&f, 0, 1, 409, h_fwd);
    assert_eq!(fwd.b_cod, b_l1a);
    let mut dual = VeluMap64::from_kernel(&f, 0, fwd.b_cod, 409, h_dual);
    dual.negate_y = neg_dual;
    assert_eq!(dual.b_cod, 1);
    (fwd, dual, b_l1b, b_floor)
}

/* ==================== K-283 Persisted Certificate Loader ==================== */

/// Load the committed K-283 (`sect283k1`, `ell=1697`) forward + dual kernel polynomials
/// from `data/k283_1697_kernels.txt` for independent first-principles verification.
pub fn load_k283_1697_maps(path: &str) -> (VeluMap320, VeluMap320) {
    let f = Gf320Ctx::k283();
    let content = std::fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("failed to read K-283 kernel file {}: {}", path, e));
    let mut b_floor = F320::ZERO;
    let mut h_fwd = Vec::with_capacity(849);
    let mut h_dual = Vec::with_capacity(849);
    let mut mode = 0u8;
    for line in content.lines() {
        let s = line.trim();
        if s.is_empty() {
            continue;
        }
        if let Some(rest) = s.strip_prefix("b_floor=") {
            b_floor = F320::from_hex(rest);
        } else if s == "h_fwd_start" {
            mode = 1;
        } else if s == "h_dual_start" {
            mode = 2;
        } else if mode == 1 {
            h_fwd.push(F320::from_hex(s));
        } else if mode == 2 {
            h_dual.push(F320::from_hex(s));
        }
    }
    let fwd = VeluMap320::from_kernel(&f, F320::ZERO, F320::ONE, 1697, h_fwd);
    assert_eq!(fwd.b_cod, b_floor, "K-283 b_floor mismatch with sigma_1");
    let mut dual = VeluMap320::from_kernel(&f, F320::ZERO, fwd.b_cod, 1697, h_dual);
    assert_eq!(dual.b_cod, F320::ONE, "K-283 dual codomain must return to crater");
    align_dual320_sign(&f, &fwd, &mut dual);
    (fwd, dual)
}

/* ==================== Full Two-Sided Isogeny Verification ==================== */

#[derive(Clone, Debug)]
pub struct MapVerification {
    pub order_checks_passed: usize,
    pub order_checks_total: usize,
    pub hom_passed: usize,
    pub hom_total: usize,
    pub dual_fwd_passed: usize,
    pub dual_rev_passed: usize,
    pub dual_total: usize,
    pub planted_recovery_passed: usize,
    pub planted_recovery_total: usize,
}

impl MapVerification {
    pub fn all_passed(&self) -> bool {
        self.order_checks_passed == self.order_checks_total
            && self.hom_passed == self.hom_total
            && self.dual_fwd_passed == self.dual_total
            && self.dual_rev_passed == self.dual_total
            && self.planted_recovery_passed == self.planted_recovery_total
    }
}

#[allow(clippy::too_many_arguments)]
pub fn verify_velu64_pair(
    f: &Gf64Ctx,
    fwd: &VeluMap64,
    dual: &VeluMap64,
    n_order: u64,
    cofactor: u64,
    r: u64,
    seed: u64,
    hom_pairs: usize,
    planted_trials: usize,
) -> MapVerification {
    let e_dom = Ec64::new(*f, fwd.a, fwd.b_dom);
    let e_cod = Ec64::new(*f, fwd.a, fwd.b_cod);
    let mut rng = SplitMix64(seed);

    let mut order_ok = 0;
    for _ in 0..hom_pairs {
        let p = e_cod.random_point(&mut rng);
        if e_cod.x_ladder_is_inf(p.x, n_order) {
            order_ok += 1;
        }
    }

    let mut hom_ok = 0;
    let mut dual_fwd_ok = 0;
    let mut dual_rev_ok = 0;
    for _ in 0..hom_pairs {
        let p = e_dom.random_subgroup_point(&mut rng, cofactor, r);
        let q = e_dom.random_subgroup_point(&mut rng, cofactor, r);
        let fp = fwd.eval(f, p);
        let fq = fwd.eval(f, q);
        let fpq = fwd.eval(f, e_dom.add(p, q));
        if e_cod.on_curve(fp)
            && e_cod.on_curve(fq)
            && fpq == e_cod.add(fp, fq)
            && !fp.inf
            && e_cod.smul(r, fp).inf
        {
            hom_ok += 1;
        }
        let back = dual.eval(f, fp);
        if back == e_dom.smul(fwd.ell % r, p) {
            dual_fwd_ok += 1;
        }
        let r_pt = e_cod.random_subgroup_point(&mut rng, cofactor, r);
        let rt = fwd.eval(f, dual.eval(f, r_pt));
        if rt == e_cod.smul(fwd.ell % r, r_pt) {
            dual_rev_ok += 1;
        }
    }

    let r_big = BigUint::from_u64(r);
    let inv_ell = r_big.mod_inv_u64(fwd.ell).unwrap().to_u64_checked().unwrap();
    let g = e_dom.random_subgroup_point(&mut rng, cofactor, r);
    let g_cod = fwd.eval(f, g);
    let mut rec_ok = 0;
    for _ in 0..planted_trials {
        let k = (rng.next_u64() % (r - 1)) + 1;
        let q = e_dom.smul(k, g);
        let q_cod = fwd.eval(f, q);
        let q_rec = e_dom.smul(inv_ell, dual.eval(f, q_cod));
        if q_cod == e_cod.smul(k, g_cod) && q_rec == q {
            rec_ok += 1;
        }
    }

    MapVerification {
        order_checks_passed: order_ok,
        order_checks_total: hom_pairs,
        hom_passed: hom_ok,
        hom_total: hom_pairs,
        dual_fwd_passed: dual_fwd_ok,
        dual_rev_passed: dual_rev_ok,
        dual_total: hom_pairs,
        planted_recovery_passed: rec_ok,
        planted_recovery_total: planted_trials,
    }
}

#[allow(clippy::too_many_arguments)]
pub fn verify_velu320_pair(
    f: &Gf320Ctx,
    fwd: &VeluMap320,
    dual: &VeluMap320,
    n_order: &BigUint,
    cofactor: u64,
    r: &BigUint,
    seed: u64,
    hom_pairs: usize,
    planted_trials: usize,
) -> MapVerification {
    let e_dom = Ec320::new(*f, fwd.a, fwd.b_dom);
    let e_cod = Ec320::new(*f, fwd.a, fwd.b_cod);
    let mut rng = SplitMix64(seed);
    let g = e_dom.random_subgroup_point(&mut rng, cofactor, r);
    let g_cod = fwd.eval(f, g);
    assert!(e_cod.on_curve(g_cod) && !g_cod.inf && e_cod.smul_big(r, g_cod).inf);
    let inv_ell = r.mod_inv_u64(fwd.ell).unwrap();

    let nthreads = std::thread::available_parallelism()
        .map(|v| v.get().min(16))
        .unwrap_or(4);

    let (order_ok, hom_ok, dual_fwd_ok, dual_rev_ok, rec_ok) = std::thread::scope(|s| {
        let mut handles = Vec::new();
        let hom_chunk = hom_pairs.div_ceil(nthreads);
        let rec_chunk = planted_trials.div_ceil(nthreads);
        let inv_ell_ref = &inv_ell;
        for tid in 0..nthreads {
            let h_start = tid * hom_chunk;
            let h_end = (h_start + hom_chunk).min(hom_pairs);
            let r_start = tid * rec_chunk;
            let r_end = (r_start + rec_chunk).min(planted_trials);
            if h_start >= hom_pairs && r_start >= planted_trials {
                break;
            }
            handles.push(s.spawn(move || {
                let mut trng =
                    SplitMix64(seed ^ ((tid as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15)));
                let mut loc_ord = 0usize;
                let mut loc_hom = 0usize;
                let mut loc_df = 0usize;
                let mut loc_dr = 0usize;
                let mut loc_rec = 0usize;
                for i in h_start..h_end {
                    let p_ord = e_cod.random_point(&mut trng);
                    if e_cod.smul_big(n_order, p_ord).inf {
                        loc_ord += 1;
                    }
                    let (p, q) = if i < 16 {
                        (
                            e_dom.random_subgroup_point(&mut trng, cofactor, r),
                            e_dom.random_subgroup_point(&mut trng, cofactor, r),
                        )
                    } else {
                        let k1 = (trng.next_u64() & 0xFFFF_FFFF) + 2;
                        let k2 = (trng.next_u64() & 0xFFFF_FFFF) + 2;
                        (e_dom.smul_u64(k1, g), e_dom.smul_u64(k2, g))
                    };
                    let fp = fwd.eval(f, p);
                    let fq = fwd.eval(f, q);
                    let fpq = fwd.eval(f, e_dom.add(p, q));
                    if e_cod.on_curve(fp)
                        && e_cod.on_curve(fq)
                        && fpq == e_cod.add(fp, fq)
                        && !fp.inf
                    {
                        loc_hom += 1;
                    }
                    let back = dual.eval(f, fp);
                    if back == e_dom.smul_u64(fwd.ell, p) {
                        loc_df += 1;
                    }
                    let k3 = (trng.next_u64() & 0xFFFF_FFFF) + 2;
                    let r_pt = e_cod.smul_u64(k3, g_cod);
                    let rt = fwd.eval(f, dual.eval(f, r_pt));
                    if rt == e_cod.smul_u64(fwd.ell, r_pt) {
                        loc_dr += 1;
                    }
                }
                for _ in r_start..r_end {
                    let k = (trng.next_u64() & 0xFFFF_FFFF_FFFF) + 3;
                    let q = e_dom.smul_u64(k, g);
                    let q_cod = fwd.eval(f, q);
                    let q_rec = e_dom.smul_big(inv_ell_ref, dual.eval(f, q_cod));
                    if q_cod == e_cod.smul_u64(k, g_cod) && q_rec == q {
                        loc_rec += 1;
                    }
                }
                (loc_ord, loc_hom, loc_df, loc_dr, loc_rec)
            }));
        }
        let mut tot = (0usize, 0usize, 0usize, 0usize, 0usize);
        for h in handles {
            let x = h.join().unwrap();
            tot.0 += x.0;
            tot.1 += x.1;
            tot.2 += x.2;
            tot.3 += x.3;
            tot.4 += x.4;
        }
        tot
    });

    MapVerification {
        order_checks_passed: order_ok,
        order_checks_total: hom_pairs,
        hom_passed: hom_ok,
        hom_total: hom_pairs,
        dual_fwd_passed: dual_fwd_ok,
        dual_rev_passed: dual_rev_ok,
        dual_total: hom_pairs,
        planted_recovery_passed: rec_ok,
        planted_recovery_total: planted_trials,
    }
}
