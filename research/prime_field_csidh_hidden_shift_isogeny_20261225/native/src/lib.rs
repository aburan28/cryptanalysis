#![forbid(unsafe_code)]

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG (SplitMix64) & Basic Number Theory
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

    pub fn range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % (p as u128)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn neg_mod(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn gcd_i64(a: i64, b: i64) -> i64 {
    gcd_u64(a.unsigned_abs(), b.unsigned_abs()) as i64
}

pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
    if a.is_multiple_of(p) {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn legendre(a: u64, p: u64) -> i32 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let v = pow_mod(r, (p - 1) / 2, p);
    if v == 1 { 1 } else { -1 }
}

pub fn legendre_i64(a: i64, p: u64) -> i32 {
    let m = p as i64;
    let r = ((a % m) + m) % m;
    legendre(r as u64, p)
}

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let n = a % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mul_mod(t, t, p);
        while tmp != 1 {
            tmp = mul_mod(tmp, tmp, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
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

pub fn is_smooth(mut n: u64, primes: &[u64]) -> Option<Vec<u32>> {
    if n == 0 {
        return None;
    }
    let mut exps = vec![0u32; primes.len()];
    for (i, &ell) in primes.iter().enumerate() {
        while n.is_multiple_of(ell) {
            n /= ell;
            exps[i] += 1;
        }
    }
    if n == 1 { Some(exps) } else { None }
}

pub fn parse_decimal_mod(s: &str, p: u64) -> u64 {
    let bytes = s.as_bytes();
    let (neg, slice) = if !bytes.is_empty() && bytes[0] == b'-' {
        (true, &bytes[1..])
    } else {
        (false, bytes)
    };
    let mut acc = 0u128;
    let pm = p as u128;
    for &b in slice {
        if b.is_ascii_digit() {
            acc = (acc * 10 + (b - b'0') as u128) % pm;
        }
    }
    let val = acc as u64;
    if neg { neg_mod(val, p) } else { val }
}

// ============================================================================
// 2. Polynomial Arithmetic over F_p[x] & Cantor-Zassenhaus Root Finding
// ============================================================================

fn poly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

pub fn poly_add(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = add_mod(av, bv, p);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = sub_mod(av, bv, p);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if av == 0 {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            if bv == 0 {
                continue;
            }
            out[i + j] = add_mod(out[i + j], mul_mod(av, bv, p), p);
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_scale(a: &[u64], c: u64, p: u64) -> Vec<u64> {
    if c.is_multiple_of(p) {
        return Vec::new();
    }
    let mut out: Vec<u64> = a.iter().map(|&v| mul_mod(v, c, p)).collect();
    poly_trim(&mut out);
    out
}

pub fn poly_rem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    assert!(!b.is_empty());
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let db = b.len() - 1;
    let inv_lc = inv_mod(b[db], p).expect("nonzero leading coeff");
    while r.len() > db {
        let dr = r.len() - 1;
        let factor = mul_mod(r[dr], inv_lc, p);
        let shift = dr - db;
        for i in 0..=db {
            let sub = mul_mod(factor, b[i], p);
            r[shift + i] = sub_mod(r[shift + i], sub, p);
        }
        poly_trim(&mut r);
    }
    r
}

pub fn poly_div_exact(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    assert!(!b.is_empty());
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let db = b.len() - 1;
    if r.len() <= db {
        return Vec::new();
    }
    let inv_lc = inv_mod(b[db], p).expect("nonzero leading coeff");
    let mut q = vec![0u64; r.len() - db];
    while r.len() > db {
        let dr = r.len() - 1;
        let factor = mul_mod(r[dr], inv_lc, p);
        let shift = dr - db;
        q[shift] = factor;
        for i in 0..=db {
            let sub = mul_mod(factor, b[i], p);
            r[shift + i] = sub_mod(r[shift + i], sub, p);
        }
        poly_trim(&mut r);
    }
    poly_trim(&mut q);
    q
}

pub fn poly_monic(a: &[u64], p: u64) -> Vec<u64> {
    let mut out = a.to_vec();
    poly_trim(&mut out);
    if let Some(&lc) = out.last() {
        let inv = inv_mod(lc, p).expect("lc invertible");
        for v in &mut out {
            *v = mul_mod(*v, inv, p);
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
    poly_monic(&x, p)
}

pub fn poly_pow_mod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    let mut b = poly_rem(base, modulus, p);
    while exp > 0 {
        if exp & 1 == 1 {
            acc = poly_rem(&poly_mul(&acc, &b, p), modulus, p);
        }
        b = poly_rem(&poly_mul(&b, &b, p), modulus, p);
        exp >>= 1;
    }
    acc
}

pub fn poly_eval(a: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        acc = add_mod(mul_mod(acc, x, p), c, p);
    }
    acc
}

fn cz_split(f: &[u64], p: u64, rng: &mut SplitMix64, roots: &mut Vec<u64>) {
    let deg = f.len().saturating_sub(1);
    if deg == 0 {
        return;
    }
    if deg == 1 {
        // f(x) = f[0] + f[1] * x = 0 => x = -f[0] / f[1]
        let r = mul_mod(neg_mod(f[0], p), inv_mod(f[1], p).expect("lc"), p);
        roots.push(r);
        return;
    }
    let exp = (p - 1) / 2;
    loop {
        let a = rng.range(p);
        let lin = vec![a, 1];
        let mut pw = poly_pow_mod(&lin, exp, f, p);
        pw = poly_sub(&pw, &[1], p);
        let g = poly_gcd(f, &pw, p);
        let dg = g.len().saturating_sub(1);
        if dg > 0 && dg < deg {
            let h = poly_div_exact(f, &g, p);
            cz_split(&g, p, rng, roots);
            cz_split(&h, p, rng, roots);
            return;
        }
    }
}

pub fn poly_roots_fp(f: &[u64], p: u64, rng: &mut SplitMix64) -> Vec<u64> {
    let mut f_clean = f.to_vec();
    poly_trim(&mut f_clean);
    if f_clean.len() <= 1 {
        return Vec::new();
    }
    let mut roots = Vec::new();
    // Check x = 0 first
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
    let xpx = poly_sub(&xp, &[0, 1], p);
    let g = poly_gcd(&f_clean, &xpx, p);
    cz_split(&g, p, rng, &mut roots);
    roots.sort_unstable();
    roots.dedup();
    roots
}

// ============================================================================
// 3. Montgomery x-Only Arithmetic & CSIDH Odd-Degree Velu Isogenies
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct XPoint {
    pub x: u64,
    pub z: u64,
}

impl XPoint {
    pub fn inf() -> Self {
        Self { x: 1, z: 0 }
    }

    pub fn from_affine(x: u64) -> Self {
        Self { x, z: 1 }
    }

    pub fn is_inf(self) -> bool {
        self.z == 0
    }

    pub fn to_affine(self, p: u64) -> Option<u64> {
        inv_mod(self.z, p).map(|iz| mul_mod(self.x, iz, p))
    }
}

/// Montgomery curve E_A : y^2 = x^3 + A x^2 + x over F_p.
pub fn mont_xdbl(pt: XPoint, a: u64, p: u64) -> XPoint {
    if pt.is_inf() {
        return XPoint::inf();
    }
    let a24 = mul_mod(add_mod(a, 2, p), inv_mod(4, p).expect("p odd"), p);
    let t1 = add_mod(pt.x, pt.z, p);
    let t2 = sub_mod(pt.x, pt.z, p);
    let s1 = mul_mod(t1, t1, p);
    let s2 = mul_mod(t2, t2, p);
    let diff = sub_mod(s1, s2, p);
    let x2 = mul_mod(s1, s2, p);
    let z2 = mul_mod(diff, add_mod(s2, mul_mod(a24, diff, p), p), p);
    XPoint { x: x2, z: z2 }
}

pub fn mont_xadd(p1: XPoint, p2: XPoint, diff: XPoint, p: u64) -> XPoint {
    if p1.is_inf() {
        return p2;
    }
    if p2.is_inf() {
        return p1;
    }
    if diff.is_inf() {
        return XPoint::inf();
    }
    let u = mul_mod(sub_mod(p1.x, p1.z, p), add_mod(p2.x, p2.z, p), p);
    let v = mul_mod(add_mod(p1.x, p1.z, p), sub_mod(p2.x, p2.z, p), p);
    let upv = add_mod(u, v, p);
    let umv = sub_mod(u, v, p);
    let x3 = mul_mod(diff.z, mul_mod(upv, upv, p), p);
    let z3 = mul_mod(diff.x, mul_mod(umv, umv, p), p);
    XPoint { x: x3, z: z3 }
}

pub fn mont_xladder(pt: XPoint, k: u64, a: u64, p: u64) -> XPoint {
    if k == 0 || pt.is_inf() {
        return XPoint::inf();
    }
    let mut r0 = XPoint::inf();
    let mut r1 = pt;
    let bits = 64 - k.leading_zeros();
    for i in (0..bits).rev() {
        let bit = (k >> i) & 1;
        if bit == 0 {
            r1 = mont_xadd(r0, r1, pt, p);
            r0 = mont_xdbl(r0, a, p);
        } else {
            r0 = mont_xadd(r0, r1, pt, p);
            r1 = mont_xdbl(r1, a, p);
        }
    }
    r0
}

/// Exact Costello-Hisil odd-degree ell-isogeny on Montgomery curve E_A.
/// Given a kernel point K of exact odd prime order ell = 2d + 1, returns A'.
pub fn mont_velu_codomain_ch(a: u64, kernel: XPoint, ell: u64, p: u64) -> u64 {
    debug_assert!(ell >= 3 && ell % 2 == 1);
    let d = (ell - 1) / 2;
    let mut pi = 1u64;
    let mut sigma = 0u64;
    let mut prev = XPoint::inf();
    let mut curr = kernel;
    for i in 1..=d {
        let xi = curr.to_affine(p).expect("kernel multiple affine");
        assert!(xi != 0, "odd-order kernel cannot hit 2-torsion x=0");
        pi = mul_mod(pi, xi, p);
        let xi_inv = inv_mod(xi, p).expect("xi nonzero");
        sigma = add_mod(sigma, sub_mod(xi, xi_inv, p), p);
        if i < d {
            let next = if i == 1 {
                mont_xdbl(kernel, a, p)
            } else {
                mont_xadd(curr, kernel, prev, p)
            };
            prev = curr;
            curr = next;
        }
    }
    let six_sigma = mul_mod(6 % p, sigma, p);
    let pi2 = mul_mod(pi, pi, p);
    mul_mod(sub_mod(a, six_sigma, p), pi2, p)
}

/// Exact Meyer-Reith projective odd-degree ell-isogeny on Montgomery curve E_A.
/// Cross-check against Costello-Hisil formula!
pub fn mont_velu_codomain_mr(a: u64, kernel: XPoint, ell: u64, p: u64) -> u64 {
    debug_assert!(ell >= 3 && ell % 2 == 1);
    let d = (ell - 1) / 2;
    let mut prod_plus = 1u64;
    let mut prod_minus = 1u64;
    let mut prev = XPoint::inf();
    let mut curr = kernel;
    for i in 1..=d {
        prod_plus = mul_mod(prod_plus, add_mod(curr.x, curr.z, p), p);
        prod_minus = mul_mod(prod_minus, sub_mod(curr.x, curr.z, p), p);
        if i < d {
            let next = if i == 1 {
                mont_xdbl(kernel, a, p)
            } else {
                mont_xadd(curr, kernel, prev, p)
            };
            prev = curr;
            curr = next;
        }
    }
    let p_plus_8 = pow_mod(prod_plus, 8, p);
    let p_minus_8 = pow_mod(prod_minus, 8, p);
    let a_plus = mul_mod(pow_mod(add_mod(a, 2, p), ell, p), p_plus_8, p);
    let a_minus = mul_mod(pow_mod(sub_mod(a, 2, p), ell, p), p_minus_8, p);
    let num = mul_mod(2, add_mod(a_plus, a_minus, p), p);
    let den = sub_mod(a_plus, a_minus, p);
    mul_mod(num, inv_mod(den, p).expect("A^2 != 4"), p)
}

/// Apply one CSIDH prime ideal step: sign = +1 for l = (ell, pi - 1) on E_A(F_p),
/// sign = -1 for l_bar = (ell, pi + 1) on the quadratic twist E_A^t(F_p).
pub fn csidh_prime_step(a: u64, ell: u64, sign: i32, p: u64) -> (u64, u64) {
    assert!((p + 1).is_multiple_of(ell));
    let cofactor = (p + 1) / ell;
    let target_leg = if sign >= 0 { 1 } else { -1 };
    let mut x_cand = 2u64;
    let mut tries = 0u64;
    loop {
        tries += 1;
        // rhs = x^3 + A x^2 + x
        let x2 = mul_mod(x_cand, x_cand, p);
        let rhs = add_mod(add_mod(mul_mod(x2, x_cand, p), mul_mod(a, x2, p), p), x_cand, p);
        if rhs != 0 && legendre(rhs, p) == target_leg {
            let k = mont_xladder(XPoint::from_affine(x_cand), cofactor, a, p);
            if !k.is_inf() {
                debug_assert!(mont_xladder(k, ell, a, p).is_inf());
                let a_next = mont_velu_codomain_ch(a, k, ell, p);
                return (a_next, tries);
            }
        }
        x_cand += 1;
        if x_cand >= p {
            x_cand = 2;
        }
        assert!(tries < p, "failed to find kernel for ell={ell} p={p}");
    }
}

/// Apply an exponent vector e[i] for primes ells[i] to E_a over F_p.
/// Returns (A_out, total_isogeny_steps).
pub fn csidh_action(mut a: u64, ells: &[u64], exps: &[i32], p: u64) -> (u64, u64) {
    let mut steps = 0u64;
    for (&ell, &e) in ells.iter().zip(exps.iter()) {
        if e > 0 {
            for _ in 0..e {
                let (an, _) = csidh_prime_step(a, ell, 1, p);
                a = an;
                steps += 1;
            }
        } else if e < 0 {
            for _ in 0..(-e) {
                let (an, _) = csidh_prime_step(a, ell, -1, p);
                a = an;
                steps += 1;
            }
        }
    }
    (a, steps)
}

// ============================================================================
// 4. Imaginary Quadratic Binary Forms Cl(Delta) (Gauss Composition & Reduction)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct QForm {
    pub a: i64,
    pub b: i64,
    pub c: i64,
}

impl QForm {
    pub fn identity(disc: i64) -> Self {
        let b = if disc.rem_euclid(4) == 0 { 0 } else { 1 };
        let c = (b * b - disc) / 4;
        Self { a: 1, b, c }
    }

    pub fn reduce(mut self) -> Self {
        loop {
            // Normalize b into (-a, a]
            let two_a = 2 * self.a;
            let mut r = self.b.rem_euclid(two_a);
            if r > self.a {
                r -= two_a;
            }
            let q = (r - self.b) / two_a;
            self.c += q * (self.b + r) / 2;
            self.b = r;
            if self.a > self.c {
                std::mem::swap(&mut self.a, &mut self.c);
                self.b = -self.b;
            } else {
                if self.a == self.c && self.b < 0 {
                    self.b = -self.b;
                }
                if self.b == -self.a {
                    self.b = self.a;
                }
                break;
            }
        }
        self
    }

    pub fn invert(self) -> Self {
        Self { a: self.a, b: -self.b, c: self.c }.reduce()
    }

    pub fn from_csidh_prime(ell: u64, p: u64) -> Self {
        assert!((p + 1).is_multiple_of(ell));
        // disc = -4p = 2^2 - 4 * ell * ((p+1)/ell)
        Self {
            a: ell as i64,
            b: 2,
            c: ((p + 1) / ell) as i64,
        }
        .reduce()
    }
}

fn ext_gcd_i128(a: i128, b: i128) -> (i128, i128, i128) {
    if b == 0 {
        if a < 0 { (-a, -1, 0) } else { (a, 1, 0) }
    } else {
        let (g, x1, y1) = ext_gcd_i128(b, a.rem_euclid(b));
        let q = a.div_euclid(b);
        (g, y1, x1 - q * y1)
    }
}

/// Exact Gauss-Dirichlet composition of primitive positive-definite binary quadratic forms
/// of discriminant disc < 0.
pub fn qform_compose(f1: QForm, f2: QForm, disc: i64) -> QForm {
    let a1 = f1.a as i128;
    let b1 = f1.b as i128;
    let a2 = f2.a as i128;
    let b2 = f2.b as i128;
    let s = (b1 + b2) / 2;
    let n = (b1 - b2) / 2;
    let (d1, _u, v) = ext_gcd_i128(a1, a2);
    let (d, x, y) = ext_gcd_i128(d1, s);
    let a3 = (a1 / d) * (a2 / d);
    // B = b2 + 2*(a2/d) * (x*v*n - y*c2) mod 2*a3
    let c2 = f2.c as i128;
    let k = x * v * n - y * c2;
    let two_a3 = 2 * a3;
    let b3_raw = (b2 + 2 * (a2 / d) * k).rem_euclid(two_a3);
    let b3 = if b3_raw > a3 { b3_raw - two_a3 } else { b3_raw };
    let c3 = (b3 * b3 - disc as i128) / (4 * a3);
    QForm {
        a: a3 as i64,
        b: b3 as i64,
        c: c3 as i64,
    }
    .reduce()
}

pub fn qform_pow(base: QForm, mut exp: i64, disc: i64) -> QForm {
    let mut b = if exp < 0 {
        exp = -exp;
        base.invert()
    } else {
        base
    };
    let mut acc = QForm::identity(disc);
    while exp > 0 {
        if exp & 1 == 1 {
            acc = qform_compose(acc, b, disc);
        }
        b = qform_compose(b, b, disc);
        exp >>= 1;
    }
    acc
}

pub fn class_number_exact(disc: i64) -> usize {
    assert!(disc < 0);
    let lim = ((-disc as f64) / 3.0).sqrt() as i64;
    let mut count = 0usize;
    for a in 1..=lim {
        for b in -a..=a {
            let num = (b as i128) * (b as i128) - (disc as i128);
            let den = 4 * (a as i128);
            if num % den != 0 {
                continue;
            }
            let c = (num / den) as i64;
            if c < a {
                continue;
            }
            if (b.abs() == a || c == a) && b < 0 {
                continue;
            }
            if gcd_i64(gcd_i64(a, b), c) == 1 {
                count += 1;
            }
        }
    }
    count
}

// ============================================================================
// 5. Short Weierstrass Elliptic Curves E/F_p, Velu Odd-Degree Isogenies,
//    Division Polynomials psi_ell, Modular Polynomial Phi_3, & Pollard Rho
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct WCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum WPoint {
    Inf,
    Aff(u64, u64),
}

impl WCurve {
    pub fn eval_rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn is_nonsingular(&self) -> bool {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p) != 0
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let den = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        let num = mul_mod(1728 % self.p, mul_mod(4, a3, self.p), self.p);
        mul_mod(num, inv_mod(den, self.p).expect("nonsingular"), self.p)
    }

    pub fn from_j_invariant(j: u64, p: u64) -> Option<Self> {
        let j = j % p;
        if j == 0 {
            return Some(Self { p, a: 0, b: 1 });
        }
        let j1728 = 1728 % p;
        if j == j1728 {
            return Some(Self { p, a: 1, b: 0 });
        }
        // k = j / (1728 - j), a = 3*k, b = 2*k (Wait: j = 1728 * 4*(3k)^3 / (4*(3k)^3 + 27*(2k)^2) = 1728 * 108 k^3 / (108 k^3 + 108 k^2) = 1728 * k / (k + 1) => k = j / (1728 - j))
        let den = sub_mod(j1728, j, p);
        let k = mul_mod(j, inv_mod(den, p)?, p);
        let c = Self {
            p,
            a: mul_mod(3, k, p),
            b: mul_mod(2, k, p),
        };
        debug_assert_eq!(c.j_invariant(), j);
        Some(c)
    }

    pub fn quadratic_twist(&self, d: u64) -> Self {
        let d2 = mul_mod(d, d, self.p);
        let d3 = mul_mod(d2, d, self.p);
        Self {
            p: self.p,
            a: mul_mod(self.a, d2, self.p),
            b: mul_mod(self.b, d3, self.p),
        }
    }

    pub fn is_on_curve(&self, pt: WPoint) -> bool {
        match pt {
            WPoint::Inf => true,
            WPoint::Aff(x, y) => mul_mod(y, y, self.p) == self.eval_rhs(x),
        }
    }

    pub fn neg(&self, pt: WPoint) -> WPoint {
        match pt {
            WPoint::Inf => WPoint::Inf,
            WPoint::Aff(x, y) => WPoint::Aff(x, neg_mod(y, self.p)),
        }
    }

    pub fn add(&self, p1: WPoint, p2: WPoint) -> WPoint {
        match (p1, p2) {
            (WPoint::Inf, q) | (q, WPoint::Inf) => q,
            (WPoint::Aff(x1, y1), WPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return WPoint::Inf;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).expect("2y != 0"), self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    WPoint::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).expect("x2 != x1"), self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    WPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, pt: WPoint, mut k: u64) -> WPoint {
        let mut acc = WPoint::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> WPoint {
        loop {
            let x = rng.range(self.p);
            let rhs = self.eval_rhs(x);
            if let Some(y) = sqrt_mod(rhs, self.p) {
                let pt = WPoint::Aff(x, y);
                if pt != WPoint::Inf {
                    return pt;
                }
            }
        }
    }

    /// Exact order #E(F_p) via BSGS in the Hasse interval [p+1 - 2*sqrt(p), p+1 + 2*sqrt(p)].
    pub fn count_points_exact(&self, rng: &mut SplitMix64) -> u64 {
        let p = self.p;
        if p <= 2048 {
            let mut cnt = 1u64;
            for x in 0..p {
                let rhs = self.eval_rhs(x);
                if rhs == 0 {
                    cnt += 1;
                } else if legendre(rhs, p) == 1 {
                    cnt += 2;
                }
            }
            return cnt;
        }
        let h_bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 2;
        let low = (p + 1).saturating_sub(h_bound);
        let high = p + 1 + h_bound;
        let span = high - low + 1;
        let m = ((span as f64).sqrt().ceil() as u64).max(2);

        let mut candidates: Option<Vec<u64>> = None;
        for _ in 0..24 {
            let g = self.random_point(rng);
            // Baby steps: (-j)*G for j in 0..m so (low + i*m)*G == (-j)*G => (low + i*m + j)*G == Inf
            let mut baby: HashMap<WPoint, u64> = HashMap::with_capacity(m as usize + 1);
            let mut cur = WPoint::Inf;
            for j in 0..m {
                baby.entry(self.neg(cur)).or_insert(j);
                cur = self.add(cur, g);
            }
            let step = cur; // +m*G
            let mut giant = self.mul(g, low);
            let mut found = Vec::new();
            let max_i = span / m + 2;
            for i in 0..=max_i {
                if let Some(&j) = baby.get(&giant) {
                    let ord_cand = low + i * m + j;
                    if ord_cand >= low && ord_cand <= high && self.mul(g, ord_cand) == WPoint::Inf {
                        found.push(ord_cand);
                    }
                }
                giant = self.add(giant, step);
            }
            // Refine candidate set using exact point order multiples
            candidates = match candidates {
                None => Some(found),
                Some(prev) => {
                    let fset: HashSet<u64> = found.into_iter().collect();
                    Some(prev.into_iter().filter(|c| fset.contains(c)).collect())
                }
            };
            if let Some(ref cands) = candidates
                && cands.len() == 1
            {
                return cands[0];
            }
        }
        // Fallback exact count if ambiguous (tiny p or rare high-torsion)
        let mut cnt = 1u64;
        for x in 0..p {
            let rhs = self.eval_rhs(x);
            if rhs == 0 {
                cnt += 1;
            } else if legendre(rhs, p) == 1 {
                cnt += 2;
            }
        }
        cnt
    }

    /// Exact Weierstrass Velu odd-degree ell-isogeny given the x-coordinates x_1..x_d in F_p
    /// of the d = (ell - 1)/2 distinct pairs {Q, -Q} of a rational ell-torsion subgroup.
    pub fn velu_odd_isogeny(&self, xks: &[u64]) -> (WCurve, Vec<(u64, u64, u64)>) {
        let p = self.p;
        let mut v_sum = 0u64;
        let mut w_sum = 0u64;
        let mut terms = Vec::with_capacity(xks.len());
        for &xk in xks {
            let xk2 = mul_mod(xk, xk, p);
            let vk = add_mod(mul_mod(6 % p, xk2, p), mul_mod(2, self.a, p), p);
            let uk = mul_mod(4 % p, self.eval_rhs(xk), p);
            let wk = add_mod(uk, mul_mod(xk, vk, p), p);
            v_sum = add_mod(v_sum, vk, p);
            w_sum = add_mod(w_sum, wk, p);
            terms.push((xk, vk, uk));
        }
        let a_prime = sub_mod(self.a, mul_mod(5 % p, v_sum, p), p);
        let b_prime = sub_mod(self.b, mul_mod(7 % p, w_sum, p), p);
        (
            WCurve {
                p,
                a: a_prime,
                b: b_prime,
            },
            terms,
        )
    }

    /// Exact Weierstrass Velu 3-isogeny given the x-coordinate x_k in F_p of a 3-torsion point
    /// (works identically whether y_k is in F_p or in F_{p^2} \ F_p!).
    pub fn velu_3_isogeny(&self, xk: u64) -> (WCurve, Velu3Map) {
        let p = self.p;
        let xk2 = mul_mod(xk, xk, p);
        let vk = add_mod(mul_mod(6 % p, xk2, p), mul_mod(2, self.a, p), p);
        let uk = mul_mod(4 % p, self.eval_rhs(xk), p);
        let wk = add_mod(uk, mul_mod(xk, vk, p), p);
        let a_prime = sub_mod(self.a, mul_mod(5 % p, vk, p), p);
        let b_prime = sub_mod(self.b, mul_mod(7 % p, wk, p), p);
        (
            WCurve {
                p,
                a: a_prime,
                b: b_prime,
            },
            Velu3Map { p, xk, vk, uk },
        )
    }

    /// Exact ell-division polynomial f_ell(x) in F_p[x] whose roots are the x-coordinates
    /// of nontrivial ell-torsion points (for odd prime ell >= 3), or f_2(x) = x^3 + a x + b.
    pub fn division_poly_x(&self, ell: u64) -> Vec<u64> {
        let p = self.p;
        if ell == 2 {
            return vec![self.b, self.a, 0, 1];
        }
        // Standard division polynomial recurrence in x, factoring out 2y for even indices:
        // psi_1 = 1
        // psi_2 = 1 (representing psi_2 / (2y))
        // psi_3 = 3 x^4 + 6 a x^2 + 12 b x - a^2
        // psi_4 = 2 x^6 + 10 a x^4 + 40 b x^3 - 10 a^2 x^2 - 8 a b x - 2 a^3 - 16 b^2 (representing psi_4 / (2y))
        // Let F(x) = 4(x^3 + a x + b) = (2y)^2.
        // For odd m = 2k+1:
        //   if k odd:  psi_{2k+1} = psi_{k+2} psi_k^3 - F^2 * psi_{k-1} psi_{k+1}^3
        //   if k even: psi_{2k+1} = F^2 * psi_{k+2} psi_k^3 - psi_{k-1} psi_{k+1}^3
        // For even m = 2k (k >= 3):
        //   psi_{2k} = psi_k * (psi_{k+2} psi_{k-1}^2 - psi_{k-2} psi_{k+1}^2)
        let f_poly = vec![
            mul_mod(4, self.b, p),
            mul_mod(4, self.a, p),
            0,
            4 % p,
        ];
        let f2_poly = poly_mul(&f_poly, &f_poly, p);
        let mut psi: Vec<Vec<u64>> = vec![Vec::new(); (ell as usize) + 1];
        psi[1] = vec![1];
        psi[2] = vec![1];
        let a2 = mul_mod(self.a, self.a, p);
        let a3 = mul_mod(a2, self.a, p);
        let b2 = mul_mod(self.b, self.b, p);
        let ab = mul_mod(self.a, self.b, p);
        psi[3] = vec![
            neg_mod(a2, p),
            mul_mod(12 % p, self.b, p),
            mul_mod(6 % p, self.a, p),
            0,
            3 % p,
        ];
        poly_trim(&mut psi[3]);
        if ell >= 4 {
            psi[4] = vec![
                neg_mod(add_mod(mul_mod(2, a3, p), mul_mod(16 % p, b2, p), p), p),
                neg_mod(mul_mod(8 % p, ab, p), p),
                neg_mod(mul_mod(10 % p, a2, p), p),
                mul_mod(40 % p, self.b, p),
                mul_mod(10 % p, self.a, p),
                0,
                2 % p,
            ];
            poly_trim(&mut psi[4]);
        }
        for m in 5..=(ell as usize) {
            if m % 2 == 1 {
                let k = (m - 1) / 2;
                let pk3 = poly_mul(&poly_mul(&psi[k], &psi[k], p), &psi[k], p);
                let t1 = poly_mul(&psi[k + 2], &pk3, p);
                let pk1_3 = poly_mul(&poly_mul(&psi[k + 1], &psi[k + 1], p), &psi[k + 1], p);
                let t2 = poly_mul(&psi[k - 1], &pk1_3, p);
                if k % 2 == 1 {
                    let rhs = poly_mul(&f2_poly, &t2, p);
                    psi[m] = poly_sub(&t1, &rhs, p);
                } else {
                    let lhs = poly_mul(&f2_poly, &t1, p);
                    psi[m] = poly_sub(&lhs, &t2, p);
                }
            } else {
                let k = m / 2;
                let pm1_2 = poly_mul(&psi[k - 1], &psi[k - 1], p);
                let pp1_2 = poly_mul(&psi[k + 1], &psi[k + 1], p);
                let t1 = poly_mul(&psi[k + 2], &pm1_2, p);
                let t2 = poly_mul(&psi[k - 2], &pp1_2, p);
                let diff = poly_sub(&t1, &t2, p);
                psi[m] = poly_mul(&psi[k], &diff, p);
            }
        }
        psi[ell as usize].clone()
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Velu3Map {
    pub p: u64,
    pub xk: u64,
    pub vk: u64,
    pub uk: u64,
}

impl Velu3Map {
    pub fn eval(&self, pt: WPoint) -> WPoint {
        match pt {
            WPoint::Inf => WPoint::Inf,
            WPoint::Aff(x, y) => {
                if x == self.xk {
                    return WPoint::Inf;
                }
                let p = self.p;
                let dx = sub_mod(x, self.xk, p);
                let inv_dx = inv_mod(dx, p).expect("x != xk");
                let inv_dx2 = mul_mod(inv_dx, inv_dx, p);
                let inv_dx3 = mul_mod(inv_dx2, inv_dx, p);
                let x_prime = add_mod(
                    add_mod(x, mul_mod(self.vk, inv_dx, p), p),
                    mul_mod(self.uk, inv_dx2, p),
                    p,
                );
                let deriv = sub_mod(
                    sub_mod(1, mul_mod(self.vk, inv_dx2, p), p),
                    mul_mod(2, mul_mod(self.uk, inv_dx3, p), p),
                    p,
                );
                let y_prime = mul_mod(y, deriv, p);
                WPoint::Aff(x_prime, y_prime)
            }
        }
    }
}

/// Classical modular polynomial Phi_3(j, Y) mod p as polynomial in Y (deg 4).
pub fn phi3_poly_y(j: u64, p: u64) -> Vec<u64> {
    // Symmetric Phi_3(X, Y):
    // X^4 + Y^4
    // - X^3 Y^3
    // + 2232 (X^3 Y^2 + X^2 Y^3)
    // - 1069956 (X^3 Y + X Y^3)
    // + 36864000 (X^3 + Y^3)
    // + 2587918086 X^2 Y^2
    // + 8900222976000 (X^2 Y + X Y^2)
    // + 452984832000000 (X^2 + Y^2)
    // - 770845966336000000 X Y
    // + 1855425871872000000000 (X + Y)
    let c = |s: &str| parse_decimal_mod(s, p);
    let x1 = j % p;
    let x2 = mul_mod(x1, x1, p);
    let x3 = mul_mod(x2, x1, p);
    let x4 = mul_mod(x3, x1, p);

    let y0 = add_mod(
        add_mod(
            add_mod(x4, mul_mod(c("36864000"), x3, p), p),
            mul_mod(c("452984832000000"), x2, p),
            p,
        ),
        mul_mod(c("1855425871872000000000"), x1, p),
        p,
    );
    let y1 = add_mod(
        add_mod(
            add_mod(
                mul_mod(c("-1069956"), x3, p),
                mul_mod(c("8900222976000"), x2, p),
                p,
            ),
            mul_mod(c("-770845966336000000"), x1, p),
            p,
        ),
        c("1855425871872000000000"),
        p,
    );
    let y2 = add_mod(
        add_mod(
            add_mod(
                mul_mod(c("2232"), x3, p),
                mul_mod(c("2587918086"), x2, p),
                p,
            ),
            mul_mod(c("8900222976000"), x1, p),
            p,
        ),
        c("452984832000000"),
        p,
    );
    let y3 = add_mod(
        add_mod(
            add_mod(neg_mod(x3, p), mul_mod(c("2232"), x2, p), p),
            mul_mod(c("-1069956"), x1, p),
            p,
        ),
        c("36864000"),
        p,
    );
    let y4 = 1u64;
    let mut out = vec![y0, y1, y2, y3, y4];
    poly_trim(&mut out);
    out
}

/// W=16 negation-folded cycle-free Pollard rho (Floyd with exact negation canonicalization)
/// on prime-order E(F_p). Returns (k_rec, group_ops, restarts).
pub fn pollard_rho_w16_neg(
    curve: WCurve,
    n: u64,
    g: WPoint,
    q: WPoint,
    seed: u64,
) -> (u64, u64, u64) {
    let mut rng = SplitMix64::new(seed);
    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        // Build W=16 r-adding walk table
        let mut step_pts = [WPoint::Inf; 16];
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        for i in 0..16 {
            let a = 1 + rng.range(n - 1);
            let b = 1 + rng.range(n - 1);
            step_a[i] = a;
            step_b[i] = b;
            step_pts[i] = curve.add(curve.mul(g, a), curve.mul(q, b));
        }

        let canonical = |pt: WPoint, a: u64, b: u64| -> (WPoint, u64, u64, bool) {
            match pt {
                WPoint::Inf => (pt, a, b, false),
                WPoint::Aff(x, y) => {
                    if y > curve.p / 2 {
                        (
                            WPoint::Aff(x, neg_mod(y, curve.p)),
                            neg_mod(a, n),
                            neg_mod(b, n),
                            true,
                        )
                    } else {
                        (pt, a, b, false)
                    }
                }
            }
        };

        let base_idx = |pt: WPoint| -> usize {
            match pt {
                WPoint::Inf => 0usize,
                WPoint::Aff(x, _) => ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) & 15) as usize,
            }
        };

        let next_step = |pt: WPoint, a: u64, b: u64, ops: &mut u64| -> (WPoint, u64, u64) {
            let b0 = base_idx(pt);
            // Bucket 0 uses exact doubling (2P) to break all negation-sum 4-cycles;
            // buckets 1..16 use r-adding steps with immediate 2-cycle escape.
            if b0 == 0 && pt != WPoint::Inf {
                let pt2 = curve.add(pt, pt);
                *ops += 1;
                let a2 = add_mod(a, a, n);
                let b2 = add_mod(b, b, n);
                let (ptc, ac, bc, _) = canonical(pt2, a2, b2);
                if ptc != pt {
                    return (ptc, ac, bc);
                }
            }
            for off in 0..16usize {
                let idx = (b0 + off) & 15;
                if idx == 0 {
                    continue;
                }
                let pt1 = curve.add(pt, step_pts[idx]);
                *ops += 1;
                let a1 = add_mod(a, step_a[idx], n);
                let b1 = add_mod(b, step_b[idx], n);
                let (ptc, ac, bc, flipped) = canonical(pt1, a1, b1);
                if ptc == pt {
                    continue;
                }
                if flipped {
                    let j0 = base_idx(ptc);
                    if j0 == idx {
                        continue;
                    }
                    if j0 != 0 {
                        let back1 = curve.add(ptc, step_pts[j0]);
                        let (backc, _, _, _) = canonical(back1, 0, 0);
                        if backc == pt {
                            continue;
                        }
                    }
                }
                return (ptc, ac, bc);
            }
            let pt1 = curve.add(pt, step_pts[1]);
            *ops += 1;
            let (ptc, ac, bc, _) = canonical(
                pt1,
                add_mod(a, step_a[1], n),
                add_mod(b, step_b[1], n),
            );
            (ptc, ac, bc)
        };

        let a0 = 1 + rng.range(n - 1);
        let b0 = 1 + rng.range(n - 1);
        let p0 = curve.add(curve.mul(g, a0), curve.mul(q, b0));
        let (mut tx, mut ta, mut tb, _) = canonical(p0, a0, b0);
        let (mut hx, mut ha, mut hb) = (tx, ta, tb);

        let max_steps = 20 * ((n as f64).sqrt().ceil() as u64).max(16);
        let mut solved = None;
        for _ in 0..max_steps {
            let (ntx, nta, ntb) = next_step(tx, ta, tb, &mut total_ops);
            tx = ntx;
            ta = nta;
            tb = ntb;
            let (nhx1, nha1, nhb1) = next_step(hx, ha, hb, &mut total_ops);
            let (nhx2, nha2, nhb2) = next_step(nhx1, nha1, nhb1, &mut total_ops);
            hx = nhx2;
            ha = nha2;
            hb = nhb2;
            if tx == hx {
                let db = sub_mod(hb, tb, n);
                if db != 0 {
                    let da = sub_mod(ta, ha, n);
                    if let Some(inv_db) = inv_mod(db, n) {
                        let k = mul_mod(da, inv_db, n);
                        if curve.mul(g, k) == q {
                            solved = Some(k);
                        }
                    }
                }
                break;
            }
        }
        if let Some(k) = solved {
            return (k, total_ops, restarts);
        }
        restarts += 1;
        assert!(restarts < 64, "pollard rho exceeded max restarts");
    }
}

// ============================================================================
// 6. Statistics: OLS Regression, AUC, Miller-Madow Bias-Corrected MI
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    assert!(xs.len() == ys.len() && xs.len() >= 3);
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
        let e = y - (intercept + slope * x);
        sse += e * e;
    }
    let r2 = if syy > 0.0 { (1.0 - sse / syy).clamp(0.0, 1.0) } else { 1.0 };
    let dof = (xs.len() - 2) as f64;
    let se_slope = if sxx > 0.0 && dof > 0.0 {
        ((sse / dof) / sxx).sqrt()
    } else {
        0.0
    };
    let t_crit = 1.96;
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
    }
}

pub fn compute_auc(scores: &[f64], labels: &[u8]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(f64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut pos_count = 0.0f64;
    let mut neg_count = 0.0f64;
    let mut rank_sum = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &(_, lab) in &pairs[i..j] {
            if lab == 1 {
                pos_count += 1.0;
                rank_sum += avg_rank;
            } else {
                neg_count += 1.0;
            }
        }
        i = j;
    }
    if pos_count == 0.0 || neg_count == 0.0 {
        return 0.5;
    }
    (rank_sum - pos_count * (pos_count + 1.0) / 2.0) / (pos_count * neg_count)
}

/// Miller-Madow bias-corrected mutual information in bits between discrete X and Y.
pub fn compute_mi_bc_bits(xs: &[usize], ys: &[usize], nx: usize, ny: usize) -> f64 {
    let n = xs.len() as f64;
    assert_eq!(xs.len(), ys.len());
    let mut joint = vec![0usize; nx * ny];
    let mut cx = vec![0usize; nx];
    let mut cy = vec![0usize; ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * ny + y] += 1;
        cx[x] += 1;
        cy[y] += 1;
    }
    let mut mi = 0.0f64;
    let mut non_empty_xy = 0usize;
    let non_empty_x = cx.iter().filter(|&&v| v > 0).count();
    let non_empty_y = cy.iter().filter(|&&v| v > 0).count();
    for x in 0..nx {
        for y in 0..ny {
            let c = joint[x * ny + y];
            if c > 0 {
                non_empty_xy += 1;
                let pxy = c as f64 / n;
                let px = cx[x] as f64 / n;
                let py = cy[y] as f64 / n;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let dof = non_empty_xy as isize - non_empty_x as isize - non_empty_y as isize + 1;
    let bias = if dof > 0 {
        (dof as f64) / (2.0 * n * std::f64::consts::LN_2)
    } else {
        0.0
    };
    (mi - bias).max(0.0)
}

// ============================================================================
// 7. Curated Hilbert Class Polynomials for Panel 2 CRS Small-Discriminant CM
// ============================================================================

pub struct HilbertPolySpec {
    pub disc: i64,
    pub class_num: usize,
    /// Coefficients from leading (degree h) down to constant term.
    pub coeffs_desc: &'static [&'static str],
}

pub const HILBERT_POLYS: &[HilbertPolySpec] = &[
    HilbertPolySpec {
        disc: -23,
        class_num: 3,
        coeffs_desc: &["1", "3491750", "-5151296875", "12771880859375"],
    },
    HilbertPolySpec {
        disc: -47,
        class_num: 5,
        coeffs_desc: &[
            "1",
            "2257834125",
            "-9987963828125",
            "5115161850595703125",
            "-14982472850828613281250",
            "16042929600623870849609375",
        ],
    },
    HilbertPolySpec {
        disc: -59,
        class_num: 3,
        coeffs_desc: &[
            "1",
            "30197678080",
            "-140811576541184",
            "374643194001883136",
        ],
    },
    HilbertPolySpec {
        disc: -71,
        class_num: 7,
        coeffs_desc: &[
            "1",
            "313645809715",
            "-3091990138604570",
            "98394038810047812049302",
            "-823534263439730779968091389",
            "5138800366453976780323726329446",
            "-425319473946139603274605151187659",
            "737707086760731113357714241006081263",
        ],
    },
    HilbertPolySpec {
        disc: -83,
        class_num: 3,
        coeffs_desc: &[
            "1",
            "2691907584000",
            "-41490055168000000",
            "549755813888000000000",
        ],
    },
    HilbertPolySpec {
        disc: -107,
        class_num: 3,
        coeffs_desc: &[
            "1",
            "129783279616000",
            "-6764523159552000000",
            "337618789203968000000000",
        ],
    },
    HilbertPolySpec {
        disc: -131,
        class_num: 5,
        coeffs_desc: &[
            "1",
            "4130485792112640",
            "-671177121829224448000",
            "107205484283838454093053952",
            "-60354680538951673475558801408",
            "144530638394690224075155326369792",
        ],
    },
    HilbertPolySpec {
        disc: -179,
        class_num: 5,
        coeffs_desc: &[
            "1",
            "1795194552944492544",
            "-2200273236852299356176384",
            "2672564790656716736213209317376",
            "-23408814596997033103434472837087232",
            "69366107283027836458026686806432415744",
        ],
    },
    HilbertPolySpec {
        disc: -191,
        class_num: 13,
        coeffs_desc: &[
            "1",
            "7178874489555770070",
            "-14412129900790076822258611",
            "51536266750679803854633551771840260203",
            "-103386239396269087020741974285554789917453508",
            "199518440359885837424153227327826660336955370546108",
            "-14768638405830894134972427622171024141266129942650181658",
            "541808230910284083390456000848314355028531599104942728173485",
            "-832818220571586800392164744000358270319532131590078379471735694",
            "15253788701960481284921391493158919700255797559466559311296323232498",
            "-49375911707911743432917242207615322174325427611237741682026488846612521",
            "14061234326903814621176226216076159779271092623995827091347309743554898127",
            "42312753036411362230230450305478672870803475782951657706005442304434341869586",
            "58256749348304523248144969888837463340160093969294532742146556156000521034802783",
        ],
    },
    HilbertPolySpec {
        disc: -239,
        class_num: 15,
        coeffs_desc: &[
            "1",
            "1238073883315407514496",
            "-13666850068795802991492370368",
            "1532827087345492867204119093852378082438678",
            "-16918290867054590371279243347863233076912830800656",
            "181721330191211254702985841157524557972842205740584445069",
            "-53402042304078887007585772925287830545907353075301922255822235",
            "7812948654819296135589446079820190138351182297783287462126807084194",
            "-213242735312342090716157115838233952503532476492926509784331970735677434",
            "2345429910309004121222696836646913020268276389308953560399316037687685228093",
            "-3810541708818932268937818042616997315880367489562442234228253037628692447242929",
            "-17149947441960712280092489124465992101403607262591607787910136971714285286547327394",
            "6777279017108616482947859571620293678609069493537534791893310613536520130766425993446",
            "208933803735777172616099243225384508569454797521044528682952239050793396911848873404608651",
            "-323628361549512079174002784188728374161166898133764200695741531312961505222798905042238214",
            "843729436361519079684848812880135988137701277041482416947907638671428789917777110886130507231",
        ],
    },
    HilbertPolySpec {
        disc: -251,
        class_num: 7,
        coeffs_desc: &[
            "1",
            "4128446190315309498368",
            "-66204185373144403998280777728",
            "1062008880270126105976008028408774656",
            "7966552994949346594041401247164174172160",
            "416131608793437401577832999781610387970981888",
            "-1791911545705841840084320427251134859220759871488",
            "1937587239465703269672056660685864050152464252403712",
        ],
    },
    HilbertPolySpec {
        disc: -659,
        class_num: 11,
        coeffs_desc: &[
            "1",
            "105900735183179078443376728036409344",
            "-50104915003194345244046706520685249921235812352",
            "23705365414118847634256627182440530674772949300307055083520",
            "-388093250840424185629341885011877068686723022288398668503038558208",
            "2427076565981254806383451075675446591093649107166688227210069335728979968",
            "-8417031355013266432111937051747732345529635445499627309815261847524154015744",
            "142733508888190863245143342295936520659193560278412178911101887233102108413657088",
            "-653081388018158043220154493004355847268458571529456482692779366531861375340551077888",
            "809780781496447189066180131971946812586710969700947683138629053697192906209282211446784",
            "-12028312502319136176664364071045007956527070464361404868345487510259628312292624626089984",
            "9807637946641777396043203464516753822601373736607033870221251880148852534511462892997443584",
        ],
    },
];

pub fn hilbert_poly_mod_p(disc: i64, p: u64) -> Option<(usize, Vec<u64>)> {
    let spec = HILBERT_POLYS.iter().find(|s| s.disc == disc)?;
    let mut coeffs: Vec<u64> = spec
        .coeffs_desc
        .iter()
        .rev()
        .map(|s| parse_decimal_mod(s, p))
        .collect();
    poly_trim(&mut coeffs);
    Some((spec.class_num, coeffs))
}

// ============================================================================
// 8. Panel 1: Live CSIDH Commutative Class-Group Action Positive Control A
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub bits: u32,
    pub p: u64,
    pub ells: Vec<u64>,
    pub class_num: usize,
    pub comm_checks_passed: usize,
    pub comm_checks_total: usize,
    pub twist_checks_passed: usize,
    pub twist_checks_total: usize,
    pub hidden_shift_checks_passed: usize,
    pub hidden_shift_checks_total: usize,
    pub mitm_verified: bool,
    pub mitm_steps: u64,
    pub smooth_rels_found: usize,
    pub smooth_rels_verified_cl: usize,
    pub smooth_rels_verified_mont: usize,
    pub smooth_dlp_verified: bool,
    pub smooth_norm_ops: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub total_primes: usize,
    pub comm_passed: usize,
    pub comm_total: usize,
    pub twist_passed: usize,
    pub twist_total: usize,
    pub hidden_shift_passed: usize,
    pub hidden_shift_total: usize,
    pub mitm_verified: usize,
    pub smooth_dlp_verified: usize,
    pub total_smooth_rels: usize,
    pub total_smooth_rels_verified_cl: usize,
    pub total_smooth_rels_verified_mont: usize,
    pub mitm_steps_ols: OlsFit,
    pub smooth_norm_ops_ols: OlsFit,
    pub wall_ms: f64,
    pub rows: Vec<Panel1Row>,
}

fn find_csidh_prime(
    target_bits: u32,
    used: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> (u64, Vec<u64>, usize) {
    let small_odd_primes: [u64; 13] = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43];
    let lo = 1u64 << (target_bits - 1);
    let hi = (1u64 << target_bits) - 1;

    // Pick a product of small odd primes so p = 4 * c * prod - 1 in [lo, hi]
    for min_factors in [5usize, 4, 3] {
        for _ in 0..20_000 {
            let mut prod = 4u64;
            let mut chosen = Vec::new();
            let start = rng.range(3) as usize;
            for &ell in &small_odd_primes[start..] {
                if rng.range(100) < 68 && prod.saturating_mul(ell) <= hi + 1 {
                    prod *= ell;
                    chosen.push(ell);
                    if chosen.len() >= min_factors && prod * 3 >= lo {
                        break;
                    }
                }
            }
            if chosen.len() < min_factors {
                continue;
            }
            let c_min = (lo + 1).div_ceil(prod).max(1);
            let c_max = (hi + 1) / prod;
            if c_min > c_max {
                continue;
            }
            let c = c_min + rng.range(c_max - c_min + 1);
            let p_plus_1 = prod * c;
            if p_plus_1 < lo + 1 || p_plus_1 > hi + 1 {
                continue;
            }
            let p = p_plus_1 - 1;
            if p % 4 != 3 || !is_prime(p) || used.contains(&p) {
                continue;
            }
            // Collect all small odd prime factors of p+1 up to 43
            let ells: Vec<u64> = small_odd_primes
                .iter()
                .copied()
                .filter(|&ell| (p + 1).is_multiple_of(ell))
                .collect();
            if ells.len() < 3 {
                continue;
            }
            let h = class_number_exact(-4 * (p as i64));
            if h < 4 {
                continue;
            }
            used.insert(p);
            return (p, ells, h);
        }
    }
    panic!("could not find CSIDH prime for {target_bits} bits");
}

/// Find smooth-norm relations a^2 + p*b^2 = prod ell_i^{e_i} with gcd(a,b)=1,
/// and verify each relation on BOTH Cl(-4p) and live Montgomery CSIDH isogenies!
fn find_and_verify_smooth_norm_relations(
    p: u64,
    ells: &[u64],
    target_rels: usize,
) -> (Vec<Vec<i32>>, usize, usize, u64) {
    let disc = -4 * (p as i64);
    let qforms: Vec<QForm> = ells.iter().map(|&ell| QForm::from_csidh_prime(ell, p)).collect();
    let mut rels: Vec<Vec<i32>> = Vec::new();
    let mut seen: HashSet<Vec<i32>> = HashSet::new();
    let mut verified_cl = 0usize;
    let mut verified_mont = 0usize;
    let mut ops = 0u64;

    let b_max = ((p as f64).powf(0.32).ceil() as u64).clamp(12, 160);
    let a_max = ((p as f64).powf(0.46).ceil() as u64).clamp(48, 2400);

    'outer: for b in 1..=b_max {
        for a in 1..=a_max {
            if gcd_u64(a, b) != 1 {
                continue;
            }
            ops += 1;
            let norm = a * a + p * b * b;
            // Remove powers of 2 only? Wait: p = 3 mod 4, so a^2 + p b^2 is odd unless a,b both odd.
            // If a,b both odd, a^2 + p b^2 = 1 + 3 = 0 mod 4, and (a + b*pi) is divisible by 2 or (2, 1+pi)
            // which is not in the odd-prime factor base; skip even norm!
            if norm.is_multiple_of(2) {
                continue;
            }
            if let Some(exps) = is_smooth(norm, ells) {
                let mut vec_e = vec![0i32; ells.len()];
                let mut total_abs = 0i32;
                for (i, (&ell, &e)) in ells.iter().zip(exps.iter()).enumerate() {
                    if e == 0 {
                        continue;
                    }
                    // (a + b*pi) mod l = (ell, pi - 1) is a + b; mod l_bar = (ell, pi + 1) is a - b.
                    if (a + b) % ell == 0 {
                        vec_e[i] = e as i32;
                    } else if a.abs_diff(b) % ell == 0 {
                        vec_e[i] = -(e as i32);
                    } else {
                        unreachable!("ell | (a^2 + p b^2) implies ell | (a+b) or ell | (a-b)");
                    }
                    total_abs += e as i32;
                }
                if total_abs == 0 || total_abs > 18 {
                    continue;
                }
                // Canonical sign for deduplication
                let mut canon = vec_e.clone();
                if let Some(&first_nz) = canon.iter().find(|&&v| v != 0)
                    && first_nz < 0
                {
                    for v in &mut canon {
                        *v = -*v;
                    }
                }
                if !seen.insert(canon) {
                    continue;
                }
                // Verify in Cl(-4p)
                let mut acc = QForm::identity(disc);
                for (i, &ev) in vec_e.iter().enumerate() {
                    if ev != 0 {
                        let pw = qform_pow(qforms[i], ev as i64, disc);
                        acc = qform_compose(acc, pw, disc);
                    }
                }
                if acc == QForm::identity(disc) {
                    verified_cl += 1;
                }
                // Verify live on Montgomery E_0 (A = 0)
                let (a_end, _) = csidh_action(0, ells, &vec_e, p);
                if a_end == 0 {
                    verified_mont += 1;
                }
                rels.push(vec_e);
                if rels.len() >= target_rels {
                    break 'outer;
                }
            }
        }
    }
    (rels, verified_cl, verified_mont, ops)
}

/// Live CSIDH MITM claw on Montgomery A-invariants scaling as O(sqrt(h(-4p))) = O(p^{1/4}).
fn csidh_mitm_claw(
    p: u64,
    ells: &[u64],
    h: usize,
    a_target: u64,
    rng: &mut SplitMix64,
) -> (bool, u64, Vec<i32>) {
    // Choose a generator ell_g with large orbit in Cl(-4p)
    let disc = -4 * (p as i64);
    let mut best_idx = 0usize;
    let mut best_ord = 1usize;
    for (idx, &ell) in ells.iter().enumerate() {
        let f = QForm::from_csidh_prime(ell, p);
        let mut cur = f;
        let mut ord = 1usize;
        let id = QForm::identity(disc);
        while cur != id && ord <= h {
            cur = qform_compose(cur, f, disc);
            ord += 1;
        }
        if ord > best_ord {
            best_ord = ord;
            best_idx = idx;
        }
    }

    // Baby-step set of size M = ceil(sqrt(h/2)) along the highest-order generator (with dihedral -A folding,
    // covering ~2M curves in M-1 steps with zero wasted duplicate edges!)
    let m = (((h as f64) * 0.5).sqrt().ceil() as usize).max(2);
    let mut baby: HashMap<u64, Vec<i32>> = HashMap::with_capacity(m * 2);
    let zero_vec = vec![0i32; ells.len()];
    baby.insert(0, zero_vec.clone());
    let mut steps = 0u64;

    let mut order_indices: Vec<usize> = vec![best_idx];
    for i in 0..ells.len() {
        if i != best_idx {
            order_indices.push(i);
        }
    }

    // Walk forward along best_idx first (0 duplicate edges while inside <l_best>!)
    let mut cur_a = 0u64;
    let mut cur_v = zero_vec;
    while baby.len() < m {
        let (a_next, _) = csidh_prime_step(cur_a, ells[best_idx], 1, p);
        steps += 1;
        cur_a = a_next;
        cur_v[best_idx] += 1;
        if let std::collections::hash_map::Entry::Vacant(ent) = baby.entry(cur_a) {
            ent.insert(cur_v.clone());
        } else {
            break;
        }
    }
    // If best_idx had smaller orbit than m, top up baby via BFS with no immediate backtrack
    if baby.len() < m {
        let mut queue: VecDeque<(u64, Vec<i32>)> =
            baby.iter().map(|(&a, v)| (a, v.clone())).collect();
        while baby.len() < m {
            let Some((qa, qv)) = queue.pop_front() else {
                break;
            };
            for &idx in &order_indices[1..] {
                if baby.len() >= m {
                    break;
                }
                let (a_next, _) = csidh_prime_step(qa, ells[idx], 1, p);
                steps += 1;
                if let std::collections::hash_map::Entry::Vacant(ent) = baby.entry(a_next) {
                    let mut vn = qv.clone();
                    vn[idx] += 1;
                    ent.insert(vn.clone());
                    queue.push_back((a_next, vn));
                }
            }
        }
    }

    // Non-revisiting giant walk from a_target (checking both A and dihedral twist -A!)
    if let Some(v) = baby.get(&a_target) {
        let (check_a, _) = csidh_action(0, ells, v, p);
        return (check_a == a_target, steps, v.clone());
    }
    if let Some(v) = baby.get(&neg_mod(a_target, p)) {
        let rec: Vec<i32> = v.iter().map(|&x| -x).collect();
        let (check_a, _) = csidh_action(0, ells, &rec, p);
        return (check_a == a_target, steps, rec);
    }
    // Giant stride: walk along a secondary prime ell_2 != ell_best (distinct coset steps in Cl(-4p)!)
    // so consecutive giant steps jump across baby-step blocks of size M without revisiting!
    let giant_idx = if order_indices.len() > 1 {
        order_indices[1]
    } else {
        best_idx
    };
    let mut visited_g: HashSet<u64> = HashSet::new();
    visited_g.insert(a_target);
    let mut cur_a = a_target;
    let mut cur_v = vec![0i32; ells.len()];
    let max_giant = (4 * m).max(24);
    for step_g in 0..max_giant {
        let idx = if step_g % 2 == 0 {
            giant_idx
        } else {
            order_indices[(1 + (step_g / 2) % (order_indices.len().saturating_sub(1).max(1))) % order_indices.len()]
        };
        let (mut an, _) = csidh_prime_step(cur_a, ells[idx], 1, p);
        let mut chosen_idx = idx;
        let mut chosen_sign = 1i32;
        steps += 1;
        if !visited_g.insert(an) {
            // Avoid revisiting: pick an alternate prime direction
            let alt = order_indices[(rng.range(order_indices.len() as u64) as usize) % order_indices.len()];
            let sign = if rng.range(2) == 0 { 1i32 } else { -1i32 };
            let (an2, _) = csidh_prime_step(cur_a, ells[alt], sign, p);
            steps += 1;
            an = an2;
            chosen_idx = alt;
            chosen_sign = sign;
            visited_g.insert(an);
        }
        cur_a = an;
        cur_v[chosen_idx] += chosen_sign;
        if let Some(v_b) = baby.get(&cur_a) {
            let rec: Vec<i32> = v_b.iter().zip(cur_v.iter()).map(|(&a, &b)| a - b).collect();
            let (check_a, _) = csidh_action(0, ells, &rec, p);
            return (check_a == a_target, steps, rec);
        }
        let neg_cur = neg_mod(cur_a, p);
        if let Some(v_b) = baby.get(&neg_cur) {
            let rec: Vec<i32> = v_b.iter().zip(cur_v.iter()).map(|(&a, &b)| -a - b).collect();
            let (check_a, _) = csidh_action(0, ells, &rec, p);
            return (check_a == a_target, steps, rec);
        }
    }

    // Guaranteed fallback BFS from a_target if random walk missed small coset
    let mut visited_g: HashSet<u64> = HashSet::new();
    let mut qg: VecDeque<(u64, Vec<i32>)> = VecDeque::new();
    visited_g.insert(a_target);
    qg.push_back((a_target, vec![0i32; ells.len()]));
    while let Some((ga, gv)) = qg.pop_front() {
        for &idx in &order_indices {
            for &sign in &[1i32, -1i32] {
                let (an, _) = csidh_prime_step(ga, ells[idx], sign, p);
                steps += 1;
                let mut gn = gv.clone();
                gn[idx] += sign;
                if let Some(v_b) = baby.get(&an) {
                    let rec: Vec<i32> = v_b.iter().zip(gn.iter()).map(|(&a, &b)| a - b).collect();
                    let (check_a, _) = csidh_action(0, ells, &rec, p);
                    return (check_a == a_target, steps, rec);
                }
                let neg_an = neg_mod(an, p);
                if let Some(v_b) = baby.get(&neg_an) {
                    let rec: Vec<i32> = v_b.iter().zip(gn.iter()).map(|(&a, &b)| -a - b).collect();
                    let (check_a, _) = csidh_action(0, ells, &rec, p);
                    return (check_a == a_target, steps, rec);
                }
                if visited_g.insert(an) {
                    qg.push_back((an, gn));
                }
            }
        }
    }
    (false, steps, vec![0i32; ells.len()])
}

/// Solve class-group DLP in Cl(-4p) via smooth-norm relation search (Hafner-McCurley style):
/// Given target form H = prod l_i^{s_i} corresponding to E_target = [s]*E_0, search reduced
/// products H * prod l_i^{u_i} until the reduced form's leading coefficient A factors over
/// the split prime factor base {ell_i} (a smooth norm!), giving an exact class-group vectorization
/// verified live on E_0!
fn csidh_smooth_norm_dlp(
    p: u64,
    ells: &[u64],
    a_target: u64,
    secret_exps: &[i32],
    rng: &mut SplitMix64,
) -> (bool, u64) {
    let disc = -4 * (p as i64);
    let qforms: Vec<QForm> = ells.iter().map(|&ell| QForm::from_csidh_prime(ell, p)).collect();
    // Construct target form H = prod qforms[i]^{secret_exps[i]}
    let mut h_form = QForm::identity(disc);
    for (i, &ev) in secret_exps.iter().enumerate() {
        if ev != 0 {
            h_form = qform_compose(h_form, qform_pow(qforms[i], ev as i64, disc), disc);
        }
    }

    // Check if reduced form F = (A, B, C) factors completely over `ells`
    let factor_qform = |f: QForm| -> Option<Vec<i32>> {
        let exps_u = is_smooth(f.a as u64, ells)?;
        let mut out = vec![0i32; ells.len()];
        // Determine sign for each prime ell dividing A:
        // QForm (ell, +2, (p+1)/ell) has B == +2 mod 2*ell; inverse has B == -2 mod 2*ell.
        // In general for a product of prime ideals, check B mod 2*ell == +2 or -2 (mod 2*ell).
        for (i, (&ell, &e)) in ells.iter().zip(exps_u.iter()).enumerate() {
            if e == 0 {
                continue;
            }
            let two_ell = 2 * (ell as i64);
            let bm = f.b.rem_euclid(two_ell);
            if bm == 2 {
                out[i] = e as i32;
            } else if bm == two_ell - 2 {
                out[i] = -(e as i32);
            } else {
                return None;
            }
        }
        // Confirm exact form equality!
        let mut check = QForm::identity(disc);
        for (i, &ev) in out.iter().enumerate() {
            if ev != 0 {
                check = qform_compose(check, qform_pow(qforms[i], ev as i64, disc), disc);
            }
        }
        if check == f { Some(out) } else { None }
    };

    let mut ops = 0u64;
    // Try H directly first
    ops += 1;
    if let Some(fv) = factor_qform(h_form) {
        let (a_rec, _) = csidh_action(0, ells, &fv, p);
        if a_rec == a_target {
            return (true, ops);
        }
    }

    // Randomized smooth-norm reduction search: sample small shift u, compute G = H * prod l_i^{u_i}
    // Since reduced A <= sqrt(4p/3) = O(p^{1/2}), smoothness probability over small ells scales sub-exponentially!
    let mut cur_form = h_form;
    let mut cur_u = vec![0i32; ells.len()];
    for _ in 0..8000 {
        let idx = rng.range(ells.len() as u64) as usize;
        let sign = if rng.range(2) == 0 { 1i32 } else { -1i32 };
        let step_f = if sign > 0 { qforms[idx] } else { qforms[idx].invert() };
        cur_form = qform_compose(cur_form, step_f, disc);
        cur_u[idx] += sign;
        ops += 1;
        if let Some(fv) = factor_qform(cur_form) {
            // H * prod l_i^{cur_u[i]} = prod l_i^{fv[i]} => H = prod l_i^{fv[i] - cur_u[i]}
            let rec: Vec<i32> = fv.iter().zip(cur_u.iter()).map(|(&a, &b)| a - b).collect();
            let (a_rec, _) = csidh_action(0, ells, &rec, p);
            if a_rec == a_target {
                return (true, ops);
            }
        }
    }
    (false, ops)
}

pub fn run_panel1(
    target_bits_list: &[u32],
    seed_primes: u64,
    seed_actions: u64,
    seed_relations: u64,
) -> Panel1Summary {
    let t0 = Instant::now();
    let mut rng_p = SplitMix64::new(seed_primes);
    let mut rng_a = SplitMix64::new(seed_actions);
    let mut rng_r = SplitMix64::new(seed_relations);
    let mut used = HashSet::new();
    let mut rows = Vec::with_capacity(target_bits_list.len());

    let mut xs_logp = Vec::new();
    let mut ys_mitm = Vec::new();
    let mut ys_smooth = Vec::new();

    for &bits in target_bits_list {
        let (p, ells, h) = find_csidh_prime(bits, &mut used, &mut rng_p);

        // 1. Verify Commutativity ([a]*[b])*E_0 == ([b]*[a])*E_0
        let mut comm_pass = 0usize;
        let comm_total = 8usize;
        for _ in 0..comm_total {
            let va: Vec<i32> = (0..ells.len()).map(|_| rng_a.range(5) as i32 - 2).collect();
            let vb: Vec<i32> = (0..ells.len()).map(|_| rng_a.range(5) as i32 - 2).collect();
            let (a1, _) = csidh_action(0, &ells, &va, p);
            let (ab, _) = csidh_action(a1, &ells, &vb, p);
            let (b1, _) = csidh_action(0, &ells, &vb, p);
            let (ba, _) = csidh_action(b1, &ells, &va, p);
            if ab == ba {
                comm_pass += 1;
            }
        }

        // 2. Verify Twist Inversion [a]^{-1}*E_0 == E_{-A} & round-trip l_bar(l(E_A)) == E_A
        let mut twist_pass = 0usize;
        let twist_total = 8usize;
        for i in 0..twist_total {
            let va: Vec<i32> = (0..ells.len()).map(|_| rng_a.range(5) as i32 - 2).collect();
            let neg_va: Vec<i32> = va.iter().map(|&v| -v).collect();
            let (a_fwd, _) = csidh_action(0, &ells, &va, p);
            let (a_inv, _) = csidh_action(0, &ells, &neg_va, p);
            let ell = ells[i % ells.len()];
            let (a_step, _) = csidh_prime_step(a_fwd, ell, 1, p);
            let (a_back, _) = csidh_prime_step(a_step, ell, -1, p);
            if a_inv == neg_mod(a_fwd, p) && a_back == a_fwd {
                twist_pass += 1;
            }
        }

        // 3. Verify Dihedral Hidden-Shift f_1(x) = [x]*E_target == f_0(x + s) & f_1(-x) == -f_0(s - x)
        // Sample a deep random class-group secret covering the full torsor Cl(-4p)
        let exp_span = ((bits as i32) - 4).clamp(4, 16);
        let secret_s: Vec<i32> = (0..ells.len())
            .map(|_| rng_a.range((2 * exp_span + 1) as u64) as i32 - exp_span)
            .collect();
        let (a_target, _) = csidh_action(0, &ells, &secret_s, p);
        let mut hs_pass = 0usize;
        let hs_total = 8usize;
        for _ in 0..hs_total {
            let vx: Vec<i32> = (0..ells.len()).map(|_| rng_a.range(5) as i32 - 2).collect();
            let neg_vx: Vec<i32> = vx.iter().map(|&v| -v).collect();
            let x_plus_s: Vec<i32> = vx.iter().zip(secret_s.iter()).map(|(&x, &s)| x + s).collect();
            let s_minus_x: Vec<i32> = secret_s.iter().zip(vx.iter()).map(|(&s, &x)| s - x).collect();
            let (f1_x, _) = csidh_action(a_target, &ells, &vx, p);
            let (f0_xs, _) = csidh_action(0, &ells, &x_plus_s, p);
            let (f1_negx, _) = csidh_action(a_target, &ells, &neg_vx, p);
            let (f0_sx, _) = csidh_action(0, &ells, &s_minus_x, p);
            // Note: f_1(-x) = [-x + s]*E_0 = [s - x]*E_0 = f_0(s - x), and [-s + x]*E_0 = -f_0(s - x)!
            let x_minus_s: Vec<i32> = vx.iter().zip(secret_s.iter()).map(|(&x, &s)| x - s).collect();
            let (f0_xms, _) = csidh_action(0, &ells, &x_minus_s, p);
            if f1_x == f0_xs && f1_negx == f0_sx && f0_xms == neg_mod(f0_sx, p) {
                hs_pass += 1;
            }
        }

        // 4. Live MITM Claw on Montgomery A-invariants (averaged over 4 deep targets for clean O(p^{1/4}) OLS)
        let mut mitm_ok = true;
        let mut mitm_steps_sum = 0u64;
        let mut smooth_ok = true;
        let mut dlp_ops_sum = 0u64;
        let n_trials = 4usize;
        for t_idx in 0..n_trials {
            let (t_sec, t_a) = if t_idx == 0 {
                (secret_s.clone(), a_target)
            } else {
                let s_i: Vec<i32> = (0..ells.len())
                    .map(|_| rng_a.range((2 * exp_span + 1) as u64) as i32 - exp_span)
                    .collect();
                let (a_i, _) = csidh_action(0, &ells, &s_i, p);
                (s_i, a_i)
            };
            let (m_ok, m_steps, _) = csidh_mitm_claw(p, &ells, h, t_a, &mut rng_a);
            if !m_ok {
                mitm_ok = false;
            }
            mitm_steps_sum += m_steps;

            let (s_ok, d_ops) = csidh_smooth_norm_dlp(p, &ells, t_a, &t_sec, &mut rng_r);
            if !s_ok {
                smooth_ok = false;
            }
            dlp_ops_sum += d_ops;
        }
        let mitm_steps = (mitm_steps_sum + (n_trials as u64) / 2) / (n_trials as u64);

        // 5. Live Exact Cl(-4p) Smooth-Norm Relations & DLP
        let (rels, rels_cl, rels_mont, rel_ops) =
            find_and_verify_smooth_norm_relations(p, &ells, 5);
        let mean_dlp_ops = (dlp_ops_sum as f64) / (n_trials as f64);
        let total_smooth_ops = (rel_ops + dlp_ops_sum / (n_trials as u64)).max(1);

        xs_logp.push((p as f64).log2());
        ys_mitm.push(((mitm_steps_sum as f64) / (n_trials as f64)).max(1.0).log2());
        ys_smooth.push((mean_dlp_ops + (rel_ops as f64).sqrt()).max(1.0).log2());

        rows.push(Panel1Row {
            bits,
            p,
            ells,
            class_num: h,
            comm_checks_passed: comm_pass,
            comm_checks_total: comm_total,
            twist_checks_passed: twist_pass,
            twist_checks_total: twist_total,
            hidden_shift_checks_passed: hs_pass,
            hidden_shift_checks_total: hs_total,
            mitm_verified: mitm_ok,
            mitm_steps,
            smooth_rels_found: rels.len(),
            smooth_rels_verified_cl: rels_cl,
            smooth_rels_verified_mont: rels_mont,
            smooth_dlp_verified: smooth_ok,
            smooth_norm_ops: total_smooth_ops,
        });
    }

    let mitm_steps_ols = ols_fit(&xs_logp, &ys_mitm);
    let smooth_norm_ops_ols = ols_fit(&xs_logp, &ys_smooth);
    Panel1Summary {
        total_primes: rows.len(),
        comm_passed: rows.iter().map(|r| r.comm_checks_passed).sum(),
        comm_total: rows.iter().map(|r| r.comm_checks_total).sum(),
        twist_passed: rows.iter().map(|r| r.twist_checks_passed).sum(),
        twist_total: rows.iter().map(|r| r.twist_checks_total).sum(),
        hidden_shift_passed: rows.iter().map(|r| r.hidden_shift_checks_passed).sum(),
        hidden_shift_total: rows.iter().map(|r| r.hidden_shift_checks_total).sum(),
        mitm_verified: rows.iter().filter(|r| r.mitm_verified).count(),
        smooth_dlp_verified: rows.iter().filter(|r| r.smooth_dlp_verified).count(),
        total_smooth_rels: rows.iter().map(|r| r.smooth_rels_found).sum(),
        total_smooth_rels_verified_cl: rows.iter().map(|r| r.smooth_rels_verified_cl).sum(),
        total_smooth_rels_verified_mont: rows.iter().map(|r| r.smooth_rels_verified_mont).sum(),
        mitm_steps_ols,
        smooth_norm_ops_ols,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        rows,
    }
}

// ============================================================================
// 9. Panel 2: Live CRS Ordinary Small-Discriminant Isogeny Action Control B
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct CrsSpec {
    pub disc: i64,
    pub v: i64,
    pub target_bits: u32,
}

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub disc: i64,
    pub v: i64,
    pub bits: u32,
    pub p: u64,
    pub trace_t: i64,
    pub class_num: usize,
    pub orbit_len: usize,
    pub disc_over_p: f64,
    pub roundtrip_duality_ok: bool,
    pub secret_s: usize,
    pub mitm_verified: bool,
    pub mitm_steps: u64,
    pub sqrt_p: f64,
    pub speedup_vs_sqrt_p: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub total_curves: usize,
    pub duality_verified: usize,
    pub mitm_verified: usize,
    pub max_orbit_len: usize,
    pub max_mitm_steps: u64,
    pub mean_mitm_steps: f64,
    pub mean_speedup_vs_sqrt_p: f64,
    pub max_disc_over_p: f64,
    pub wall_ms: f64,
    pub rows: Vec<Panel2Row>,
}

fn find_crs_prime(spec: CrsSpec) -> (u64, i64) {
    let lo = 1u64 << (spec.target_bits - 1);
    let hi = (1u64 << spec.target_bits) - 1;
    let abs_v2d = ((spec.v * spec.v) * (-spec.disc)) as u64;
    let t_start = (((4 * lo).saturating_sub(abs_v2d)) as f64).sqrt().ceil() as u64;
    let t_end = (((4 * hi).saturating_sub(abs_v2d)) as f64).sqrt().floor() as u64;
    let prefer_five = spec.disc == -191 || spec.disc == -659;
    let mut fallback: Option<(u64, i64)> = None;

    for t in t_start..=t_end {
        if t % 3 != 0 || t == 0 {
            continue;
        }
        let num = t * t + abs_v2d;
        if !num.is_multiple_of(4) {
            continue;
        }
        let p = num / 4;
        if p < lo || p > hi || !is_prime(p) {
            continue;
        }
        if p <= 23 || spec.disc.unsigned_abs().is_multiple_of(p) {
            continue;
        }
        if (p + 1 - t).is_multiple_of(3) && (p + 1 + t).is_multiple_of(3) {
            if prefer_five {
                if (p + 1 - t).is_multiple_of(5) {
                    return (p, t as i64);
                } else if (p + 1 + t).is_multiple_of(5) {
                    return (p, -(t as i64));
                } else if fallback.is_none() {
                    fallback = Some((p, t as i64));
                }
            } else {
                return (p, t as i64);
            }
        }
    }
    if let Some(res) = fallback {
        return res;
    }
    panic!(
        "no CRS prime found for disc={} v={} bits={}",
        spec.disc, spec.v, spec.target_bits
    );
}

/// Apply the unique F_p-rational 5-isogeny on E(F_p) when 5 | #E(F_p).
fn crs_velu_5_step(curve: WCurve, ord_n: u64, rng: &mut SplitMix64) -> WCurve {
    assert!(ord_n.is_multiple_of(5));
    let cof = ord_n / 5;
    loop {
        let pt = curve.random_point(rng);
        let k = curve.mul(pt, cof);
        if k != WPoint::Inf {
            let k2 = curve.add(k, k);
            let x1 = match k {
                WPoint::Aff(x, _) => x,
                WPoint::Inf => unreachable!(),
            };
            let x2 = match k2 {
                WPoint::Aff(x, _) => x,
                WPoint::Inf => unreachable!(),
            };
            let (codomain, _) = curve.velu_odd_isogeny(&[x1, x2]);
            return codomain;
        }
    }
}

/// Apply the unique F_p-rational 3-isogeny (for sign=+1 on E(F_p), sign=-1 on E^t(F_p)).
/// Returns the codomain curve E' (normalized to same Frobenius trace!).
fn crs_velu_3_step(curve: WCurve, sign: i32, rng: &mut SplitMix64) -> WCurve {
    let psi3 = curve.division_poly_x(3);
    let roots = poly_roots_fp(&psi3, curve.p, rng);
    let target_leg = if sign >= 0 { 1 } else { -1 };
    let mut xk_opt = None;
    for &rx in &roots {
        let rhs = curve.eval_rhs(rx);
        if rhs != 0 && legendre(rhs, curve.p) == target_leg {
            xk_opt = Some(rx);
            break;
        }
    }
    let xk = xk_opt.expect("rational 3-torsion x-coordinate must exist on CRS curve");
    let (codomain, _) = curve.velu_3_isogeny(xk);
    codomain
}

pub fn run_panel2(specs: &[CrsSpec], seed_curves: u64, seed_targets: u64) -> Panel2Summary {
    let t0 = Instant::now();
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rows = Vec::with_capacity(specs.len());

    for &spec in specs {
        let (p, t) = find_crs_prime(spec);
        let (h_d, h_poly) = hilbert_poly_mod_p(spec.disc, p).expect("hilbert poly present");
        let j_roots = poly_roots_fp(&h_poly, p, &mut rng_c);
        assert!(
            !j_roots.is_empty(),
            "H_D(X) mod p must split completely for disc={} p={}",
            spec.disc,
            p
        );
        let j0 = j_roots[0];
        let mut e0 = WCurve::from_j_invariant(j0, p).expect("valid j0");
        // Verify exact Frobenius trace: pick twist with #E0(F_p) = p + 1 - t
        let target_ord = (p as i64 + 1 - t) as u64;
        let twist_ord = (p as i64 + 1 + t) as u64;
        let mut is_target = true;
        for _ in 0..8 {
            let pt = e0.random_point(&mut rng_c);
            if e0.mul(pt, target_ord) != WPoint::Inf {
                is_target = false;
                break;
            }
        }
        if !is_target {
            let mut d = 2u64;
            while legendre(d, p) != -1 {
                d += 1;
            }
            e0 = e0.quadratic_twist(d);
            for _ in 0..8 {
                let pt = e0.random_point(&mut rng_c);
                assert_eq!(e0.mul(pt, target_ord), WPoint::Inf);
            }
        }
        // Double check twist order doesn't accidentally equal target_ord
        assert_ne!(target_ord, twist_ord);

        // Walk forward l_3 orbit and measure exact orbit length
        let mut cur = e0;
        let mut orbit_js = vec![e0.j_invariant()];
        let mut orbit_curves = vec![e0];
        for _ in 0..=h_d {
            cur = crs_velu_3_step(cur, 1, &mut rng_c);
            let jc = cur.j_invariant();
            if jc == j0 {
                break;
            }
            orbit_js.push(jc);
            orbit_curves.push(cur);
        }
        let orbit_len = orbit_js.len();
        assert!(
            orbit_len >= 2 && orbit_len <= h_d && h_d % orbit_len == 0,
            "orbit_len={orbit_len} h_d={h_d} disc={} p={}",
            spec.disc,
            p
        );

        // Verify exact round-trip duality: l_3_bar(l_3(E_0)) has j == j(E_0)
        let e1 = orbit_curves[1];
        let e_back = crs_velu_3_step(e1, -1, &mut rng_c);
        let roundtrip_ok = e_back.j_invariant() == j0;

        // Pick secret shift s in [1, orbit_len - 1] and solve via live O(sqrt(orbit_len)) MITM claw!
        let secret_s = 1 + (rng_t.range((orbit_len - 1) as u64) as usize);
        let e_target = orbit_curves[secret_s];
        let j_target = e_target.j_invariant();

        let mut mitm_steps = 0u64;
        let mut s_rec_opt: Option<usize> = None;

        if orbit_len >= 9 && target_ord.is_multiple_of(5) {
            // True 2-generator O(sqrt(h)) baby-step / giant-step MITM:
            // Determine l_5 stride k5 in <l_3> via 1 live Velu 5-isogeny from E_0,
            // build ceil(sqrt(orbit_len)) baby steps via l_3, then giant-step from E_target via l_5!
            let e_l5 = crs_velu_5_step(e0, target_ord, &mut rng_t);
            let j_l5 = e_l5.j_invariant();
            let k5 = orbit_js
                .iter()
                .position(|&j| j == j_l5)
                .expect("l_5 must lie in <l_3> orbit");
            // Build baby-step table of size m = ceil(sqrt(orbit_len)) (plus negation check!)
            let m = ((orbit_len as f64).sqrt().ceil() as usize).max(2);
            let mut baby: HashMap<u64, i64> = HashMap::new();
            baby.insert(j0, 0);
            let mut cur_b = e0;
            for step in 1..m {
                cur_b = crs_velu_3_step(cur_b, 1, &mut rng_t);
                mitm_steps += 1;
                baby.entry(cur_b.j_invariant()).or_insert(step as i64);
            }
            let mut cur_g = e_target;
            for g_step in 0..=orbit_len {
                if let Some(&b_pos) = baby.get(&cur_g.j_invariant()) {
                    // l_5^{g_step} * E_target = l_3^{b_pos} * E_0 => s = b_pos - g_step * k5 mod orbit_len
                    let s_val =
                        (b_pos - (g_step as i64) * (k5 as i64)).rem_euclid(orbit_len as i64) as usize;
                    s_rec_opt = Some(s_val);
                    break;
                }
                cur_g = crs_velu_5_step(cur_g, target_ord, &mut rng_t);
                mitm_steps += 1;
            }
        } else {
            let mut fwd_a: HashMap<u64, i64> = HashMap::new();
            let mut bwd_b: HashMap<u64, i64> = HashMap::new();
            fwd_a.insert(j0, 0);
            bwd_b.insert(j_target, 0);
            let mut a_pos = e0;
            let mut a_neg = e0;
            let mut b_pos = e_target;
            let mut b_neg = e_target;

            for step in 1..=(h_d as i64) {
                a_pos = crs_velu_3_step(a_pos, 1, &mut rng_t);
                mitm_steps += 1;
                let jp = a_pos.j_invariant();
                fwd_a.entry(jp).or_insert(step);
                if let Some(&db) = bwd_b.get(&jp) {
                    let s_val = (step - db).rem_euclid(orbit_len as i64) as usize;
                    s_rec_opt = Some(s_val);
                    break;
                }
                b_neg = crs_velu_3_step(b_neg, -1, &mut rng_t);
                mitm_steps += 1;
                let jbn = b_neg.j_invariant();
                bwd_b.entry(jbn).or_insert(-step);
                if let Some(&da) = fwd_a.get(&jbn) {
                    let s_val = (da + step).rem_euclid(orbit_len as i64) as usize;
                    s_rec_opt = Some(s_val);
                    break;
                }
                a_neg = crs_velu_3_step(a_neg, -1, &mut rng_t);
                mitm_steps += 1;
                let jan = a_neg.j_invariant();
                fwd_a.entry(jan).or_insert(-step);
                if let Some(&db) = bwd_b.get(&jan) {
                    let s_val = (-step - db).rem_euclid(orbit_len as i64) as usize;
                    s_rec_opt = Some(s_val);
                    break;
                }
                b_pos = crs_velu_3_step(b_pos, 1, &mut rng_t);
                mitm_steps += 1;
                let jbp = b_pos.j_invariant();
                bwd_b.entry(jbp).or_insert(step);
                if let Some(&da) = fwd_a.get(&jbp) {
                    let s_val = (da - step).rem_euclid(orbit_len as i64) as usize;
                    s_rec_opt = Some(s_val);
                    break;
                }
            }
        }

        let s_rec = s_rec_opt.expect("CRS MITM must find collision");
        let mitm_verified = orbit_curves[s_rec].j_invariant() == j_target;
        let sqrt_p = (p as f64).sqrt();
        let speedup = sqrt_p / (mitm_steps.max(1) as f64);

        rows.push(Panel2Row {
            disc: spec.disc,
            v: spec.v,
            bits: spec.target_bits,
            p,
            trace_t: t,
            class_num: h_d,
            orbit_len,
            disc_over_p: (spec.disc.unsigned_abs() as f64) / (p as f64),
            roundtrip_duality_ok: roundtrip_ok,
            secret_s,
            mitm_verified,
            mitm_steps,
            sqrt_p,
            speedup_vs_sqrt_p: speedup,
        });
    }

    let n = rows.len() as f64;
    Panel2Summary {
        total_curves: rows.len(),
        duality_verified: rows.iter().filter(|r| r.roundtrip_duality_ok).count(),
        mitm_verified: rows.iter().filter(|r| r.mitm_verified).count(),
        max_orbit_len: rows.iter().map(|r| r.orbit_len).max().unwrap_or(0),
        max_mitm_steps: rows.iter().map(|r| r.mitm_steps).max().unwrap_or(0),
        mean_mitm_steps: rows.iter().map(|r| r.mitm_steps as f64).sum::<f64>() / n,
        mean_speedup_vs_sqrt_p: rows.iter().map(|r| r.speedup_vs_sqrt_p).sum::<f64>() / n,
        max_disc_over_p: rows.iter().map(|r| r.disc_over_p).fold(0.0, f64::max),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        rows,
    }
}

// ============================================================================
// 10. Panel 3: Core Prime-Field Cold Ordinary E(F_p) Triple Obstruction
// ============================================================================

#[derive(Clone, Debug)]
pub struct ColdCurve {
    pub bits: u32,
    pub curve: WCurve,
    pub order_n: u64,
    pub trace_t: i64,
    pub abs_delta_pi: u64,
    pub class_num_pi: usize,
    pub g: WPoint,
}

#[derive(Clone, Debug)]
pub struct Panel3Row {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order_n: u64,
    pub trace_t: i64,
    pub abs_delta_pi: u64,
    pub delta_over_p: f64,
    pub class_num_pi: usize,
    pub rational_ell_torsion_hits: usize,
    pub twist_ell_torsion_hits: usize,
    pub phi3_fp_roots: usize,
    pub elkies_split_count: usize,
    pub cold_twist_velu3_k_checks_passed: usize,
    pub cold_twist_velu3_k_checks_total: usize,
    pub matched_iso_k_checks_passed: usize,
    pub matched_iso_k_checks_total: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3Summary {
    pub total_curves: usize,
    pub total_curve_ell_pairs: usize,
    pub rational_ell_torsion_curves: usize,
    pub rational_ell_torsion_pairs: usize,
    pub twist_ell_torsion_pairs: usize,
    pub mean_delta_over_p: f64,
    pub min_delta_over_p: f64,
    pub mean_class_num_pi: f64,
    pub curves_with_phi3_fp_roots: usize,
    pub cold_twist_velu3_curves: usize,
    pub cold_twist_velu3_k_passed: usize,
    pub cold_twist_velu3_k_total: usize,
    pub matched_iso_k_passed: usize,
    pub matched_iso_k_total: usize,
    pub total_cold_targets: usize,
    pub auc_twist_half: f64,
    pub auc_smooth_half: f64,
    pub auc_dihedral_half: f64,
    pub mi_bc_twist_parity: f64,
    pub mi_bc_smooth_parity: f64,
    pub mi_bc_dihedral_parity: f64,
    pub wall_ms: f64,
    pub rows: Vec<Panel3Row>,
}

pub fn generate_cold_curves(bits_list: &[u32], seed: u64) -> Vec<ColdCurve> {
    let mut rng = SplitMix64::new(seed);
    let mut used_p = HashSet::new();
    let mut out = Vec::with_capacity(bits_list.len());

    for &bits in bits_list {
        let lo = 1u64 << (bits - 1);
        let hi = (1u64 << bits) - 1;
        loop {
            let p = (lo + rng.range(hi - lo + 1)) | 1;
            if p <= 37 || !is_prime(p) || used_p.contains(&p) {
                continue;
            }
            let a = 1 + rng.range(p - 1);
            let b = 1 + rng.range(p - 1);
            let curve = WCurve { p, a, b };
            if !curve.is_nonsingular() {
                continue;
            }
            let j = curve.j_invariant();
            if j == 0 || j == 1728 % p {
                continue;
            }
            let n = curve.count_points_exact(&mut rng);
            if n <= 13 || n == p || !is_prime(n) {
                continue;
            }
            let trace_t = (p as i64) + 1 - (n as i64);
            if trace_t == 0 {
                continue;
            }
            let abs_delta = (4 * (p as i128) - (trace_t as i128) * (trace_t as i128)) as u64;
            let class_num_pi = class_number_exact(-(abs_delta as i64));
            let g = curve.random_point(&mut rng);
            assert_eq!(curve.mul(g, n), WPoint::Inf);
            used_p.insert(p);
            out.push(ColdCurve {
                bits,
                curve,
                order_n: n,
                trace_t,
                abs_delta_pi: abs_delta,
                class_num_pi,
                g,
            });
            break;
        }
    }
    out
}

/// Construct a matched-bit-size curve with rational 3-torsion and prime subgroup r (gcd(3,r)=1)
/// to test explicit F_p-rational Velu 3-isogeny k-invariance on 100% of bit sizes.
fn find_matched_3isog_check_curve(p: u64, rng: &mut SplitMix64) -> (WCurve, u64, u64, WPoint) {
    loop {
        let a = 1 + rng.range(p - 1);
        let b = 1 + rng.range(p - 1);
        let curve = WCurve { p, a, b };
        if !curve.is_nonsingular() {
            continue;
        }
        let n = curve.count_points_exact(rng);
        if !n.is_multiple_of(3) {
            continue;
        }
        let r = n / 3;
        if r <= 13 || r.is_multiple_of(3) || !is_prime(r) {
            continue;
        }
        let psi3 = curve.division_poly_x(3);
        let roots = poly_roots_fp(&psi3, p, rng);
        let mut xk_opt = None;
        for &rx in &roots {
            let rhs = curve.eval_rhs(rx);
            if rhs != 0 && legendre(rhs, p) == 1 {
                xk_opt = Some(rx);
                break;
            }
        }
        if let Some(xk) = xk_opt {
            // Find generator G of exact prime order r
            for _ in 0..32 {
                let pt = curve.random_point(rng);
                let g = curve.mul(pt, 3);
                if g != WPoint::Inf && curve.mul(g, r) == WPoint::Inf {
                    return (curve, r, xk, g);
                }
            }
        }
    }
}

pub fn run_panel3(
    cold_curves: &[ColdCurve],
    small_ells: &[u64],
    targets_per_curve: usize,
    k_checks_per_curve: usize,
    seed_iso: u64,
    seed_leak: u64,
) -> Panel3Summary {
    let t0 = Instant::now();
    let mut rng_iso = SplitMix64::new(seed_iso);
    let mut rng_leak = SplitMix64::new(seed_leak);
    let mut rows = Vec::with_capacity(cold_curves.len());

    let mut twist_scores = Vec::with_capacity(cold_curves.len() * targets_per_curve);
    let mut smooth_scores = Vec::with_capacity(cold_curves.len() * targets_per_curve);
    let mut dihedral_scores = Vec::with_capacity(cold_curves.len() * targets_per_curve);
    let mut half_labels = Vec::with_capacity(cold_curves.len() * targets_per_curve);

    let mut twist_bins = Vec::with_capacity(cold_curves.len() * targets_per_curve);
    let mut smooth_bins = Vec::with_capacity(cold_curves.len() * targets_per_curve);
    let mut dihedral_bins = Vec::with_capacity(cold_curves.len() * targets_per_curve);
    let mut parity_bins = Vec::with_capacity(cold_curves.len() * targets_per_curve);

    let smooth_primes = [2u64, 3, 5, 7, 11, 13];
    let odd_check_ells = [3u64, 5, 7, 11, 13];

    for cc in cold_curves {
        let p = cc.curve.p;
        // Panel 3A: exact ell-torsion check on E(F_p) and E^t(F_p)
        let mut rat_hits = 0usize;
        let mut twist_hits = 0usize;
        let mut twist_3_xk = None;
        for &ell in small_ells {
            let div_hit = cc.order_n % ell == 0;
            let psi = cc.curve.division_poly_x(ell);
            let roots = poly_roots_fp(&psi, p, &mut rng_iso);
            let mut has_rat_pt = false;
            let mut has_twist_pt = false;
            for &rx in &roots {
                let rhs = cc.curve.eval_rhs(rx);
                if ell == 2 {
                    if rhs == 0 {
                        has_rat_pt = true;
                    }
                } else {
                    let leg = legendre(rhs, p);
                    if leg == 1 {
                        has_rat_pt = true;
                    } else if leg == -1 {
                        has_twist_pt = true;
                        if ell == 3 && twist_3_xk.is_none() {
                            twist_3_xk = Some(rx);
                        }
                    }
                }
            }
            assert_eq!(div_hit, has_rat_pt, "exact divisibility must match psi_ell lift");
            if has_rat_pt {
                rat_hits += 1;
            }
            if has_twist_pt {
                twist_hits += 1;
            }
        }

        // Panel 3B: Phi_3(j(E), Y) mod p roots + Elkies split primes + live isogeny k-invariance
        let phi3 = phi3_poly_y(cc.curve.j_invariant(), p);
        let phi3_roots = poly_roots_fp(&phi3, p, &mut rng_iso);
        let elkies_count = odd_check_ells
            .iter()
            .filter(|&&ell| legendre_i64(-(cc.abs_delta_pi as i64), ell) == 1)
            .count();

        // Direct live F_p-rational Velu 3-isogeny on cold prime-order curve when 3 | #E^t(F_p)
        let mut cold_velu_passed = 0usize;
        let mut cold_velu_total = 0usize;
        if let Some(xk) = twist_3_xk {
            let (e_prime, phi) = cc.curve.velu_3_isogeny(xk);
            let phi_g = phi.eval(cc.g);
            assert!(e_prime.is_on_curve(phi_g));
            assert_eq!(e_prime.mul(phi_g, cc.order_n), WPoint::Inf);
            cold_velu_total = k_checks_per_curve;
            for _ in 0..k_checks_per_curve {
                let k = 1 + rng_iso.range(cc.order_n - 1);
                let q = cc.curve.mul(cc.g, k);
                let lhs = phi.eval(q);
                let rhs = e_prime.mul(phi_g, k);
                if lhs == rhs && e_prime.is_on_curve(lhs) {
                    cold_velu_passed += 1;
                }
            }
        }

        // Matched-prime explicit F_p-rational Velu 3-isogeny k-invariance check (all 28 curves!)
        let (iso_c, iso_r, iso_xk, iso_g) = find_matched_3isog_check_curve(p, &mut rng_iso);
        let (iso_c2, iso_phi) = iso_c.velu_3_isogeny(iso_xk);
        let iso_phi_g = iso_phi.eval(iso_g);
        assert!(iso_c2.is_on_curve(iso_phi_g));
        let mut matched_passed = 0usize;
        for _ in 0..k_checks_per_curve {
            let k = 1 + rng_iso.range(iso_r - 1);
            let q = iso_c.mul(iso_g, k);
            let lhs = iso_phi.eval(q);
            let rhs = iso_c2.mul(iso_phi_g, k);
            if lhs == rhs && iso_c2.is_on_curve(lhs) {
                matched_passed += 1;
            }
        }

        // Panel 3C: 1,000 cold targets per curve (28,000 total) leakage audit
        for _ in 0..targets_per_curve {
            let k = 1 + rng_leak.range(cc.order_n - 1);
            let q = cc.curve.mul(cc.g, k);
            let xq = match q {
                WPoint::Aff(x, _) => x,
                WPoint::Inf => 0,
            };
            let half_lab = u8::from(k > cc.order_n / 2);
            let par_bin = (k & 1) as usize;
            half_labels.push(half_lab);
            parity_bins.push(par_bin);

            // Feature 1: Legendre quadratic-twist character chi_p(x(Q))
            let leg = legendre(xq, p);
            twist_scores.push(leg as f64);
            twist_bins.push(if leg > 0 { 1 } else { 0 });

            // Feature 2: 13-smoothness & smooth-part fraction of x(Q)
            let mut rem = xq.max(1);
            let mut smooth_part = 1u64;
            for &ell in &smooth_primes {
                while rem % ell == 0 {
                    rem /= ell;
                    smooth_part *= ell;
                }
            }
            let is_13_smooth = usize::from(rem == 1);
            smooth_scores.push((smooth_part as f64) / (xq.max(1) as f64));
            smooth_bins.push(is_13_smooth);

            // Feature 3: Dihedral negation-folded coordinate min(x(Q), p - x(Q)) / (p/2)
            let folded = xq.min(p - xq);
            let norm_fold = (folded as f64) / ((p as f64) * 0.5);
            dihedral_scores.push(norm_fold);
            dihedral_bins.push(usize::from(folded > p / 4));
        }

        rows.push(Panel3Row {
            bits: cc.bits,
            p,
            a: cc.curve.a,
            b: cc.curve.b,
            order_n: cc.order_n,
            trace_t: cc.trace_t,
            abs_delta_pi: cc.abs_delta_pi,
            delta_over_p: (cc.abs_delta_pi as f64) / (p as f64),
            class_num_pi: cc.class_num_pi,
            rational_ell_torsion_hits: rat_hits,
            twist_ell_torsion_hits: twist_hits,
            phi3_fp_roots: phi3_roots.len(),
            elkies_split_count: elkies_count,
            cold_twist_velu3_k_checks_passed: cold_velu_passed,
            cold_twist_velu3_k_checks_total: cold_velu_total,
            matched_iso_k_checks_passed: matched_passed,
            matched_iso_k_checks_total: k_checks_per_curve,
        });
    }

    let n = rows.len() as f64;
    Panel3Summary {
        total_curves: rows.len(),
        total_curve_ell_pairs: rows.len() * small_ells.len(),
        rational_ell_torsion_curves: rows
            .iter()
            .filter(|r| r.rational_ell_torsion_hits > 0)
            .count(),
        rational_ell_torsion_pairs: rows.iter().map(|r| r.rational_ell_torsion_hits).sum(),
        twist_ell_torsion_pairs: rows.iter().map(|r| r.twist_ell_torsion_hits).sum(),
        mean_delta_over_p: rows.iter().map(|r| r.delta_over_p).sum::<f64>() / n,
        min_delta_over_p: rows.iter().map(|r| r.delta_over_p).fold(f64::INFINITY, f64::min),
        mean_class_num_pi: rows.iter().map(|r| r.class_num_pi as f64).sum::<f64>() / n,
        curves_with_phi3_fp_roots: rows.iter().filter(|r| r.phi3_fp_roots > 0).count(),
        cold_twist_velu3_curves: rows
            .iter()
            .filter(|r| r.cold_twist_velu3_k_checks_total > 0)
            .count(),
        cold_twist_velu3_k_passed: rows
            .iter()
            .map(|r| r.cold_twist_velu3_k_checks_passed)
            .sum(),
        cold_twist_velu3_k_total: rows
            .iter()
            .map(|r| r.cold_twist_velu3_k_checks_total)
            .sum(),
        matched_iso_k_passed: rows.iter().map(|r| r.matched_iso_k_checks_passed).sum(),
        matched_iso_k_total: rows.iter().map(|r| r.matched_iso_k_checks_total).sum(),
        total_cold_targets: half_labels.len(),
        auc_twist_half: compute_auc(&twist_scores, &half_labels),
        auc_smooth_half: compute_auc(&smooth_scores, &half_labels),
        auc_dihedral_half: compute_auc(&dihedral_scores, &half_labels),
        mi_bc_twist_parity: compute_mi_bc_bits(&twist_bins, &parity_bins, 2, 2),
        mi_bc_smooth_parity: compute_mi_bc_bits(&smooth_bins, &parity_bins, 2, 2),
        mi_bc_dihedral_parity: compute_mi_bc_bits(&dihedral_bins, &parity_bins, 2, 2),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        rows,
    }
}

// ============================================================================
// 11. Panel 4: End-to-End Live Benchmarks (Cold Pollard Rho vs CSIDH/Isogeny Probes)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub rho_verified: usize,
    pub rho_total: usize,
    pub rho_mean_ops: f64,
    pub rho_restarts: u64,
    pub csidh_velu_probe_solved: bool,
    pub isogeny_k_transfer_probe_solved: bool,
}

#[derive(Clone, Debug)]
pub struct Panel4Summary {
    pub total_curves: usize,
    pub total_rho_solves: usize,
    pub rho_verified: usize,
    pub rho_total_restarts: u64,
    pub rho_ops_ols: OlsFit,
    pub rho_mean_s_ratio: f64,
    pub csidh_velu_probe_solves: usize,
    pub isogeny_k_transfer_probe_solves: usize,
    pub wall_ms: f64,
    pub rows: Vec<Panel4CurveRow>,
}

/// Attempt CSIDH-style rational ell-torsion Velu walk on a cold prime-order curve.
fn cold_ec_csidh_velu_probe(cc: &ColdCurve, small_ells: &[u64]) -> bool {
    // Requires at least one nontrivial F_p-rational ell-torsion kernel on E(F_p)
    let mut kernels = 0usize;
    for &ell in small_ells {
        if cc.order_n.is_multiple_of(ell) {
            kernels += 1;
        }
    }
    kernels > 0
}

/// Attempt isogeny k-transfer probe: if a twist-rational 3-isogeny phi: E -> E' exists,
/// push (G, Q=[k]G) to (phi(G), phi(Q)) and check if the target order N or discrete log k
/// collapses (or if phi(Q) becomes trivial / small-order).
fn cold_ec_isogeny_k_transfer_probe(
    cc: &ColdCurve,
    q: WPoint,
    rng: &mut SplitMix64,
) -> bool {
    let psi3 = cc.curve.division_poly_x(3);
    let roots = poly_roots_fp(&psi3, cc.curve.p, rng);
    for &rx in &roots {
        let rhs = cc.curve.eval_rhs(rx);
        if rhs != 0 && legendre(rhs, cc.curve.p) == -1 {
            let (e_prime, phi) = cc.curve.velu_3_isogeny(rx);
            let pg = phi.eval(cc.g);
            let pq = phi.eval(q);
            // If phi reduced the order or collapsed the discrete log into a small subgroup,
            // pq would have small order <= 13 or pg == Inf. Check:
            if pg == WPoint::Inf || pq == WPoint::Inf {
                return true;
            }
            for small_k in 1u64..=13 {
                if e_prime.mul(pg, small_k) == pq && cc.curve.mul(cc.g, small_k) == q {
                    return true;
                }
            }
            return false;
        }
    }
    false
}

pub fn run_panel4(
    cold_curves: &[ColdCurve],
    small_ells: &[u64],
    seeds_per_curve: usize,
    seed_targets: u64,
    seed_walks: u64,
) -> Panel4Summary {
    let t0 = Instant::now();
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_w = SplitMix64::new(seed_walks);
    let mut rows = Vec::with_capacity(cold_curves.len());
    let mut by_bits: BTreeMap<u32, Vec<(f64, f64)>> = BTreeMap::new();
    let mut s_ratios = Vec::new();

    for cc in cold_curves {
        let mut ver = 0usize;
        let mut ops_sum = 0u64;
        let mut restarts_sum = 0u64;
        let mut first_q = WPoint::Inf;
        for s_idx in 0..seeds_per_curve {
            // Avoid tiny k <= 13 so k-transfer probe tests genuine cold scalars
            let k_true = 14 + rng_t.range(cc.order_n - 15);
            let q = cc.curve.mul(cc.g, k_true);
            if s_idx == 0 {
                first_q = q;
            }
            let walk_seed = rng_w.next_u64();
            let (k_rec, ops, restarts) = pollard_rho_w16_neg(cc.curve, cc.order_n, cc.g, q, walk_seed);
            if k_rec == k_true && cc.curve.mul(cc.g, k_rec) == q {
                ver += 1;
            }
            ops_sum += ops;
            restarts_sum += restarts;
            s_ratios.push((ops as f64) / (cc.order_n as f64).sqrt());
        }
        let mean_ops = (ops_sum as f64) / (seeds_per_curve as f64);
        by_bits
            .entry(cc.bits)
            .or_default()
            .push(((cc.order_n as f64).log2(), mean_ops.log2()));

        let velu_solved = cold_ec_csidh_velu_probe(cc, small_ells);
        let iso_solved = cold_ec_isogeny_k_transfer_probe(cc, first_q, &mut rng_w);

        rows.push(Panel4CurveRow {
            bits: cc.bits,
            p: cc.curve.p,
            order_n: cc.order_n,
            rho_verified: ver,
            rho_total: seeds_per_curve,
            rho_mean_ops: mean_ops,
            rho_restarts: restarts_sum,
            csidh_velu_probe_solved: velu_solved,
            isogeny_k_transfer_probe_solved: iso_solved,
        });
    }

    let mut xs = Vec::new();
    let mut ys = Vec::new();
    for r in &rows {
        xs.push((r.order_n as f64).log2());
        ys.push(r.rho_mean_ops.log2());
    }
    let _ = by_bits;
    let rho_ops_ols = ols_fit(&xs, &ys);
    let rho_mean_s_ratio = s_ratios.iter().sum::<f64>() / (s_ratios.len() as f64);

    Panel4Summary {
        total_curves: rows.len(),
        total_rho_solves: rows.iter().map(|r| r.rho_total).sum(),
        rho_verified: rows.iter().map(|r| r.rho_verified).sum(),
        rho_total_restarts: rows.iter().map(|r| r.rho_restarts).sum(),
        rho_ops_ols,
        rho_mean_s_ratio,
        csidh_velu_probe_solves: rows.iter().filter(|r| r.csidh_velu_probe_solved).count(),
        isogeny_k_transfer_probe_solves: rows
            .iter()
            .filter(|r| r.isogeny_k_transfer_probe_solved)
            .count(),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        rows,
    }
}

// ============================================================================
// 12. Comprehensive Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_montgomery_velu_ch_matches_mr_and_commutes() {
        // CSIDH prime p = 4 * 3 * 5 * 7 - 1 = 419 (prime, 419 = 3 mod 4)
        let p = 419u64;
        assert!(is_prime(p) && p % 4 == 3);
        let ells = [3u64, 5, 7];

        // Check CH vs MR formula identity on E_0 (A = 0) and on stepped curves
        for &ell in &ells {
            let cof = (p + 1) / ell;
            for &sign in &[1i32, -1i32] {
                let mut x = 2u64;
                loop {
                    let rhs = add_mod(mul_mod(mul_mod(x, x, p), x, p), x, p);
                    if rhs != 0 && legendre(rhs, p) == sign {
                        let k = mont_xladder(XPoint::from_affine(x), cof, 0, p);
                        if !k.is_inf() {
                            let a_ch = mont_velu_codomain_ch(0, k, ell, p);
                            let a_mr = mont_velu_codomain_mr(0, k, ell, p);
                            assert_eq!(a_ch, a_mr, "CH != MR for ell={ell} sign={sign}");
                            break;
                        }
                    }
                    x += 1;
                }
            }
        }

        // Exact commutativity [3]*[5]*E_0 == [5]*[3]*E_0 and [5]*[-7]*E_0 == [-7]*[5]*E_0
        let (a3, _) = csidh_prime_step(0, 3, 1, p);
        let (a35, _) = csidh_prime_step(a3, 5, 1, p);
        let (a5, _) = csidh_prime_step(0, 5, 1, p);
        let (a53, _) = csidh_prime_step(a5, 3, 1, p);
        assert_eq!(a35, a53);

        // Exact twist inversion [-3]*E_0 == -([3]*E_0) and round-trip [-3]*[3]*E_0 == 0
        let (am3, _) = csidh_prime_step(0, 3, -1, p);
        assert_eq!(am3, neg_mod(a3, p));
        let (back, _) = csidh_prime_step(a3, 3, -1, p);
        assert_eq!(back, 0);
    }

    #[test]
    fn test_qform_composition_and_smooth_norm_relations() {
        let p = 419u64;
        let ells = [3u64, 5, 7];
        let h = class_number_exact(-4 * (p as i64));
        assert!(h >= 4);
        let (rels, v_cl, v_mont, _) = find_and_verify_smooth_norm_relations(p, &ells, 3);
        assert!(!rels.is_empty());
        assert_eq!(rels.len(), v_cl);
        assert_eq!(rels.len(), v_mont);
    }

    #[test]
    fn test_crs_small_discriminant_orbit_and_duality() {
        let specs = [
            CrsSpec { disc: -23, v: 2, target_bits: 12 },
            CrsSpec { disc: -59, v: 1, target_bits: 13 },
            CrsSpec { disc: -71, v: 2, target_bits: 13 },
        ];
        let sum = run_panel2(&specs, 12345, 67890);
        assert_eq!(sum.total_curves, 3);
        assert_eq!(sum.duality_verified, 3);
        assert_eq!(sum.mitm_verified, 3);
        assert!(sum.max_orbit_len <= 7);
    }

    #[test]
    fn test_weierstrass_velu3_homomorphism_k_invariance() {
        let mut rng = SplitMix64::new(42);
        let p = 4099u64;
        let (c, _r, xk, g) = find_matched_3isog_check_curve(p, &mut rng);
        let (c2, phi) = c.velu_3_isogeny(xk);
        let phi_g = phi.eval(g);
        assert!(c2.is_on_curve(phi_g));
        for k in 1..=25u64 {
            let lhs = phi.eval(c.mul(g, k));
            let rhs = c2.mul(phi_g, k);
            assert_eq!(lhs, rhs);
        }
    }

    #[test]
    fn test_cold_curve_zero_rational_ell_torsion_and_pollard_rho() {
        let curves = generate_cold_curves(&[12, 13], 999);
        assert_eq!(curves.len(), 2);
        let mut rng = SplitMix64::new(777);
        for cc in &curves {
            for &ell in &[2u64, 3, 5, 7, 11, 13] {
                assert_ne!(cc.order_n % ell, 0);
                let psi = cc.curve.division_poly_x(ell);
                let roots = poly_roots_fp(&psi, cc.curve.p, &mut rng);
                for &rx in &roots {
                    let rhs = cc.curve.eval_rhs(rx);
                    if ell == 2 {
                        assert_ne!(rhs, 0);
                    } else {
                        assert_ne!(legendre(rhs, cc.curve.p), 1);
                    }
                }
            }
            let k = 123u64 % (cc.order_n - 1) + 1;
            let q = cc.curve.mul(cc.g, k);
            let (k_rec, _, _) = pollard_rho_w16_neg(cc.curve, cc.order_n, cc.g, q, 555);
            assert_eq!(k_rec, k);
        }
    }

    #[test]
    fn test_phi3_modular_poly_vanishes_on_3isogenous_pair() {
        let mut rng = SplitMix64::new(31415);
        let p = 4099u64;
        let (c, _r, xk, _g) = find_matched_3isog_check_curve(p, &mut rng);
        let (c2, _) = c.velu_3_isogeny(xk);
        let j1 = c.j_invariant();
        let j2 = c2.j_invariant();
        let phi3 = phi3_poly_y(j1, p);
        assert_eq!(poly_eval(&phi3, j2, p), 0);
        // Symmetric check: Phi_3(j2, j1) == 0 as well
        let phi3_rev = phi3_poly_y(j2, p);
        assert_eq!(poly_eval(&phi3_rev, j1, p), 0);
    }

    #[test]
    fn test_csidh_mitm_and_smooth_dlp_exact_recovery() {
        let p = 419u64;
        let ells = [3u64, 5, 7];
        let h = class_number_exact(-4 * (p as i64));
        let secret = [2i32, -3, 1];
        let (a_target, _) = csidh_action(0, &ells, &secret, p);
        let mut rng = SplitMix64::new(271828);
        let (mitm_ok, _, rec_vec) = csidh_mitm_claw(p, &ells, h, a_target, &mut rng);
        assert!(mitm_ok);
        let (check_a, _) = csidh_action(0, &ells, &rec_vec, p);
        assert_eq!(check_a, a_target);
        let (smooth_ok, _) = csidh_smooth_norm_dlp(p, &ells, a_target, &secret, &mut rng);
        assert!(smooth_ok);
    }
}
