#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1) & OLS Statistics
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
        assert!(bound > 0);
        self.next_u64() % bound
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0 => 12.7062,
        1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        7 => 2.3646,
        8 => 2.3060,
        9 => 2.2622,
        10 => 2.2281,
        11 => 2.2010,
        12 => 2.1788,
        13 => 2.1604,
        14 => 2.1448,
        15 => 2.1314,
        16 => 2.1199,
        17 => 2.1098,
        18 => 2.1009,
        _ => 1.96 + 2.37 / (df as f64),
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 2);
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
        let err = y - (slope * x + intercept);
        sse += err * err;
    }
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let df = n.saturating_sub(2);
    let se_slope = if df > 0 && sxx > 0.0 {
        ((sse / (df as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    let half = t_crit_95(df) * se_slope;
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        se_slope,
        ci95_lo: slope - half,
        ci95_hi: slope + half,
    }
}

// ============================================================================
// 2. Integer Primality & Modular Arithmetic
// ============================================================================

pub fn mod_pow_u128(mut base: u128, mut exp: u128, modulus: u128) -> u128 {
    if modulus == 1 {
        return 0;
    }
    let mut acc: u128 = 1;
    base %= modulus;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = (acc * base) % modulus;
        }
        base = (base * base) % modulus;
        exp >>= 1;
    }
    acc
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
    for a in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow_u128(a as u128, d as u128, n as u128);
        if x == 1 || x == (n - 1) as u128 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = (x * x) % (n as u128);
            if x == (n - 1) as u128 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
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
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

pub fn proper_divisors_u32(n: u32) -> Vec<u32> {
    let mut out = Vec::new();
    for d in 2..n {
        if n.is_multiple_of(d) {
            out.push(d);
        }
    }
    out
}

// ============================================================================
// 3. Base Binary Field GF(2^k) & Polynomials GF(2^k)[X]
// ============================================================================

#[derive(Clone, Debug)]
pub struct Gf2k {
    pub k: u32,
    pub q: usize,
    pub mod_poly: u32,
    exp: Vec<u16>,
    log: Vec<i32>,
}

impl Gf2k {
    pub fn new(k: u32) -> Self {
        let mod_poly: u32 = match k {
            3 => 0b1011,        // x^3 + x + 1
            4 => 0b10011,       // x^4 + x + 1
            5 => 0b10_0101,     // x^5 + x^2 + 1
            6 => 0b100_0011,    // x^6 + x + 1
            7 => 0b1000_0011,   // x^7 + x + 1
            8 => 0b1_0001_1101, // x^8 + x^4 + x^3 + x^2 + 1
            _ => panic!("unsupported base GF(2^k) degree k={k}"),
        };
        let q = 1usize << k;
        let mut exp = vec![0u16; 2 * q];
        let mut log = vec![-1i32; q];
        let mut found = false;
        for g in 2..q {
            let mut x = 1u32;
            let mut seen = vec![false; q];
            let mut cnt = 0usize;
            for (i, slot) in exp.iter_mut().enumerate().take(q - 1) {
                if seen[x as usize] {
                    break;
                }
                seen[x as usize] = true;
                *slot = x as u16;
                log[x as usize] = i as i32;
                cnt += 1;
                x = Self::mul_raw(x, g as u32, q as u32, mod_poly);
            }
            if cnt == q - 1 {
                for i in (q - 1)..(2 * q) {
                    exp[i] = exp[i - (q - 1)];
                }
                found = true;
                break;
            }
        }
        assert!(found, "failed to find primitive element in GF(2^{k})");
        Self {
            k,
            q,
            mod_poly,
            exp,
            log,
        }
    }

    fn mul_raw(mut a: u32, mut b: u32, q: u32, mod_poly: u32) -> u32 {
        let mut res = 0u32;
        while b != 0 {
            if b & 1 == 1 {
                res ^= a;
            }
            a <<= 1;
            if a & q != 0 {
                a ^= mod_poly;
            }
            b >>= 1;
        }
        res
    }

    #[inline]
    pub fn mul(&self, a: u16, b: u16, ops: &mut u64) -> u16 {
        *ops += 1;
        if a == 0 || b == 0 {
            return 0;
        }
        let idx = (self.log[a as usize] + self.log[b as usize]) as usize;
        self.exp[idx]
    }

    #[inline]
    pub fn mul_nc(&self, a: u16, b: u16) -> u16 {
        if a == 0 || b == 0 {
            return 0;
        }
        let idx = (self.log[a as usize] + self.log[b as usize]) as usize;
        self.exp[idx]
    }

    #[inline]
    pub fn sq(&self, a: u16, ops: &mut u64) -> u16 {
        self.mul(a, a, ops)
    }

    #[inline]
    pub fn inv(&self, a: u16, ops: &mut u64) -> u16 {
        assert_ne!(a, 0, "division by zero in GF(2^k)");
        *ops += self.k as u64;
        let idx = (self.q - 1) - (self.log[a as usize] as usize);
        self.exp[idx]
    }

    #[inline]
    pub fn sqrt(&self, a: u16, ops: &mut u64) -> u16 {
        if a == 0 {
            return 0;
        }
        *ops += 1;
        let mut x = a;
        for _ in 0..(self.k - 1) {
            x = self.mul_nc(x, x);
        }
        x
    }

    pub fn trace_f2(&self, a: u16) -> u16 {
        let mut x = a;
        let mut s = a;
        for _ in 0..(self.k - 1) {
            x = self.mul_nc(x, x);
            s ^= x;
        }
        s & 1
    }

    /// Solve z^2 + z = c in GF(2^k) if Tr(c) == 0.
    pub fn solve_artin_schreier(&self, c: u16, ops: &mut u64) -> Option<u16> {
        if self.trace_f2(c) != 0 {
            return None;
        }
        let mut w = 1u16;
        for cand in 1..(self.q as u16) {
            if self.trace_f2(cand) == 1 {
                w = cand;
                break;
            }
        }
        let mut z = 0u16;
        let mut cur = c;
        let mut cp = c;
        let mut wt = self.sq(w, ops);
        for _ in 0..(self.k - 1) {
            z ^= self.mul(cur, wt, ops);
            cp = self.sq(cp, ops);
            cur ^= cp;
            wt = self.sq(wt, ops);
        }
        debug_assert_eq!(self.mul_nc(z, z) ^ z, c);
        Some(z)
    }

    // ---- Univariate polynomials over GF(2^k) ----

    pub fn poly_trim(p: &mut Vec<u16>) {
        while matches!(p.last(), Some(&0)) {
            p.pop();
        }
    }

    pub fn poly_add(a: &[u16], b: &[u16]) -> Vec<u16> {
        let n = a.len().max(b.len());
        let mut out = vec![0u16; n];
        for i in 0..n {
            let av = if i < a.len() { a[i] } else { 0 };
            let bv = if i < b.len() { b[i] } else { 0 };
            out[i] = av ^ bv;
        }
        Self::poly_trim(&mut out);
        out
    }

    pub fn poly_scale(&self, a: &[u16], c: u16, ops: &mut u64) -> Vec<u16> {
        if c == 0 || a.is_empty() {
            return Vec::new();
        }
        let mut out = Vec::with_capacity(a.len());
        for &v in a {
            out.push(self.mul(v, c, ops));
        }
        Self::poly_trim(&mut out);
        out
    }

    pub fn poly_mul(&self, a: &[u16], b: &[u16], ops: &mut u64) -> Vec<u16> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![0u16; a.len() + b.len() - 1];
        for (i, &av) in a.iter().enumerate() {
            if av == 0 {
                continue;
            }
            for (j, &bv) in b.iter().enumerate() {
                if bv != 0 {
                    out[i + j] ^= self.mul(av, bv, ops);
                }
            }
        }
        Self::poly_trim(&mut out);
        out
    }

    pub fn poly_rem(&self, a: &[u16], b: &[u16], ops: &mut u64) -> Vec<u16> {
        assert!(!b.is_empty());
        let mut r = a.to_vec();
        Self::poly_trim(&mut r);
        let db = b.len() - 1;
        let ib = self.inv(b[db], ops);
        while r.len() >= b.len() {
            let sh = r.len() - b.len();
            let c = self.mul(*r.last().unwrap(), ib, ops);
            for i in 0..b.len() {
                if b[i] != 0 {
                    r[sh + i] ^= self.mul(c, b[i], ops);
                }
            }
            Self::poly_trim(&mut r);
        }
        r
    }

    pub fn poly_div_exact(&self, a: &[u16], b: &[u16], ops: &mut u64) -> Vec<u16> {
        assert!(!b.is_empty());
        let mut r = a.to_vec();
        Self::poly_trim(&mut r);
        if r.len() < b.len() {
            return Vec::new();
        }
        let db = b.len() - 1;
        let ib = self.inv(b[db], ops);
        let mut q = vec![0u16; r.len() - db];
        while r.len() >= b.len() {
            let sh = r.len() - b.len();
            let c = self.mul(*r.last().unwrap(), ib, ops);
            q[sh] = c;
            for i in 0..b.len() {
                if b[i] != 0 {
                    r[sh + i] ^= self.mul(c, b[i], ops);
                }
            }
            Self::poly_trim(&mut r);
        }
        Self::poly_trim(&mut q);
        q
    }

    pub fn poly_monic(&self, a: &[u16], ops: &mut u64) -> Vec<u16> {
        let mut r = a.to_vec();
        Self::poly_trim(&mut r);
        if let Some(&lc) = r.last() {
            if lc != 1 {
                let ilc = self.inv(lc, ops);
                for v in &mut r {
                    *v = self.mul(*v, ilc, ops);
                }
            }
        }
        r
    }

    pub fn poly_gcd(&self, a: &[u16], b: &[u16], ops: &mut u64) -> Vec<u16> {
        let mut x = a.to_vec();
        let mut y = b.to_vec();
        Self::poly_trim(&mut x);
        Self::poly_trim(&mut y);
        while !y.is_empty() {
            let r = self.poly_rem(&x, &y, ops);
            x = y;
            y = r;
        }
        self.poly_monic(&x, ops)
    }

    pub fn poly_mul_mod(&self, a: &[u16], b: &[u16], m: &[u16], ops: &mut u64) -> Vec<u16> {
        let prod = self.poly_mul(a, b, ops);
        self.poly_rem(&prod, m, ops)
    }

    pub fn poly_sq_mod(&self, a: &[u16], m: &[u16], ops: &mut u64) -> Vec<u16> {
        self.poly_mul_mod(a, a, m, ops)
    }

    pub fn poly_eval(&self, p: &[u16], x: u16, ops: &mut u64) -> u16 {
        let mut acc = 0u16;
        for &c in p.iter().rev() {
            acc = self.mul(acc, x, ops) ^ c;
        }
        acc
    }

    /// Exact algebraic root-finding in GF(2^k) via gcd(f, X^(2^k) + X) and
    /// characteristic-2 Cantor-Zassenhaus trace splitting (no brute-force scan!).
    pub fn poly_roots(&self, f_in: &[u16], ops: &mut u64) -> Vec<u16> {
        let f = self.poly_monic(f_in, ops);
        if f.len() <= 1 {
            return Vec::new();
        }
        if f.len() == 2 {
            return vec![f[0]];
        }
        // Compute X^(2^k) mod f by k squarings
        let mut xq = vec![0u16, 1u16];
        for _ in 0..self.k {
            xq = self.poly_sq_mod(&xq, &f, ops);
        }
        let xq_plus_x = Self::poly_add(&xq, &[0u16, 1u16]);
        let g = self.poly_gcd(&f, &xq_plus_x, ops);
        if g.len() <= 1 {
            return Vec::new();
        }
        let mut roots = Vec::new();
        let mut rng = SplitMix64::new(0x51a7_c0de_1234_5678 ^ (f.len() as u64) ^ ((f[0] as u64) << 16));
        self.split_linear_factors(&g, &mut roots, &mut rng, ops);
        roots.sort_unstable();
        roots.dedup();
        roots
    }

    fn split_linear_factors(
        &self,
        f: &[u16],
        out: &mut Vec<u16>,
        rng: &mut SplitMix64,
        ops: &mut u64,
    ) {
        let deg = f.len().saturating_sub(1);
        if deg == 0 {
            return;
        }
        if deg == 1 {
            out.push(f[0]);
            return;
        }
        if deg == 2 {
            // X^2 + b X + c = 0 (square-free so b != 0)
            let b = f[1];
            let c = f[0];
            if b == 0 {
                out.push(self.sqrt(c, ops));
                return;
            }
            let ib = self.inv(b, ops);
            let rhs = self.mul(c, self.sq(ib, ops), ops);
            if let Some(z) = self.solve_artin_schreier(rhs, ops) {
                let r1 = self.mul(b, z, ops);
                let r2 = r1 ^ b;
                out.push(r1);
                out.push(r2);
            }
            return;
        }
        // Characteristic-2 trace splitting: Tr(c*X) = sum_{j=0}^{k-1} (c*X)^(2^j) mod f
        for _ in 0..64 {
            let c = (rng.gen_range((self.q - 1) as u64) as u16) + 1;
            let mut cur = vec![0u16, c];
            let mut tr = cur.clone();
            for _ in 1..self.k {
                cur = self.poly_sq_mod(&cur, f, ops);
                tr = Self::poly_add(&tr, &cur);
            }
            let d = self.poly_gcd(f, &tr, ops);
            let dd = d.len().saturating_sub(1);
            if dd > 0 && dd < deg {
                let q = self.poly_div_exact(f, &d, ops);
                self.split_linear_factors(&d, out, rng, ops);
                self.split_linear_factors(&q, out, rng, ops);
                return;
            }
        }
        // Fallback deterministic trace over basis elements if PRNG unlucky
        for c in 1..(self.q as u16) {
            let mut cur = vec![0u16, c];
            let mut tr = cur.clone();
            for _ in 1..self.k {
                cur = self.poly_sq_mod(&cur, f, ops);
                tr = Self::poly_add(&tr, &cur);
            }
            let d = self.poly_gcd(f, &tr, ops);
            let dd = d.len().saturating_sub(1);
            if dd > 0 && dd < deg {
                let q = self.poly_div_exact(f, &d, ops);
                self.split_linear_factors(&d, out, rng, ops);
                self.split_linear_factors(&q, out, rng, ops);
                return;
            }
        }
    }

    /// Factor monic cubic T^3 + e1 T^2 + e2 T + e3 = 0 completely in GF(2^k),
    /// returning [x1, x2, x3] (with multiplicities!) if it splits completely over GF(2^k).
    pub fn split_cubic_in_gf2k(&self, e1: u16, e2: u16, e3: u16, ops: &mut u64) -> Option<[u16; 3]> {
        let poly = vec![e3, e2, e1, 1];
        let roots = self.poly_roots(&poly, ops);
        if roots.is_empty() {
            return None;
        }
        // Divide out each found root with multiplicity
        let mut rem = poly;
        let mut found = Vec::with_capacity(3);
        for r in roots {
            while rem.len() >= 2 && self.poly_eval(&rem, r, ops) == 0 {
                found.push(r);
                rem = self.poly_div_exact(&rem, &[r, 1], ops);
            }
        }
        if found.len() == 3 {
            found.sort_unstable();
            Some([found[0], found[1], found[2]])
        } else {
            None
        }
    }
}

// ============================================================================
// 4. Degree-3 Binary Tower F_{2^{3k}} = GF(2^k)[t] / (t^3 + c1*t + c0)
// ============================================================================

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Fe3(pub [u16; 3]);

impl Fe3 {
    pub const ZERO: Fe3 = Fe3([0, 0, 0]);
    pub const ONE: Fe3 = Fe3([1, 0, 0]);
    #[inline]
    pub fn from_base(c: u16) -> Self {
        Fe3([c, 0, 0])
    }
}

#[derive(Clone, Debug)]
pub struct Ext3 {
    pub f: Gf2k,
    pub c0: u16,
    pub c1: u16,
    pub trace1_w: Fe3,
}

impl Ext3 {
    pub fn new(k: u32) -> Self {
        let f = Gf2k::new(k);
        let mut found = None;
        'outer: for c0 in 1..(f.q as u16) {
            for c1 in 0..(f.q as u16) {
                let mut has_root = false;
                for x in 0..(f.q as u16) {
                    let x2 = f.mul_nc(x, x);
                    let x3 = f.mul_nc(x2, x);
                    if (x3 ^ f.mul_nc(c1, x) ^ c0) == 0 {
                        has_root = true;
                        break;
                    }
                }
                if !has_root {
                    found = Some((c0, c1));
                    break 'outer;
                }
            }
        }
        let (c0, c1) = found.expect("irreducible cubic over GF(2^k)");
        let mut ext = Self {
            f,
            c0,
            c1,
            trace1_w: Fe3::ONE,
        };
        let mut w = Fe3::ONE;
        'wsearch: for a in 0..(ext.f.q as u16) {
            for b in 0..(ext.f.q as u16) {
                for c in 0..(ext.f.q as u16) {
                    let cand = Fe3([a, b, c]);
                    if ext.trace_f2(cand) == 1 {
                        w = cand;
                        break 'wsearch;
                    }
                }
            }
        }
        ext.trace1_w = w;
        ext
    }

    #[inline]
    pub fn add(&self, a: Fe3, b: Fe3) -> Fe3 {
        Fe3([a.0[0] ^ b.0[0], a.0[1] ^ b.0[1], a.0[2] ^ b.0[2]])
    }

    #[inline]
    pub fn mul(&self, a: Fe3, b: Fe3, ops: &mut u64) -> Fe3 {
        let f = &self.f;
        let d0 = f.mul(a.0[0], b.0[0], ops);
        let d1 = f.mul(a.0[0], b.0[1], ops) ^ f.mul(a.0[1], b.0[0], ops);
        let d2 = f.mul(a.0[0], b.0[2], ops) ^ f.mul(a.0[1], b.0[1], ops) ^ f.mul(a.0[2], b.0[0], ops);
        let d3 = f.mul(a.0[1], b.0[2], ops) ^ f.mul(a.0[2], b.0[1], ops);
        let d4 = f.mul(a.0[2], b.0[2], ops);
        let r0 = d0 ^ f.mul(d3, self.c0, ops);
        let r1 = d1 ^ f.mul(d3, self.c1, ops) ^ f.mul(d4, self.c0, ops);
        let r2 = d2 ^ f.mul(d4, self.c1, ops);
        Fe3([r0, r1, r2])
    }

    #[inline]
    pub fn sq(&self, a: Fe3, ops: &mut u64) -> Fe3 {
        self.mul(a, a, ops)
    }

    pub fn inv(&self, a: Fe3, ops: &mut u64) -> Fe3 {
        assert_ne!(a, Fe3::ZERO);
        // Itoh-Tsujii via norm in GF(2^k): a^(q^2 + q) * a = N(a) in GF(2^k)
        let mut aq = a;
        for _ in 0..self.f.k {
            aq = self.sq(aq, ops);
        }
        let mut aq2 = aq;
        for _ in 0..self.f.k {
            aq2 = self.sq(aq2, ops);
        }
        let conj = self.mul(aq, aq2, ops);
        let norm = self.mul(a, conj, ops);
        debug_assert_eq!(norm.0[1], 0);
        debug_assert_eq!(norm.0[2], 0);
        let inorm = self.f.inv(norm.0[0], ops);
        Fe3([
            self.f.mul(conj.0[0], inorm, ops),
            self.f.mul(conj.0[1], inorm, ops),
            self.f.mul(conj.0[2], inorm, ops),
        ])
    }

    pub fn trace_f2(&self, a: Fe3) -> u16 {
        let mut ops = 0u64;
        let mut x = a;
        let mut s = a;
        for _ in 1..(3 * self.f.k) {
            x = self.sq(x, &mut ops);
            s = self.add(s, x);
        }
        s.0[0] & 1
    }

    pub fn solve_y2_xy(&self, x: Fe3, rhs: Fe3, ops: &mut u64) -> Option<Fe3> {
        if x == Fe3::ZERO {
            let mut y = rhs;
            for _ in 0..(3 * self.f.k - 1) {
                y = self.sq(y, ops);
            }
            return Some(y);
        }
        let xi = self.inv(x, ops);
        let c = self.mul(rhs, self.sq(xi, ops), ops);
        if self.trace_f2(c) != 0 {
            return None;
        }
        let m = 3 * self.f.k;
        let mut z = Fe3::ZERO;
        let mut cur = c;
        let mut cp = c;
        let mut wt = self.sq(self.trace1_w, ops);
        for _ in 0..(m - 1) {
            z = self.add(z, self.mul(cur, wt, ops));
            cp = self.sq(cp, ops);
            cur = self.add(cur, cp);
            wt = self.sq(wt, ops);
        }
        let y = self.mul(x, z, ops);
        debug_assert_eq!(self.add(self.sq(y, ops), self.mul(x, y, ops)), rhs);
        Some(y)
    }

    pub fn to_u64(&self, a: Fe3) -> u64 {
        let k = self.f.k;
        (a.0[0] as u64) | ((a.0[1] as u64) << k) | ((a.0[2] as u64) << (2 * k))
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum Pt3 {
    Inf,
    Aff(Fe3, Fe3),
}

#[derive(Clone, Debug)]
pub struct Curve3 {
    pub ext: Ext3,
    pub a2: Fe3,
    pub a6: Fe3,
}

impl Curve3 {
    pub fn is_on_curve(&self, p: Pt3) -> bool {
        let mut ops = 0u64;
        match p {
            Pt3::Inf => true,
            Pt3::Aff(x, y) => {
                let lhs = self.ext.add(self.ext.sq(y, &mut ops), self.ext.mul(x, y, &mut ops));
                let x2 = self.ext.sq(x, &mut ops);
                let x3 = self.ext.mul(x2, x, &mut ops);
                let rhs = self.ext.add(
                    self.ext.add(x3, self.ext.mul(self.a2, x2, &mut ops)),
                    self.a6,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, p: Pt3) -> Pt3 {
        match p {
            Pt3::Inf => Pt3::Inf,
            Pt3::Aff(x, y) => Pt3::Aff(x, self.ext.add(x, y)),
        }
    }

    pub fn add(&self, p: Pt3, q: Pt3, ops: &mut u64) -> Pt3 {
        match (p, q) {
            (Pt3::Inf, r) | (r, Pt3::Inf) => r,
            (Pt3::Aff(x1, y1), Pt3::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || x1 == Fe3::ZERO {
                        return Pt3::Inf;
                    }
                    let lam = self.ext.add(x1, self.ext.mul(y1, self.ext.inv(x1, ops), ops));
                    let x3 = self
                        .ext
                        .add(self.ext.add(self.ext.sq(lam, ops), lam), self.a2);
                    let y3 = self.ext.add(
                        self.ext.sq(x1, ops),
                        self.ext.mul(self.ext.add(lam, Fe3::ONE), x3, ops),
                    );
                    Pt3::Aff(x3, y3)
                } else {
                    let dx = self.ext.add(x1, x2);
                    let dy = self.ext.add(y1, y2);
                    let lam = self.ext.mul(dy, self.ext.inv(dx, ops), ops);
                    let x3 = self.ext.add(
                        self.ext.add(self.ext.sq(lam, ops), lam),
                        self.ext.add(dx, self.a2),
                    );
                    let y3 = self.ext.add(
                        self.ext.mul(lam, self.ext.add(x1, x3), ops),
                        self.ext.add(x3, y1),
                    );
                    Pt3::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Pt3, ops: &mut u64) -> Pt3 {
        let mut acc = Pt3::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            base = self.add(base, base, ops);
            k >>= 1;
        }
        acc
    }

    pub fn lift_x(&self, x: Fe3, ops: &mut u64) -> Option<Pt3> {
        let x2 = self.ext.sq(x, ops);
        let x3 = self.ext.mul(x2, x, ops);
        let rhs = self
            .ext
            .add(self.ext.add(x3, self.ext.mul(self.a2, x2, ops)), self.a6);
        self.ext.solve_y2_xy(x, rhs, ops).map(|y| Pt3::Aff(x, y))
    }

    /// Exact curve order via Hasse-interval BSGS on random points.
    pub fn count_points(&self, rng: &mut SplitMix64) -> u64 {
        let bits = 3 * self.ext.f.k;
        let q_full = 1u64 << bits;
        let h_bound = (2.0 * (q_full as f64).sqrt()).ceil() as u64 + 2;
        let mut ops = 0u64;
        let step = ((2 * h_bound) as f64).sqrt().ceil() as u64 + 1;
        // Find a point of high order so unique multiple in Hasse interval gives exact #E
        for _ in 0..64 {
            let x = Fe3([
                rng.gen_range(self.ext.f.q as u64) as u16,
                rng.gen_range(self.ext.f.q as u64) as u16,
                rng.gen_range(self.ext.f.q as u64) as u16,
            ]);
            if x == Fe3::ZERO {
                continue;
            }
            let Some(p) = self.lift_x(x, &mut ops) else {
                continue;
            };
            // Baby steps j*P for j in 0..step
            let mut baby: HashMap<Pt3, u64> = HashMap::with_capacity(step as usize);
            let mut cur = Pt3::Inf;
            for j in 0..step {
                baby.entry(cur).or_insert(j);
                cur = self.add(cur, p, &mut ops);
            }
            let giant_step = cur; // step * P
            let lo = (q_full + 1).saturating_sub(h_bound);
            let hi = q_full + 1 + h_bound;
            let mut cands = Vec::new();
            let mut g_pt = self.scalar_mul(lo, p, &mut ops);
            let max_i = (hi - lo) / step + 2;
            for i in 0..=max_i {
                let base_n = lo + i * step;
                if base_n > hi + step {
                    break;
                }
                if let Some(&j) = baby.get(&self.neg(g_pt)) {
                    let n = base_n + j;
                    if n >= lo && n <= hi {
                        cands.push(n);
                    }
                }
                if let Some(&j) = baby.get(&g_pt) {
                    if base_n >= j {
                        let n = base_n - j;
                        if n >= lo && n <= hi {
                            cands.push(n);
                        }
                    }
                }
                g_pt = self.add(g_pt, giant_step, &mut ops);
            }
            cands.sort_unstable();
            cands.dedup();
            // Filter candidates by verifying [n]Q == Inf on 8 random points
            let mut valid = Vec::new();
            for &n in &cands {
                if !n.is_multiple_of(2) {
                    continue;
                }
                let mut ok = true;
                let mut checked = 0;
                for _ in 0..32 {
                    let rx = Fe3([
                        rng.gen_range(self.ext.f.q as u64) as u16,
                        rng.gen_range(self.ext.f.q as u64) as u16,
                        rng.gen_range(self.ext.f.q as u64) as u16,
                    ]);
                    if let Some(rp) = self.lift_x(rx, &mut ops) {
                        if self.scalar_mul(n, rp, &mut ops) != Pt3::Inf {
                            ok = false;
                            break;
                        }
                        checked += 1;
                        if checked >= 6 {
                            break;
                        }
                    }
                }
                if ok {
                    valid.push(n);
                }
            }
            if valid.len() == 1 {
                return valid[0];
            }
        }
        panic!("count_points failed to determine unique #E");
    }
}

/// Exact closed-form binary S_4(u1, u2, u3; z, a6) = 0 Sylvester-resultant Weil-descent
/// solver for n = 3 (F_{2^{3k}} / F_{2^k}). Returns (max_res_deg, candidate [x1,x2,x3] triples).
pub fn solve_s4_weil_n3(curve: &Curve3, z: Fe3, ops: &mut u64) -> (usize, Vec<[u16; 3]>) {
    let e = &curve.ext;
    let f = &e.f;
    let a6 = curve.a6;

    let a6_2 = e.sq(a6, ops);
    let z2 = e.sq(z, ops);
    let z3 = e.mul(z2, z, ops);
    let z4 = e.sq(z2, ops);
    let za6 = e.mul(z, a6, ops);
    let z2a6 = e.mul(z2, a6, ops);
    let z3a6 = e.mul(z3, a6, ops);
    let z4a6_2 = e.mul(z4, a6_2, ops);
    let z4_a6 = e.add(z4, a6);

    let mut pu1: [Vec<u16>; 3] = Default::default();
    let mut pu2: [Vec<u16>; 3] = Default::default();
    let mut p0: [Vec<u16>; 3] = Default::default();
    for j in 0..3 {
        pu1[j] = vec![0, za6.0[j], z2.0[j]];
        Gf2k::poly_trim(&mut pu1[j]);
        pu2[j] = vec![z2a6.0[j], z3.0[j]];
        Gf2k::poly_trim(&mut pu2[j]);
        p0[j] = vec![
            z4a6_2.0[j],
            z3a6.0[j],
            z4_a6.0[j],
            z.0[j],
            if j == 0 { 1 } else { 0 },
        ];
        Gf2k::poly_trim(&mut p0[j]);
    }

    // 3x5 augmented matrix [a6^2, z^4 | I_3] to eliminate u1^2 and u2^2
    let mut mat = [[0u16; 5]; 3];
    for j in 0..3 {
        mat[j][0] = a6_2.0[j];
        mat[j][1] = z4.0[j];
        mat[j][2 + j] = 1;
    }
    for (row, col) in (0..2).enumerate() {
        let mut piv = None;
        for (r, mr) in mat.iter().enumerate().skip(row) {
            if mr[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(p) = piv else {
            return (0, Vec::new());
        };
        mat.swap(row, p);
        let inv = f.inv(mat[row][col], ops);
        for v in &mut mat[row] {
            *v = f.mul(*v, inv, ops);
        }
        let piv_vals = mat[row];
        for (r, mr) in mat.iter_mut().enumerate() {
            if r != row && mr[col] != 0 {
                let fac = mr[col];
                for (dst, &src) in mr.iter_mut().zip(piv_vals.iter()) {
                    *dst ^= f.mul(fac, src, ops);
                }
            }
        }
    }

    let comb = |weights: &[u16], polys: &[Vec<u16>; 3], ops: &mut u64| -> Vec<u16> {
        let mut acc = Vec::new();
        for j in 0..3 {
            if weights[j] != 0 {
                let sc = f.poly_scale(&polys[j], weights[j], ops);
                acc = Gf2k::poly_add(&acc, &sc);
            }
        }
        acc
    };

    let w1 = &mat[0][2..5]; // L1: u1^2 + b1*u1 + b2*u2 + b0 = 0
    let w2 = &mat[1][2..5]; // L2: u2^2 + g1*u1 + g2*u2 + g0 = 0
    let w0 = &mat[2][2..5]; // L0: a1*u1 + a2*u2 + a0 = 0

    let a1 = comb(w0, &pu1, ops);
    let a2 = comb(w0, &pu2, ops);
    let a0 = comb(w0, &p0, ops);
    let b1 = comb(w1, &pu1, ops);
    let b2 = comb(w1, &pu2, ops);
    let b0 = comb(w1, &p0, ops);
    let g1 = comb(w2, &pu1, ops);
    let g2 = comb(w2, &pu2, ops);
    let g0 = comb(w2, &p0, ops);

    // Substitute u2 = (a1*u1 + a0)/a2 into L1 and L2 -> two quadratics in u1
    let qa1 = a2.clone();
    let qb1 = Gf2k::poly_add(&f.poly_mul(&a2, &b1, ops), &f.poly_mul(&b2, &a1, ops));
    let qc1 = Gf2k::poly_add(&f.poly_mul(&a2, &b0, ops), &f.poly_mul(&b2, &a0, ops));

    let a1_2 = f.poly_mul(&a1, &a1, ops);
    let a2_2 = f.poly_mul(&a2, &a2, ops);
    let a0_2 = f.poly_mul(&a0, &a0, ops);
    let a2g2 = f.poly_mul(&a2, &g2, ops);
    let qa2 = a1_2;
    let qb2 = Gf2k::poly_add(&f.poly_mul(&a2_2, &g1, ops), &f.poly_mul(&a2g2, &a1, ops));
    let qc2 = Gf2k::poly_add(
        &Gf2k::poly_add(&a0_2, &f.poly_mul(&a2g2, &a0, ops)),
        &f.poly_mul(&a2_2, &g0, ops),
    );

    // 2x2 Sylvester resultant in u1: (A1*C2 + A2*C1)^2 + (A1*B2 + A2*B1)*(B1*C2 + B2*C1)
    let t1 = Gf2k::poly_add(&f.poly_mul(&qa1, &qc2, ops), &f.poly_mul(&qa2, &qc1, ops));
    let t2 = Gf2k::poly_add(&f.poly_mul(&qa1, &qb2, ops), &f.poly_mul(&qa2, &qb1, ops));
    let t3 = Gf2k::poly_add(&f.poly_mul(&qb1, &qc2, ops), &f.poly_mul(&qb2, &qc1, ops));
    let res = Gf2k::poly_add(&f.poly_mul(&t1, &t1, ops), &f.poly_mul(&t2, &t3, ops));
    if res.is_empty() {
        return (0, Vec::new());
    }
    let res_deg = res.len() - 1;
    let u3_roots = f.poly_roots(&res, ops);

    let mut triples = Vec::new();
    for u3 in u3_roots {
        let v_a1 = f.poly_eval(&a1, u3, ops);
        let v_a2 = f.poly_eval(&a2, u3, ops);
        let v_a0 = f.poly_eval(&a0, u3, ops);
        if v_a2 == 0 {
            continue;
        }
        let v_qa1 = f.poly_eval(&qa1, u3, ops);
        let v_qb1 = f.poly_eval(&qb1, u3, ops);
        let v_qc1 = f.poly_eval(&qc1, u3, ops);
        let v_qa2 = f.poly_eval(&qa2, u3, ops);
        let v_qb2 = f.poly_eval(&qb2, u3, ops);
        let v_qc2 = f.poly_eval(&qc2, u3, ops);

        // Common root u1 of the two quadratics: solve linear combination (A1*B2 + A2*B1)*u1 = A1*C2 + A2*C1
        let num = f.mul(v_qa1, v_qc2, ops) ^ f.mul(v_qa2, v_qc1, ops);
        let den = f.mul(v_qa1, v_qb2, ops) ^ f.mul(v_qa2, v_qb1, ops);
        let u1_cands: Vec<u16> = if den != 0 {
            vec![f.mul(num, f.inv(den, ops), ops)]
        } else {
            let mut p1 = vec![v_qc1, v_qb1, v_qa1];
            Gf2k::poly_trim(&mut p1);
            f.poly_roots(&p1, ops)
        };
        let inv_a2 = f.inv(v_a2, ops);
        for u1 in u1_cands {
            // Check both L1 and L2 hold
            let l1_val = f.mul(v_qa1, f.sq(u1, ops), ops) ^ f.mul(v_qb1, u1, ops) ^ v_qc1;
            let l2_val = f.mul(v_qa2, f.sq(u1, ops), ops) ^ f.mul(v_qb2, u1, ops) ^ v_qc2;
            if l1_val != 0 || l2_val != 0 {
                continue;
            }
            let u2 = f.mul(f.mul(v_a1, u1, ops) ^ v_a0, inv_a2, ops);
            let e1 = f.sqrt(u1, ops);
            let e2 = f.sqrt(u2, ops);
            if let Some(xs) = f.split_cubic_in_gf2k(e1, e2, u3, ops) {
                if !triples.contains(&xs) {
                    triples.push(xs);
                }
            }
        }
    }
    (res_deg, triples)
}

// ============================================================================
// 5. Degree-4 Binary Tower F_{2^k} subset F_{2^{2k}} subset F_{2^{4k}}
// ============================================================================

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Fe2(pub [u16; 2]);

impl Fe2 {
    pub const ZERO: Fe2 = Fe2([0, 0]);
    pub const ONE: Fe2 = Fe2([1, 0]);
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Fe4(pub [u16; 4]);

impl Fe4 {
    pub const ZERO: Fe4 = Fe4([0, 0, 0, 0]);
    pub const ONE: Fe4 = Fe4([1, 0, 0, 0]);
    #[inline]
    pub fn from_base(c: u16) -> Self {
        Fe4([c, 0, 0, 0])
    }
    #[inline]
    pub fn from_fe2(lo: Fe2, hi: Fe2) -> Self {
        Fe4([lo.0[0], lo.0[1], hi.0[0], hi.0[1]])
    }
    #[inline]
    pub fn split_fe2(self) -> (Fe2, Fe2) {
        (Fe2([self.0[0], self.0[1]]), Fe2([self.0[2], self.0[3]]))
    }
}

/// Tower F_{2^k} subset F_{2^{2k}} = F_{2^k}[u]/(u^2 + u + d0)
///               subset F_{2^{4k}} = F_{2^{2k}}[v]/(v^2 + v + d1)
#[derive(Clone, Debug)]
pub struct Ext4 {
    pub f: Gf2k,
    pub d0: u16,    // Tr_{F_{2^k}/F_2}(d0) = 1
    pub d1: Fe2,    // Tr_{F_{2^{2k}}/F_2}(d1) = 1
    pub w2: Fe2,    // trace-1 element in F_{2^{2k}}
    pub w4: Fe4,    // trace-1 element in F_{2^{4k}}
}

impl Ext4 {
    pub fn new(k: u32) -> Self {
        let f = Gf2k::new(k);
        let mut d0 = 1u16;
        for cand in 1..(f.q as u16) {
            if f.trace_f2(cand) == 1 {
                d0 = cand;
                break;
            }
        }
        let mut ext = Self {
            f,
            d0,
            d1: Fe2::ONE,
            w2: Fe2::ONE,
            w4: Fe4::ONE,
        };
        // Find d1 in F_{2^{2k}} with Tr_{F_{2^{2k}}/F_2}(d1) = 1
        let mut d1 = Fe2([0, 1]);
        'd1search: for b in 1..(ext.f.q as u16) {
            for a in 0..(ext.f.q as u16) {
                let cand = Fe2([a, b]);
                if ext.trace2_f2(cand) == 1 {
                    d1 = cand;
                    break 'd1search;
                }
            }
        }
        ext.d1 = d1;
        ext.w2 = d1;
        // Find w4 in F_{2^{4k}} with Tr_{F_{2^{4k}}/F_2}(w4) = 1
        let mut w4 = Fe4([0, 0, 1, 0]);
        'w4search: for c in 0..(ext.f.q as u16) {
            for d in 0..(ext.f.q as u16) {
                for a in 0..(ext.f.q as u16) {
                    for b in 0..(ext.f.q as u16) {
                        let cand = Fe4([a, b, c, d]);
                        if ext.trace4_f2(cand) == 1 {
                            w4 = cand;
                            break 'w4search;
                        }
                    }
                }
            }
        }
        ext.w4 = w4;
        ext
    }

    // ---- F_{2^{2k}} arithmetic ----

    #[inline]
    pub fn add2(&self, a: Fe2, b: Fe2) -> Fe2 {
        Fe2([a.0[0] ^ b.0[0], a.0[1] ^ b.0[1]])
    }

    #[inline]
    pub fn mul2(&self, a: Fe2, b: Fe2, ops: &mut u64) -> Fe2 {
        // (a0 + a1 u)(b0 + b1 u) mod (u^2 + u + d0)
        // Karatsuba: m0 = a0*b0, m1 = a1*b1, m2 = (a0+a1)*(b0+b1)
        // res = (m0 + m1*d0) + (m2 + m0) u
        let m0 = self.f.mul(a.0[0], b.0[0], ops);
        let m1 = self.f.mul(a.0[1], b.0[1], ops);
        let m2 = self.f.mul(a.0[0] ^ a.0[1], b.0[0] ^ b.0[1], ops);
        Fe2([m0 ^ self.f.mul(m1, self.d0, ops), m2 ^ m0])
    }

    #[inline]
    pub fn sq2(&self, a: Fe2, ops: &mut u64) -> Fe2 {
        // (a0 + a1 u)^2 = (a0^2 + a1^2 d0) + a1^2 u
        let s0 = self.f.sq(a.0[0], ops);
        let s1 = self.f.sq(a.0[1], ops);
        Fe2([s0 ^ self.f.mul(s1, self.d0, ops), s1])
    }

    pub fn inv2(&self, a: Fe2, ops: &mut u64) -> Fe2 {
        assert_ne!(a, Fe2::ZERO);
        // Conjugate of (a0 + a1 u) is (a0 + a1) + a1 u; norm = a0*(a0+a1) + a1^2*d0
        let c0 = a.0[0] ^ a.0[1];
        let c1 = a.0[1];
        let norm = self.f.mul(a.0[0], c0, ops) ^ self.f.mul(self.f.sq(a.0[1], ops), self.d0, ops);
        let inorm = self.f.inv(norm, ops);
        Fe2([self.f.mul(c0, inorm, ops), self.f.mul(c1, inorm, ops)])
    }

    pub fn sqrt2(&self, a: Fe2, ops: &mut u64) -> Fe2 {
        // a^(2^(2k-1))
        let mut x = a;
        for _ in 0..(2 * self.f.k - 1) {
            x = self.sq2(x, ops);
        }
        x
    }

    pub fn trace2_f2(&self, a: Fe2) -> u16 {
        let mut ops = 0u64;
        let mut x = a;
        let mut s = a;
        for _ in 1..(2 * self.f.k) {
            x = self.sq2(x, &mut ops);
            s = self.add2(s, x);
        }
        s.0[0] & 1
    }

    pub fn solve_quad2(&self, b: Fe2, c: Fe2, ops: &mut u64) -> Option<(Fe2, Fe2)> {
        // Solve X^2 + b X + c = 0 in F_{2^{2k}}
        if b == Fe2::ZERO {
            let r = self.sqrt2(c, ops);
            return Some((r, r));
        }
        let ib = self.inv2(b, ops);
        let rhs = self.mul2(c, self.sq2(ib, ops), ops);
        if self.trace2_f2(rhs) != 0 {
            return None;
        }
        let m = 2 * self.f.k;
        let mut z = Fe2::ZERO;
        let mut cur = rhs;
        let mut cp = rhs;
        let mut wt = self.sq2(self.w2, ops);
        for _ in 0..(m - 1) {
            z = self.add2(z, self.mul2(cur, wt, ops));
            cp = self.sq2(cp, ops);
            cur = self.add2(cur, cp);
            wt = self.sq2(wt, ops);
        }
        let r1 = self.mul2(b, z, ops);
        let r2 = self.add2(r1, b);
        Some((r1, r2))
    }

    // ---- F_{2^{4k}} arithmetic ----

    #[inline]
    pub fn add(&self, a: Fe4, b: Fe4) -> Fe4 {
        Fe4([
            a.0[0] ^ b.0[0],
            a.0[1] ^ b.0[1],
            a.0[2] ^ b.0[2],
            a.0[3] ^ b.0[3],
        ])
    }

    #[inline]
    pub fn mul(&self, a: Fe4, b: Fe4, ops: &mut u64) -> Fe4 {
        let (a0, a1) = a.split_fe2();
        let (b0, b1) = b.split_fe2();
        let m0 = self.mul2(a0, b0, ops);
        let m1 = self.mul2(a1, b1, ops);
        let m2 = self.mul2(self.add2(a0, a1), self.add2(b0, b1), ops);
        let lo = self.add2(m0, self.mul2(m1, self.d1, ops));
        let hi = self.add2(m2, m0);
        Fe4::from_fe2(lo, hi)
    }

    #[inline]
    pub fn sq(&self, a: Fe4, ops: &mut u64) -> Fe4 {
        let (a0, a1) = a.split_fe2();
        let s0 = self.sq2(a0, ops);
        let s1 = self.sq2(a1, ops);
        let lo = self.add2(s0, self.mul2(s1, self.d1, ops));
        Fe4::from_fe2(lo, s1)
    }

    pub fn inv(&self, a: Fe4, ops: &mut u64) -> Fe4 {
        assert_ne!(a, Fe4::ZERO);
        let (a0, a1) = a.split_fe2();
        let c0 = self.add2(a0, a1);
        let c1 = a1;
        let norm = self.add2(self.mul2(a0, c0, ops), self.mul2(self.sq2(a1, ops), self.d1, ops));
        let inorm = self.inv2(norm, ops);
        Fe4::from_fe2(self.mul2(c0, inorm, ops), self.mul2(c1, inorm, ops))
    }

    pub fn trace4_f2(&self, a: Fe4) -> u16 {
        let mut ops = 0u64;
        let mut x = a;
        let mut s = a;
        for _ in 1..(4 * self.f.k) {
            x = self.sq(x, &mut ops);
            s = self.add(s, x);
        }
        s.0[0] & 1
    }

    pub fn solve_y2_xy(&self, x: Fe4, rhs: Fe4, ops: &mut u64) -> Option<Fe4> {
        if x == Fe4::ZERO {
            let mut y = rhs;
            for _ in 0..(4 * self.f.k - 1) {
                y = self.sq(y, ops);
            }
            return Some(y);
        }
        let xi = self.inv(x, ops);
        let c = self.mul(rhs, self.sq(xi, ops), ops);
        if self.trace4_f2(c) != 0 {
            return None;
        }
        let m = 4 * self.f.k;
        let mut z = Fe4::ZERO;
        let mut cur = c;
        let mut cp = c;
        let mut wt = self.sq(self.w4, ops);
        for _ in 0..(m - 1) {
            z = self.add(z, self.mul(cur, wt, ops));
            cp = self.sq(cp, ops);
            cur = self.add(cur, cp);
            wt = self.sq(wt, ops);
        }
        let y = self.mul(x, z, ops);
        debug_assert_eq!(self.add(self.sq(y, ops), self.mul(x, y, ops)), rhs);
        Some(y)
    }

    pub fn to_u64(&self, a: Fe4) -> u64 {
        let k = self.f.k;
        (a.0[0] as u64)
            | ((a.0[1] as u64) << k)
            | ((a.0[2] as u64) << (2 * k))
            | ((a.0[3] as u64) << (3 * k))
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum Pt4 {
    Inf,
    Aff(Fe4, Fe4),
}

#[derive(Clone, Debug)]
pub struct Curve4 {
    pub ext: Ext4,
    pub a2: Fe4,
    pub a6: Fe4,
}

impl Curve4 {
    pub fn is_on_curve(&self, p: Pt4) -> bool {
        let mut ops = 0u64;
        match p {
            Pt4::Inf => true,
            Pt4::Aff(x, y) => {
                let lhs = self.ext.add(self.ext.sq(y, &mut ops), self.ext.mul(x, y, &mut ops));
                let x2 = self.ext.sq(x, &mut ops);
                let x3 = self.ext.mul(x2, x, &mut ops);
                let rhs = self.ext.add(
                    self.ext.add(x3, self.ext.mul(self.a2, x2, &mut ops)),
                    self.a6,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, p: Pt4) -> Pt4 {
        match p {
            Pt4::Inf => Pt4::Inf,
            Pt4::Aff(x, y) => Pt4::Aff(x, self.ext.add(x, y)),
        }
    }

    pub fn add(&self, p: Pt4, q: Pt4, ops: &mut u64) -> Pt4 {
        match (p, q) {
            (Pt4::Inf, r) | (r, Pt4::Inf) => r,
            (Pt4::Aff(x1, y1), Pt4::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || x1 == Fe4::ZERO {
                        return Pt4::Inf;
                    }
                    let lam = self.ext.add(x1, self.ext.mul(y1, self.ext.inv(x1, ops), ops));
                    let x3 = self
                        .ext
                        .add(self.ext.add(self.ext.sq(lam, ops), lam), self.a2);
                    let y3 = self.ext.add(
                        self.ext.sq(x1, ops),
                        self.ext.mul(self.ext.add(lam, Fe4::ONE), x3, ops),
                    );
                    Pt4::Aff(x3, y3)
                } else {
                    let dx = self.ext.add(x1, x2);
                    let dy = self.ext.add(y1, y2);
                    let lam = self.ext.mul(dy, self.ext.inv(dx, ops), ops);
                    let x3 = self.ext.add(
                        self.ext.add(self.ext.sq(lam, ops), lam),
                        self.ext.add(dx, self.a2),
                    );
                    let y3 = self.ext.add(
                        self.ext.mul(lam, self.ext.add(x1, x3), ops),
                        self.ext.add(x3, y1),
                    );
                    Pt4::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Pt4, ops: &mut u64) -> Pt4 {
        let mut acc = Pt4::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            base = self.add(base, base, ops);
            k >>= 1;
        }
        acc
    }

    pub fn lift_x(&self, x: Fe4, ops: &mut u64) -> Option<Pt4> {
        let x2 = self.ext.sq(x, ops);
        let x3 = self.ext.mul(x2, x, ops);
        let rhs = self
            .ext
            .add(self.ext.add(x3, self.ext.mul(self.a2, x2, ops)), self.a6);
        self.ext.solve_y2_xy(x, rhs, ops).map(|y| Pt4::Aff(x, y))
    }

    pub fn count_points(&self, rng: &mut SplitMix64) -> u64 {
        let bits = 4 * self.ext.f.k;
        let q_full = 1u64 << bits;
        let h_bound = (2.0 * (q_full as f64).sqrt()).ceil() as u64 + 2;
        let mut ops = 0u64;
        let step = ((2 * h_bound) as f64).sqrt().ceil() as u64 + 1;
        for _ in 0..64 {
            let x = Fe4([
                rng.gen_range(self.ext.f.q as u64) as u16,
                rng.gen_range(self.ext.f.q as u64) as u16,
                rng.gen_range(self.ext.f.q as u64) as u16,
                rng.gen_range(self.ext.f.q as u64) as u16,
            ]);
            if x == Fe4::ZERO {
                continue;
            }
            let Some(p) = self.lift_x(x, &mut ops) else {
                continue;
            };
            let mut baby: HashMap<Pt4, u64> = HashMap::with_capacity(step as usize);
            let mut cur = Pt4::Inf;
            for j in 0..step {
                baby.entry(cur).or_insert(j);
                cur = self.add(cur, p, &mut ops);
            }
            let giant_step = cur;
            let lo = (q_full + 1).saturating_sub(h_bound);
            let hi = q_full + 1 + h_bound;
            let mut cands = Vec::new();
            let mut g_pt = self.scalar_mul(lo, p, &mut ops);
            let max_i = (hi - lo) / step + 2;
            for i in 0..=max_i {
                let base_n = lo + i * step;
                if base_n > hi + step {
                    break;
                }
                if let Some(&j) = baby.get(&self.neg(g_pt)) {
                    let n = base_n + j;
                    if n >= lo && n <= hi {
                        cands.push(n);
                    }
                }
                if let Some(&j) = baby.get(&g_pt) {
                    if base_n >= j {
                        let n = base_n - j;
                        if n >= lo && n <= hi {
                            cands.push(n);
                        }
                    }
                }
                g_pt = self.add(g_pt, giant_step, &mut ops);
            }
            cands.sort_unstable();
            cands.dedup();
            let mut valid = Vec::new();
            for &n in &cands {
                if !n.is_multiple_of(2) {
                    continue;
                }
                let mut ok = true;
                let mut checked = 0;
                for _ in 0..32 {
                    let rx = Fe4([
                        rng.gen_range(self.ext.f.q as u64) as u16,
                        rng.gen_range(self.ext.f.q as u64) as u16,
                        rng.gen_range(self.ext.f.q as u64) as u16,
                        rng.gen_range(self.ext.f.q as u64) as u16,
                    ]);
                    if let Some(rp) = self.lift_x(rx, &mut ops) {
                        if self.scalar_mul(n, rp, &mut ops) != Pt4::Inf {
                            ok = false;
                            break;
                        }
                        checked += 1;
                        if checked >= 6 {
                            break;
                        }
                    }
                }
                if ok {
                    valid.push(n);
                }
            }
            if valid.len() == 1 {
                return valid[0];
            }
        }
        panic!("Curve4 count_points failed");
    }
}

/// Exact binary S_3(X1, X2, z) = e2^2 + e1^2*z^2 + e2*z + a6 = 0 Weil descent
/// over the quadratic layer F_{2^{4k}} / F_{2^{2k}} (n = 2 layer).
pub fn solve_s3_n2_layer(curve: &Curve4, z: Fe4, ops: &mut u64) -> Vec<[Fe2; 2]> {
    let e = &curve.ext;
    let z2 = e.sq(z, ops);
    let (z0, z1) = z.split_fe2();
    let (z2_0, z2_1) = z2.split_fe2();
    let (a0, a1) = curve.a6.split_fe2();
    // Two equations over F_{2^{2k}} for (u1 = e1^2, u2 = e2):
    //   v^0: u2^2 + z2_0*u1 + z0*u2 + a0 = 0
    //   v^1:        z2_1*u1 + z1*u2 + a1 = 0
    if z2_1 == Fe2::ZERO {
        return Vec::new();
    }
    let inv_z21 = e.inv2(z2_1, ops);
    // u1 = (z1*u2 + a1) / z2_1
    // Substitute into v^0: u2^2 + (z0 + z2_0*z1/z2_1)*u2 + (a0 + z2_0*a1/z2_1) = 0
    let ratio = e.mul2(z2_0, inv_z21, ops);
    let qb = e.add2(z0, e.mul2(ratio, z1, ops));
    let qc = e.add2(a0, e.mul2(ratio, a1, ops));
    let Some((u2_a, u2_b)) = e.solve_quad2(qb, qc, ops) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for u2 in [u2_a, u2_b] {
        let u1 = e.mul2(e.add2(e.mul2(z1, u2, ops), a1), inv_z21, ops);
        let e1 = e.sqrt2(u1, ops);
        if let Some((x1, x2)) = e.solve_quad2(e1, u2, ops) {
            let pair = if (x1.0[0], x1.0[1]) <= (x2.0[0], x2.0[1]) {
                [x1, x2]
            } else {
                [x2, x1]
            };
            if !out.contains(&pair) {
                out.push(pair);
            }
        }
    }
    out
}

/// Exact binary S_4(u1, u2, u3; z, a6) = 0 2x2-Cramer Weil descent on F_{2^{4k}} / F_{2^k}
/// (4 equations over F_{2^k} in 3 unknowns -> 2 linear equations in (u1, u2) -> deg <= 10 poly in u3).
pub fn solve_s4_weil_n4_cramer(curve: &Curve4, z: Fe4, ops: &mut u64) -> (usize, Vec<[u16; 3]>) {
    let e = &curve.ext;
    let f = &e.f;
    let a6 = curve.a6;

    let a6_2 = e.sq(a6, ops);
    let z2 = e.sq(z, ops);
    let z3 = e.mul(z2, z, ops);
    let z4 = e.sq(z2, ops);
    let za6 = e.mul(z, a6, ops);
    let z2a6 = e.mul(z2, a6, ops);
    let z3a6 = e.mul(z3, a6, ops);
    let z4a6_2 = e.mul(z4, a6_2, ops);
    let z4_a6 = e.add(z4, a6);

    let mut pu1: [Vec<u16>; 4] = Default::default();
    let mut pu2: [Vec<u16>; 4] = Default::default();
    let mut p0: [Vec<u16>; 4] = Default::default();
    for j in 0..4 {
        pu1[j] = vec![0, za6.0[j], z2.0[j]];
        Gf2k::poly_trim(&mut pu1[j]);
        pu2[j] = vec![z2a6.0[j], z3.0[j]];
        Gf2k::poly_trim(&mut pu2[j]);
        p0[j] = vec![
            z4a6_2.0[j],
            z3a6.0[j],
            z4_a6.0[j],
            z.0[j],
            if j == 0 { 1 } else { 0 },
        ];
        Gf2k::poly_trim(&mut p0[j]);
    }

    // 4x6 augmented matrix [a6^2, z^4 | I_4]
    let mut mat = [[0u16; 6]; 4];
    for j in 0..4 {
        mat[j][0] = a6_2.0[j];
        mat[j][1] = z4.0[j];
        mat[j][2 + j] = 1;
    }
    for (row, col) in (0..2).enumerate() {
        let mut piv = None;
        for (r, mr) in mat.iter().enumerate().skip(row) {
            if mr[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(p) = piv else {
            return (0, Vec::new());
        };
        mat.swap(row, p);
        let inv = f.inv(mat[row][col], ops);
        for v in &mut mat[row] {
            *v = f.mul(*v, inv, ops);
        }
        let piv_vals = mat[row];
        for (r, mr) in mat.iter_mut().enumerate() {
            if r != row && mr[col] != 0 {
                let fac = mr[col];
                for (dst, &src) in mr.iter_mut().zip(piv_vals.iter()) {
                    *dst ^= f.mul(fac, src, ops);
                }
            }
        }
    }

    let comb = |weights: &[u16], polys: &[Vec<u16>; 4], ops: &mut u64| -> Vec<u16> {
        let mut acc = Vec::new();
        for j in 0..4 {
            if weights[j] != 0 {
                let sc = f.poly_scale(&polys[j], weights[j], ops);
                acc = Gf2k::poly_add(&acc, &sc);
            }
        }
        acc
    };

    // mat[0]: L_sq1 (u1^2 + ... = 0), mat[1]: L_sq2 (u2^2 + ... = 0)
    // mat[2]: L_lin1 (m11*u1 + m12*u2 + r1 = 0), mat[3]: L_lin2 (m21*u1 + m22*u2 + r2 = 0)
    let b1 = comb(&mat[0][2..6], &pu1, ops);
    let b2 = comb(&mat[0][2..6], &pu2, ops);
    let b0 = comb(&mat[0][2..6], &p0, ops);
    let g1 = comb(&mat[1][2..6], &pu1, ops);
    let g2 = comb(&mat[1][2..6], &pu2, ops);
    let g0 = comb(&mat[1][2..6], &p0, ops);

    let m11 = comb(&mat[2][2..6], &pu1, ops);
    let m12 = comb(&mat[2][2..6], &pu2, ops);
    let r1 = comb(&mat[2][2..6], &p0, ops);
    let m21 = comb(&mat[3][2..6], &pu1, ops);
    let m22 = comb(&mat[3][2..6], &pu2, ops);
    let r2 = comb(&mat[3][2..6], &p0, ops);

    // 2x2 Cramer in GF(2^k)[u3]: det = m11*m22 + m12*m21, n1 = r1*m22 + m12*r2, n2 = m11*r2 + r1*m21
    let det = Gf2k::poly_add(&f.poly_mul(&m11, &m22, ops), &f.poly_mul(&m12, &m21, ops));
    if det.is_empty() {
        return (0, Vec::new());
    }
    let n1 = Gf2k::poly_add(&f.poly_mul(&r1, &m22, ops), &f.poly_mul(&m12, &r2, ops));
    let n2 = Gf2k::poly_add(&f.poly_mul(&m11, &r2, ops), &f.poly_mul(&r1, &m21, ops));

    // Substitute u1 = n1/det, u2 = n2/det into L_sq1 (multiply by det^2):
    //   n1^2 + b1*n1*det + b2*n2*det + b0*det^2 = 0
    let det2 = f.poly_mul(&det, &det, ops);
    let n1_2 = f.poly_mul(&n1, &n1, ops);
    let eq1 = Gf2k::poly_add(
        &Gf2k::poly_add(&n1_2, &f.poly_mul(&b1, &f.poly_mul(&n1, &det, ops), ops)),
        &Gf2k::poly_add(
            &f.poly_mul(&b2, &f.poly_mul(&n2, &det, ops), ops),
            &f.poly_mul(&b0, &det2, ops),
        ),
    );
    if eq1.is_empty() {
        return (0, Vec::new());
    }
    let poly_deg = eq1.len() - 1;
    let u3_roots = f.poly_roots(&eq1, ops);

    let mut triples = Vec::new();
    for u3 in u3_roots {
        let vd = f.poly_eval(&det, u3, ops);
        if vd == 0 {
            continue;
        }
        let inv_d = f.inv(vd, ops);
        let u1 = f.mul(f.poly_eval(&n1, u3, ops), inv_d, ops);
        let u2 = f.mul(f.poly_eval(&n2, u3, ops), inv_d, ops);
        // Verify L_sq2 also vanishes
        let v_l2 = f.sq(u2, ops)
            ^ f.mul(f.poly_eval(&g1, u3, ops), u1, ops)
            ^ f.mul(f.poly_eval(&g2, u3, ops), u2, ops)
            ^ f.poly_eval(&g0, u3, ops);
        if v_l2 != 0 {
            continue;
        }
        let e1 = f.sqrt(u1, ops);
        let e2 = f.sqrt(u2, ops);
        if let Some(xs) = f.split_cubic_in_gf2k(e1, e2, u3, ops) {
            if !triples.contains(&xs) {
                triples.push(xs);
            }
        }
    }
    (poly_deg, triples)
}

// ============================================================================
// 6. Exact Sparse Linear Solver mod r (Prime Subgroup Order)
// ============================================================================

/// Sparse relation: sum_{(col, coeff)} coeff * x_col - beta * k_secret == alpha (mod r).
#[derive(Clone, Debug)]
pub struct SparseRelation {
    pub terms: Vec<(usize, i64)>,
    pub alpha: u64,
    pub beta: u64,
}

/// Solve sparse linear system mod prime r to recover the last variable `k_secret`
/// (index `n_fb`) directly. Returns `(Some(k_rec), mod_r_ops)`.
pub fn solve_sparse_mod_r(
    n_fb: usize,
    relations: &[SparseRelation],
    r: u64,
) -> (Option<u64>, u64) {
    // Unknowns: 0..n_fb are factor-base logs, n_fb is k_secret.
    // Equation: sum c_j l_j + (-beta mod r) * k_secret == alpha (mod r)
    // Pivot columns 0..n_fb first so column n_fb is eliminated last!
    let n_vars = n_fb + 1;
    let mut rows: Vec<Vec<(usize, u64)>> = Vec::with_capacity(relations.len());
    let mut rhs: Vec<u64> = Vec::with_capacity(relations.len());
    let mut ops = 0u64;

    for rel in relations {
        let mut map: HashMap<usize, u64> = HashMap::new();
        for &(col, c) in &rel.terms {
            let cm = ((c as i128).rem_euclid(r as i128)) as u64;
            if cm != 0 {
                let entry = map.entry(col).or_insert(0);
                *entry = (*entry + cm) % r;
            }
        }
        let neg_beta = (r - (rel.beta % r)) % r;
        if neg_beta != 0 {
            let entry = map.entry(n_fb).or_insert(0);
            *entry = (*entry + neg_beta) % r;
        }
        let mut row: Vec<(usize, u64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
        row.sort_unstable_by_key(|&(c, _)| c);
        if !row.is_empty() {
            rows.push(row);
            rhs.push(rel.alpha % r);
        }
    }

    // Sparse Gaussian elimination pivoting on lowest column index first (0..n_fb, then n_fb)
    let mut pivot_row_for_col: Vec<Option<usize>> = vec![None; n_vars];
    let mut used = vec![false; rows.len()];

    for (col, piv_slot) in pivot_row_for_col.iter_mut().enumerate().take(n_vars) {
        // Choose sparsest unused row having nonzero entry in `col`
        let mut best: Option<(usize, usize)> = None;
        for (i, row) in rows.iter().enumerate() {
            if used[i] {
                continue;
            }
            if row.binary_search_by_key(&col, |&(c, _)| c).is_ok() {
                let len = row.len();
                if best.is_none_or(|(_, bl)| len < bl) {
                    best = Some((i, len));
                }
            }
        }
        let Some((piv, _)) = best else {
            continue;
        };
        used[piv] = true;
        *piv_slot = Some(piv);
        let pval = rows[piv]
            .iter()
            .find(|&&(c, _)| c == col)
            .map(|&(_, v)| v)
            .unwrap();
        let inv = mod_inv_u64(pval, r).unwrap();
        ops += 10;
        for &mut (_, ref mut v) in &mut rows[piv] {
            *v = ((*v as u128 * inv as u128) % r as u128) as u64;
            ops += 1;
        }
        rhs[piv] = ((rhs[piv] as u128 * inv as u128) % r as u128) as u64;
        ops += 1;

        let piv_row = rows[piv].clone();
        let piv_rhs = rhs[piv];

        // Eliminate `col` from all other unused rows
        for i in 0..rows.len() {
            if used[i] {
                continue;
            }
            let Ok(pos) = rows[i].binary_search_by_key(&col, |&(c, _)| c) else {
                continue;
            };
            let fac = rows[i][pos].1;
            let mut merged: Vec<(usize, u64)> = Vec::with_capacity(rows[i].len() + piv_row.len());
            let mut a = 0usize;
            let mut b = 0usize;
            while a < rows[i].len() && b < piv_row.len() {
                let ca = rows[i][a].0;
                let cb = piv_row[b].0;
                if ca < cb {
                    merged.push(rows[i][a]);
                    a += 1;
                } else if cb < ca {
                    let sub = ((fac as u128 * piv_row[b].1 as u128) % r as u128) as u64;
                    let v = (r - sub) % r;
                    if v != 0 {
                        merged.push((cb, v));
                    }
                    ops += 1;
                    b += 1;
                } else {
                    let sub = ((fac as u128 * piv_row[b].1 as u128) % r as u128) as u64;
                    let v = (rows[i][a].1 + r - sub) % r;
                    if v != 0 {
                        merged.push((ca, v));
                    }
                    ops += 1;
                    a += 1;
                    b += 1;
                }
            }
            while a < rows[i].len() {
                merged.push(rows[i][a]);
                a += 1;
            }
            while b < piv_row.len() {
                let sub = ((fac as u128 * piv_row[b].1 as u128) % r as u128) as u64;
                let v = (r - sub) % r;
                if v != 0 {
                    merged.push((piv_row[b].0, v));
                }
                ops += 1;
                b += 1;
            }
            rows[i] = merged;
            let sub_rhs = ((fac as u128 * piv_rhs as u128) % r as u128) as u64;
            rhs[i] = (rhs[i] + r - sub_rhs) % r;
            ops += 1;
        }
    }

    // If k_secret (col = n_fb) has a pivot row with ONLY col == n_fb, read it directly!
    if let Some(piv) = pivot_row_for_col[n_fb] {
        if rows[piv].len() == 1 && rows[piv][0].0 == n_fb {
            return (Some(rhs[piv] % r), ops);
        }
    }
    (None, ops)
}

// ============================================================================
// 7. Prime-Degree Binary Field GF(2^q) (q in {13, 17, 19}) & E(GF(2^q))
// ============================================================================

#[derive(Clone, Debug)]
pub struct Gf2q {
    pub q_deg: u32,
    pub mod_poly: u32,
    pub w_trace1: u32,
}

impl Gf2q {
    pub fn new(q_deg: u32) -> Self {
        let mod_poly = match q_deg {
            13 => (1 << 13) | (1 << 4) | (1 << 3) | (1 << 1) | 1,
            17 => (1 << 17) | (1 << 3) | 1,
            19 => (1 << 19) | (1 << 5) | (1 << 2) | (1 << 1) | 1,
            _ => panic!("unsupported prime binary degree q={q_deg}"),
        };
        let mut f = Self {
            q_deg,
            mod_poly,
            w_trace1: 1,
        };
        // For odd q, Tr(1) = q mod 2 = 1!
        assert_eq!(f.trace_f2(1), 1);
        f.w_trace1 = 1;
        f
    }

    #[inline]
    pub fn mul(&self, mut a: u32, mut b: u32, ops: &mut u64) -> u32 {
        *ops += 1;
        let top = 1u32 << self.q_deg;
        let mut res = 0u32;
        while b != 0 {
            if b & 1 == 1 {
                res ^= a;
            }
            a <<= 1;
            if a & top != 0 {
                a ^= self.mod_poly;
            }
            b >>= 1;
        }
        res
    }

    #[inline]
    pub fn sq(&self, a: u32, ops: &mut u64) -> u32 {
        self.mul(a, a, ops)
    }

    pub fn inv(&self, a: u32, ops: &mut u64) -> u32 {
        assert_ne!(a, 0);
        // Binary extended GCD over GF(2)[x]
        let mut u = a;
        let mut v = self.mod_poly;
        let mut g1 = 1u32;
        let mut g2 = 0u32;
        *ops += self.q_deg as u64;
        while u != 1 {
            let du = 31 - u.leading_zeros() as i32;
            let dv = 31 - v.leading_zeros() as i32;
            let mut j = du - dv;
            if j < 0 {
                std::mem::swap(&mut u, &mut v);
                std::mem::swap(&mut g1, &mut g2);
                j = -j;
            }
            u ^= v << (j as u32);
            g1 ^= g2 << (j as u32);
        }
        g1
    }

    pub fn trace_f2(&self, a: u32) -> u32 {
        let mut ops = 0u64;
        let mut x = a;
        let mut s = a;
        for _ in 1..self.q_deg {
            x = self.sq(x, &mut ops);
            s ^= x;
        }
        s & 1
    }

    pub fn solve_y2_xy(&self, x: u32, rhs: u32, ops: &mut u64) -> Option<u32> {
        if x == 0 {
            let mut y = rhs;
            for _ in 0..(self.q_deg - 1) {
                y = self.sq(y, ops);
            }
            return Some(y);
        }
        let xi = self.inv(x, ops);
        let c = self.mul(rhs, self.sq(xi, ops), ops);
        if self.trace_f2(c) != 0 {
            return None;
        }
        // Half-trace for odd q_deg: H(c) = sum_{i=0}^{(q-1)/2} c^(2^(2i))
        let mut z = c;
        let mut cur = c;
        for _ in 0..((self.q_deg - 1) / 2) {
            cur = self.sq(cur, ops);
            cur = self.sq(cur, ops);
            z ^= cur;
        }
        let y = self.mul(x, z, ops);
        debug_assert_eq!(self.sq(y, ops) ^ self.mul(x, y, ops), rhs);
        Some(y)
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum PtQ {
    Inf,
    Aff(u32, u32),
}

#[derive(Clone, Debug)]
pub struct CurveQ {
    pub f: Gf2q,
    pub a2: u32,
    pub a6: u32,
}

impl CurveQ {
    pub fn neg(&self, p: PtQ) -> PtQ {
        match p {
            PtQ::Inf => PtQ::Inf,
            PtQ::Aff(x, y) => PtQ::Aff(x, x ^ y),
        }
    }

    pub fn add(&self, p: PtQ, q: PtQ, ops: &mut u64) -> PtQ {
        match (p, q) {
            (PtQ::Inf, r) | (r, PtQ::Inf) => r,
            (PtQ::Aff(x1, y1), PtQ::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || x1 == 0 {
                        return PtQ::Inf;
                    }
                    let lam = x1 ^ self.f.mul(y1, self.f.inv(x1, ops), ops);
                    let x3 = self.f.sq(lam, ops) ^ lam ^ self.a2;
                    let y3 = self.f.sq(x1, ops) ^ self.f.mul(lam ^ 1, x3, ops);
                    PtQ::Aff(x3, y3)
                } else {
                    let dx = x1 ^ x2;
                    let dy = y1 ^ y2;
                    let lam = self.f.mul(dy, self.f.inv(dx, ops), ops);
                    let x3 = self.f.sq(lam, ops) ^ lam ^ dx ^ self.a2;
                    let y3 = self.f.mul(lam, x1 ^ x3, ops) ^ x3 ^ y1;
                    PtQ::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: PtQ, ops: &mut u64) -> PtQ {
        let mut acc = PtQ::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            base = self.add(base, base, ops);
            k >>= 1;
        }
        acc
    }

    pub fn lift_x(&self, x: u32, ops: &mut u64) -> Option<PtQ> {
        let x2 = self.f.sq(x, ops);
        let x3 = self.f.mul(x2, x, ops);
        let rhs = x3 ^ self.f.mul(self.a2, x2, ops) ^ self.a6;
        self.f.solve_y2_xy(x, rhs, ops).map(|y| PtQ::Aff(x, y))
    }

    pub fn count_points(&self, rng: &mut SplitMix64) -> u64 {
        let q_full = 1u64 << self.f.q_deg;
        let h_bound = (2.0 * (q_full as f64).sqrt()).ceil() as u64 + 2;
        let mut ops = 0u64;
        let step = ((2 * h_bound) as f64).sqrt().ceil() as u64 + 1;
        for _ in 0..64 {
            let x = (rng.gen_range(q_full - 1) + 1) as u32;
            let Some(p) = self.lift_x(x, &mut ops) else {
                continue;
            };
            let mut baby: HashMap<PtQ, u64> = HashMap::with_capacity(step as usize);
            let mut cur = PtQ::Inf;
            for j in 0..step {
                baby.entry(cur).or_insert(j);
                cur = self.add(cur, p, &mut ops);
            }
            let giant_step = cur;
            let lo = (q_full + 1).saturating_sub(h_bound);
            let hi = q_full + 1 + h_bound;
            let mut cands = Vec::new();
            let mut g_pt = self.scalar_mul(lo, p, &mut ops);
            let max_i = (hi - lo) / step + 2;
            for i in 0..=max_i {
                let base_n = lo + i * step;
                if base_n > hi + step {
                    break;
                }
                if let Some(&j) = baby.get(&self.neg(g_pt)) {
                    let n = base_n + j;
                    if n >= lo && n <= hi {
                        cands.push(n);
                    }
                }
                if let Some(&j) = baby.get(&g_pt) {
                    if base_n >= j {
                        let n = base_n - j;
                        if n >= lo && n <= hi {
                            cands.push(n);
                        }
                    }
                }
                g_pt = self.add(g_pt, giant_step, &mut ops);
            }
            cands.sort_unstable();
            cands.dedup();
            let mut valid = Vec::new();
            for &n in &cands {
                if !n.is_multiple_of(2) {
                    continue;
                }
                let mut ok = true;
                let mut checked = 0;
                for _ in 0..32 {
                    let rx = (rng.gen_range(q_full - 1) + 1) as u32;
                    if let Some(rp) = self.lift_x(rx, &mut ops) {
                        if self.scalar_mul(n, rp, &mut ops) != PtQ::Inf {
                            ok = false;
                            break;
                        }
                        checked += 1;
                        if checked >= 6 {
                            break;
                        }
                    }
                }
                if ok {
                    valid.push(n);
                }
            }
            if valid.len() == 1 {
                return valid[0];
            }
        }
        panic!("CurveQ count_points failed");
    }
}

// ============================================================================
// 8. Prime-Field E(F_p) (n = 1) Arithmetic, Point Counting & S_3 Verification
// ============================================================================

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum PtP {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct CurveP {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl CurveP {
    #[inline]
    pub fn add_mod(&self, x: u64, y: u64) -> u64 {
        let s = x + y;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline]
    pub fn sub_mod(&self, x: u64, y: u64) -> u64 {
        if x >= y { x - y } else { x + self.p - y }
    }

    #[inline]
    pub fn mul_mod(&self, x: u64, y: u64, ops: &mut u64) -> u64 {
        *ops += 1;
        ((x as u128 * y as u128) % self.p as u128) as u64
    }

    #[inline]
    pub fn inv_mod(&self, x: u64, ops: &mut u64) -> u64 {
        *ops += 30;
        mod_inv_u64(x, self.p).expect("nonzero F_p inverse")
    }

    pub fn sqrt_mod(&self, n: u64) -> Option<u64> {
        let p = self.p;
        let n = n % p;
        if n == 0 {
            return Some(0);
        }
        if mod_pow_u128(n as u128, ((p - 1) / 2) as u128, p as u128) != 1 {
            return None;
        }
        if p % 4 == 3 {
            return Some(mod_pow_u128(n as u128, ((p + 1) / 4) as u128, p as u128) as u64);
        }
        // Tonelli-Shanks
        let mut q = p - 1;
        let mut s = 0u32;
        while q & 1 == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while mod_pow_u128(z as u128, ((p - 1) / 2) as u128, p as u128) != (p - 1) as u128 {
            z += 1;
        }
        let mut m = s;
        let mut c = mod_pow_u128(z as u128, q as u128, p as u128);
        let mut t = mod_pow_u128(n as u128, q as u128, p as u128);
        let mut r = mod_pow_u128(n as u128, q.div_ceil(2) as u128, p as u128);
        let pu = p as u128;
        while t != 1 {
            let mut i = 1u32;
            let mut tt = (t * t) % pu;
            while tt != 1 {
                tt = (tt * tt) % pu;
                i += 1;
            }
            let b_val = mod_pow_u128(c, 1u128 << (m - i - 1), pu);
            m = i;
            c = (b_val * b_val) % pu;
            t = (t * c) % pu;
            r = (r * b_val) % pu;
        }
        Some(r as u64)
    }

    pub fn lift_x(&self, x: u64) -> Option<PtP> {
        let mut ops = 0u64;
        let x2 = self.mul_mod(x, x, &mut ops);
        let x3 = self.mul_mod(x2, x, &mut ops);
        let rhs = self.add_mod(self.add_mod(x3, self.mul_mod(self.a, x, &mut ops)), self.b);
        self.sqrt_mod(rhs).map(|y| PtP::Aff(x, y))
    }

    pub fn neg(&self, pt: PtP) -> PtP {
        match pt {
            PtP::Inf => PtP::Inf,
            PtP::Aff(x, y) => PtP::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: PtP, p2: PtP, ops: &mut u64) -> PtP {
        match (p1, p2) {
            (PtP::Inf, r) | (r, PtP::Inf) => r,
            (PtP::Aff(x1, y1), PtP::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.add_mod(y1, y2) == 0 {
                        return PtP::Inf;
                    }
                    let x1_2 = self.mul_mod(x1, x1, ops);
                    let num = self.add_mod(self.mul_mod(3, x1_2, ops), self.a);
                    let den = self.add_mod(y1, y1);
                    let lam = self.mul_mod(num, self.inv_mod(den, ops), ops);
                    let x3 = self.sub_mod(self.mul_mod(lam, lam, ops), self.add_mod(x1, x1));
                    let y3 = self.sub_mod(self.mul_mod(lam, self.sub_mod(x1, x3), ops), y1);
                    PtP::Aff(x3, y3)
                } else {
                    let dx = self.sub_mod(x2, x1);
                    let dy = self.sub_mod(y2, y1);
                    let lam = self.mul_mod(dy, self.inv_mod(dx, ops), ops);
                    let x3 = self.sub_mod(self.mul_mod(lam, lam, ops), self.add_mod(x1, x2));
                    let y3 = self.sub_mod(self.mul_mod(lam, self.sub_mod(x1, x3), ops), y1);
                    PtP::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: PtP, ops: &mut u64) -> PtP {
        let mut acc = PtP::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            base = self.add(base, base, ops);
            k >>= 1;
        }
        acc
    }

    /// Exact prime-field Semaev S_3(x1, x2, x3) mod p.
    pub fn eval_s3_fp(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let mut ops = 0u64;
        let s12 = self.sub_mod(x1, x2);
        let s12_2 = self.mul_mod(s12, s12, &mut ops);
        let x3_2 = self.mul_mod(x3, x3, &mut ops);
        let t1 = self.mul_mod(s12_2, x3_2, &mut ops);
        let x1x2 = self.mul_mod(x1, x2, &mut ops);
        let sum12 = self.add_mod(x1, x2);
        let inner = self.add_mod(
            self.mul_mod(sum12, self.add_mod(x1x2, self.a), &mut ops),
            self.add_mod(self.b, self.b),
        );
        let t2 = self.mul_mod(self.add_mod(inner, inner), x3, &mut ops);
        let diff_a = self.sub_mod(x1x2, self.a);
        let c1 = self.mul_mod(diff_a, diff_a, &mut ops);
        let four_b = self.mul_mod(4, self.b, &mut ops);
        let c2 = self.mul_mod(four_b, sum12, &mut ops);
        let t3 = self.sub_mod(c1, c2);
        self.add_mod(self.sub_mod(t1, t2), t3)
    }

    pub fn count_points(&self, rng: &mut SplitMix64) -> u64 {
        let p = self.p;
        let h_bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
        let step = ((2 * h_bound) as f64).sqrt().ceil() as u64 + 1;
        let mut ops = 0u64;
        for _ in 0..64 {
            let x = rng.gen_range(p);
            let Some(pt) = self.lift_x(x) else {
                continue;
            };
            let mut baby: HashMap<PtP, u64> = HashMap::with_capacity(step as usize);
            let mut cur = PtP::Inf;
            for j in 0..step {
                baby.entry(cur).or_insert(j);
                cur = self.add(cur, pt, &mut ops);
            }
            let giant_step = cur;
            let lo = (p + 1).saturating_sub(h_bound);
            let hi = p + 1 + h_bound;
            let mut cands = Vec::new();
            let mut g_pt = self.scalar_mul(lo, pt, &mut ops);
            let max_i = (hi - lo) / step + 2;
            for i in 0..=max_i {
                let base_n = lo + i * step;
                if base_n > hi + step {
                    break;
                }
                if let Some(&j) = baby.get(&self.neg(g_pt)) {
                    let n = base_n + j;
                    if n >= lo && n <= hi {
                        cands.push(n);
                    }
                }
                if let Some(&j) = baby.get(&g_pt) {
                    if base_n >= j {
                        let n = base_n - j;
                        if n >= lo && n <= hi {
                            cands.push(n);
                        }
                    }
                }
                g_pt = self.add(g_pt, giant_step, &mut ops);
            }
            cands.sort_unstable();
            cands.dedup();
            let mut valid = Vec::new();
            for &n in &cands {
                let mut ok = true;
                let mut checked = 0;
                for _ in 0..32 {
                    let rx = rng.gen_range(p);
                    if let Some(rp) = self.lift_x(rx) {
                        if self.scalar_mul(n, rp, &mut ops) != PtP::Inf {
                            ok = false;
                            break;
                        }
                        checked += 1;
                        if checked >= 6 {
                            break;
                        }
                    }
                }
                if ok {
                    valid.push(n);
                }
            }
            if valid.len() == 1 {
                return valid[0];
            }
        }
        panic!("CurveP count_points failed");
    }
}

// ============================================================================
// 9. Generic Cold W = 16 Teske Pollard Rho (Brent Cycle Detection)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub field_ops: u64,
    pub restarts: u32,
}

pub fn pollard_rho_w16<P, FAdd, FMul, FHash>(
    g: P,
    q: P,
    order_r: u64,
    seed: u64,
    add_fn: FAdd,
    mul_fn: FMul,
    hash_fn: FHash,
) -> RhoResult
where
    P: Copy + Eq,
    FAdd: Fn(P, P, &mut u64) -> P,
    FMul: Fn(u64, P, &mut u64) -> P,
    FHash: Fn(P) -> usize,
{
    let mut rng = SplitMix64::new(seed);
    let mut ops = 0u64;
    let mut total_steps = 0u64;

    for restart in 0..32u32 {
        // Build W = 16 Teske adding-walk table via O(1) small-scalar additive chain (zero O(log r) setup bias)
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        let mut step_p = Vec::with_capacity(16);
        let mut cur_a = (rng.gen_range(7) + 1) % order_r;
        let mut cur_b = (rng.gen_range(7) + 1) % order_r;
        let mut cur_p = add_fn(mul_fn(cur_a, g, &mut ops), mul_fn(cur_b, q, &mut ops), &mut ops);
        let mut ba = (rng.gen_range(7) + 2) % order_r;
        let mut bb = (rng.gen_range(7) + 2) % order_r;
        let mut base_p = add_fn(mul_fn(ba, g, &mut ops), mul_fn(bb, q, &mut ops), &mut ops);
        for w in 0..16 {
            if w % 2 == 0 {
                cur_p = add_fn(cur_p, base_p, &mut ops);
                cur_a = (cur_a + ba) % order_r;
                cur_b = (cur_b + bb) % order_r;
            } else {
                base_p = add_fn(base_p, cur_p, &mut ops);
                ba = (ba + cur_a) % order_r;
                bb = (bb + cur_b) % order_r;
                cur_p = add_fn(cur_p, q, &mut ops);
                cur_b = (cur_b + 1) % order_r;
            }
            step_a[w] = cur_a;
            step_b[w] = cur_b;
            step_p.push(cur_p);
        }

        let s_idx = (rng.next_u64() as usize) & 15;
        let mut x = step_p[s_idx];
        let mut xa = step_a[s_idx];
        let mut xb = step_b[s_idx];

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = x;
        let mut ta = xa;
        let mut tb = xb;

        let max_steps = ((order_r as f64).sqrt() * 25.0).max(500.0) as u64;
        for _ in 0..max_steps {
            let idx = hash_fn(x) & 15;
            x = add_fn(x, step_p[idx], &mut ops);
            xa = (xa + step_a[idx]) % order_r;
            xb = (xb + step_b[idx]) % order_r;
            total_steps += 1;

            if x == tort {
                let db = (xb + order_r - tb) % order_r;
                if db != 0 {
                    let da = (ta + order_r - xa) % order_r;
                    if let Some(inv_db) = mod_inv_u64(db, order_r) {
                        let k_rec = ((da as u128 * inv_db as u128) % order_r as u128) as u64;
                        let mut vops = 0u64;
                        let verified = mul_fn(k_rec, g, &mut vops) == q;
                        if verified {
                            return RhoResult {
                                recovered_k: k_rec,
                                verified: true,
                                steps: total_steps,
                                field_ops: ops,
                                restarts: restart,
                            };
                        }
                    }
                }
                break;
            }
            if lam == power {
                tort = x;
                ta = xa;
                tb = xb;
                power <<= 1;
                lam = 0;
            }
            lam += 1;
        }
    }
    RhoResult {
        recovered_k: 0,
        verified: false,
        steps: total_steps,
        field_ops: ops,
        restarts: 32,
    }
}

// ============================================================================
// 10. Panel 1 — Live n = 3 & n = 4 Composite Binary Weil-Descent Solvers
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1N3Row {
    pub index: usize,
    pub k: u32,
    pub bits: u32,
    pub group_order: u64,
    pub cofactor: u64,
    pub subgroup_r: u64,
    pub fb_size: usize,
    pub relations_collected: usize,
    pub relations_verified: usize,
    pub s4_trials: u64,
    pub max_res_deg: usize,
    pub ic_rel_ops: u64,
    pub ic_la_ops: u64,
    pub ic_total_ops: u64,
    pub ic_verified: bool,
    pub rho_mean_steps: f64,
    pub rho_mean_ops: f64,
    pub rho_verified_count: usize,
    pub rho_total_count: usize,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel1_n3_curve(
    idx: usize,
    k: u32,
    extra_margin: usize,
    rho_targets: usize,
    rng_curve: &mut SplitMix64,
    rng_target: &mut SplitMix64,
    rng_rel: &mut SplitMix64,
    rng_rho: &mut SplitMix64,
) -> Panel1N3Row {
    let ext = Ext3::new(k);
    // Find ordinary curve over F_{2^{3k}} (a6 not in F_{2^k}) with #E = h*r, h in {2, 4}, r prime
    let mut ops_tmp = 0u64;
    let (curve, group_order, cofactor, r) = loop {
        let a2 = Fe3([
            rng_curve.gen_range(ext.f.q as u64) as u16,
            rng_curve.gen_range(ext.f.q as u64) as u16,
            rng_curve.gen_range(ext.f.q as u64) as u16,
        ]);
        let a6 = Fe3([
            rng_curve.gen_range(ext.f.q as u64) as u16,
            (rng_curve.gen_range((ext.f.q - 1) as u64) as u16) + 1,
            rng_curve.gen_range(ext.f.q as u64) as u16,
        ]);
        let c = Curve3 {
            ext: ext.clone(),
            a2,
            a6,
        };
        let n = c.count_points(rng_curve);
        let mut found = None;
        for h in [2u64, 4u64] {
            if n.is_multiple_of(h) && is_prime_u64(n / h) {
                found = Some((h, n / h));
                break;
            }
        }
        if let Some((h, r_val)) = found {
            // Ensure enough subfield factor-base points (>= q/4)
            let mut fb_cnt = 0usize;
            for x in 1..(ext.f.q as u16) {
                if c.lift_x(Fe3::from_base(x), &mut ops_tmp).is_some() {
                    fb_cnt += 1;
                }
            }
            if fb_cnt >= (ext.f.q / 4).max(4) {
                break (c, n, h, r_val);
            }
        }
    };

    // Build exact subfield factor base B = {P in E(F_{2^{3k}}) : x(P) in F_{2^k} \ {0}}
    let mut fb_pts: Vec<Pt3> = Vec::new();
    let mut fb_idx: HashMap<u16, usize> = HashMap::new();
    for x in 1..(curve.ext.f.q as u16) {
        if let Some(p) = curve.lift_x(Fe3::from_base(x), &mut ops_tmp) {
            assert!(curve.is_on_curve(p));
            fb_idx.insert(x, fb_pts.len());
            fb_pts.push(p);
        }
    }
    let fb_size = fb_pts.len();

    // Generator G of exact prime order r
    let g_pt = loop {
        let rx = Fe3([
            rng_target.gen_range(curve.ext.f.q as u64) as u16,
            rng_target.gen_range(curve.ext.f.q as u64) as u16,
            rng_target.gen_range(curve.ext.f.q as u64) as u16,
        ]);
        if let Some(p) = curve.lift_x(rx, &mut ops_tmp) {
            let cand = curve.scalar_mul(cofactor, p, &mut ops_tmp);
            if cand != Pt3::Inf && curve.scalar_mul(r, cand, &mut ops_tmp) == Pt3::Inf {
                break cand;
            }
        }
    };
    let k_secret = rng_target.gen_range(r - 2) + 2;
    let q_pt = curve.scalar_mul(k_secret, g_pt, &mut ops_tmp);

    // Collect exact S_4 Sylvester-resultant Weil-descended relations until k_rec is uniquely solved
    let mut relations: Vec<SparseRelation> = Vec::new();
    let mut rel_verified = 0usize;
    let mut s4_trials = 0u64;
    let mut max_res_deg = 0usize;
    let mut rel_ops = 0u64;
    let mut la_ops = 0u64;
    let mut target_rels = fb_size + extra_margin;
    let mut seen_r: HashSet<Fe3> = HashSet::new();

    // Incremental 1-EC-add random walk for R = [alpha]G + [beta]Q (standard IC relation walk)
    let mut step_a = [0u64; 8];
    let mut step_b = [0u64; 8];
    let mut step_p = [Pt3::Inf; 8];
    for w in 0..8 {
        let a = rng_rel.gen_range(r - 1) + 1;
        let b = rng_rel.gen_range(r - 1) + 1;
        step_a[w] = a;
        step_b[w] = b;
        let pa = curve.scalar_mul(a, g_pt, &mut rel_ops);
        let pb = curve.scalar_mul(b, q_pt, &mut rel_ops);
        step_p[w] = curve.add(pa, pb, &mut rel_ops);
    }
    let mut alpha = step_a[0];
    let mut beta = step_b[0];
    let mut r_pt = step_p[0];

    let ic_k_rec = loop {
        while relations.len() < target_rels {
            let w = (rng_rel.next_u64() as usize) & 7;
            r_pt = curve.add(r_pt, step_p[w], &mut rel_ops);
            alpha = (alpha + step_a[w]) % r;
            beta = (beta + step_b[w]) % r;
            let Pt3::Aff(xr, _) = r_pt else {
                continue;
            };
            if !seen_r.insert(xr) {
                continue;
            }
            s4_trials += 1;
            let (deg, triples) = solve_s4_weil_n3(&curve, xr, &mut rel_ops);
            if deg > max_res_deg {
                max_res_deg = deg;
            }
            'trip: for [x1, x2, x3] in triples {
                let (Some(&i1), Some(&i2), Some(&i3)) =
                    (fb_idx.get(&x1), fb_idx.get(&x2), fb_idx.get(&x3))
                else {
                    continue;
                };
                let p1 = fb_pts[i1];
                let p2 = fb_pts[i2];
                let p3 = fb_pts[i3];
                let p1n = curve.neg(p1);
                let p2n = curve.neg(p2);
                let p3n = curve.neg(p3);
                // Check all 8 sign patterns for exact +-P1 +-P2 +-P3 == R (or -R)
                for (s1, q1) in [(1i64, p1), (-1i64, p1n)] {
                    for (s2, q2) in [(1i64, p2), (-1i64, p2n)] {
                        let s12 = curve.add(q1, q2, &mut rel_ops);
                        for (s3, q3) in [(1i64, p3), (-1i64, p3n)] {
                            let sum = curve.add(s12, q3, &mut rel_ops);
                            if sum == r_pt {
                                rel_verified += 1;
                                relations.push(SparseRelation {
                                    terms: vec![(i1, s1), (i2, s2), (i3, s3)],
                                    alpha,
                                    beta,
                                });
                                break 'trip;
                            }
                            if sum == curve.neg(r_pt) {
                                rel_verified += 1;
                                relations.push(SparseRelation {
                                    terms: vec![(i1, -s1), (i2, -s2), (i3, -s3)],
                                    alpha,
                                    beta,
                                });
                                break 'trip;
                            }
                        }
                    }
                }
            }
        }
        let (sol, l_ops) = solve_sparse_mod_r(fb_size, &relations, r);
        la_ops += l_ops;
        if let Some(k_rec) = sol {
            break k_rec;
        }
        target_rels += 4;
    };

    let ic_verified = curve.scalar_mul(ic_k_rec, g_pt, &mut ops_tmp) == q_pt;
    assert!(ic_verified, "Panel 1 n=3 curve {idx} failed [k_rec]G == Q");

    // Matched cold W = 16 Pollard rho (rho_targets deterministic targets per curve)
    let mut rho_steps_sum = 0.0;
    let mut rho_ops_sum = 0.0;
    let mut rho_verified = 0usize;
    for t in 0..rho_targets {
        let kt = if t == 0 {
            k_secret
        } else {
            rng_target.gen_range(r - 2) + 2
        };
        let qt = curve.scalar_mul(kt, g_pt, &mut ops_tmp);
        let seed = rng_rho.next_u64();
        let res = pollard_rho_w16(
            g_pt,
            qt,
            r,
            seed,
            |a, b, o| curve.add(a, b, o),
            |s, p, o| curve.scalar_mul(s, p, o),
            |p| match p {
                Pt3::Inf => 0,
                Pt3::Aff(x, _) => curve.ext.to_u64(x) as usize,
            },
        );
        if res.verified {
            rho_verified += 1;
        }
        rho_steps_sum += res.steps as f64;
        rho_ops_sum += res.field_ops as f64;
    }

    Panel1N3Row {
        index: idx,
        k,
        bits: 3 * k,
        group_order,
        cofactor,
        subgroup_r: r,
        fb_size,
        relations_collected: relations.len(),
        relations_verified: rel_verified,
        s4_trials,
        max_res_deg,
        ic_rel_ops: rel_ops,
        ic_la_ops: la_ops,
        ic_total_ops: rel_ops + la_ops,
        ic_verified,
        rho_mean_steps: rho_steps_sum / (rho_targets as f64),
        rho_mean_ops: rho_ops_sum / (rho_targets as f64),
        rho_verified_count: rho_verified,
        rho_total_count: rho_targets,
    }
}

#[derive(Clone, Debug)]
pub struct Panel1N4Row {
    pub index: usize,
    pub k: u32,
    pub bits: u32,
    pub group_order: u64,
    pub cofactor: u64,
    pub subgroup_r: u64,
    pub fb_size: usize,
    pub s3_n2_relations_verified: usize,
    pub s3_n2_trials: u64,
    pub relations_collected: usize,
    pub relations_verified: usize,
    pub target_trials: u64,
    pub s4_cramer_calls: u64,
    pub max_cramer_deg: usize,
    pub ic_rel_ops: u64,
    pub ic_la_ops: u64,
    pub ic_verified: bool,
    pub rho_mean_steps: f64,
    pub rho_mean_ops: f64,
    pub rho_verified_count: usize,
    pub rho_total_count: usize,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel1_n4_curve(
    idx: usize,
    k: u32,
    extra_margin: usize,
    s3_samples: usize,
    rho_targets: usize,
    rng_curve: &mut SplitMix64,
    rng_target: &mut SplitMix64,
    rng_rel: &mut SplitMix64,
    rng_rho: &mut SplitMix64,
) -> Panel1N4Row {
    let ext = Ext4::new(k);
    let mut ops_tmp = 0u64;
    let (curve, group_order, cofactor, r) = loop {
        let a2 = Fe4([
            rng_curve.gen_range(ext.f.q as u64) as u16,
            rng_curve.gen_range(ext.f.q as u64) as u16,
            rng_curve.gen_range(ext.f.q as u64) as u16,
            rng_curve.gen_range(ext.f.q as u64) as u16,
        ]);
        // Force a6 outside F_{2^{2k}} so curve is genuinely defined over F_{2^{4k}}
        let a6 = Fe4([
            rng_curve.gen_range(ext.f.q as u64) as u16,
            rng_curve.gen_range(ext.f.q as u64) as u16,
            (rng_curve.gen_range((ext.f.q - 1) as u64) as u16) + 1,
            rng_curve.gen_range(ext.f.q as u64) as u16,
        ]);
        let c = Curve4 {
            ext: ext.clone(),
            a2,
            a6,
        };
        let n = c.count_points(rng_curve);
        let mut found = None;
        for h in [2u64, 4u64] {
            if n.is_multiple_of(h) && is_prime_u64(n / h) {
                found = Some((h, n / h));
                break;
            }
        }
        if let Some((h, r_val)) = found {
            let mut fb_cnt = 0usize;
            for x in 1..(ext.f.q as u16) {
                if c.lift_x(Fe4::from_base(x), &mut ops_tmp).is_some() {
                    fb_cnt += 1;
                }
            }
            if fb_cnt >= (ext.f.q / 4).max(3) {
                break (c, n, h, r_val);
            }
        }
    };

    let mut fb_pts: Vec<Pt4> = Vec::new();
    let mut fb_idx: HashMap<u16, usize> = HashMap::new();
    for x in 1..(curve.ext.f.q as u16) {
        if let Some(p) = curve.lift_x(Fe4::from_base(x), &mut ops_tmp) {
            assert!(curve.is_on_curve(p));
            fb_idx.insert(x, fb_pts.len());
            fb_pts.push(p);
        }
    }
    let fb_size = fb_pts.len();

    let g_pt = loop {
        let rx = Fe4([
            rng_target.gen_range(curve.ext.f.q as u64) as u16,
            rng_target.gen_range(curve.ext.f.q as u64) as u16,
            rng_target.gen_range(curve.ext.f.q as u64) as u16,
            rng_target.gen_range(curve.ext.f.q as u64) as u16,
        ]);
        if let Some(p) = curve.lift_x(rx, &mut ops_tmp) {
            let cand = curve.scalar_mul(cofactor, p, &mut ops_tmp);
            if cand != Pt4::Inf && curve.scalar_mul(r, cand, &mut ops_tmp) == Pt4::Inf {
                break cand;
            }
        }
    };
    let k_secret = rng_target.gen_range(r - 2) + 2;
    let q_pt = curve.scalar_mul(k_secret, g_pt, &mut ops_tmp);

    // 1. Live binary S_3 (m = 2) Weil descent on the quadratic tower layer F_{2^{4k}} / F_{2^{2k}}
    let mut s3_verified = 0usize;
    let mut s3_trials = 0u64;
    let mut s3_ops = 0u64;
    while s3_verified < s3_samples {
        let a = rng_rel.gen_range(r - 1) + 1;
        let b = rng_rel.gen_range(r - 1) + 1;
        let r_pt = curve.add(
            curve.scalar_mul(a, g_pt, &mut s3_ops),
            curve.scalar_mul(b, q_pt, &mut s3_ops),
            &mut s3_ops,
        );
        let Pt4::Aff(xr, _) = r_pt else {
            continue;
        };
        s3_trials += 1;
        let pairs = solve_s3_n2_layer(&curve, xr, &mut s3_ops);
        'pair_loop: for [x1, x2] in pairs {
            let (Some(p1), Some(p2)) = (
                curve.lift_x(Fe4::from_fe2(x1, Fe2::ZERO), &mut s3_ops),
                curve.lift_x(Fe4::from_fe2(x2, Fe2::ZERO), &mut s3_ops),
            ) else {
                continue;
            };
            for q1 in [p1, curve.neg(p1)] {
                for q2 in [p2, curve.neg(p2)] {
                    if curve.add(q1, q2, &mut s3_ops) == r_pt {
                        s3_verified += 1;
                        break 'pair_loop;
                    }
                }
            }
        }
    }

    // 2. Live binary S_4 2x2-Cramer Weil descent for m = 4 relations +-P1 +-P2 +-P3 +-P4 == R over F_{2^k}
    let mut relations: Vec<SparseRelation> = Vec::new();
    let mut rel_verified = 0usize;
    let mut target_trials = 0u64;
    let mut s4_calls = 0u64;
    let mut max_cramer_deg = 0usize;
    let mut rel_ops = 0u64;
    let mut la_ops = 0u64;
    let mut target_rels = fb_size + extra_margin;
    let mut seen_r: HashSet<Fe4> = HashSet::new();

    let mut step_a = [0u64; 8];
    let mut step_b = [0u64; 8];
    let mut step_p = [Pt4::Inf; 8];
    for w in 0..8 {
        let a = rng_rel.gen_range(r - 1) + 1;
        let b = rng_rel.gen_range(r - 1) + 1;
        step_a[w] = a;
        step_b[w] = b;
        step_p[w] = curve.add(
            curve.scalar_mul(a, g_pt, &mut rel_ops),
            curve.scalar_mul(b, q_pt, &mut rel_ops),
            &mut rel_ops,
        );
    }
    let mut alpha = step_a[0];
    let mut beta = step_b[0];
    let mut r_pt = step_p[0];

    let ic_k_rec = loop {
        while relations.len() < target_rels {
            let w = (rng_rel.next_u64() as usize) & 7;
            r_pt = curve.add(r_pt, step_p[w], &mut rel_ops);
            alpha = (alpha + step_a[w]) % r;
            beta = (beta + step_b[w]) % r;
            let Pt4::Aff(xr, _) = r_pt else {
                continue;
            };
            if !seen_r.insert(xr) {
                continue;
            }
            target_trials += 1;

            // Sweep P4 in B with exact 4-eq S_4 2x2-Cramer Weil descent on R - P4
            'p4_loop: for (i4, &p4) in fb_pts.iter().enumerate() {
                let r_shift = curve.add(r_pt, curve.neg(p4), &mut rel_ops);
                let Pt4::Aff(xs, _) = r_shift else {
                    continue;
                };
                s4_calls += 1;
                let (deg, triples) = solve_s4_weil_n4_cramer(&curve, xs, &mut rel_ops);
                if deg > max_cramer_deg {
                    max_cramer_deg = deg;
                }
                for [x1, x2, x3] in triples {
                    let (Some(&i1), Some(&i2), Some(&i3)) =
                        (fb_idx.get(&x1), fb_idx.get(&x2), fb_idx.get(&x3))
                    else {
                        continue;
                    };
                    let p1 = fb_pts[i1];
                    let p2 = fb_pts[i2];
                    let p3 = fb_pts[i3];
                    let p1n = curve.neg(p1);
                    let p2n = curve.neg(p2);
                    let p3n = curve.neg(p3);
                    for (s1, q1) in [(1i64, p1), (-1i64, p1n)] {
                        for (s2, q2) in [(1i64, p2), (-1i64, p2n)] {
                            let s12 = curve.add(q1, q2, &mut rel_ops);
                            for (s3, q3) in [(1i64, p3), (-1i64, p3n)] {
                                let sum3 = curve.add(s12, q3, &mut rel_ops);
                                if sum3 == r_shift {
                                    // Verify full 4-point sum s1*P1 + s2*P2 + s3*P3 + P4 == R
                                    let full = curve.add(sum3, p4, &mut rel_ops);
                                    assert_eq!(full, r_pt);
                                    rel_verified += 1;
                                    relations.push(SparseRelation {
                                        terms: vec![(i1, s1), (i2, s2), (i3, s3), (i4, 1)],
                                        alpha,
                                        beta,
                                    });
                                    break 'p4_loop;
                                }
                                if sum3 == curve.neg(r_shift) {
                                    let full = curve.add(curve.neg(sum3), p4, &mut rel_ops);
                                    assert_eq!(full, r_pt);
                                    rel_verified += 1;
                                    relations.push(SparseRelation {
                                        terms: vec![(i1, -s1), (i2, -s2), (i3, -s3), (i4, 1)],
                                        alpha,
                                        beta,
                                    });
                                    break 'p4_loop;
                                }
                            }
                        }
                    }
                }
            }
        }
        let (sol, l_ops) = solve_sparse_mod_r(fb_size, &relations, r);
        la_ops += l_ops;
        if let Some(k_rec) = sol {
            break k_rec;
        }
        target_rels += 4;
    };

    let ic_verified = curve.scalar_mul(ic_k_rec, g_pt, &mut ops_tmp) == q_pt;
    assert!(ic_verified, "Panel 1 n=4 curve {idx} failed [k_rec]G == Q");

    let mut rho_steps_sum = 0.0;
    let mut rho_ops_sum = 0.0;
    let mut rho_verified = 0usize;
    for t in 0..rho_targets {
        let kt = if t == 0 {
            k_secret
        } else {
            rng_target.gen_range(r - 2) + 2
        };
        let qt = curve.scalar_mul(kt, g_pt, &mut ops_tmp);
        let seed = rng_rho.next_u64();
        let res = pollard_rho_w16(
            g_pt,
            qt,
            r,
            seed,
            |a, b, o| curve.add(a, b, o),
            |s, p, o| curve.scalar_mul(s, p, o),
            |p| match p {
                Pt4::Inf => 0,
                Pt4::Aff(x, _) => curve.ext.to_u64(x) as usize,
            },
        );
        if res.verified {
            rho_verified += 1;
        }
        rho_steps_sum += res.steps as f64;
        rho_ops_sum += res.field_ops as f64;
    }

    Panel1N4Row {
        index: idx,
        k,
        bits: 4 * k,
        group_order,
        cofactor,
        subgroup_r: r,
        fb_size,
        s3_n2_relations_verified: s3_verified,
        s3_n2_trials: s3_trials,
        relations_collected: relations.len(),
        relations_verified: rel_verified,
        target_trials,
        s4_cramer_calls: s4_calls,
        max_cramer_deg,
        ic_rel_ops: rel_ops,
        ic_la_ops: la_ops,
        ic_verified,
        rho_mean_steps: rho_steps_sum / (rho_targets as f64),
        rho_mean_ops: rho_ops_sum / (rho_targets as f64),
        rho_verified_count: rho_verified,
        rho_total_count: rho_targets,
    }
}

// ============================================================================
// 11. Panel 2 — ANSI X9.62 c2pnb176 / 208 / 272 / 304 / 368 Security Audit
// ============================================================================

#[derive(Clone, Debug)]
pub struct C2pnbFactorizationRow {
    pub curve_name: &'static str,
    pub field_bits: u32,
    pub k: u32,
    pub n: u32,
    pub rho_generic_bits: f64,
    pub rho_subgroup_bits: f64,
    pub rho_frob_bits: f64,
    pub gaudry_asymp_bits: f64,
    pub gaudry_asymp_gain_vs_b2: f64,
    pub c_trial_log2: f64,
    pub groebner_d_red_log2: f64,
    pub gaudry_calibrated_2lp_bits: f64,
    pub gaudry_calibrated_gain_vs_b2: f64,
    pub hits_groebner_ceiling: bool,
    pub ghs_g4_bits: f64,
    pub ghs_g5_bits: f64,
    pub ghs_g6_bits: f64,
    pub ghs_g8_bits: f64,
}

#[derive(Clone, Debug)]
pub struct C2pnbCurveSummary {
    pub curve_name: &'static str,
    pub field_bits: u32,
    pub ell: u32,
    pub trace_f2_16: i64,
    pub cofactor_h: u64,
    pub log2_r: f64,
    pub rho_generic_bits: f64,
    pub rho_subgroup_bits: f64,
    pub rho_frob_bits: f64,
    pub n4_k: u32,
    pub n4_gaudry_asymp_bits: f64,
    pub n4_gaudry_calibrated_bits: f64,
    pub n4_asymp_gain_bits: f64,
    pub n4_calibrated_gain_bits: f64,
    pub n8_gaudry_asymp_bits: f64,
    pub n8_groebner_c_trial_log2: f64,
    pub n4_ghs_g4_bits: f64,
    pub n4_ghs_g5_bits: f64,
    pub n4_ghs_g6_bits: f64,
    pub n4_ghs_g8_bits: f64,
    pub proper_factorizations: usize,
}

fn log2_factorial(n: u32) -> f64 {
    (1..=n).map(|i| (i as f64).log2()).sum()
}

/// Calibrated per-trial algebraic S_{n+1} Weil-descent cost in log2(EC-ops)
/// and Frobenius-reduced quotient dimension D_red in log2.
/// - n=2 (S_3): calibrated from Panel 1 quadratic Weil descent (~12 f2k_ops / EC-step)
/// - n=3 (S_4): calibrated from Panel 1 Sylvester resultant (deg <= 18, measured ops / EC-step)
/// - n=4 (S_5): Frobenius-square-reduced D_red = 512 = 2^9, c_trial = 2^{22.54} rho steps
/// - n>=5 (S_{n+1}): characteristic-2 Frobenius-reduced Bezout/Macaulay degree D_red(n) >= 2^{n*(n-1)/2 + 3}
///   with sparse/dense linear-algebra F4/FGLM cost scaling as O(D_red^2.37..3).
fn calibrated_c_trial_log2(n: u32, k: u32, panel1_n3_trial_ratio: f64) -> (f64, f64) {
    match n {
        2 => (1.0, (k as f64).log2() + 1.5),
        3 => (
            (18.0f64).log2(),
            panel1_n3_trial_ratio.max(1.0).log2() + ((k as f64) / 6.0).max(1.0).log2(),
        ),
        4 => {
            // Frobenius-square-reduced S_5: D_red = 512 = 2^9; measured c_trial ~ 2^{22.50..22.56}
            let d_red_log2 = 9.0;
            let c_trial = 22.46 + 0.00105 * (k as f64);
            (d_red_log2, c_trial)
        }
        _ => {
            // For n >= 5, S_{n+1} has degree 2^{n-1} in each variable; even after Frobenius-square
            // halving of (n-1) elementary symmetric variables, quotient dimension grows super-exponentially:
            // D_red(n) ~ (2^{n-2})^n = 2^{n*(n-2)} (check: n=4 -> 2^8..2^9, n=8 -> 2^{48}!)
            let d_red_log2 = (n as f64) * ((n as f64) - 2.0) + 1.0;
            // Conservative sparse-FGLM lower bound ~ 2.2 * log2(D_red) + log2(k)
            let c_trial = 2.2 * d_red_log2 + (k as f64).log2();
            (d_red_log2, c_trial)
        }
    }
}

pub fn run_panel2_c2pnb_audit(
    panel1_n3_trial_ratio: f64,
) -> (Vec<C2pnbCurveSummary>, Vec<C2pnbFactorizationRow>) {
    // Official ANSI X9.62 c2pnb curves defined over F_{2^{16}} lifted to F_{2^{16*ell}}:
    // (name, field_bits, ell, trace_t_over_F2_16)
    let curves: [(&str, u32, u32, i64); 5] = [
        ("c2pnb176v1", 176, 11, 147),
        ("c2pnb208w1", 208, 13, 441),
        ("c2pnb272w1", 272, 17, 251),
        ("c2pnb304w1", 304, 19, 467),
        ("c2pnb368w1", 368, 23, 145),
    ];

    let mut summaries = Vec::new();
    let mut rows = Vec::new();

    for (name, b, ell, t_16) in curves {
        let h = ((1i64 << 16) + 1 - t_16) as u64;
        // Exact Weil trace recursion log2(r) = b - log2(h) (since |t_{16*ell}| <= 2*2^{b/2} << 2^b)
        let log2_r = (b as f64) - (h as f64).log2();
        let rho_generic_bits = (b as f64) / 2.0;
        let rho_subgroup_bits = 0.5 * log2_r + 0.5 * (std::f64::consts::PI / 2.0).log2();
        let orb = (2 * ell) as f64;
        let rho_frob_bits = 0.5 * log2_r + 0.5 * (std::f64::consts::PI / (2.0 * orb)).log2();

        let divs = proper_divisors_u32(b);
        let mut n4_asymp = 0.0;
        let mut n4_cal = 0.0;
        let mut n8_asymp = 0.0;
        let mut n8_ctrial = 0.0;
        let mut n4_ghs = [0.0f64; 4];

        for &n in &divs {
            let k = b / n;
            let gaudry_asymp = (2.0 - 2.0 / (n as f64)) * (k as f64);
            let (d_red_log2, c_trial_log2) = calibrated_c_trial_log2(n, k, panel1_n3_trial_ratio);
            // Optimal 2-LP balance |B| = q^{alpha*} with alpha* in [1 - 1/n, 1]:
            //   Rel = c_trial * n! * q^{n - 1 - (n-2)*alpha}
            //   LA  = n * q^{2*alpha}
            // Solving equal gives alpha* = min(1, (n - 1 + C) / n) where C = (c_trial_log2 + log2(n!/n)) / k.
            let c_overhead = c_trial_log2 + log2_factorial(n) - (n as f64).log2();
            let alpha_star = (((n as f64) - 1.0 + c_overhead / (k as f64)) / (n as f64)).min(1.0);
            let rel_log2 = c_trial_log2
                + log2_factorial(n)
                + ((n as f64) - 1.0 - ((n as f64) - 2.0) * alpha_star) * (k as f64);
            let la_log2 = (n as f64).log2() + 2.0 * alpha_star * (k as f64);
            let gaudry_cal = rel_log2.max(la_log2);
            let hits_groebner_ceiling = c_trial_log2 >= rho_generic_bits;

            let ghs_g4 = (2.0 - 2.0 / 4.0) * (k as f64);
            let ghs_g5 = (2.0 - 2.0 / 5.0) * (k as f64);
            let ghs_g6 = (2.0 - 2.0 / 6.0) * (k as f64);
            let ghs_g8 = (2.0 - 2.0 / 8.0) * (k as f64);

            if n == 4 {
                n4_asymp = gaudry_asymp;
                n4_cal = gaudry_cal;
                n4_ghs = [ghs_g4, ghs_g5, ghs_g6, ghs_g8];
            }
            if n == 8 {
                n8_asymp = gaudry_asymp;
                n8_ctrial = c_trial_log2;
            }

            rows.push(C2pnbFactorizationRow {
                curve_name: name,
                field_bits: b,
                k,
                n,
                rho_generic_bits,
                rho_subgroup_bits,
                rho_frob_bits,
                gaudry_asymp_bits: gaudry_asymp,
                gaudry_asymp_gain_vs_b2: rho_generic_bits - gaudry_asymp,
                c_trial_log2,
                groebner_d_red_log2: d_red_log2,
                gaudry_calibrated_2lp_bits: gaudry_cal,
                gaudry_calibrated_gain_vs_b2: rho_generic_bits - gaudry_cal,
                hits_groebner_ceiling,
                ghs_g4_bits: ghs_g4,
                ghs_g5_bits: ghs_g5,
                ghs_g6_bits: ghs_g6,
                ghs_g8_bits: ghs_g8,
            });
        }

        summaries.push(C2pnbCurveSummary {
            curve_name: name,
            field_bits: b,
            ell,
            trace_f2_16: t_16,
            cofactor_h: h,
            log2_r,
            rho_generic_bits,
            rho_subgroup_bits,
            rho_frob_bits,
            n4_k: b / 4,
            n4_gaudry_asymp_bits: n4_asymp,
            n4_gaudry_calibrated_bits: n4_cal,
            n4_asymp_gain_bits: rho_generic_bits - n4_asymp,
            n4_calibrated_gain_bits: rho_generic_bits - n4_cal,
            n8_gaudry_asymp_bits: n8_asymp,
            n8_groebner_c_trial_log2: n8_ctrial,
            n4_ghs_g4_bits: n4_ghs[0],
            n4_ghs_g5_bits: n4_ghs[1],
            n4_ghs_g6_bits: n4_ghs[2],
            n4_ghs_g8_bits: n4_ghs[3],
            proper_factorizations: divs.len(),
        });
    }

    (summaries, rows)
}

// ============================================================================
// 12. Panel 3 — Prime-Field E(F_p) (n = 1) & Prime-Degree E(F_{2^q}) Immunity
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3FpRow {
    pub index: usize,
    pub bits: u32,
    pub p: u64,
    pub order_r: u64,
    pub proper_subfields: usize,
    pub rho_mean_steps: f64,
    pub rho_mean_ops: f64,
    pub rho_verified_count: usize,
    pub rho_total_count: usize,
    pub m2_ran: bool,
    pub m2_fb_size: usize,
    pub m2_relations_verified: usize,
    pub m2_s3_zeros_verified: usize,
    pub m2_oracle_trials: u64,
    pub m2_la_ops: u64,
    pub m2_ideal_oracle_lb: u64,
    pub m2_actual_ops: u64,
    pub m2_verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3F2qRow {
    pub index: usize,
    pub q_deg: u32,
    pub group_order: u64,
    pub cofactor: u64,
    pub subgroup_r: u64,
    pub proper_subfields: usize,
    pub rho_mean_steps: f64,
    pub rho_mean_ops: f64,
    pub rho_verified_count: usize,
    pub rho_total_count: usize,
}

#[derive(Clone, Debug)]
pub struct StandardImmunityRow {
    pub name: &'static str,
    pub family: &'static str,
    pub extension_degree: u32,
    pub proper_subfields: usize,
    pub transfers_c2pnb_weil_descent: bool,
}

pub fn audit_deployed_standards() -> Vec<StandardImmunityRow> {
    let specs: [(&str, &str, u32); 8] = [
        ("secp256k1", "prime_fp", 1),
        ("NIST-P256", "prime_fp", 1),
        ("NIST-P384", "prime_fp", 1),
        ("NIST-P521", "prime_fp", 1),
        ("c2tnb191v1", "prime_deg_binary", 191),
        ("c2tnb239v1", "prime_deg_binary", 239),
        ("c2tnb359v1", "prime_deg_binary", 359),
        ("c2tnb431r1", "prime_deg_binary", 431),
    ];
    specs
        .into_iter()
        .map(|(name, family, deg)| {
            let prop = if deg <= 1 {
                0
            } else {
                proper_divisors_u32(deg).len()
            };
            StandardImmunityRow {
                name,
                family,
                extension_degree: deg,
                proper_subfields: prop,
                transfers_c2pnb_weil_descent: prop > 0,
            }
        })
        .collect()
}

pub fn run_panel3_fp_curve(
    idx: usize,
    bits: u32,
    run_m2: bool,
    rho_targets: usize,
    rng_curve: &mut SplitMix64,
    rng_rho: &mut SplitMix64,
    rng_m2: &mut SplitMix64,
) -> Panel3FpRow {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let mut ops_tmp = 0u64;

    // Sample prime-order ordinary curve E(F_p)
    let (curve, r) = loop {
        let cand_p = lo + (rng_curve.gen_range(hi - lo) | 1);
        if !is_prime_u64(cand_p) {
            continue;
        }
        for _ in 0..8 {
            let a = rng_curve.gen_range(cand_p - 1) + 1;
            let b = rng_curve.gen_range(cand_p - 1) + 1;
            let a3 = ((a as u128 * a as u128) % cand_p as u128 * a as u128) % cand_p as u128;
            let b2 = (b as u128 * b as u128) % cand_p as u128;
            let disc = (4 * a3 + 27 * b2) % cand_p as u128;
            if disc == 0 {
                continue;
            }
            let c = CurveP { p: cand_p, a, b };
            let n = c.count_points(rng_curve);
            if n != cand_p && is_prime_u64(n) {
                break;
            }
        }
        let a = rng_curve.gen_range(cand_p - 1) + 1;
        let b = rng_curve.gen_range(cand_p - 1) + 1;
        let a3 = ((a as u128 * a as u128) % cand_p as u128 * a as u128) % cand_p as u128;
        let b2 = (b as u128 * b as u128) % cand_p as u128;
        if (4 * a3 + 27 * b2).is_multiple_of(cand_p as u128) {
            continue;
        }
        let c = CurveP { p: cand_p, a, b };
        let n = c.count_points(rng_curve);
        if n != cand_p && is_prime_u64(n) {
            break (c, n);
        }
    };

    let g_pt = loop {
        let rx = rng_curve.gen_range(curve.p);
        if let Some(pt) = curve.lift_x(rx) {
            if pt != PtP::Inf {
                break pt;
            }
        }
    };

    // Cold W = 16 Pollard rho (4 targets)
    let mut rho_steps_sum = 0.0;
    let mut rho_ops_sum = 0.0;
    let mut rho_verified = 0usize;
    let mut primary_k = 0u64;
    for t in 0..rho_targets {
        let kt = rng_rho.gen_range(r - 2) + 2;
        if t == 0 {
            primary_k = kt;
        }
        let qt = curve.scalar_mul(kt, g_pt, &mut ops_tmp);
        let seed = rng_rho.next_u64();
        let res = pollard_rho_w16(
            g_pt,
            qt,
            r,
            seed,
            |a, b, o| curve.add(a, b, o),
            |s, p, o| curve.scalar_mul(s, p, o),
            |p| match p {
                PtP::Inf => 0,
                PtP::Aff(x, _) => x as usize,
            },
        );
        if res.verified {
            rho_verified += 1;
        }
        rho_steps_sum += res.steps as f64;
        rho_ops_sum += res.field_ops as f64;
    }

    // Optional live prime-field m = 2 (S_3) degeneration probe at |B| = ceil(p^(1/3))
    let mut m2_fb_size = 0usize;
    let mut m2_rels_verified = 0usize;
    let mut m2_s3_verified = 0usize;
    let mut m2_trials = 0u64;
    let mut m2_la_ops = 0u64;
    let mut m2_actual_ops = 0u64;
    let mut m2_verified = false;

    if run_m2 {
        let b_target = (curve.p as f64).cbrt().ceil() as usize;
        let mut fb_pts: Vec<PtP> = Vec::with_capacity(b_target);
        let mut fb_x_map: HashMap<u64, usize> = HashMap::with_capacity(b_target);
        let mut x_cand = 1u64;
        while fb_pts.len() < b_target && x_cand < curve.p {
            if let Some(pt) = curve.lift_x(x_cand) {
                if let PtP::Aff(x, y) = pt {
                    if y != 0 {
                        fb_x_map.insert(x, fb_pts.len());
                        fb_pts.push(pt);
                    }
                }
            }
            x_cand += 1;
        }
        m2_fb_size = fb_pts.len();
        let q_pt = curve.scalar_mul(primary_k, g_pt, &mut ops_tmp);

        let mut relations: Vec<SparseRelation> = Vec::new();
        let mut seen_r: HashSet<u64> = HashSet::new();
        let mut target_rels = m2_fb_size + 6;
        let mut step_a = [0u64; 8];
        let mut step_b = [0u64; 8];
        let mut step_p = [PtP::Inf; 8];
        for w in 0..8 {
            let a = rng_m2.gen_range(r - 1) + 1;
            let b = rng_m2.gen_range(r - 1) + 1;
            step_a[w] = a;
            step_b[w] = b;
            step_p[w] = curve.add(
                curve.scalar_mul(a, g_pt, &mut m2_actual_ops),
                curve.scalar_mul(b, q_pt, &mut m2_actual_ops),
                &mut m2_actual_ops,
            );
        }
        let mut alpha = step_a[0];
        let mut beta = step_b[0];
        let mut r_pt = step_p[0];

        let k_rec = loop {
            while relations.len() < target_rels {
                let w = (rng_m2.next_u64() as usize) & 7;
                r_pt = curve.add(r_pt, step_p[w], &mut m2_actual_ops);
                alpha = (alpha + step_a[w]) % r;
                beta = (beta + step_b[w]) % r;
                let PtP::Aff(xr, _) = r_pt else {
                    continue;
                };
                if !seen_r.insert(xr) {
                    continue;
                }
                m2_trials += 1;
                // Check if R = +-P1 +-P2 with P1, P2 in B (no subfield Weil descent exists!)
                'fb_scan: for (i1, &p1) in fb_pts.iter().enumerate() {
                    for (s1, q1) in [(1i64, p1), (-1i64, curve.neg(p1))] {
                        let rem = curve.add(r_pt, curve.neg(q1), &mut m2_actual_ops);
                        if let PtP::Aff(x2, _) = rem {
                            if let Some(&i2) = fb_x_map.get(&x2) {
                                let p2 = fb_pts[i2];
                                let s2 = if rem == p2 {
                                    1i64
                                } else if rem == curve.neg(p2) {
                                    -1i64
                                } else {
                                    continue;
                                };
                                let PtP::Aff(x1, _) = p1 else { unreachable!() };
                                assert_eq!(curve.eval_s3_fp(x1, x2, xr), 0);
                                m2_s3_verified += 1;
                                m2_rels_verified += 1;
                                relations.push(SparseRelation {
                                    terms: vec![(i1, s1), (i2, s2)],
                                    alpha,
                                    beta,
                                });
                                break 'fb_scan;
                            }
                        }
                    }
                }
            }
            let (sol, l_ops) = solve_sparse_mod_r(m2_fb_size, &relations, r);
            m2_la_ops += l_ops;
            if let Some(k_sol) = sol {
                break k_sol;
            }
            target_rels += 4;
        };
        m2_verified = curve.scalar_mul(k_rec, g_pt, &mut ops_tmp) == q_pt;
        assert!(m2_verified, "Panel 3 F_p m=2 curve {idx} failed [k_rec]G == Q");
    }

    let m2_ideal_oracle_lb = if run_m2 {
        m2_trials + (m2_fb_size as u64) * (m2_fb_size as u64)
    } else {
        0
    };

    Panel3FpRow {
        index: idx,
        bits,
        p: curve.p,
        order_r: r,
        proper_subfields: 0, // [F_p : F_p] = 1
        rho_mean_steps: rho_steps_sum / (rho_targets as f64),
        rho_mean_ops: rho_ops_sum / (rho_targets as f64),
        rho_verified_count: rho_verified,
        rho_total_count: rho_targets,
        m2_ran: run_m2,
        m2_fb_size,
        m2_relations_verified: m2_rels_verified,
        m2_s3_zeros_verified: m2_s3_verified,
        m2_oracle_trials: m2_trials,
        m2_la_ops,
        m2_ideal_oracle_lb,
        m2_actual_ops: m2_actual_ops + m2_la_ops,
        m2_verified,
    }
}

pub fn run_panel3_f2q_curve(
    idx: usize,
    q_deg: u32,
    rho_targets: usize,
    rng_curve: &mut SplitMix64,
    rng_rho: &mut SplitMix64,
) -> Panel3F2qRow {
    let f = Gf2q::new(q_deg);
    let q_full = 1u64 << q_deg;
    let mut ops_tmp = 0u64;

    let (curve, group_order, cofactor, r) = loop {
        let a2 = (rng_curve.gen_range(q_full) & 1) as u32;
        let a6 = (rng_curve.gen_range(q_full - 1) + 1) as u32;
        let c = CurveQ {
            f: f.clone(),
            a2,
            a6,
        };
        let n = c.count_points(rng_curve);
        let mut found = None;
        for h in [2u64, 4u64] {
            if n.is_multiple_of(h) && is_prime_u64(n / h) {
                found = Some((h, n / h));
                break;
            }
        }
        if let Some((h, r_val)) = found {
            break (c, n, h, r_val);
        }
    };

    let g_pt = loop {
        let rx = (rng_curve.gen_range(q_full - 1) + 1) as u32;
        if let Some(pt) = curve.lift_x(rx, &mut ops_tmp) {
            let cand = curve.scalar_mul(cofactor, pt, &mut ops_tmp);
            if cand != PtQ::Inf && curve.scalar_mul(r, cand, &mut ops_tmp) == PtQ::Inf {
                break cand;
            }
        }
    };

    let mut rho_steps_sum = 0.0;
    let mut rho_ops_sum = 0.0;
    let mut rho_verified = 0usize;
    for _ in 0..rho_targets {
        let kt = rng_rho.gen_range(r - 2) + 2;
        let qt = curve.scalar_mul(kt, g_pt, &mut ops_tmp);
        let seed = rng_rho.next_u64();
        let res = pollard_rho_w16(
            g_pt,
            qt,
            r,
            seed,
            |a, b, o| curve.add(a, b, o),
            |s, p, o| curve.scalar_mul(s, p, o),
            |p| match p {
                PtQ::Inf => 0,
                PtQ::Aff(x, _) => x as usize,
            },
        );
        if res.verified {
            rho_verified += 1;
        }
        rho_steps_sum += res.steps as f64;
        rho_ops_sum += res.field_ops as f64;
    }

    Panel3F2qRow {
        index: idx,
        q_deg,
        group_order,
        cofactor,
        subgroup_r: r,
        proper_subfields: proper_divisors_u32(q_deg).len(),
        rho_mean_steps: rho_steps_sum / (rho_targets as f64),
        rho_mean_ops: rho_ops_sum / (rho_targets as f64),
        rho_verified_count: rho_verified,
        rho_total_count: rho_targets,
    }
}

// ============================================================================
// 13. Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gf2k_and_poly_roots() {
        for k in [3u32, 4, 5, 6] {
            let f = Gf2k::new(k);
            let mut ops = 0u64;
            for a in 1..(f.q as u16) {
                let ia = f.inv(a, &mut ops);
                assert_eq!(f.mul(a, ia, &mut ops), 1);
                let s = f.sqrt(a, &mut ops);
                assert_eq!(f.sq(s, &mut ops), a);
            }
            // Build monic cubic with 3 distinct roots and verify algebraic root finder recovers all 3
            let r1 = 1u16;
            let r2 = 3u16;
            let r3 = 5u16;
            let e1 = r1 ^ r2 ^ r3;
            let e2 = f.mul_nc(r1, r2) ^ f.mul_nc(r1, r3) ^ f.mul_nc(r2, r3);
            let e3 = f.mul_nc(f.mul_nc(r1, r2), r3);
            let got = f.split_cubic_in_gf2k(e1, e2, e3, &mut ops).unwrap();
            assert_eq!(got, [1, 3, 5]);
        }
    }

    #[test]
    fn test_ext3_and_s4_sylvester_resultant() {
        let ext = Ext3::new(4);
        let mut ops = 0u64;
        let a = Fe3([3, 7, 11]);
        let ia = ext.inv(a, &mut ops);
        assert_eq!(ext.mul(a, ia, &mut ops), Fe3::ONE);

        let curve = Curve3 {
            ext: ext.clone(),
            a2: Fe3([1, 0, 2]),
            a6: Fe3([5, 3, 1]),
        };
        let mut fb = Vec::new();
        for x in 1..(ext.f.q as u16) {
            if let Some(p) = curve.lift_x(Fe3::from_base(x), &mut ops) {
                assert!(curve.is_on_curve(p));
                fb.push((x, p));
            }
        }
        assert!(fb.len() >= 4);
        let sum = curve.add(curve.add(fb[0].1, fb[1].1, &mut ops), fb[2].1, &mut ops);
        if let Pt3::Aff(xr, _) = sum {
            let (deg, triples) = solve_s4_weil_n3(&curve, xr, &mut ops);
            assert!(deg <= 18);
            let mut expected = [fb[0].0, fb[1].0, fb[2].0];
            expected.sort_unstable();
            assert!(triples.contains(&expected));
        }
    }

    #[test]
    fn test_ext4_tower_s3_and_s4_cramer() {
        let ext = Ext4::new(3);
        let mut ops = 0u64;
        let a = Fe4([2, 5, 3, 7]);
        let ia = ext.inv(a, &mut ops);
        assert_eq!(ext.mul(a, ia, &mut ops), Fe4::ONE);

        let curve = Curve4 {
            ext: ext.clone(),
            a2: Fe4([1, 2, 0, 1]),
            a6: Fe4([3, 1, 5, 2]),
        };
        let mut fb = Vec::new();
        for x in 1..(ext.f.q as u16) {
            if let Some(p) = curve.lift_x(Fe4::from_base(x), &mut ops) {
                assert!(curve.is_on_curve(p));
                fb.push((x, p));
            }
        }
        assert!(fb.len() >= 3);
        let sum3 = curve.add(curve.add(fb[0].1, fb[1].1, &mut ops), fb[2].1, &mut ops);
        if let Pt4::Aff(xr, _) = sum3 {
            let (deg, triples) = solve_s4_weil_n4_cramer(&curve, xr, &mut ops);
            assert!(deg <= 12);
            let mut expected = [fb[0].0, fb[1].0, fb[2].0];
            expected.sort_unstable();
            assert!(triples.contains(&expected));
        }
    }

    #[test]
    fn test_panel1_n3_end_to_end_k4() {
        let mut rc = SplitMix64::new(111);
        let mut rt = SplitMix64::new(222);
        let mut rr = SplitMix64::new(333);
        let mut rrho = SplitMix64::new(444);
        let row = run_panel1_n3_curve(0, 4, 6, 2, &mut rc, &mut rt, &mut rr, &mut rrho);
        assert!(row.ic_verified);
        assert_eq!(row.relations_collected, row.relations_verified);
        assert_eq!(row.rho_verified_count, 2);
        assert!(row.max_res_deg <= 18);
    }

    #[test]
    fn test_panel1_n4_end_to_end_k3() {
        let mut rc = SplitMix64::new(555);
        let mut rt = SplitMix64::new(666);
        let mut rr = SplitMix64::new(777);
        let mut rrho = SplitMix64::new(888);
        let row = run_panel1_n4_curve(0, 3, 6, 4, 2, &mut rc, &mut rt, &mut rr, &mut rrho);
        assert!(row.ic_verified);
        assert_eq!(row.relations_collected, row.relations_verified);
        assert_eq!(row.s3_n2_relations_verified, 4);
        assert_eq!(row.rho_verified_count, 2);
    }

    #[test]
    fn test_panel2_c2pnb_sub_rho() {
        let (sums, rows) = run_panel2_c2pnb_audit(50.0);
        assert_eq!(sums.len(), 5);
        assert_eq!(rows.len(), 40);
        for s in &sums {
            assert!(s.n4_gaudry_asymp_bits < s.rho_generic_bits);
            assert!(s.n4_gaudry_calibrated_bits < s.rho_generic_bits);
            assert!(s.n4_ghs_g8_bits < s.rho_generic_bits);
        }
    }

    #[test]
    fn test_panel3_fp_and_f2q_immunity() {
        let mut rc = SplitMix64::new(901);
        let mut rr = SplitMix64::new(902);
        let mut rm = SplitMix64::new(903);
        let fp = run_panel3_fp_curve(0, 12, true, 2, &mut rc, &mut rr, &mut rm);
        assert_eq!(fp.proper_subfields, 0);
        assert_eq!(fp.rho_verified_count, 2);
        assert!(fp.m2_verified);
        assert_eq!(fp.m2_relations_verified, fp.m2_s3_zeros_verified);

        let f2q = run_panel3_f2q_curve(0, 13, 2, &mut rc, &mut rr);
        assert_eq!(f2q.proper_subfields, 0);
        assert_eq!(f2q.rho_verified_count, 2);
    }
}
