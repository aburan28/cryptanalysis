#![forbid(unsafe_code)]

//! Prime field `F_p`, finite extension field `F_{p^n}` (`n <= 8`), tower extension
//! `F_{q^k} = F_q[u]/(P(u))` (`k <= 5`), cyclotomic ring `Z[zeta_ell]` (`ell in {3, 5, 7}`),
//! and exact integer polynomial arithmetic `Z[T]` for Hasse-Weil L-polynomials.

/// Deterministic SplitMix64 PRNG.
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
        self.next_u64() % bound
    }
}

// ============================================================================
// Prime Field F_p arithmetic (u64 modulus < 2^62)
// ============================================================================

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    let p128 = p as u128;
    (if s >= p128 { s - p128 } else { s }) as u64
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
pub fn fp_sqr(a: u64, p: u64) -> u64 {
    fp_mul(a, a, p)
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul(res, base, p);
        }
        base = fp_sqr(base, p);
        exp >>= 1;
    }
    res
}

pub fn fp_inv(a: u64, p: u64) -> u64 {
    assert!(a != 0, "fp_inv called with 0");
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
    for _ in 0..256 {
        if new_r == 0 {
            break;
        }
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "fp_inv: non-invertible element");
    if t < 0 {
        t += p as i128;
    }
    t as u64
}

pub fn fp_legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = fp_pow(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if fp_legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    for cand in 2..p {
        if fp_legendre(cand, p) == -1 {
            z = cand;
            break;
        }
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    for _ in 0..128 {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2 = fp_sqr(t, p);
        while i < m && t2 != 1 {
            t2 = fp_sqr(t2, p);
            i += 1;
        }
        if i == m {
            return None;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_sqr(b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    None
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &sp in &SMALL {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &BASES {
        if a % n == 0 {
            continue;
        }
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = fp_sqr(x, n);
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

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    for _ in 0..128 {
        if b == 0 {
            return a;
        }
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut factors = Vec::new();
    let mut d = 2u64;
    let mut steps = 0usize;
    while d * d <= n && steps < 2_000_000 {
        steps += 1;
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            factors.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        factors.push((n, 1));
    }
    factors
}

// ============================================================================
// Extension Field F_q = F_{p^n} (n <= 8)
// ============================================================================

pub const MAX_N: usize = 8;

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct FqElem {
    pub c: [u64; MAX_N],
}

impl FqElem {
    pub const ZERO: Self = Self { c: [0; MAX_N] };

    pub fn from_fp(v: u64, p: u64) -> Self {
        let mut c = [0u64; MAX_N];
        c[0] = v % p;
        Self { c }
    }

    pub fn is_zero(&self) -> bool {
        self.c.iter().all(|&x| x == 0)
    }

    pub fn is_one(&self) -> bool {
        self.c[0] == 1 && self.c[1..].iter().all(|&x| x == 0)
    }

    pub fn is_in_prime_subfield(&self) -> bool {
        self.c[1..].iter().all(|&x| x == 0)
    }
}

#[derive(Clone, Debug)]
pub struct FqCtx {
    pub p: u64,
    pub n: usize,
    pub q: u64,
    /// Monic irreducible polynomial of degree `n`: `irr[0..n]` are lower coeffs, `irr[n] = 1`.
    pub irr: [u64; MAX_N + 1],
}

fn fp_poly_trim(a: &mut Vec<u64>) {
    while a.len() > 1 && *a.last().unwrap() == 0 {
        a.pop();
    }
}

fn fp_poly_mul_mod(a: &[u64], b: &[u64], m: &[u64], p: u64) -> Vec<u64> {
    let deg_m = m.len() - 1;
    let mut res = vec![0u64; a.len() + b.len()];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            res[i + j] = fp_add(res[i + j], fp_mul(ai, bj, p), p);
        }
    }
    for i in (deg_m..res.len()).rev() {
        let lead = res[i];
        if lead != 0 {
            let off = i - deg_m;
            for j in 0..=deg_m {
                let sub = fp_mul(lead, m[j], p);
                res[off + j] = fp_sub(res[off + j], sub, p);
            }
        }
    }
    res.truncate(deg_m);
    fp_poly_trim(&mut res);
    res
}

fn fp_poly_pow_x_mod(mut exp: u128, m: &[u64], p: u64) -> Vec<u64> {
    let mut res = vec![1u64];
    let mut base = if m.len() == 2 {
        vec![fp_neg(m[0], p)]
    } else {
        vec![0u64, 1u64]
    };
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_poly_mul_mod(&res, &base, m, p);
        }
        base = fp_poly_mul_mod(&base, &base, m, p);
        exp >>= 1;
    }
    res
}

fn fp_poly_rem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    fp_poly_trim(&mut r);
    let mut d = b.to_vec();
    fp_poly_trim(&mut d);
    let deg_d = d.len() - 1;
    let inv_lead = fp_inv(d[deg_d], p);
    for _ in 0..(r.len() + 2) {
        fp_poly_trim(&mut r);
        if r.len() < d.len() || (r.len() == 1 && r[0] == 0) {
            break;
        }
        let off = r.len() - d.len();
        let factor = fp_mul(*r.last().unwrap(), inv_lead, p);
        for j in 0..d.len() {
            r[off + j] = fp_sub(r[off + j], fp_mul(factor, d[j], p), p);
        }
    }
    fp_poly_trim(&mut r);
    r
}

fn fp_poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    fp_poly_trim(&mut x);
    fp_poly_trim(&mut y);
    for _ in 0..128 {
        if y.len() == 1 && y[0] == 0 {
            break;
        }
        let r = fp_poly_rem(&x, &y, p);
        x = y;
        y = r;
    }
    if let Some(&lead) = x.last() {
        if lead != 0 {
            let inv = fp_inv(lead, p);
            for v in &mut x {
                *v = fp_mul(*v, inv, p);
            }
        }
    }
    x
}

fn fp_poly_is_irreducible(m: &[u64], p: u64) -> bool {
    let n = m.len() - 1;
    if n == 1 {
        return true;
    }
    let p_pow_n = (p as u128).pow(n as u32);
    let xp = fp_poly_pow_x_mod(p_pow_n, m, p);
    // Check x^{p^n} == x mod m
    if !(xp.len() == 2 && xp[0] == 0 && xp[1] == 1) {
        return false;
    }
    let prime_divs = factor_u64(n as u64);
    for (r, _) in prime_divs {
        let e = (n as u64 / r) as u32;
        let p_pow_e = (p as u128).pow(e);
        let mut xpe = fp_poly_pow_x_mod(p_pow_e, m, p);
        if xpe.len() < 2 {
            xpe.resize(2, 0);
        }
        xpe[1] = fp_sub(xpe[1], 1, p);
        fp_poly_trim(&mut xpe);
        let g = fp_poly_gcd(&xpe, m, p);
        if g.len() != 1 || g[0] != 1 {
            return false;
        }
    }
    true
}

impl FqCtx {
    pub fn new(p: u64, n: usize) -> Self {
        assert!((1..=MAX_N).contains(&n));
        let q = (p as u128).pow(n as u32) as u64;
        if n == 1 {
            let mut irr = [0u64; MAX_N + 1];
            irr[1] = 1;
            return Self { p, n, q, irr };
        }
        // Deterministically find sparse monic irreducible polynomial of degree n over F_p.
        let mut found: Option<Vec<u64>> = None;
        // First try binomials t^n + c
        for c in 1..p {
            let mut m = vec![0u64; n + 1];
            m[0] = c;
            m[n] = 1;
            if fp_poly_is_irreducible(&m, p) {
                found = Some(m);
                break;
            }
        }
        // Next try trinomials t^n + b t^k + c
        if found.is_none() {
            'outer_tri: for k in 1..n {
                for b in 1..p {
                    for c in 1..p {
                        let mut m = vec![0u64; n + 1];
                        m[0] = c;
                        m[k] = b;
                        m[n] = 1;
                        if fp_poly_is_irreducible(&m, p) {
                            found = Some(m);
                            break 'outer_tri;
                        }
                    }
                }
            }
        }
        // Next try 4-nomials t^n + a t^2 + b t + c
        if found.is_none() && n >= 3 {
            'outer_quad: for a in 1..p {
                for b in 0..p {
                    for c in 1..p {
                        let mut m = vec![0u64; n + 1];
                        m[0] = c;
                        m[1] = b;
                        m[2] = a;
                        m[n] = 1;
                        if fp_poly_is_irreducible(&m, p) {
                            found = Some(m);
                            break 'outer_quad;
                        }
                    }
                }
            }
        }
        let poly = found.expect("failed to find irreducible polynomial over F_p");
        let mut irr = [0u64; MAX_N + 1];
        for (i, &v) in poly.iter().enumerate() {
            irr[i] = v;
        }
        Self { p, n, q, irr }
    }

    pub fn zero(&self) -> FqElem {
        FqElem::ZERO
    }

    pub fn one(&self) -> FqElem {
        FqElem::from_fp(1, self.p)
    }

    #[allow(clippy::wrong_self_convention)]
    pub fn from_fp(&self, v: u64) -> FqElem {
        FqElem::from_fp(v, self.p)
    }

    pub fn gen(&self) -> FqElem {
        let mut c = [0u64; MAX_N];
        if self.n == 1 {
            c[0] = 1;
        } else {
            c[1] = 1;
        }
        FqElem { c }
    }

    #[allow(clippy::wrong_self_convention)]
    pub fn from_index(&self, mut idx: u64) -> FqElem {
        let mut c = [0u64; MAX_N];
        for ci in c.iter_mut().take(self.n) {
            *ci = idx % self.p;
            idx /= self.p;
        }
        FqElem { c }
    }

    pub fn to_index(&self, a: &FqElem) -> usize {
        let mut idx = 0u64;
        for i in (0..self.n).rev() {
            idx = idx * self.p + a.c[i];
        }
        idx as usize
    }

    #[inline]
    pub fn add(&self, a: &FqElem, b: &FqElem) -> FqElem {
        let mut c = [0u64; MAX_N];
        for (i, ci) in c.iter_mut().enumerate().take(self.n) {
            *ci = fp_add(a.c[i], b.c[i], self.p);
        }
        FqElem { c }
    }

    #[inline]
    pub fn sub(&self, a: &FqElem, b: &FqElem) -> FqElem {
        let mut c = [0u64; MAX_N];
        for (i, ci) in c.iter_mut().enumerate().take(self.n) {
            *ci = fp_sub(a.c[i], b.c[i], self.p);
        }
        FqElem { c }
    }

    #[inline]
    pub fn neg(&self, a: &FqElem) -> FqElem {
        let mut c = [0u64; MAX_N];
        for (i, ci) in c.iter_mut().enumerate().take(self.n) {
            *ci = fp_neg(a.c[i], self.p);
        }
        FqElem { c }
    }

    #[inline]
    pub fn mul(&self, a: &FqElem, b: &FqElem) -> FqElem {
        if self.n == 1 {
            return self.from_fp(fp_mul(a.c[0], b.c[0], self.p));
        }
        let mut tmp = [0u64; 2 * MAX_N];
        for i in 0..self.n {
            let ai = a.c[i];
            if ai == 0 {
                continue;
            }
            for j in 0..self.n {
                let bj = b.c[j];
                if bj != 0 {
                    tmp[i + j] = fp_add(tmp[i + j], fp_mul(ai, bj, self.p), self.p);
                }
            }
        }
        for i in (self.n..(2 * self.n - 1)).rev() {
            let lead = tmp[i];
            if lead != 0 {
                let off = i - self.n;
                for j in 0..self.n {
                    if self.irr[j] != 0 {
                        tmp[off + j] = fp_sub(tmp[off + j], fp_mul(lead, self.irr[j], self.p), self.p);
                    }
                }
                tmp[i] = 0;
            }
        }
        let mut c = [0u64; MAX_N];
        c[..self.n].copy_from_slice(&tmp[..self.n]);
        FqElem { c }
    }

    #[inline]
    pub fn sqr(&self, a: &FqElem) -> FqElem {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: FqElem, mut exp: u128) -> FqElem {
        let mut res = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(&res, &base);
            }
            base = self.sqr(&base);
            exp >>= 1;
        }
        res
    }

    pub fn inv(&self, a: &FqElem) -> FqElem {
        assert!(!a.is_zero(), "FqCtx::inv on zero");
        if self.n == 1 {
            return self.from_fp(fp_inv(a.c[0], self.p));
        }
        // Extended Euclidean algorithm in F_p[t]
        let mut r0 = self.irr[..=self.n].to_vec();
        let mut r1 = a.c[..self.n].to_vec();
        fp_poly_trim(&mut r1);
        let mut t0 = vec![0u64];
        let mut t1 = vec![1u64];
        for _ in 0..64 {
            if r1.len() == 1 && r1[0] == 0 {
                break;
            }
            // Poly division r0 = q * r1 + rem
            let mut rem = r0.clone();
            let deg1 = r1.len() - 1;
            let inv_lead = fp_inv(r1[deg1], self.p);
            let mut q = if rem.len() >= r1.len() {
                vec![0u64; rem.len() - r1.len() + 1]
            } else {
                vec![0u64]
            };
            while rem.len() >= r1.len() && !(rem.len() == 1 && rem[0] == 0) {
                let off = rem.len() - r1.len();
                let fac = fp_mul(*rem.last().unwrap(), inv_lead, self.p);
                q[off] = fp_add(q[off], fac, self.p);
                for j in 0..r1.len() {
                    rem[off + j] = fp_sub(rem[off + j], fp_mul(fac, r1[j], self.p), self.p);
                }
                fp_poly_trim(&mut rem);
            }
            // t2 = t0 - q * t1
            let qt1 = fp_poly_mul_mod(&q, &t1, &self.irr[..=self.n], self.p);
            let mut t2 = vec![0u64; t0.len().max(qt1.len())];
            for (i, &v) in t0.iter().enumerate() {
                t2[i] = fp_add(t2[i], v, self.p);
            }
            for (i, &v) in qt1.iter().enumerate() {
                t2[i] = fp_sub(t2[i], v, self.p);
            }
            fp_poly_trim(&mut t2);
            r0 = r1;
            r1 = rem;
            t0 = t1;
            t1 = t2;
        }
        assert!(r0.len() == 1 && r0[0] != 0, "FqCtx::inv failed");
        let scale = fp_inv(r0[0], self.p);
        let mut c = [0u64; MAX_N];
        for (i, &v) in t0.iter().enumerate().take(self.n) {
            c[i] = fp_mul(v, scale, self.p);
        }
        FqElem { c }
    }

    pub fn frob(&self, a: &FqElem) -> FqElem {
        self.pow(*a, self.p as u128)
    }

    /// Trace Tr_{F_{p^n} / F_p}(a) as an element of F_p.
    pub fn trace_to_fp(&self, a: &FqElem) -> u64 {
        let mut acc = self.zero();
        let mut cur = *a;
        for _ in 0..self.n {
            acc = self.add(&acc, &cur);
            cur = self.frob(&cur);
        }
        debug_assert!(acc.is_in_prime_subfield());
        acc.c[0]
    }

    /// Square root in F_q (odd q) via Tonelli-Shanks.
    pub fn sqrt(&self, a: &FqElem) -> Option<FqElem> {
        if a.is_zero() {
            return Some(self.zero());
        }
        if self.n == 1 {
            return fp_sqrt(a.c[0], self.p).map(|v| self.from_fp(v));
        }
        let q = self.q as u128;
        let leg = self.pow(*a, (q - 1) / 2);
        if !leg.is_one() {
            return None;
        }
        if q % 4 == 3 {
            return Some(self.pow(*a, (q + 1) / 4));
        }
        let mut s = 0u32;
        let mut q_odd = q - 1;
        while q_odd & 1 == 0 {
            q_odd >>= 1;
            s += 1;
        }
        let mut z = self.zero();
        for idx in 2..self.q.min(10000) {
            let cand = self.from_index(idx);
            if !self.pow(cand, (q - 1) / 2).is_one() {
                z = cand;
                break;
            }
        }
        assert!(!z.is_zero(), "no non-residue found in F_q");
        let mut m = s;
        let mut c = self.pow(z, q_odd);
        let mut t = self.pow(*a, q_odd);
        let mut r = self.pow(*a, q_odd.div_ceil(2));
        for _ in 0..128 {
            if t.is_one() {
                return Some(r);
            }
            let mut i = 1u32;
            let mut t2 = self.sqr(&t);
            while i < m && !t2.is_one() {
                t2 = self.sqr(&t2);
                i += 1;
            }
            if i == m {
                return None;
            }
            let b = self.pow(c, 1u128 << (m - i - 1));
            m = i;
            c = self.sqr(&b);
            t = self.mul(&t, &c);
            r = self.mul(&r, &b);
        }
        None
    }

    /// Solve z^p - z = v in F_{p^n} (returns all p roots if Tr_{F_{p^n}/F_p}(v) == 0).
    pub fn solve_artin_schreier(&self, v: &FqElem) -> Vec<FqElem> {
        if self.trace_to_fp(v) != 0 {
            return Vec::new();
        }
        // Find alpha with Tr(alpha) == 1
        let mut alpha = self.zero();
        for idx in 1..self.q.min(10000) {
            let cand = self.from_index(idx);
            let tr = self.trace_to_fp(&cand);
            if tr != 0 {
                let inv_tr = self.from_fp(fp_inv(tr, self.p));
                alpha = self.mul(&cand, &inv_tr);
                break;
            }
        }
        assert!(!alpha.is_zero());
        // Hilbert 90 additive explicit solution:
        // z0 = - sum_{i=0}^{n-2} (sum_{j=0}^{i} v^{p^j}) * alpha^{p^{i+1}}
        // Let's verify z0^p - z0 = v!
        // z0^p - z0 = - sum_{i=0}^{n-2} (sum_{j=0}^i v^{p^{j+1}}) alpha^{p^{i+2}}
        //           + sum_{i=0}^{n-2} (sum_{j=0}^i v^{p^j}) alpha^{p^{i+1}}
        // Since Tr(v) = 0 and Tr(alpha) = 1, telescoping gives z0^p - z0 = v!
        let mut v_pows = Vec::with_capacity(self.n);
        let mut cur_v = *v;
        for _ in 0..self.n {
            v_pows.push(cur_v);
            cur_v = self.frob(&cur_v);
        }
        let mut a_pows = Vec::with_capacity(self.n);
        let mut cur_a = alpha;
        for _ in 0..self.n {
            a_pows.push(cur_a);
            cur_a = self.frob(&cur_a);
        }
        let mut z0 = self.zero();
        let mut partial_v = self.zero();
        for i in 0..(self.n.saturating_sub(1)) {
            partial_v = self.add(&partial_v, &v_pows[i]);
            let term = self.mul(&partial_v, &a_pows[i + 1]);
            z0 = self.sub(&z0, &term);
        }
        // Verify z0^p - z0 == v (handle sign convention cleanly)
        let check = self.sub(&self.frob(&z0), &z0);
        if check != *v {
            // Try negated z0
            let nz0 = self.neg(&z0);
            let check2 = self.sub(&self.frob(&nz0), &nz0);
            assert_eq!(check2, *v, "Artin-Schreier explicit root verification failed");
            z0 = nz0;
        }
        let mut roots = Vec::with_capacity(self.p as usize);
        for k in 0..self.p {
            roots.push(self.add(&z0, &self.from_fp(k)));
        }
        roots
    }
}

// ============================================================================
// Relative Extension Field F_{q^k} = F_q[u] / (P(u)) (k <= 5)
// ============================================================================

pub const MAX_K: usize = 6;

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct FqkElem {
    pub c: [FqElem; MAX_K],
}

impl FqkElem {
    pub const ZERO: Self = Self {
        c: [FqElem::ZERO; MAX_K],
    };

    pub fn from_fq(v: FqElem) -> Self {
        let mut c = [FqElem::ZERO; MAX_K];
        c[0] = v;
        Self { c }
    }

    pub fn is_zero(&self) -> bool {
        self.c.iter().all(|x| x.is_zero())
    }
}

#[derive(Clone, Debug)]
pub struct FqkCtx {
    pub base: FqCtx,
    pub k: usize,
    pub qk: u64,
    /// Monic irreducible polynomial over F_q of degree k (`irr[k] = 1`).
    pub irr: [FqElem; MAX_K + 1],
}

fn fq_poly_trim(a: &mut Vec<FqElem>) {
    while a.len() > 1 && a.last().unwrap().is_zero() {
        a.pop();
    }
}

fn fq_poly_mul_mod(a: &[FqElem], b: &[FqElem], m: &[FqElem], ctx: &FqCtx) -> Vec<FqElem> {
    let deg_m = m.len() - 1;
    let mut res = vec![ctx.zero(); a.len() + b.len()];
    for (i, ai) in a.iter().enumerate() {
        if ai.is_zero() {
            continue;
        }
        for (j, bj) in b.iter().enumerate() {
            if bj.is_zero() {
                continue;
            }
            let prod = ctx.mul(ai, bj);
            res[i + j] = ctx.add(&res[i + j], &prod);
        }
    }
    for i in (deg_m..res.len()).rev() {
        let lead = res[i];
        if !lead.is_zero() {
            let off = i - deg_m;
            for j in 0..=deg_m {
                let sub = ctx.mul(&lead, &m[j]);
                res[off + j] = ctx.sub(&res[off + j], &sub);
            }
        }
    }
    res.truncate(deg_m);
    fq_poly_trim(&mut res);
    res
}

fn fq_poly_pow_x_mod(mut exp: u128, m: &[FqElem], ctx: &FqCtx) -> Vec<FqElem> {
    let mut res = vec![ctx.one()];
    let mut base = if m.len() == 2 {
        vec![ctx.neg(&m[0])]
    } else {
        vec![ctx.zero(), ctx.one()]
    };
    while exp > 0 {
        if exp & 1 == 1 {
            res = fq_poly_mul_mod(&res, &base, m, ctx);
        }
        base = fq_poly_mul_mod(&base, &base, m, ctx);
        exp >>= 1;
    }
    res
}

fn fq_poly_rem(a: &[FqElem], b: &[FqElem], ctx: &FqCtx) -> Vec<FqElem> {
    let mut r = a.to_vec();
    fq_poly_trim(&mut r);
    let mut d = b.to_vec();
    fq_poly_trim(&mut d);
    let deg_d = d.len() - 1;
    let inv_lead = ctx.inv(&d[deg_d]);
    for _ in 0..(r.len() + 2) {
        fq_poly_trim(&mut r);
        if r.len() < d.len() || (r.len() == 1 && r[0].is_zero()) {
            break;
        }
        let off = r.len() - d.len();
        let fac = ctx.mul(r.last().unwrap(), &inv_lead);
        for j in 0..d.len() {
            let sub = ctx.mul(&fac, &d[j]);
            r[off + j] = ctx.sub(&r[off + j], &sub);
        }
    }
    fq_poly_trim(&mut r);
    r
}

fn fq_poly_gcd(a: &[FqElem], b: &[FqElem], ctx: &FqCtx) -> Vec<FqElem> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    fq_poly_trim(&mut x);
    fq_poly_trim(&mut y);
    for _ in 0..64 {
        if y.len() == 1 && y[0].is_zero() {
            break;
        }
        let r = fq_poly_rem(&x, &y, ctx);
        x = y;
        y = r;
    }
    if let Some(lead) = x.last().copied() {
        if !lead.is_zero() {
            let inv = ctx.inv(&lead);
            for v in &mut x {
                *v = ctx.mul(v, &inv);
            }
        }
    }
    x
}

fn fq_poly_is_irreducible(m: &[FqElem], ctx: &FqCtx) -> bool {
    let k = m.len() - 1;
    if k == 1 {
        return true;
    }
    let q_pow_k = (ctx.q as u128).pow(k as u32);
    let xp = fq_poly_pow_x_mod(q_pow_k, m, ctx);
    if !(xp.len() == 2 && xp[0].is_zero() && xp[1].is_one()) {
        return false;
    }
    for (r, _) in factor_u64(k as u64) {
        let e = (k as u64 / r) as u32;
        let q_pow_e = (ctx.q as u128).pow(e);
        let mut xpe = fq_poly_pow_x_mod(q_pow_e, m, ctx);
        if xpe.len() < 2 {
            xpe.resize(2, ctx.zero());
        }
        xpe[1] = ctx.sub(&xpe[1], &ctx.one());
        fq_poly_trim(&mut xpe);
        let g = fq_poly_gcd(&xpe, m, ctx);
        if g.len() != 1 || !g[0].is_one() {
            return false;
        }
    }
    true
}

impl FqkCtx {
    pub fn new(base: FqCtx, k: usize) -> Self {
        assert!((1..=MAX_K).contains(&k));
        let qk = (base.q as u128).pow(k as u32) as u64;
        if k == 1 {
            let mut irr = [FqElem::ZERO; MAX_K + 1];
            irr[1] = base.one();
            return Self { base, k, qk, irr };
        }
        let mut found: Option<Vec<FqElem>> = None;
        let max_c = base.q.min(512);
        // Binomials u^k + c
        for idx in 1..max_c {
            let c = base.from_index(idx);
            let mut m = vec![base.zero(); k + 1];
            m[0] = c;
            m[k] = base.one();
            if fq_poly_is_irreducible(&m, &base) {
                found = Some(m);
                break;
            }
        }
        // Trinomials u^k + b u + c
        if found.is_none() {
            'outer: for b_idx in 1..max_c {
                let b = base.from_index(b_idx);
                for c_idx in 1..max_c {
                    let c = base.from_index(c_idx);
                    let mut m = vec![base.zero(); k + 1];
                    m[0] = c;
                    m[1] = b;
                    m[k] = base.one();
                    if fq_poly_is_irreducible(&m, &base) {
                        found = Some(m);
                        break 'outer;
                    }
                }
            }
        }
        // 4-nomials u^k + a u^2 + b u + c
        if found.is_none() && k >= 3 {
            'outer4: for a_idx in 1..max_c.min(64) {
                let a = base.from_index(a_idx);
                for b_idx in 0..max_c.min(64) {
                    let b = base.from_index(b_idx);
                    for c_idx in 1..max_c.min(64) {
                        let c = base.from_index(c_idx);
                        let mut m = vec![base.zero(); k + 1];
                        m[0] = c;
                        m[1] = b;
                        m[2] = a;
                        m[k] = base.one();
                        if fq_poly_is_irreducible(&m, &base) {
                            found = Some(m);
                            break 'outer4;
                        }
                    }
                }
            }
        }
        // Deterministic random monic fallback
        if found.is_none() {
            let mut rng = SplitMix64::new(0x1234_5678_9abc_def0 ^ base.q ^ (k as u64));
            for _ in 0..10_000 {
                let mut m = vec![base.zero(); k + 1];
                m[0] = base.from_index(1 + rng.gen_range(base.q - 1));
                for mi in m.iter_mut().take(k).skip(1) {
                    *mi = base.from_index(rng.gen_range(base.q));
                }
                m[k] = base.one();
                if fq_poly_is_irreducible(&m, &base) {
                    found = Some(m);
                    break;
                }
            }
        }
        let poly = found.unwrap_or_else(|| {
            panic!(
                "failed to find irreducible polynomial of degree {k} over F_{}^{}",
                base.p, base.n
            )
        });
        let mut irr = [FqElem::ZERO; MAX_K + 1];
        for (i, &v) in poly.iter().enumerate() {
            irr[i] = v;
        }
        Self { base, k, qk, irr }
    }

    pub fn zero(&self) -> FqkElem {
        FqkElem::ZERO
    }

    pub fn one(&self) -> FqkElem {
        FqkElem::from_fq(self.base.one())
    }

    pub fn embed(&self, v: FqElem) -> FqkElem {
        FqkElem::from_fq(v)
    }

    #[allow(clippy::wrong_self_convention)]
    pub fn from_index(&self, mut idx: u64) -> FqkElem {
        let mut c = [FqElem::ZERO; MAX_K];
        for ci in c.iter_mut().take(self.k) {
            *ci = self.base.from_index(idx % self.base.q);
            idx /= self.base.q;
        }
        FqkElem { c }
    }

    pub fn to_index(&self, a: &FqkElem) -> usize {
        let mut idx = 0usize;
        let q = self.base.q as usize;
        for i in (0..self.k).rev() {
            idx = idx * q + self.base.to_index(&a.c[i]);
        }
        idx
    }

    #[inline]
    pub fn add(&self, a: &FqkElem, b: &FqkElem) -> FqkElem {
        let mut c = [FqElem::ZERO; MAX_K];
        for (i, ci) in c.iter_mut().enumerate().take(self.k) {
            *ci = self.base.add(&a.c[i], &b.c[i]);
        }
        FqkElem { c }
    }

    #[inline]
    pub fn sub(&self, a: &FqkElem, b: &FqkElem) -> FqkElem {
        let mut c = [FqElem::ZERO; MAX_K];
        for (i, ci) in c.iter_mut().enumerate().take(self.k) {
            *ci = self.base.sub(&a.c[i], &b.c[i]);
        }
        FqkElem { c }
    }

    #[inline]
    pub fn mul_scalar(&self, s: &FqElem, a: &FqkElem) -> FqkElem {
        let mut c = [FqElem::ZERO; MAX_K];
        for (i, ci) in c.iter_mut().enumerate().take(self.k) {
            *ci = self.base.mul(s, &a.c[i]);
        }
        FqkElem { c }
    }

    #[inline]
    pub fn mul(&self, a: &FqkElem, b: &FqkElem) -> FqkElem {
        if self.k == 1 {
            return FqkElem::from_fq(self.base.mul(&a.c[0], &b.c[0]));
        }
        let mut tmp = [FqElem::ZERO; 2 * MAX_K];
        for i in 0..self.k {
            if a.c[i].is_zero() {
                continue;
            }
            for j in 0..self.k {
                if !b.c[j].is_zero() {
                    let prod = self.base.mul(&a.c[i], &b.c[j]);
                    tmp[i + j] = self.base.add(&tmp[i + j], &prod);
                }
            }
        }
        for i in (self.k..(2 * self.k - 1)).rev() {
            let lead = tmp[i];
            if !lead.is_zero() {
                let off = i - self.k;
                for j in 0..self.k {
                    if !self.irr[j].is_zero() {
                        let sub = self.base.mul(&lead, &self.irr[j]);
                        tmp[off + j] = self.base.sub(&tmp[off + j], &sub);
                    }
                }
                tmp[i] = FqElem::ZERO;
            }
        }
        let mut c = [FqElem::ZERO; MAX_K];
        c[..self.k].copy_from_slice(&tmp[..self.k]);
        FqkElem { c }
    }

    #[inline]
    pub fn sqr(&self, a: &FqkElem) -> FqkElem {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: FqkElem, mut exp: u128) -> FqkElem {
        let mut res = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(&res, &base);
            }
            base = self.sqr(&base);
            exp >>= 1;
        }
        res
    }

    /// Trace Tr_{F_{q^k} / F_p}(a) as u64 in F_p.
    pub fn trace_to_fp(&self, a: &FqkElem) -> u64 {
        let mut acc = self.zero();
        let mut cur = *a;
        let q = self.base.q as u128;
        for _ in 0..self.k {
            acc = self.add(&acc, &cur);
            cur = self.pow(cur, q);
        }
        self.base.trace_to_fp(&acc.c[0])
    }

    /// Precompute a generator of F_{q^k}^* for multiplicative character evaluation.
    pub fn multiplicative_generator(&self) -> FqkElem {
        let ord = self.qk - 1;
        let facs = factor_u64(ord);
        for idx in 1..self.qk {
            let cand = self.from_index(idx);
            let mut ok = true;
            for &(pr, _) in &facs {
                if self.pow(cand, (ord / pr) as u128) == self.one() {
                    ok = false;
                    break;
                }
            }
            if ok {
                return cand;
            }
        }
        panic!("no multiplicative generator found in F_qk");
    }
}

// ============================================================================
// Exact Cyclotomic Ring Z[zeta_ell] for prime ell in {3, 5, 7}
// Represented modulo Phi_ell(z) = 1 + z + ... + z^{ell-1} (rank ell - 1).
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CycInt {
    pub ell: usize,
    pub c: [i128; 6], // uses indices 0..(ell - 1)
}

impl CycInt {
    pub fn zero(ell: usize) -> Self {
        Self { ell, c: [0; 6] }
    }

    pub fn from_int(ell: usize, v: i128) -> Self {
        let mut c = [0i128; 6];
        c[0] = v;
        Self { ell, c }
    }

    pub fn zeta_pow(ell: usize, exp: usize) -> Self {
        let r = exp % ell;
        let mut c = [0i128; 6];
        if r < ell - 1 {
            c[r] = 1;
        } else {
            // zeta^{ell - 1} = -(1 + zeta + ... + zeta^{ell - 2})
            for ci in c.iter_mut().take(ell - 1) {
                *ci = -1;
            }
        }
        Self { ell, c }
    }

    pub fn is_zero(&self) -> bool {
        self.c[..(self.ell - 1)].iter().all(|&x| x == 0)
    }

    pub fn as_int(&self) -> Option<i128> {
        if self.c[1..(self.ell - 1)].iter().all(|&x| x == 0) {
            Some(self.c[0])
        } else {
            None
        }
    }

    pub fn add(&self, o: &Self) -> Self {
        debug_assert_eq!(self.ell, o.ell);
        let mut c = [0i128; 6];
        for (i, ci) in c.iter_mut().enumerate().take(self.ell - 1) {
            *ci = self.c[i] + o.c[i];
        }
        Self { ell: self.ell, c }
    }

    #[cfg(test)]
    pub fn sub(&self, o: &Self) -> Self {
        debug_assert_eq!(self.ell, o.ell);
        let mut c = [0i128; 6];
        for (i, ci) in c.iter_mut().enumerate().take(self.ell - 1) {
            *ci = self.c[i] - o.c[i];
        }
        Self { ell: self.ell, c }
    }

    pub fn neg(&self) -> Self {
        let mut c = [0i128; 6];
        for (i, ci) in c.iter_mut().enumerate().take(self.ell - 1) {
            *ci = -self.c[i];
        }
        Self { ell: self.ell, c }
    }

    pub fn mul(&self, o: &Self) -> Self {
        debug_assert_eq!(self.ell, o.ell);
        let d = self.ell - 1;
        let mut raw = [0i128; 12];
        for i in 0..d {
            for j in 0..d {
                raw[(i + j) % self.ell] += self.c[i] * o.c[j];
            }
        }
        let top = raw[d];
        let mut c = [0i128; 6];
        for i in 0..d {
            c[i] = raw[i] - top;
        }
        Self { ell: self.ell, c }
    }

    pub fn div_exact_int(&self, k: i128) -> Self {
        let mut c = [0i128; 6];
        for (i, ci) in c.iter_mut().enumerate().take(self.ell - 1) {
            assert_eq!(self.c[i] % k, 0, "CycInt::div_exact_int not divisible");
            *ci = self.c[i] / k;
        }
        Self { ell: self.ell, c }
    }

    /// Galois automorphism sigma_a: zeta -> zeta^a (for 1 <= a < ell).
    pub fn galois_conj(&self, a: usize) -> Self {
        let mut res = Self::zero(self.ell);
        for i in 0..(self.ell - 1) {
            if self.c[i] != 0 {
                let zp = Self::zeta_pow(self.ell, (i * a) % self.ell);
                let term = zp.mul(&Self::from_int(self.ell, self.c[i]));
                res = res.add(&term);
            }
        }
        res
    }

    /// Complex conjugate: zeta -> zeta^{ell - 1}.
    pub fn conj(&self) -> Self {
        self.galois_conj(self.ell - 1)
    }

    /// Exact division `self / denom` in `Q(zeta_ell)`, requiring result in `Z[zeta_ell]`.
    pub fn div_exact_cyc(&self, denom: &Self) -> Option<Self> {
        debug_assert_eq!(self.ell, denom.ell);
        if denom.is_zero() {
            return None;
        }
        // Compute N(denom) = prod_{a=1}^{ell-1} sigma_a(denom) in Z, and cofactor
        let mut cofac = Self::from_int(self.ell, 1);
        for a in 2..self.ell {
            cofac = cofac.mul(&denom.galois_conj(a));
        }
        let norm_cyc = denom.mul(&cofac);
        let norm_int = norm_cyc.as_int()?;
        if norm_int == 0 {
            return None;
        }
        let num = self.mul(&cofac);
        let mut c = [0i128; 6];
        for (i, ci) in c.iter_mut().enumerate().take(self.ell - 1) {
            if num.c[i] % norm_int != 0 {
                return None;
            }
            *ci = num.c[i] / norm_int;
        }
        Some(Self { ell: self.ell, c })
    }
}

/// Multiply two polynomials over `Z[zeta_ell]`.
pub fn cyc_poly_mul(a: &[CycInt], b: &[CycInt], ell: usize) -> Vec<CycInt> {
    let mut res = vec![CycInt::zero(ell); a.len() + b.len() - 1];
    for (i, ai) in a.iter().enumerate() {
        for (j, bj) in b.iter().enumerate() {
            res[i + j] = res[i + j].add(&ai.mul(bj));
        }
    }
    res
}

/// Exact integer polynomial arithmetic `Z[T]`.
pub fn int_poly_mul(a: &[i128], b: &[i128]) -> Vec<i128> {
    let mut res = vec![0i128; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            res[i + j] += ai * bj;
        }
    }
    res
}

/// Check exact divisibility `divisor | dividend` in `Z[T]`, returning quotient if exact.
pub fn int_poly_div_exact(dividend: &[i128], divisor: &[i128]) -> Option<Vec<i128>> {
    if divisor.is_empty() || *divisor.last().unwrap() == 0 {
        return None;
    }
    let mut rem = dividend.to_vec();
    while rem.len() > 1 && *rem.last().unwrap() == 0 {
        rem.pop();
    }
    if rem.len() < divisor.len() {
        return if rem.iter().all(|&x| x == 0) {
            Some(vec![0])
        } else {
            None
        };
    }
    let q_len = rem.len() - divisor.len() + 1;
    let mut q = vec![0i128; q_len];
    let lead = *divisor.last().unwrap();
    for i in (0..q_len).rev() {
        let top = rem[i + divisor.len() - 1];
        if top % lead != 0 {
            return None;
        }
        let coeff = top / lead;
        q[i] = coeff;
        for j in 0..divisor.len() {
            rem[i + j] -= coeff * divisor[j];
        }
    }
    if rem.iter().all(|&x| x == 0) {
        Some(q)
    } else {
        None
    }
}

/// Check palindromic Hasse-Weil functional equation `c_{2g - j} = q^{g - j} * c_j` for all `j`.
pub fn check_lpoly_palindrome(lpoly: &[i128], q: u64, g: usize) -> bool {
    if lpoly.len() != 2 * g + 1 {
        return false;
    }
    if lpoly[0] != 1 {
        return false;
    }
    let q128 = q as i128;
    for j in 0..=g {
        let qpow = q128.pow((g - j) as u32);
        if lpoly[2 * g - j] != lpoly[j] * qpow {
            return false;
        }
    }
    true
}

/// Compute `p`-rank = `deg(L_C(T) mod p)` from an integer L-polynomial.
pub fn lpoly_p_rank(lpoly: &[i128], p: u64) -> usize {
    let p128 = p as i128;
    let mut deg = 0usize;
    for (i, &c) in lpoly.iter().enumerate() {
        if c.rem_euclid(p128) != 0 {
            deg = i;
        }
    }
    deg
}

/// Compute `#C(F_{q^k})` predicted by an integer L-polynomial `L_C(T) = 1 + c_1 T + ... + c_{2g} T^{2g}`.
pub fn lpoly_predict_point_counts(lpoly: &[i128], q: u64, max_k: usize) -> Vec<u64> {
    let mut s_vals = vec![0i128; max_k + 1];
    for k in 1..=max_k {
        let ck = if k < lpoly.len() { lpoly[k] } else { 0 };
        let mut sum = -(k as i128) * ck;
        for j in 1..k {
            let cj = if j < lpoly.len() { lpoly[j] } else { 0 };
            sum -= cj * s_vals[k - j];
        }
        s_vals[k] = sum;
    }
    let mut counts = Vec::with_capacity(max_k);
    for (k, &sk) in s_vals.iter().enumerate().take(max_k + 1).skip(1) {
        let qk = (q as i128).pow(k as u32);
        let n_k = qk + 1 - sk;
        assert!(n_k >= 0, "negative predicted point count");
        counts.push(n_k as u64);
    }
    counts
}

/// Reconstruct integer `L_C(T)` of genus `g` directly from `N_1..N_g` via Newton identities.
pub fn lpoly_from_point_counts(counts: &[u64], q: u64, g: usize) -> Option<Vec<i128>> {
    if counts.len() < g {
        return None;
    }
    let mut s = vec![0i128; g + 1];
    for k in 1..=g {
        let qk = (q as i128).pow(k as u32);
        s[k] = qk + 1 - counts[k - 1] as i128;
    }
    let mut c = vec![0i128; 2 * g + 1];
    c[0] = 1;
    for k in 1..=g {
        let mut num = 0i128;
        for j in 1..=k {
            num -= c[k - j] * s[j];
        }
        if num % (k as i128) != 0 {
            return None;
        }
        c[k] = num / (k as i128);
    }
    let q128 = q as i128;
    for j in 0..g {
        c[2 * g - j] = c[j] * q128.pow((g - j) as u32);
    }
    Some(c)
}

// ============================================================================
// Exact Arbitrary-Precision Signed Integer (base 10^9) for High-Degree L_C(T)
// (prevents i128 overflow on Weil-descent g = 27, 37, 40 where q^g ~ 10^57)
// ============================================================================

const BIG_BASE: u64 = 1_000_000_000;

#[derive(Clone, PartialEq, Eq, Debug)]
pub struct BigInt {
    pub neg: bool,
    pub d: Vec<u32>, // little-endian base 10^9, trimmed (0 is neg=false, d=[])
}

impl BigInt {
    pub fn zero() -> Self {
        Self {
            neg: false,
            d: Vec::new(),
        }
    }

    pub fn from_i128(v: i128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let neg = v < 0;
        let mut mag = v.unsigned_abs();
        let mut d = Vec::new();
        while mag > 0 {
            d.push((mag % BIG_BASE as u128) as u32);
            mag /= BIG_BASE as u128;
        }
        Self { neg, d }
    }

    pub fn is_zero(&self) -> bool {
        self.d.is_empty()
    }

    fn trim(&mut self) {
        while self.d.last() == Some(&0) {
            self.d.pop();
        }
        if self.d.is_empty() {
            self.neg = false;
        }
    }

    fn cmp_abs(a: &[u32], b: &[u32]) -> std::cmp::Ordering {
        if a.len() != b.len() {
            return a.len().cmp(&b.len());
        }
        for (&x, &y) in a.iter().rev().zip(b.iter().rev()) {
            if x != y {
                return x.cmp(&y);
            }
        }
        std::cmp::Ordering::Equal
    }

    fn add_abs(a: &[u32], b: &[u32]) -> Vec<u32> {
        let n = a.len().max(b.len());
        let mut res = Vec::with_capacity(n + 1);
        let mut carry = 0u64;
        for i in 0..n {
            let s = carry
                + a.get(i).copied().unwrap_or(0) as u64
                + b.get(i).copied().unwrap_or(0) as u64;
            res.push((s % BIG_BASE) as u32);
            carry = s / BIG_BASE;
        }
        if carry > 0 {
            res.push(carry as u32);
        }
        res
    }

    fn sub_abs(a: &[u32], b: &[u32]) -> Vec<u32> {
        // Assumes |a| >= |b|
        let mut res = Vec::with_capacity(a.len());
        let mut borrow = 0i64;
        for (i, &ai) in a.iter().enumerate() {
            let mut diff =
                ai as i64 - b.get(i).copied().unwrap_or(0) as i64 - borrow;
            if diff < 0 {
                diff += BIG_BASE as i64;
                borrow = 1;
            } else {
                borrow = 0;
            }
            res.push(diff as u32);
        }
        res
    }

    pub fn add(&self, o: &Self) -> Self {
        if self.neg == o.neg {
            let mut r = Self {
                neg: self.neg,
                d: Self::add_abs(&self.d, &o.d),
            };
            r.trim();
            r
        } else {
            match Self::cmp_abs(&self.d, &o.d) {
                std::cmp::Ordering::Equal => Self::zero(),
                std::cmp::Ordering::Greater => {
                    let mut r = Self {
                        neg: self.neg,
                        d: Self::sub_abs(&self.d, &o.d),
                    };
                    r.trim();
                    r
                }
                std::cmp::Ordering::Less => {
                    let mut r = Self {
                        neg: o.neg,
                        d: Self::sub_abs(&o.d, &self.d),
                    };
                    r.trim();
                    r
                }
            }
        }
    }

    pub fn sub(&self, o: &Self) -> Self {
        let mut neg_o = o.clone();
        if !neg_o.is_zero() {
            neg_o.neg = !neg_o.neg;
        }
        self.add(&neg_o)
    }

    pub fn mul(&self, o: &Self) -> Self {
        if self.is_zero() || o.is_zero() {
            return Self::zero();
        }
        let mut res = vec![0u64; self.d.len() + o.d.len()];
        for (i, &ai) in self.d.iter().enumerate() {
            for (j, &bj) in o.d.iter().enumerate() {
                res[i + j] += ai as u64 * bj as u64;
            }
        }
        let mut d = Vec::with_capacity(res.len());
        let mut carry = 0u64;
        for &v in &res {
            let s = v + carry;
            d.push((s % BIG_BASE) as u32);
            carry = s / BIG_BASE;
        }
        while carry > 0 {
            d.push((carry % BIG_BASE) as u32);
            carry /= BIG_BASE;
        }
        let mut r = Self {
            neg: self.neg ^ o.neg,
            d,
        };
        r.trim();
        r
    }

    pub fn pow_u32(&self, mut exp: u32) -> Self {
        let mut res = Self::from_i128(1);
        let mut base = self.clone();
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(&base);
            }
            base = base.mul(&base);
            exp >>= 1;
        }
        res
    }

    pub fn div_exact_u64(&self, k: u64) -> Option<Self> {
        if self.is_zero() {
            return Some(Self::zero());
        }
        let mut q = vec![0u32; self.d.len()];
        let mut rem = 0u128;
        let k128 = k as u128;
        for i in (0..self.d.len()).rev() {
            let cur = rem * BIG_BASE as u128 + self.d[i] as u128;
            q[i] = (cur / k128) as u32;
            rem = cur % k128;
        }
        if rem != 0 {
            return None;
        }
        let mut r = Self {
            neg: self.neg,
            d: q,
        };
        r.trim();
        Some(r)
    }

    pub fn rem_euclid_u64(&self, m: u64) -> u64 {
        let mut rem = 0u128;
        let m128 = m as u128;
        for &digit in self.d.iter().rev() {
            rem = (rem * BIG_BASE as u128 + digit as u128) % m128;
        }
        let r = rem as u64;
        if self.neg && r != 0 {
            m - r
        } else {
            r
        }
    }
}

pub fn big_poly_mul(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let mut res = vec![BigInt::zero(); a.len() + b.len() - 1];
    for (i, ai) in a.iter().enumerate() {
        if ai.is_zero() {
            continue;
        }
        for (j, bj) in b.iter().enumerate() {
            if !bj.is_zero() {
                res[i + j] = res[i + j].add(&ai.mul(bj));
            }
        }
    }
    res
}

pub fn big_poly_div_exact_small_lead(dividend: &[BigInt], divisor: &[i128]) -> Option<Vec<BigInt>> {
    let mut rem = dividend.to_vec();
    while rem.len() > 1 && rem.last().unwrap().is_zero() {
        rem.pop();
    }
    if rem.len() < divisor.len() {
        return None;
    }
    let lead = *divisor.last().unwrap();
    assert!(lead > 0);
    let q_len = rem.len() - divisor.len() + 1;
    let mut q = vec![BigInt::zero(); q_len];
    let div_big: Vec<BigInt> = divisor.iter().map(|&v| BigInt::from_i128(v)).collect();
    for i in (0..q_len).rev() {
        let top = rem[i + divisor.len() - 1].clone();
        let coeff = top.div_exact_u64(lead as u64)?;
        q[i] = coeff.clone();
        for j in 0..divisor.len() {
            rem[i + j] = rem[i + j].sub(&coeff.mul(&div_big[j]));
        }
    }
    if rem.iter().all(BigInt::is_zero) {
        Some(q)
    } else {
        None
    }
}

pub fn check_lpoly_palindrome_big(lpoly: &[BigInt], q: u64, g: usize) -> bool {
    if lpoly.len() != 2 * g + 1 || lpoly[0] != BigInt::from_i128(1) {
        return false;
    }
    let qb = BigInt::from_i128(q as i128);
    for j in 0..=g {
        let qpow = qb.pow_u32((g - j) as u32);
        if lpoly[2 * g - j] != lpoly[j].mul(&qpow) {
            return false;
        }
    }
    true
}

pub fn lpoly_p_rank_big(lpoly: &[BigInt], p: u64) -> usize {
    let mut deg = 0usize;
    for (i, c) in lpoly.iter().enumerate() {
        if c.rem_euclid_u64(p) != 0 {
            deg = i;
        }
    }
    deg
}

pub fn lpoly_predict_point_counts_big(lpoly: &[BigInt], q: u64, max_k: usize) -> Vec<u64> {
    let mut s_vals = vec![BigInt::zero(); max_k + 1];
    for k in 1..=max_k {
        let ck = lpoly.get(k).cloned().unwrap_or_else(BigInt::zero);
        let mut sum = BigInt::from_i128(-(k as i128)).mul(&ck);
        for j in 1..k {
            let cj = lpoly.get(j).cloned().unwrap_or_else(BigInt::zero);
            sum = sum.sub(&cj.mul(&s_vals[k - j]));
        }
        s_vals[k] = sum;
    }
    let qb = BigInt::from_i128(q as i128);
    let one = BigInt::from_i128(1);
    let mut counts = Vec::with_capacity(max_k);
    for (k, sk) in s_vals.iter().enumerate().take(max_k + 1).skip(1) {
        let nk = qb.pow_u32(k as u32).add(&one).sub(sk);
        assert!(!nk.neg, "negative predicted point count");
        let mut val = 0u64;
        for &digit in nk.d.iter().rev() {
            val = val * BIG_BASE + digit as u64;
        }
        counts.push(val);
    }
    counts
}
