#![forbid(unsafe_code)]

use std::cell::Cell;

thread_local! {
    static FPM_COUNT: Cell<u64> = const { Cell::new(0) };
}

#[inline]
pub fn reset_fpm() {
    FPM_COUNT.with(|c| c.set(0));
}

#[inline]
pub fn get_fpm() -> u64 {
    FPM_COUNT.with(|c| c.get())
}

#[inline]
pub fn tick_fpm(n: u64) {
    FPM_COUNT.with(|c| c.set(c.get() + n));
}

#[derive(Clone, Copy, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.state;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.state = x;
        x
    }

    pub fn range(&mut self, bound: u64) -> u64 {
        self.next_u64() % bound
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    tick_fpm(1);
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul(res, base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_mul(base, base, p);
        }
    }
    res
}

pub fn fp_inv(a: u64, p: u64) -> u64 {
    assert!(a != 0, "inversion of zero in F_p");
    fp_pow(a, p - 2, p)
}

/// Legendre symbol (a / p) in {-1, 0, 1} for odd prime p.
pub fn fp_legendre(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = fp_pow(a, (p - 1) / 2, p);
    if v == 1 { 1 } else { -1 }
}

/// Polynomial operations over F_p (dense, little-endian: coeffs[i] * x^i).
pub fn poly_trim(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

pub fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let len = a.len().max(b.len());
    let mut out = vec![0u64; len];
    for i in 0..len {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = fp_sub(av, bv, p);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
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
            let prod = fp_mul(ai, bj, p);
            out[i + j] = fp_add(out[i + j], prod, p);
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_rem(a: &[u64], m: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let mut m_t = m.to_vec();
    poly_trim(&mut m_t);
    if m_t.is_empty() {
        panic!("polynomial mod zero");
    }
    let dm = m_t.len() - 1;
    let lead_inv = fp_inv(m_t[dm], p);
    while r.len() > dm {
        let dr = r.len() - 1;
        let coeff = fp_mul(r[dr], lead_inv, p);
        let shift = dr - dm;
        for (i, &mi) in m_t.iter().enumerate() {
            let sub = fp_mul(coeff, mi, p);
            r[i + shift] = fp_sub(r[i + shift], sub, p);
        }
        poly_trim(&mut r);
    }
    r
}

pub fn poly_monic(a: &[u64], p: u64) -> Vec<u64> {
    let mut out = a.to_vec();
    poly_trim(&mut out);
    if let Some(&lead) = out.last() {
        let inv = fp_inv(lead, p);
        for c in &mut out {
            *c = fp_mul(*c, inv, p);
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

pub fn poly_pow_mod(mut base: Vec<u64>, mut exp: u128, modulus: &[u64], p: u64) -> Vec<u64> {
    let mut res = vec![1u64];
    base = poly_rem(&base, modulus, p);
    while exp > 0 {
        if exp & 1 == 1 {
            res = poly_rem(&poly_mul(&res, &base, p), modulus, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = poly_rem(&poly_mul(&base, &base, p), modulus, p);
        }
    }
    res
}

pub fn poly_deriv(a: &[u64], p: u64) -> Vec<u64> {
    if a.len() <= 1 {
        return vec![];
    }
    let mut out = Vec::with_capacity(a.len() - 1);
    for (i, &ai) in a.iter().enumerate().skip(1) {
        out.push(fp_mul(ai, (i as u64) % p, p));
    }
    poly_trim(&mut out);
    out
}

pub fn poly_eval(a: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        acc = fp_add(fp_mul(acc, x, p), c, p);
    }
    acc
}

pub fn poly_is_separable(a: &[u64], p: u64) -> bool {
    let d = poly_deriv(a, p);
    poly_gcd(a, &d, p).len() == 1
}

/// Rabin irreducibility test for monic polynomial f of degree n over F_p.
pub fn poly_is_irreducible(f: &[u64], p: u64) -> bool {
    let n = f.len() - 1;
    if n <= 1 {
        return n == 1;
    }
    // Check gcd(f, x^{p^k} - x) == 1 for k = 1..=n/2
    let x = vec![0u64, 1u64];
    let mut cur = x.clone();
    for k in 1..=(n / 2) {
        cur = poly_pow_mod(cur, p as u128, f, p);
        let diff = poly_sub(&cur, &x, p);
        let g = poly_gcd(f, &diff, p);
        if g.len() > 1 {
            return false;
        }
        let _ = k;
    }
    // Check x^{p^n} == x mod f
    let mut full = cur;
    for _ in (n / 2 + 1)..=n {
        full = poly_pow_mod(full, p as u128, f, p);
    }
    poly_sub(&full, &x, p).is_empty()
}

/// Fixed-max-degree extension field F_{p^n} (n <= 5).
#[derive(Clone, Debug)]
pub struct FextCtx {
    pub p: u64,
    pub n: usize,
    pub modulus: [u64; 6], // monic of degree n
    pub frob_x: [Fext; 5], // x^{i*p} mod modulus for i = 0..n
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fext {
    pub c: [u64; 5],
}

impl Fext {
    pub const ZERO: Self = Self { c: [0; 5] };
    pub const ONE: Self = Self { c: [1, 0, 0, 0, 0] };

    pub fn from_fp(a: u64, p: u64) -> Self {
        let mut c = [0u64; 5];
        c[0] = a % p;
        Self { c }
    }

    pub fn is_zero(&self) -> bool {
        self.c == [0; 5]
    }
}

impl FextCtx {
    /// Deterministically find the first monic irreducible polynomial of degree n over F_p.
    pub fn new(p: u64, n: usize) -> Self {
        assert!((2..=5).contains(&n));
        let mut found = None;
        // Prefer sparse trinomials x^n + a*x + b or x^n + b
        'outer: for b in 1..p {
            for a in 0..p {
                let mut f = vec![0u64; n + 1];
                f[0] = b;
                f[1] = a;
                f[n] = 1;
                if poly_is_irreducible(&f, p) {
                    found = Some(f);
                    break 'outer;
                }
            }
        }
        // Fallback: enumerate x^n + c_{n-1} x^{n-1} + ... + c_0
        if found.is_none() {
            let mut idx = 1u64;
            let limit = p.pow(n as u32);
            while idx < limit {
                let mut tmp = idx;
                let mut f = vec![0u64; n + 1];
                for ci in f.iter_mut().take(n) {
                    *ci = tmp % p;
                    tmp /= p;
                }
                f[n] = 1;
                if f[0] != 0 && poly_is_irreducible(&f, p) {
                    found = Some(f);
                    break;
                }
                idx += 1;
            }
        }
        let mod_vec = found.expect("irreducible polynomial must exist");
        let mut modulus = [0u64; 6];
        for (i, &v) in mod_vec.iter().enumerate() {
            modulus[i] = v;
        }
        // Precompute x^{i*p} mod modulus
        let mut frob_x = [Fext::ZERO; 5];
        frob_x[0] = Fext::ONE;
        let xp_vec = poly_pow_mod(vec![0u64, 1u64], p as u128, &mod_vec, p);
        let mut xp = Fext::ZERO;
        for (i, &v) in xp_vec.iter().enumerate() {
            xp.c[i] = v;
        }
        let tmp_ctx = Self { p, n, modulus, frob_x };
        if n > 1 {
            frob_x[1] = xp;
            for i in 2..n {
                frob_x[i] = tmp_ctx.mul(frob_x[i - 1], xp);
            }
        }
        Self { p, n, modulus, frob_x }
    }

    pub fn add(&self, a: Fext, b: Fext) -> Fext {
        let mut c = [0u64; 5];
        for (i, ci) in c.iter_mut().enumerate().take(self.n) {
            *ci = fp_add(a.c[i], b.c[i], self.p);
        }
        Fext { c }
    }

    pub fn sub(&self, a: Fext, b: Fext) -> Fext {
        let mut c = [0u64; 5];
        for (i, ci) in c.iter_mut().enumerate().take(self.n) {
            *ci = fp_sub(a.c[i], b.c[i], self.p);
        }
        Fext { c }
    }

    pub fn neg(&self, a: Fext) -> Fext {
        let mut c = [0u64; 5];
        for (i, ci) in c.iter_mut().enumerate().take(self.n) {
            *ci = fp_neg(a.c[i], self.p);
        }
        Fext { c }
    }

    pub fn mul(&self, a: Fext, b: Fext) -> Fext {
        let p = self.p;
        let n = self.n;
        let mut buf = [0u64; 9];
        for i in 0..n {
            if a.c[i] == 0 {
                continue;
            }
            for j in 0..n {
                if b.c[j] == 0 {
                    continue;
                }
                let prod = fp_mul(a.c[i], b.c[j], p);
                buf[i + j] = fp_add(buf[i + j], prod, p);
            }
        }
        for k in (n..(2 * n - 1)).rev() {
            let ck = buf[k];
            if ck == 0 {
                continue;
            }
            let shift = k - n;
            for j in 0..n {
                if self.modulus[j] == 0 {
                    continue;
                }
                let sub = fp_mul(ck, self.modulus[j], p);
                buf[shift + j] = fp_sub(buf[shift + j], sub, p);
            }
            buf[k] = 0;
        }
        let mut c = [0u64; 5];
        c[..n].copy_from_slice(&buf[..n]);
        Fext { c }
    }

    pub fn sqr(&self, a: Fext) -> Fext {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: Fext, mut exp: u128) -> Fext {
        let mut res = Fext::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base);
            }
        }
        res
    }

    /// Frobenius automorphism a -> a^p.
    pub fn frob(&self, a: Fext) -> Fext {
        let mut out = Fext::from_fp(a.c[0], self.p);
        for i in 1..self.n {
            if a.c[i] == 0 {
                continue;
            }
            let ai = a.c[i];
            let fx = self.frob_x[i];
            for j in 0..self.n {
                if fx.c[j] == 0 {
                    continue;
                }
                let term = fp_mul(ai, fx.c[j], self.p);
                out.c[j] = fp_add(out.c[j], term, self.p);
            }
        }
        out
    }

    #[cfg(test)]
    pub fn frob_k(&self, a: Fext, k: usize) -> Fext {
        let mut r = a;
        for _ in 0..k {
            r = self.frob(r);
        }
        r
    }

    pub fn inv(&self, a: Fext) -> Fext {
        assert!(!a.is_zero(), "inversion of zero in Fext");
        // Norm computation via Frobenius conjugates: a^{-1} = prod_{i=1}^{n-1} a^{p^i} / N(a)
        let mut conj = a;
        let mut adj = Fext::ONE;
        for _ in 1..self.n {
            conj = self.frob(conj);
            adj = self.mul(adj, conj);
        }
        let norm = self.mul(a, adj);
        let inv_n = fp_inv(norm.c[0], self.p);
        let mut out = Fext::ZERO;
        for i in 0..self.n {
            out.c[i] = fp_mul(adj.c[i], inv_n, self.p);
        }
        out
    }

    pub fn order(&self) -> u128 {
        (self.p as u128).pow(self.n as u32)
    }

    /// Quadratic character (Legendre symbol) in F_{p^n}: 0, 1, or -1.
    pub fn legendre(&self, a: Fext) -> i64 {
        if a.is_zero() {
            return 0;
        }
        let exp = (self.order() - 1) / 2;
        let v = self.pow(a, exp);
        if v == Fext::ONE { 1 } else { -1 }
    }

    pub fn random(&self, rng: &mut Rng) -> Fext {
        let mut c = [0u64; 5];
        for ci in c.iter_mut().take(self.n) {
            *ci = rng.range(self.p);
        }
        Fext { c }
    }

    pub fn orbit_size(&self, a: Fext) -> usize {
        let mut cur = a;
        for k in 1..=self.n {
            cur = self.frob(cur);
            if cur == a {
                return k;
            }
        }
        self.n
    }

    pub fn elem_at(&self, mut idx: u64) -> Fext {
        let mut c = [0u64; 5];
        for ci in c.iter_mut().take(self.n) {
            *ci = idx % self.p;
            idx /= self.p;
        }
        Fext { c }
    }
}

/// Polynomials over Fext (dense, little-endian).
pub fn epoly_trim(v: &mut Vec<Fext>) {
    while v.last().map(|x| x.is_zero()).unwrap_or(false) {
        v.pop();
    }
}

pub fn epoly_sub(a: &[Fext], b: &[Fext], ctx: &FextCtx) -> Vec<Fext> {
    let len = a.len().max(b.len());
    let mut out = vec![Fext::ZERO; len];
    for i in 0..len {
        let av = if i < a.len() { a[i] } else { Fext::ZERO };
        let bv = if i < b.len() { b[i] } else { Fext::ZERO };
        out[i] = ctx.sub(av, bv);
    }
    epoly_trim(&mut out);
    out
}

pub fn epoly_mul(a: &[Fext], b: &[Fext], ctx: &FextCtx) -> Vec<Fext> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut out = vec![Fext::ZERO; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai.is_zero() {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj.is_zero() {
                continue;
            }
            let prod = ctx.mul(ai, bj);
            out[i + j] = ctx.add(out[i + j], prod);
        }
    }
    epoly_trim(&mut out);
    out
}

pub fn epoly_divrem(a: &[Fext], m: &[Fext], ctx: &FextCtx) -> (Vec<Fext>, Vec<Fext>) {
    let mut r = a.to_vec();
    epoly_trim(&mut r);
    let mut m_t = m.to_vec();
    epoly_trim(&mut m_t);
    assert!(!m_t.is_empty());
    let dm = m_t.len() - 1;
    if r.len() <= dm {
        return (vec![], r);
    }
    let lead_inv = ctx.inv(m_t[dm]);
    let mut q = vec![Fext::ZERO; r.len() - dm];
    while r.len() > dm {
        let dr = r.len() - 1;
        let coeff = ctx.mul(r[dr], lead_inv);
        let shift = dr - dm;
        q[shift] = coeff;
        for (i, &mi) in m_t.iter().enumerate() {
            let sub = ctx.mul(coeff, mi);
            r[i + shift] = ctx.sub(r[i + shift], sub);
        }
        epoly_trim(&mut r);
    }
    epoly_trim(&mut q);
    (q, r)
}

pub fn epoly_rem(a: &[Fext], m: &[Fext], ctx: &FextCtx) -> Vec<Fext> {
    epoly_divrem(a, m, ctx).1
}

pub fn epoly_monic(a: &[Fext], ctx: &FextCtx) -> Vec<Fext> {
    let mut out = a.to_vec();
    epoly_trim(&mut out);
    if let Some(&lead) = out.last() {
        let inv = ctx.inv(lead);
        for c in &mut out {
            *c = ctx.mul(*c, inv);
        }
    }
    out
}

pub fn epoly_gcd(a: &[Fext], b: &[Fext], ctx: &FextCtx) -> Vec<Fext> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    epoly_trim(&mut x);
    epoly_trim(&mut y);
    while !y.is_empty() {
        let r = epoly_rem(&x, &y, ctx);
        x = y;
        y = r;
    }
    epoly_monic(&x, ctx)
}

pub fn epoly_lcm(a: &[Fext], b: &[Fext], ctx: &FextCtx) -> Vec<Fext> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let g = epoly_gcd(a, b, ctx);
    let (q, _) = epoly_divrem(a, &g, ctx);
    epoly_monic(&epoly_mul(&q, b, ctx), ctx)
}

pub fn epoly_pow_mod(mut base: Vec<Fext>, mut exp: u128, modulus: &[Fext], ctx: &FextCtx) -> Vec<Fext> {
    let mut res = vec![Fext::ONE];
    base = epoly_rem(&base, modulus, ctx);
    while exp > 0 {
        if exp & 1 == 1 {
            res = epoly_rem(&epoly_mul(&res, &base, ctx), modulus, ctx);
        }
        exp >>= 1;
        if exp > 0 {
            base = epoly_rem(&epoly_mul(&base, &base, ctx), modulus, ctx);
        }
    }
    res
}

pub fn epoly_frob(a: &[Fext], ctx: &FextCtx) -> Vec<Fext> {
    let mut out: Vec<Fext> = a.iter().map(|&c| ctx.frob(c)).collect();
    epoly_trim(&mut out);
    out
}

pub fn epoly_eval(a: &[Fext], x: Fext, ctx: &FextCtx) -> Fext {
    let mut acc = Fext::ZERO;
    for &c in a.iter().rev() {
        acc = ctx.add(ctx.mul(acc, x), c);
    }
    acc
}

/// Find all roots of a separable cubic or lower-degree polynomial over Fext via Cantor-Zassenhaus.
pub fn epoly_roots(f: &[Fext], ctx: &FextCtx, rng: &mut Rng) -> Vec<Fext> {
    let x = vec![Fext::ZERO, Fext::ONE];
    let xp = epoly_pow_mod(x.clone(), ctx.order(), f, ctx);
    let split = epoly_gcd(f, &epoly_sub(&xp, &x, ctx), ctx);
    let mut roots = Vec::new();
    epoly_roots_rec(&split, ctx, rng, &mut roots);
    roots
}

fn epoly_roots_rec(f: &[Fext], ctx: &FextCtx, rng: &mut Rng, out: &mut Vec<Fext>) {
    let deg = if f.is_empty() { 0 } else { f.len() - 1 };
    if deg == 0 {
        return;
    }
    if deg == 1 {
        // c0 + c1*x = 0 => x = -c0/c1
        let root = ctx.neg(ctx.mul(f[0], ctx.inv(f[1])));
        out.push(root);
        return;
    }
    let exp = (ctx.order() - 1) / 2;
    loop {
        let a = ctx.random(rng);
        let shift = vec![a, Fext::ONE];
        let h = epoly_sub(&epoly_pow_mod(shift, exp, f, ctx), &[Fext::ONE], ctx);
        let g = epoly_gcd(f, &h, ctx);
        let dg = if g.is_empty() { 0 } else { g.len() - 1 };
        if dg > 0 && dg < deg {
            let (q, _) = epoly_divrem(f, &g, ctx);
            epoly_roots_rec(&g, ctx, rng, out);
            epoly_roots_rec(&q, ctx, rng, out);
            return;
        }
    }
}

/// Hasse invariant test for odd prime p: E: y^2 = f(x) (monic cubic) over F_{p^n}
/// is supersingular iff coeff of x^{p-1} in f(x)^{(p-1)/2} is zero.
pub fn is_supersingular_cubic(f: &[Fext], ctx: &FextCtx) -> bool {
    let p = ctx.p as usize;
    let exp = (p - 1) / 2;
    let mut res = vec![Fext::ONE];
    let mut base = f.to_vec();
    let mut e = exp;
    while e > 0 {
        if e & 1 == 1 {
            res = epoly_mul(&res, &base, ctx);
        }
        e >>= 1;
        if e > 0 {
            base = epoly_mul(&base, &base, ctx);
        }
    }
    if res.len() < p {
        true
    } else {
        res[p - 1].is_zero()
    }
}
