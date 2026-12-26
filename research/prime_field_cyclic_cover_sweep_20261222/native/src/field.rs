#![forbid(unsafe_code)]

/// Maximum extension degree supported (n in 1..=5).
pub const MAX_DEG: usize = 5;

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
    ((a as u128 * b as u128) % p as u128) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn fp_inv(a: u64, p: u64) -> u64 {
    assert!(a != 0, "division by zero in F_p");
    fp_pow(a, p - 2, p)
}

/// Element of F_{p^n} represented in polynomial basis c[0] + c[1]*t + ... + c[n-1]*t^{n-1}.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Fpn {
    pub c: [u64; MAX_DEG],
}

impl Fpn {
    pub const ZERO: Self = Self { c: [0; MAX_DEG] };

    pub fn one() -> Self {
        let mut c = [0; MAX_DEG];
        c[0] = 1;
        Self { c }
    }

    pub fn from_fp(a: u64, p: u64) -> Self {
        let mut c = [0; MAX_DEG];
        c[0] = a % p;
        Self { c }
    }

    pub fn is_zero(&self) -> bool {
        self.c == [0; MAX_DEG]
    }
}

/// Prime-power field F_{p^n} = F_p[t] / (mod_poly(t)).
#[derive(Clone, Debug)]
pub struct ExtField {
    pub p: u64,
    pub n: usize,
    pub order: u64,
    /// Monic irreducible polynomial of degree n: mod_poly[i] for i in 0..=n.
    pub mod_poly: [u64; MAX_DEG + 1],
}

fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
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
            out[i + j] = fp_add(out[i + j], fp_mul(ai, bj, p), p);
        }
    }
    poly_trim(&mut out);
    out
}

fn poly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

fn poly_rem(a: &[u64], m: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let md = m.len() - 1;
    let lead_inv = fp_inv(m[md], p);
    while r.len() > md {
        let deg_diff = r.len() - 1 - md;
        let factor = fp_mul(r[r.len() - 1], lead_inv, p);
        for (i, &mi) in m.iter().enumerate() {
            let idx = deg_diff + i;
            r[idx] = fp_sub(r[idx], fp_mul(factor, mi, p), p);
        }
        poly_trim(&mut r);
    }
    r
}

fn poly_gcd(mut a: Vec<u64>, mut b: Vec<u64>, p: u64) -> Vec<u64> {
    poly_trim(&mut a);
    poly_trim(&mut b);
    while !b.is_empty() {
        let r = poly_rem(&a, &b, p);
        a = b;
        b = r;
    }
    if let Some(&lead) = a.last() {
        let inv = fp_inv(lead, p);
        for x in &mut a {
            *x = fp_mul(*x, inv, p);
        }
    }
    a
}

fn poly_powmod(base: &[u64], mut exp: u64, m: &[u64], p: u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    let mut b = poly_rem(base, m, p);
    while exp > 0 {
        if exp & 1 == 1 {
            acc = poly_rem(&poly_mul(&acc, &b, p), m, p);
        }
        b = poly_rem(&poly_mul(&b, &b, p), m, p);
        exp >>= 1;
    }
    acc
}

/// Rabin irreducibility test (sufficient for degree <= 5).
fn is_irreducible(m: &[u64], p: u64) -> bool {
    let n = m.len() - 1;
    if n == 1 {
        return true;
    }
    // Check t^{p^n} == t (mod m)
    let x = vec![0u64, 1u64];
    let mut xp = x.clone();
    for i in 1..=n {
        xp = poly_powmod(&xp, p, m, p);
        if i < n {
            // For n in {2, 3, 4, 5}, only check proper divisors i | n
            if n.is_multiple_of(i) && (i == 1 || (n == 4 && i == 2)) {
                let mut diff = xp.clone();
                if diff.len() < 2 {
                    diff.resize(2, 0);
                }
                diff[1] = fp_sub(diff[1], 1, p);
                poly_trim(&mut diff);
                if poly_gcd(diff, m.to_vec(), p).len() > 1 {
                    return false;
                }
            }
        }
    }
    xp == x
}

fn find_irreducible(p: u64, n: usize) -> [u64; MAX_DEG + 1] {
    let mut m = [0u64; MAX_DEG + 1];
    if n == 1 {
        m[0] = 0;
        m[1] = 1;
        return m;
    }
    // Try sparse binomials t^n - c first, then trinomials t^n + a*t + b, then exhaustive.
    for c in 1..p {
        let mut poly = vec![0u64; n + 1];
        poly[n] = 1;
        poly[0] = c;
        if is_irreducible(&poly, p) {
            for (i, &v) in poly.iter().enumerate() {
                m[i] = v;
            }
            return m;
        }
    }
    for a in 1..p {
        for b in 1..p {
            let mut poly = vec![0u64; n + 1];
            poly[n] = 1;
            poly[1] = a;
            poly[0] = b;
            if is_irreducible(&poly, p) {
                for (i, &v) in poly.iter().enumerate() {
                    m[i] = v;
                }
                return m;
            }
        }
    }
    // Fallback general search (never needed for small odd p, n <= 5, kept for completeness).
    let mut coeffs = vec![0u64; n + 1];
    coeffs[n] = 1;
    let total = p.pow(n as u32);
    for idx in 1..total {
        let mut tmp = idx;
        for c in coeffs.iter_mut().take(n) {
            *c = tmp % p;
            tmp /= p;
        }
        if coeffs[0] == 0 {
            continue;
        }
        if is_irreducible(&coeffs, p) {
            for (i, &v) in coeffs.iter().enumerate() {
                m[i] = v;
            }
            return m;
        }
    }
    panic!("no irreducible polynomial found for p={p}, n={n}");
}

impl ExtField {
    pub fn new(p: u64, n: usize) -> Self {
        assert!((1..=MAX_DEG).contains(&n));
        let mut order = 1u64;
        for _ in 0..n {
            order = order.checked_mul(p).expect("field order fits in u64");
        }
        let mod_poly = find_irreducible(p, n);
        Self {
            p,
            n,
            order,
            mod_poly,
        }
    }

    #[inline]
    pub fn add(&self, a: Fpn, b: Fpn) -> Fpn {
        let mut c = [0u64; MAX_DEG];
        for (i, item) in c.iter_mut().enumerate().take(self.n) {
            *item = fp_add(a.c[i], b.c[i], self.p);
        }
        Fpn { c }
    }

    #[inline]
    pub fn sub(&self, a: Fpn, b: Fpn) -> Fpn {
        let mut c = [0u64; MAX_DEG];
        for (i, item) in c.iter_mut().enumerate().take(self.n) {
            *item = fp_sub(a.c[i], b.c[i], self.p);
        }
        Fpn { c }
    }

    #[inline]
    pub fn neg(&self, a: Fpn) -> Fpn {
        let mut c = [0u64; MAX_DEG];
        for (i, item) in c.iter_mut().enumerate().take(self.n) {
            *item = fp_neg(a.c[i], self.p);
        }
        Fpn { c }
    }

    #[inline]
    pub fn mul(&self, a: Fpn, b: Fpn) -> Fpn {
        let n = self.n;
        let p = self.p;
        if n == 1 {
            return Fpn::from_fp(fp_mul(a.c[0], b.c[0], p), p);
        }
        let mut prod = [0u64; 2 * MAX_DEG];
        for i in 0..n {
            let ai = a.c[i];
            if ai == 0 {
                continue;
            }
            for j in 0..n {
                let bj = b.c[j];
                if bj == 0 {
                    continue;
                }
                prod[i + j] = fp_add(prod[i + j], fp_mul(ai, bj, p), p);
            }
        }
        for k in (n..(2 * n - 1)).rev() {
            let ck = prod[k];
            if ck == 0 {
                continue;
            }
            prod[k] = 0;
            for i in 0..n {
                let mi = self.mod_poly[i];
                if mi != 0 {
                    prod[k - n + i] = fp_sub(prod[k - n + i], fp_mul(ck, mi, p), p);
                }
            }
        }
        let mut c = [0u64; MAX_DEG];
        c[..n].copy_from_slice(&prod[..n]);
        Fpn { c }
    }

    #[inline]
    pub fn sqr(&self, a: Fpn) -> Fpn {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: Fpn, mut exp: u64) -> Fpn {
        let mut acc = Fpn::one();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base);
            }
        }
        acc
    }

    pub fn inv(&self, a: Fpn) -> Fpn {
        assert!(!a.is_zero(), "inversion of zero in F_{{p^n}}");
        if self.n == 1 {
            return Fpn::from_fp(fp_inv(a.c[0], self.p), self.p);
        }
        self.pow(a, self.order - 2)
    }

    /// Quadratic character: 0 if zero, 1 if nonzero square, -1 if non-square.
    pub fn legendre(&self, a: Fpn) -> i8 {
        if a.is_zero() {
            return 0;
        }
        let r = self.pow(a, (self.order - 1) / 2);
        if r == Fpn::one() {
            1
        } else {
            -1
        }
    }

    /// Number of solutions z in F_{p^n} to z^3 = a (for a != 0).
    pub fn cube_root_count(&self, a: Fpn) -> u64 {
        if a.is_zero() {
            return 1;
        }
        if !(self.order - 1).is_multiple_of(3) {
            return 1;
        }
        let r = self.pow(a, (self.order - 1) / 3);
        if r == Fpn::one() {
            3
        } else {
            0
        }
    }

    pub fn elem_from_index(&self, mut idx: u64) -> Fpn {
        let mut c = [0u64; MAX_DEG];
        for item in c.iter_mut().take(self.n) {
            *item = idx % self.p;
            idx /= self.p;
        }
        Fpn { c }
    }

    pub fn random_elem(&self, rng: &mut crate::rng::SplitMix64) -> Fpn {
        let idx = rng.gen_range(self.order);
        self.elem_from_index(idx)
    }

    pub fn embed_fp(&self, a: u64) -> Fpn {
        Fpn::from_fp(a, self.p)
    }

    /// Embed an element of F_{p^m} into F_{p^n} (only used for m = 1).
    pub fn random_nonzero(&self, rng: &mut crate::rng::SplitMix64) -> Fpn {
        let idx = 1 + rng.gen_range(self.order - 1);
        self.elem_from_index(idx)
    }
}

/// Exact F_q multiplication counter for cold FPM benchmarks.
#[derive(Clone, Copy, Debug, Default)]
pub struct FpmField {
    pub p: u64,
    pub muls: u64,
    pub invs: u64,
}

impl FpmField {
    pub fn new(p: u64) -> Self {
        Self { p, muls: 0, invs: 0 }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        fp_add(a, b, self.p)
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        fp_sub(a, b, self.p)
    }

    #[inline]
    pub fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.muls += 1;
        fp_mul(a, b, self.p)
    }

    #[inline]
    pub fn sqr(&mut self, a: u64) -> u64 {
        self.muls += 1;
        fp_mul(a, a, self.p)
    }

    pub fn pow(&mut self, mut base: u64, mut exp: u64) -> u64 {
        let mut acc = 1u64;
        base %= self.p;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base);
            }
        }
        acc
    }

    pub fn inv(&mut self, a: u64) -> u64 {
        self.invs += 1;
        self.pow(a, self.p - 2)
    }

    pub fn cube_root_check(&mut self, a: u64) -> bool {
        if a == 0 {
            return true;
        }
        if !(self.p - 1).is_multiple_of(3) {
            return true;
        }
        self.pow(a, (self.p - 1) / 3) == 1
    }
}
