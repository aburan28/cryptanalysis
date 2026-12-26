//! Exact prime-field F_p, extension fields F_{p^2}, F_{p^3}, univariate F_p[t]
//! Cantor-Zassenhaus root finding, deterministic SplitMix64 PRNG, and exact
//! field operation accounting. Zero external dependencies, `#![forbid(unsafe_code)]`.

#[derive(Clone, Debug, Default)]
pub struct OpCounter {
    pub muls: u64,
    pub invs: u64,
    pub adds: u64,
}

impl OpCounter {
    #[inline]
    pub fn add_mul(&mut self, n: u64) {
        self.muls = self.muls.saturating_add(n);
    }

    #[inline]
    pub fn add_inv(&mut self, n: u64) {
        self.invs = self.invs.saturating_add(n);
    }

    #[inline]
    pub fn add_add(&mut self, n: u64) {
        self.adds = self.adds.saturating_add(n);
    }

    #[inline]
    pub fn merge(&mut self, other: &OpCounter) {
        self.muls = self.muls.saturating_add(other.muls);
        self.invs = self.invs.saturating_add(other.invs);
        self.adds = self.adds.saturating_add(other.adds);
    }

    /// Standard weighted op count (1 mul + 30 per inversion).
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.muls.saturating_add(30u64.saturating_mul(self.invs))
    }
}

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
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
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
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
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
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
        t += p as i128;
    }
    Some(t as u64)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &q in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == q {
            return true;
        }
        if n.is_multiple_of(q) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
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
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = pow_mod(a, (p - 1) / 2, p);
    if v == 1 { 1 } else { -1 }
}

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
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

/// Exact F_{p^2} = F_p[u] / (u^2 - nr) where nr is a quadratic non-residue mod p.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { c0: 0, c1: 0 };
    pub const ONE: Self = Self { c0: 1, c1: 0 };

    pub fn from_fp(v: u64, p: u64) -> Self {
        Self { c0: v % p, c1: 0 }
    }

    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            c0: add_mod(self.c0, o.c0, p),
            c1: add_mod(self.c1, o.c1, p),
        }
    }

    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            c0: sub_mod(self.c0, o.c0, p),
            c1: sub_mod(self.c1, o.c1, p),
        }
    }

    pub fn mul(self, o: Self, nr: u64, p: u64) -> Self {
        let c0 = add_mod(
            mul_mod(self.c0, o.c0, p),
            mul_mod(nr, mul_mod(self.c1, o.c1, p), p),
            p,
        );
        let c1 = add_mod(mul_mod(self.c0, o.c1, p), mul_mod(self.c1, o.c0, p), p);
        Self { c0, c1 }
    }

    pub fn scale(self, s: u64, p: u64) -> Self {
        Self {
            c0: mul_mod(self.c0, s, p),
            c1: mul_mod(self.c1, s, p),
        }
    }
}

pub fn find_non_residue(p: u64) -> u64 {
    let mut c = 2u64;
    while c < p {
        if legendre(c, p) == -1 {
            return c;
        }
        c += 1;
    }
    unreachable!("prime p > 2 always has a quadratic non-residue")
}

/// Exact F_{p^3} = F_p[u] / (u^3 - lin * u - cst), where u^3 - lin*u - cst is irreducible over F_p.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp3Ctx {
    pub p: u64,
    pub lin: u64,
    pub cst: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Fp3 {
    pub c0: u64,
    pub c1: u64,
    pub c2: u64,
}

impl Fp3 {
    pub const ZERO: Self = Self { c0: 0, c1: 0, c2: 0 };
    pub const ONE: Self = Self { c0: 1, c1: 0, c2: 0 };

    pub fn from_fp(v: u64, p: u64) -> Self {
        Self {
            c0: v % p,
            c1: 0,
            c2: 0,
        }
    }

    pub fn is_zero(self) -> bool {
        self.c0 == 0 && self.c1 == 0 && self.c2 == 0
    }
}

impl Fp3Ctx {
    /// Deterministic irreducible cubic u^3 - lin*u - cst over F_p.
    pub fn new(p: u64) -> Self {
        // Prefer u^3 - cst when 3 | (p - 1)
        for cst in 2..p {
            let mut has_root = false;
            for x in 0..p {
                let x3 = mul_mod(mul_mod(x, x, p), x, p);
                if sub_mod(x3, cst, p) == 0 {
                    has_root = true;
                    break;
                }
            }
            if !has_root {
                return Self { p, lin: 0, cst };
            }
        }
        // Fallback: u^3 - lin*u - cst
        for lin in 1..p {
            for cst in 1..p {
                let mut has_root = false;
                for x in 0..p {
                    let x3 = mul_mod(mul_mod(x, x, p), x, p);
                    let lx = mul_mod(lin, x, p);
                    if sub_mod(sub_mod(x3, lx, p), cst, p) == 0 {
                        has_root = true;
                        break;
                    }
                }
                if !has_root {
                    return Self { p, lin, cst };
                }
            }
        }
        unreachable!("every finite field F_p has an irreducible cubic")
    }

    #[inline]
    pub fn add(&self, a: Fp3, b: Fp3) -> Fp3 {
        Fp3 {
            c0: add_mod(a.c0, b.c0, self.p),
            c1: add_mod(a.c1, b.c1, self.p),
            c2: add_mod(a.c2, b.c2, self.p),
        }
    }

    #[inline]
    pub fn sub(&self, a: Fp3, b: Fp3) -> Fp3 {
        Fp3 {
            c0: sub_mod(a.c0, b.c0, self.p),
            c1: sub_mod(a.c1, b.c1, self.p),
            c2: sub_mod(a.c2, b.c2, self.p),
        }
    }

    #[inline]
    pub fn neg(&self, a: Fp3) -> Fp3 {
        Fp3 {
            c0: neg_mod(a.c0, self.p),
            c1: neg_mod(a.c1, self.p),
            c2: neg_mod(a.c2, self.p),
        }
    }

    #[inline]
    pub fn scale(&self, a: Fp3, s: u64) -> Fp3 {
        Fp3 {
            c0: mul_mod(a.c0, s, self.p),
            c1: mul_mod(a.c1, s, self.p),
            c2: mul_mod(a.c2, s, self.p),
        }
    }

    #[inline]
    pub fn mul(&self, a: Fp3, b: Fp3, ops: &mut OpCounter) -> Fp3 {
        let p = self.p;
        // Schoolbook polynomial mul mod (u^3 - lin*u - cst): 9 base muls (+ reduction)
        let d0 = mul_mod(a.c0, b.c0, p);
        let d1 = add_mod(mul_mod(a.c0, b.c1, p), mul_mod(a.c1, b.c0, p), p);
        let d2 = add_mod(
            add_mod(mul_mod(a.c0, b.c2, p), mul_mod(a.c1, b.c1, p), p),
            mul_mod(a.c2, b.c0, p),
            p,
        );
        let d3 = add_mod(mul_mod(a.c1, b.c2, p), mul_mod(a.c2, b.c1, p), p);
        let d4 = mul_mod(a.c2, b.c2, p);
        ops.add_mul(9);

        // u^4 = lin * u^2 + cst * u
        // u^3 = lin * u + cst
        let c0 = add_mod(d0, mul_mod(d3, self.cst, p), p);
        let c1 = add_mod(
            add_mod(d1, mul_mod(d3, self.lin, p), p),
            mul_mod(d4, self.cst, p),
            p,
        );
        let c2 = add_mod(d2, mul_mod(d4, self.lin, p), p);
        if self.lin != 0 {
            ops.add_mul(4);
        } else {
            ops.add_mul(2);
        }
        Fp3 { c0, c1, c2 }
    }

    pub fn pow(&self, mut base: Fp3, mut exp: u128, ops: &mut OpCounter) -> Fp3 {
        let mut res = Fp3::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base, ops);
            }
            base = self.mul(base, base, ops);
            exp >>= 1;
        }
        res
    }

    pub fn inv(&self, a: Fp3, ops: &mut OpCounter) -> Option<Fp3> {
        if a.is_zero() {
            return None;
        }
        // Solve 3x3 linear system M(a) * x = (1, 0, 0) over F_p
        let p = self.p;
        let u = Fp3 { c0: 0, c1: 1, c2: 0 };
        let u2 = Fp3 { c0: 0, c1: 0, c2: 1 };
        let col0 = a;
        let col1 = self.mul(a, u, ops);
        let col2 = self.mul(a, u2, ops);
        let mut m = [
            [col0.c0, col1.c0, col2.c0, 1],
            [col0.c1, col1.c1, col2.c1, 0],
            [col0.c2, col1.c2, col2.c2, 0],
        ];
        for col in 0..3 {
            let mut piv = col;
            while piv < 3 && m[piv][col] == 0 {
                piv += 1;
            }
            if piv == 3 {
                return None;
            }
            m.swap(col, piv);
            let inv_p = inv_mod(m[col][col], p)?;
            ops.add_inv(1);
            for item in &mut m[col][col..4] {
                *item = mul_mod(*item, inv_p, p);
            }
            ops.add_mul((4 - col) as u64);
            for r in 0..3 {
                if r != col && m[r][col] != 0 {
                    let f = m[r][col];
                    let piv_row = m[col];
                    for (cell, &pv) in m[r][col..4].iter_mut().zip(&piv_row[col..4]) {
                        *cell = sub_mod(*cell, mul_mod(f, pv, p), p);
                    }
                    ops.add_mul((4 - col) as u64);
                }
            }
        }
        Some(Fp3 {
            c0: m[0][3],
            c1: m[1][3],
            c2: m[2][3],
        })
    }

    pub fn sqrt(&self, a: Fp3, ops: &mut OpCounter) -> Option<Fp3> {
        if a.is_zero() {
            return Some(Fp3::ZERO);
        }
        let q: u128 = (self.p as u128) * (self.p as u128) * (self.p as u128);
        let chi = self.pow(a, (q - 1) / 2, ops);
        if chi != Fp3::ONE {
            return None;
        }
        if q % 4 == 3 {
            return Some(self.pow(a, (q + 1) / 4, ops));
        }
        // Tonelli-Shanks in F_{p^3}
        let mut odd = q - 1;
        let mut s = 0u32;
        while odd.is_multiple_of(2) {
            odd /= 2;
            s += 1;
        }
        let mut rng = SplitMix64::new(0x51a7_3311u64 ^ self.p);
        let z = loop {
            let cand = Fp3 {
                c0: rng.gen_range(self.p),
                c1: rng.gen_range(self.p),
                c2: rng.gen_range(self.p),
            };
            if cand.is_zero() {
                continue;
            }
            if self.pow(cand, (q - 1) / 2, ops) != Fp3::ONE {
                break cand;
            }
        };
        let mut m = s;
        let mut c = self.pow(z, odd, ops);
        let mut t = self.pow(a, odd, ops);
        let mut r = self.pow(a, odd.div_ceil(2), ops);
        while t != Fp3::ONE {
            let mut i = 1u32;
            let mut tt = self.mul(t, t, ops);
            while tt != Fp3::ONE {
                tt = self.mul(tt, tt, ops);
                i += 1;
            }
            let b = self.pow(c, 1u128 << (m - i - 1), ops);
            m = i;
            c = self.mul(b, b, ops);
            t = self.mul(t, c, ops);
            r = self.mul(r, b, ops);
        }
        Some(r)
    }
}

// ---------- Univariate F_p[t] + Cantor-Zassenhaus root finder ----------

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct UniPoly {
    /// coeffs[i] is coefficient of t^i; trailing zeros trimmed.
    pub coeffs: Vec<u64>,
}

impl UniPoly {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> usize {
        if self.coeffs.is_empty() {
            0
        } else {
            self.coeffs.len() - 1
        }
    }

    pub fn lc(&self) -> u64 {
        self.coeffs.last().copied().unwrap_or(0)
    }

    pub fn make_monic(&self, p: u64, ops: &mut OpCounter) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let inv = inv_mod(self.lc(), p).expect("nonzero lc");
        ops.add_inv(1);
        let coeffs = self.coeffs.iter().map(|&c| mul_mod(c, inv, p)).collect();
        ops.add_mul(self.coeffs.len() as u64);
        Self { coeffs }
    }

    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = add_mod(mul_mod(acc, x, p), c, p);
        }
        acc
    }

    pub fn sub(&self, o: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(o.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = o.coeffs.get(i).copied().unwrap_or(0);
            *slot = sub_mod(a, b, p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn mul(&self, o: &Self, p: u64, ops: &mut OpCounter) -> Self {
        if self.is_zero() || o.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + o.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in o.coeffs.iter().enumerate() {
                if b != 0 {
                    out[i + j] = add_mod(out[i + j], mul_mod(a, b, p), p);
                    ops.add_mul(1);
                }
            }
        }
        Self::from_coeffs(out, p)
    }

    pub fn div_rem(&self, d: &Self, p: u64, ops: &mut OpCounter) -> (Self, Self) {
        assert!(!d.is_zero(), "division by zero polynomial");
        let mut rem = self.coeffs.clone();
        if rem.len() < d.coeffs.len() {
            return (Self::zero(), self.clone());
        }
        let deg_d = d.deg();
        let inv_lc = inv_mod(d.lc(), p).expect("nonzero divisor lc");
        ops.add_inv(1);
        let mut q = vec![0u64; rem.len() - deg_d];
        for shift in (0..=rem.len() - 1 - deg_d).rev() {
            let c = rem[shift + deg_d];
            if c != 0 {
                let factor = mul_mod(c, inv_lc, p);
                ops.add_mul(1);
                q[shift] = factor;
                for (j, &dc) in d.coeffs.iter().enumerate() {
                    if dc != 0 {
                        rem[shift + j] = sub_mod(rem[shift + j], mul_mod(factor, dc, p), p);
                        ops.add_mul(1);
                    }
                }
            }
        }
        (Self::from_coeffs(q, p), Self::from_coeffs(rem, p))
    }

    pub fn gcd(&self, o: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let mut a = self.clone();
        let mut b = o.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b, p, ops);
            a = b;
            b = r;
        }
        a.make_monic(p, ops)
    }

    pub fn pow_mod_poly(&self, mut exp: u64, m: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let mut res = Self::from_coeffs(vec![1], p);
        let mut base = self.div_rem(m, p, ops).1;
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(&base, p, ops).div_rem(m, p, ops).1;
            }
            base = base.mul(&base, p, ops).div_rem(m, p, ops).1;
            exp >>= 1;
        }
        res
    }

    /// Find all distinct roots in F_p using deterministic Cantor-Zassenhaus.
    pub fn distinct_fp_roots(&self, p: u64, ops: &mut OpCounter) -> Vec<u64> {
        if self.is_zero() || self.deg() == 0 {
            return Vec::new();
        }
        let f = self.make_monic(p, ops);
        if f.deg() == 1 {
            return vec![neg_mod(f.coeffs[0], p)];
        }
        // g = gcd(f, t^p - t)
        let t_poly = Self::from_coeffs(vec![0, 1], p);
        let tp = t_poly.pow_mod_poly(p, &f, p, ops);
        let tp_minus_t = tp.sub(&t_poly, p);
        let g = f.gcd(&tp_minus_t, p, ops);
        if g.deg() == 0 {
            return Vec::new();
        }
        let mut roots = Vec::new();
        let mut rng = SplitMix64::new(0xc001_5eed_u64 ^ p ^ (f.deg() as u64));
        cz_split(&g, p, &mut rng, &mut roots, ops);
        roots.sort_unstable();
        roots.dedup();
        roots
    }
}

fn cz_split(
    g: &UniPoly,
    p: u64,
    rng: &mut SplitMix64,
    out: &mut Vec<u64>,
    ops: &mut OpCounter,
) {
    let d = g.deg();
    if d == 0 {
        return;
    }
    if d == 1 {
        out.push(neg_mod(g.coeffs[0], p));
        return;
    }
    if d == 2 {
        // Quadratic formula: t^2 + b t + c = 0
        let b = g.coeffs[1];
        let c = g.coeffs[0];
        let disc = sub_mod(mul_mod(b, b, p), mul_mod(4, c, p), p);
        ops.add_mul(2);
        if let Some(sq) = sqrt_mod(disc, p) {
            let inv2 = inv_mod(2, p).expect("odd prime");
            ops.add_inv(1);
            let r1 = mul_mod(sub_mod(sq, b, p), inv2, p);
            let r2 = mul_mod(sub_mod(neg_mod(sq, p), b, p), inv2, p);
            ops.add_mul(2);
            out.push(r1);
            if r2 != r1 {
                out.push(r2);
            }
        }
        return;
    }
    let exp = (p - 1) / 2;
    loop {
        let a = rng.gen_range(p);
        let lin = UniPoly::from_coeffs(vec![a, 1], p);
        let h = lin.pow_mod_poly(exp, g, p, ops);
        let h_m1 = h.sub(&UniPoly::from_coeffs(vec![1], p), p);
        let factor = g.gcd(&h_m1, p, ops);
        if factor.deg() > 0 && factor.deg() < d {
            let (other, _) = g.div_rem(&factor, p, ops);
            cz_split(&factor, p, rng, out, ops);
            cz_split(&other, p, rng, out, ops);
            return;
        }
    }
}
