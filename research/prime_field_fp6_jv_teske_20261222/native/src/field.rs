//! Exact tower arithmetic for F_p -> F_{p^2} -> F_{p^6} with exact base-field F_p multiplication counting (`FPM`).

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Fp2 {
    pub a0: u64,
    pub a1: u64,
}

impl Fp2 {
    pub const ZERO: Fp2 = Fp2 { a0: 0, a1: 0 };
    pub const ONE: Fp2 = Fp2 { a0: 1, a1: 0 };
    pub fn is_zero(self) -> bool {
        self.a0 == 0 && self.a1 == 0
    }
    pub fn from_fp(a0: u64) -> Self {
        Fp2 { a0, a1: 0 }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Fp6 {
    pub c0: Fp2,
    pub c1: Fp2,
    pub c2: Fp2,
}

impl Fp6 {
    pub const ZERO: Fp6 = Fp6 {
        c0: Fp2::ZERO,
        c1: Fp2::ZERO,
        c2: Fp2::ZERO,
    };
    pub const ONE: Fp6 = Fp6 {
        c0: Fp2::ONE,
        c1: Fp2::ZERO,
        c2: Fp2::ZERO,
    };
    pub fn is_zero(self) -> bool {
        self.c0.is_zero() && self.c1.is_zero() && self.c2.is_zero()
    }
    pub fn is_in_fp2(self) -> bool {
        self.c1.is_zero() && self.c2.is_zero()
    }
    pub fn from_fp(a: u64) -> Self {
        Fp6 {
            c0: Fp2::from_fp(a),
            c1: Fp2::ZERO,
            c2: Fp2::ZERO,
        }
    }
    pub fn from_fp2(c0: Fp2) -> Self {
        Fp6 {
            c0,
            c1: Fp2::ZERO,
            c2: Fp2::ZERO,
        }
    }
}

#[derive(Clone, Debug)]
pub struct Tower {
    pub p: u64,
    /// Quadratic non-residue in F_p: F_{p^2} = F_p[u] / (u^2 - nr2)
    pub nr2: u64,
    /// Cubic non-residue in F_{p^2}: F_{p^6} = F_{p^2}[v] / (v^3 - nr6)
    pub nr6: Fp2,
    /// Exact count of base-field F_p multiplications (`FPM`) performed.
    pub fpm: u64,
}

impl Tower {
    pub fn new(p: u64) -> Self {
        let mut t = Tower {
            p,
            nr2: 0,
            nr6: Fp2::ZERO,
            fpm: 0,
        };
        // Find smallest quadratic non-residue in F_p
        let mut cand = 2u64;
        while cand < p {
            if t.fp_pow_raw(cand, (p - 1) / 2) == p - 1 {
                t.nr2 = cand;
                break;
            }
            cand += 1;
        }
        // Prefer nr2 = p - 1 when p ≡ 3 mod 4 for standard presentation
        if p % 4 == 3 {
            t.nr2 = p - 1;
        }
        assert!(t.nr2 != 0, "no quadratic non-residue found for p={p}");
        // Find deterministic cubic non-residue in F_{p^2}
        let p2 = p * p;
        assert!((p2 - 1).is_multiple_of(3), "p={p} must satisfy 3 | p^2 - 1");
        let exp = (p2 - 1) / 3;
        let mut found = false;
        'outer: for a1 in 1..p {
            for a0 in 1..p {
                let c = Fp2 { a0, a1 };
                if t.fp2_pow_raw(c, exp) != Fp2::ONE {
                    t.nr6 = c;
                    found = true;
                    break 'outer;
                }
            }
        }
        assert!(found, "no cubic non-residue found for p={p}");
        t.fpm = 0;
        t
    }

    pub fn reset_fpm(&mut self) {
        self.fpm = 0;
    }

    // --- F_p arithmetic (uncounted helpers for tower setup only) ---
    fn fp_mul_raw(&self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.p as u128) as u64
    }
    fn fp_pow_raw(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut res = 1u64;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.fp_mul_raw(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.fp_mul_raw(base, base);
            }
        }
        res
    }
    fn fp2_mul_raw(&self, a: Fp2, b: Fp2) -> Fp2 {
        let t0 = self.fp_mul_raw(a.a0, b.a0);
        let t1 = self.fp_mul_raw(a.a1, b.a1);
        let a_sum = self.fp_add(a.a0, a.a1);
        let b_sum = self.fp_add(b.a0, b.a1);
        let t2 = self.fp_mul_raw(a_sum, b_sum);
        let c0 = self.fp_add(t0, self.fp_mul_raw(t1, self.nr2));
        let c1 = self.fp_sub(self.fp_sub(t2, t0), t1);
        Fp2 { a0: c0, a1: c1 }
    }
    fn fp2_pow_raw(&self, mut base: Fp2, mut exp: u64) -> Fp2 {
        let mut res = Fp2::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.fp2_mul_raw(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.fp2_mul_raw(base, base);
            }
        }
        res
    }

    // --- F_p arithmetic (exact FPM counting) ---
    #[inline]
    pub fn fp_add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }
    #[inline]
    pub fn fp_sub(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.p - b }
    }
    #[inline]
    pub fn fp_neg(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }
    #[inline]
    pub fn fp_from_i64(&self, x: i64) -> u64 {
        let m = x.rem_euclid(self.p as i64);
        m as u64
    }
    #[inline]
    pub fn fp_mul(&mut self, a: u64, b: u64) -> u64 {
        self.fpm += 1;
        ((a as u128 * b as u128) % self.p as u128) as u64
    }
    #[inline]
    pub fn fp_sqr(&mut self, a: u64) -> u64 {
        self.fp_mul(a, a)
    }
    pub fn fp_pow(&mut self, mut base: u64, mut exp: u64) -> u64 {
        let mut res = 1u64;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.fp_mul(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.fp_sqr(base);
            }
        }
        res
    }
    pub fn fp_inv(&mut self, a: u64) -> Option<u64> {
        if a == 0 {
            None
        } else {
            Some(self.fp_pow(a, self.p - 2))
        }
    }

    // --- F_{p^2} arithmetic ---
    #[inline]
    pub fn fp2_add(&self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2 {
            a0: self.fp_add(a.a0, b.a0),
            a1: self.fp_add(a.a1, b.a1),
        }
    }
    #[inline]
    pub fn fp2_sub(&self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2 {
            a0: self.fp_sub(a.a0, b.a0),
            a1: self.fp_sub(a.a1, b.a1),
        }
    }
    #[inline]
    pub fn fp2_neg(&self, a: Fp2) -> Fp2 {
        Fp2 {
            a0: self.fp_neg(a.a0),
            a1: self.fp_neg(a.a1),
        }
    }
    pub fn fp2_mul(&mut self, a: Fp2, b: Fp2) -> Fp2 {
        // Karatsuba: 3 F_p muls + 1 mul by fixed nr2
        let t0 = self.fp_mul(a.a0, b.a0);
        let t1 = self.fp_mul(a.a1, b.a1);
        let a_sum = self.fp_add(a.a0, a.a1);
        let b_sum = self.fp_add(b.a0, b.a1);
        let t2 = self.fp_mul(a_sum, b_sum);
        let nr_t1 = if self.nr2 == self.p - 1 {
            self.fp_neg(t1)
        } else {
            self.fp_mul(t1, self.nr2)
        };
        Fp2 {
            a0: self.fp_add(t0, nr_t1),
            a1: self.fp_sub(self.fp_sub(t2, t0), t1),
        }
    }
    pub fn fp2_sqr(&mut self, a: Fp2) -> Fp2 {
        let t0 = self.fp_sqr(a.a0);
        let t1 = self.fp_sqr(a.a1);
        let cross = self.fp_mul(a.a0, a.a1);
        let nr_t1 = if self.nr2 == self.p - 1 {
            self.fp_neg(t1)
        } else {
            self.fp_mul(t1, self.nr2)
        };
        Fp2 {
            a0: self.fp_add(t0, nr_t1),
            a1: self.fp_add(cross, cross),
        }
    }
    pub fn fp2_mul_nr6(&mut self, a: Fp2) -> Fp2 {
        let nr6 = self.nr6;
        self.fp2_mul(a, nr6)
    }
    pub fn fp2_inv(&mut self, a: Fp2) -> Option<Fp2> {
        if a.is_zero() {
            return None;
        }
        let t0 = self.fp_sqr(a.a0);
        let t1 = self.fp_sqr(a.a1);
        let nr_t1 = if self.nr2 == self.p - 1 {
            self.fp_neg(t1)
        } else {
            self.fp_mul(t1, self.nr2)
        };
        let norm = self.fp_sub(t0, nr_t1);
        let norm_inv = self.fp_inv(norm)?;
        Some(Fp2 {
            a0: self.fp_mul(a.a0, norm_inv),
            a1: self.fp_mul(self.fp_neg(a.a1), norm_inv),
        })
    }

    // --- F_{p^6} arithmetic ---
    #[inline]
    pub fn fp6_add(&self, a: Fp6, b: Fp6) -> Fp6 {
        Fp6 {
            c0: self.fp2_add(a.c0, b.c0),
            c1: self.fp2_add(a.c1, b.c1),
            c2: self.fp2_add(a.c2, b.c2),
        }
    }
    #[inline]
    pub fn fp6_sub(&self, a: Fp6, b: Fp6) -> Fp6 {
        Fp6 {
            c0: self.fp2_sub(a.c0, b.c0),
            c1: self.fp2_sub(a.c1, b.c1),
            c2: self.fp2_sub(a.c2, b.c2),
        }
    }
    #[inline]
    pub fn fp6_neg(&self, a: Fp6) -> Fp6 {
        Fp6 {
            c0: self.fp2_neg(a.c0),
            c1: self.fp2_neg(a.c1),
            c2: self.fp2_neg(a.c2),
        }
    }
    pub fn fp6_mul(&mut self, a: Fp6, b: Fp6) -> Fp6 {
        // Karatsuba over F_{p^2}: 6 F_{p^2} muls + 2 mul_nr6
        let v0 = self.fp2_mul(a.c0, b.c0);
        let v1 = self.fp2_mul(a.c1, b.c1);
        let v2 = self.fp2_mul(a.c2, b.c2);

        let a12 = self.fp2_add(a.c1, a.c2);
        let b12 = self.fp2_add(b.c1, b.c2);
        let t0 = self.fp2_mul(a12, b12);
        let c0_rem = self.fp2_sub(self.fp2_sub(t0, v1), v2);
        let nr_c0 = self.fp2_mul_nr6(c0_rem);
        let c0 = self.fp2_add(v0, nr_c0);

        let a01 = self.fp2_add(a.c0, a.c1);
        let b01 = self.fp2_add(b.c0, b.c1);
        let t1 = self.fp2_mul(a01, b01);
        let c1_rem = self.fp2_sub(self.fp2_sub(t1, v0), v1);
        let nr_v2 = self.fp2_mul_nr6(v2);
        let c1 = self.fp2_add(c1_rem, nr_v2);

        let a02 = self.fp2_add(a.c0, a.c2);
        let b02 = self.fp2_add(b.c0, b.c2);
        let t2 = self.fp2_mul(a02, b02);
        let c2 = self.fp2_add(self.fp2_sub(self.fp2_sub(t2, v0), v2), v1);

        Fp6 { c0, c1, c2 }
    }
    pub fn fp6_sqr(&mut self, a: Fp6) -> Fp6 {
        // Karatsuba squaring over F_{p^2}
        let s0 = self.fp2_sqr(a.c0);
        let s1 = self.fp2_sqr(a.c1);
        let s2 = self.fp2_sqr(a.c2);
        let c01 = self.fp2_mul(a.c0, a.c1);
        let c01 = self.fp2_add(c01, c01);
        let c12 = self.fp2_mul(a.c1, a.c2);
        let c12 = self.fp2_add(c12, c12);
        let c02 = self.fp2_mul(a.c0, a.c2);
        let c02 = self.fp2_add(c02, c02);
        let nr_c12 = self.fp2_mul_nr6(c12);
        let nr_s2 = self.fp2_mul_nr6(s2);
        Fp6 {
            c0: self.fp2_add(s0, nr_c12),
            c1: self.fp2_add(c01, nr_s2),
            c2: self.fp2_add(self.fp2_add(s1, c02), Fp2::ZERO),
        }
    }
    pub fn fp6_inv(&mut self, a: Fp6) -> Option<Fp6> {
        if a.is_zero() {
            return None;
        }
        let s0 = self.fp2_sqr(a.c0);
        let p12 = self.fp2_mul(a.c1, a.c2);
        let nr_p12 = self.fp2_mul_nr6(p12);
        let t0 = self.fp2_sub(s0, nr_p12);

        let s2 = self.fp2_sqr(a.c2);
        let nr_s2 = self.fp2_mul_nr6(s2);
        let p01 = self.fp2_mul(a.c0, a.c1);
        let t1 = self.fp2_sub(nr_s2, p01);

        let s1 = self.fp2_sqr(a.c1);
        let p02 = self.fp2_mul(a.c0, a.c2);
        let t2 = self.fp2_sub(s1, p02);

        let d0 = self.fp2_mul(a.c0, t0);
        let d1 = self.fp2_mul(a.c2, t1);
        let d2 = self.fp2_mul(a.c1, t2);
        let nr_d12 = self.fp2_mul_nr6(self.fp2_add(d1, d2));
        let denom = self.fp2_add(d0, nr_d12);
        let denom_inv = self.fp2_inv(denom)?;
        Some(Fp6 {
            c0: self.fp2_mul(t0, denom_inv),
            c1: self.fp2_mul(t1, denom_inv),
            c2: self.fp2_mul(t2, denom_inv),
        })
    }
    pub fn fp6_pow(&mut self, mut base: Fp6, mut exp: u128) -> Fp6 {
        let mut res = Fp6::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.fp6_mul(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.fp6_sqr(base);
            }
        }
        res
    }
    pub fn fp6_from_i64(&self, x: i64) -> Fp6 {
        Fp6::from_fp(self.fp_from_i64(x))
    }
    pub fn fp6_size(&self) -> u128 {
        let p = self.p as u128;
        p * p * p * p * p * p
    }
    pub fn fp6_is_square(&mut self, a: Fp6) -> bool {
        if a.is_zero() {
            return true;
        }
        let exp = (self.fp6_size() - 1) / 2;
        self.fp6_pow(a, exp) == Fp6::ONE
    }
    /// Tonelli–Shanks square root in F_{p^6}.
    pub fn fp6_sqrt(&mut self, a: Fp6) -> Option<Fp6> {
        if a.is_zero() {
            return Some(Fp6::ZERO);
        }
        let q = self.fp6_size();
        if self.fp6_pow(a, (q - 1) / 2) != Fp6::ONE {
            return None;
        }
        if q % 4 == 3 {
            return Some(self.fp6_pow(a, (q + 1) / 4));
        }
        let mut s = 0u32;
        let mut d = q - 1;
        while d.is_multiple_of(2) {
            d /= 2;
            s += 1;
        }
        // Find deterministic non-square z
        let mut z = Fp6::from_fp(2);
        let mut idx = 2u64;
        while self.fp6_pow(z, (q - 1) / 2) == Fp6::ONE {
            idx += 1;
            z = self.fp6_from_index(idx);
        }
        let mut m = s;
        let mut c = self.fp6_pow(z, d);
        let mut t = self.fp6_pow(a, d);
        let mut r = self.fp6_pow(a, d.div_ceil(2));
        while t != Fp6::ONE {
            let mut i = 1u32;
            let mut tt = self.fp6_sqr(t);
            while tt != Fp6::ONE {
                tt = self.fp6_sqr(tt);
                i += 1;
                if i >= m {
                    return None;
                }
            }
            let b_exp = 1u128 << (m - i - 1);
            let b = self.fp6_pow(c, b_exp);
            m = i;
            c = self.fp6_sqr(b);
            t = self.fp6_mul(t, c);
            r = self.fp6_mul(r, b);
        }
        Some(r)
    }

    pub fn fp6_from_index(&self, mut idx: u64) -> Fp6 {
        let p = self.p;
        let a0 = idx % p;
        idx /= p;
        let a1 = idx % p;
        idx /= p;
        let b0 = idx % p;
        idx /= p;
        let b1 = idx % p;
        idx /= p;
        let c0 = idx % p;
        idx /= p;
        let c1 = idx % p;
        Fp6 {
            c0: Fp2 { a0, a1 },
            c1: Fp2 { a0: b0, a1: b1 },
            c2: Fp2 { a0: c0, a1: c1 },
        }
    }

    // --- Univariate polynomials over F_{p^6} (little-endian coeffs) ---
    pub fn poly_trim(&self, p: &mut Vec<Fp6>) {
        while let Some(last) = p.last() {
            if last.is_zero() {
                p.pop();
            } else {
                break;
            }
        }
    }
    pub fn poly_mul(&mut self, a: &[Fp6], b: &[Fp6]) -> Vec<Fp6> {
        if a.is_empty() || b.is_empty() {
            return vec![];
        }
        let mut out = vec![Fp6::ZERO; a.len() + b.len() - 1];
        for (i, &ai) in a.iter().enumerate() {
            if ai.is_zero() {
                continue;
            }
            for (j, &bj) in b.iter().enumerate() {
                if bj.is_zero() {
                    continue;
                }
                let prod = self.fp6_mul(ai, bj);
                out[i + j] = self.fp6_add(out[i + j], prod);
            }
        }
        self.poly_trim(&mut out);
        out
    }
    pub fn poly_div_rem(&mut self, a: &[Fp6], b: &[Fp6]) -> (Vec<Fp6>, Vec<Fp6>) {
        let mut rem = a.to_vec();
        self.poly_trim(&mut rem);
        let mut div = b.to_vec();
        self.poly_trim(&mut div);
        assert!(!div.is_empty(), "division by zero poly");
        let deg_b = div.len() - 1;
        let lc_inv = self.fp6_inv(div[deg_b]).unwrap();
        if rem.len() < div.len() {
            return (vec![], rem);
        }
        let mut q = vec![Fp6::ZERO; rem.len() - deg_b];
        while rem.len() >= div.len() {
            let deg_r = rem.len() - 1;
            let shift = deg_r - deg_b;
            let factor = self.fp6_mul(rem[deg_r], lc_inv);
            q[shift] = factor;
            for (j, &bj) in div.iter().enumerate() {
                let prod = self.fp6_mul(factor, bj);
                rem[j + shift] = self.fp6_sub(rem[j + shift], prod);
            }
            self.poly_trim(&mut rem);
        }
        self.poly_trim(&mut q);
        (q, rem)
    }
    pub fn poly_gcd(&mut self, mut a: Vec<Fp6>, mut b: Vec<Fp6>) -> Vec<Fp6> {
        self.poly_trim(&mut a);
        self.poly_trim(&mut b);
        while !b.is_empty() {
            let (_, r) = self.poly_div_rem(&a, &b);
            a = b;
            b = r;
        }
        if let Some(&lc) = a.last() {
            let inv = self.fp6_inv(lc).unwrap();
            for c in &mut a {
                *c = self.fp6_mul(*c, inv);
            }
        }
        a
    }
    pub fn poly_pow_mod(&mut self, mut base: Vec<Fp6>, mut exp: u128, modu: &[Fp6]) -> Vec<Fp6> {
        let mut res = vec![Fp6::ONE];
        let (_, b0) = self.poly_div_rem(&base, modu);
        base = b0;
        while exp > 0 {
            if exp & 1 == 1 {
                let prod = self.poly_mul(&res, &base);
                let (_, r) = self.poly_div_rem(&prod, modu);
                res = r;
            }
            exp >>= 1;
            if exp > 0 {
                let sq = self.poly_mul(&base, &base);
                let (_, r) = self.poly_div_rem(&sq, modu);
                base = r;
            }
        }
        res
    }
    /// Find all distinct roots of a polynomial of degree <= 3 over F_{p^6} using Cantor–Zassenhaus.
    pub fn poly_roots(&mut self, poly: &[Fp6]) -> Vec<Fp6> {
        let mut f = poly.to_vec();
        self.poly_trim(&mut f);
        if f.len() <= 1 {
            return vec![];
        }
        // Make monic
        let lc_inv = self.fp6_inv(*f.last().unwrap()).unwrap();
        for c in &mut f {
            *c = self.fp6_mul(*c, lc_inv);
        }
        // Compute gcd(f, X^q - X) to isolate linear factors
        let q = self.fp6_size();
        let xq = self.poly_pow_mod(vec![Fp6::ZERO, Fp6::ONE], q, &f);
        let mut h = xq;
        if h.len() < 2 {
            h.resize(2, Fp6::ZERO);
        }
        h[1] = self.fp6_sub(h[1], Fp6::ONE);
        self.poly_trim(&mut h);
        let split = self.poly_gcd(f, h);
        let mut roots = Vec::new();
        self.cz_split(&split, q, &mut roots, 1);
        roots.sort();
        roots.dedup();
        roots
    }

    fn cz_split(&mut self, f: &[Fp6], q: u128, roots: &mut Vec<Fp6>, mut seed: u64) {
        let deg = if f.is_empty() { 0 } else { f.len() - 1 };
        if deg == 0 {
            return;
        }
        if deg == 1 {
            let inv = self.fp6_inv(f[1]).unwrap();
            let prod = self.fp6_mul(f[0], inv);
            let r = self.fp6_neg(prod);
            roots.push(r);
            return;
        }
        if deg == 2 {
            // Solve a*x^2 + b*x + c = 0 directly via sqrt!
            let inv_a = self.fp6_inv(f[2]).unwrap();
            let b = self.fp6_mul(f[1], inv_a);
            let c = self.fp6_mul(f[0], inv_a);
            let two_inv = self.fp6_inv(Fp6::from_fp(2)).unwrap();
            let half_b = self.fp6_mul(b, two_inv);
            let hb2 = self.fp6_sqr(half_b);
            let disc = self.fp6_sub(hb2, c);
            if let Some(s) = self.fp6_sqrt(disc) {
                let r1 = self.fp6_sub(s, half_b);
                let r2 = self.fp6_sub(self.fp6_neg(s), half_b);
                roots.push(r1);
                if r2 != r1 {
                    roots.push(r2);
                }
            }
            return;
        }
        // Degree >= 3: Cantor–Zassenhaus split
        let exp = (q - 1) / 2;
        loop {
            let a = self.fp6_from_index(seed);
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let lin = vec![a, Fp6::ONE];
            let mut g = self.poly_pow_mod(lin, exp, f);
            if g.is_empty() {
                g.push(Fp6::ZERO);
            }
            g[0] = self.fp6_sub(g[0], Fp6::ONE);
            self.poly_trim(&mut g);
            let d = self.poly_gcd(f.to_vec(), g);
            let d_deg = if d.is_empty() { 0 } else { d.len() - 1 };
            if d_deg >= 1 && d_deg < deg {
                let (q_poly, _) = self.poly_div_rem(f, &d);
                self.cz_split(&d, q, roots, seed.wrapping_add(17));
                self.cz_split(&q_poly, q, roots, seed.wrapping_add(53));
                return;
            }
        }
    }
}
