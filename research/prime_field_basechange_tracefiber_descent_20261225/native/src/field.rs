#![forbid(unsafe_code)]

/// Exact F_p operation counter for honest E2E cost accounting.
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fp_muls: u64,
    pub fp_invs: u64,
    pub fp_adds: u64,
    pub group_ops: u64,
}

impl OpCounter {
    /// Weighted F_p operation count (1 mul = 1, 1 inv = 10 muls).
    #[inline]
    pub fn weighted_fp_ops(&self) -> u64 {
        self.fp_muls + 10 * self.fp_invs
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + (p - b)
    }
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
    let mut acc = 1u64 % p;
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

/// Extended Euclidean modular inverse mod `m` (returns None if gcd != 1).
pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = a as i128;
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
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

#[inline]
pub fn fp_inv(a: u64, p: u64) -> u64 {
    mod_inv(a, p).expect("nonzero element in prime field must be invertible")
}

/// Legendre symbol (a/p) in {-1, 0, 1}.
pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = fp_pow(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

/// Deterministic Tonelli-Shanks square root in F_p.
pub fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while z < p && legendre(z, p) != -1 {
        z += 1;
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
        let mut t2i = fp_mul(t, t, p);
        while i < m && t2i != 1 {
            t2i = fp_mul(t2i, t2i, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    None
}

/// Deterministic Miller-Rabin primality test for u64.
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &sp in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = fp_mul(x, x, n);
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

/// Quadratic extension F_{p^2} = F_p[u] / (u^2 - d), where d is the smallest QNR in F_p*.
pub type Fp2 = [u64; 2];

#[derive(Clone, Copy, Debug)]
pub struct Fp2Ctx {
    pub p: u64,
    pub d: u64,
}

impl Fp2Ctx {
    pub fn new(p: u64) -> Self {
        let mut d = 2u64;
        while d < p {
            if legendre(d, p) == -1 {
                return Self { p, d };
            }
            d += 1;
        }
        panic!("no quadratic non-residue found mod {p}");
    }

    #[cfg(test)]
    #[inline]
    pub fn one(&self) -> Fp2 {
        [1, 0]
    }

    #[inline]
    pub fn embed_fp(&self, a: u64) -> Fp2 {
        [a % self.p, 0]
    }

    #[inline]
    pub fn is_zero(&self, a: Fp2) -> bool {
        a[0] == 0 && a[1] == 0
    }

    #[inline]
    pub fn is_base(&self, a: Fp2) -> bool {
        a[1] == 0
    }

    #[inline]
    pub fn add(&self, a: Fp2, b: Fp2, c: &mut OpCounter) -> Fp2 {
        c.fp_adds += 2;
        [fp_add(a[0], b[0], self.p), fp_add(a[1], b[1], self.p)]
    }

    #[inline]
    pub fn sub(&self, a: Fp2, b: Fp2, c: &mut OpCounter) -> Fp2 {
        c.fp_adds += 2;
        [fp_sub(a[0], b[0], self.p), fp_sub(a[1], b[1], self.p)]
    }

    #[inline]
    pub fn neg(&self, a: Fp2) -> Fp2 {
        [fp_neg(a[0], self.p), fp_neg(a[1], self.p)]
    }

    /// Karatsuba F_{p^2} multiplication: 3 F_p muls + 1 mul by d = 4 F_p muls.
    #[inline]
    pub fn mul(&self, a: Fp2, b: Fp2, c: &mut OpCounter) -> Fp2 {
        let p = self.p;
        let v0 = fp_mul(a[0], b[0], p);
        let v1 = fp_mul(a[1], b[1], p);
        let s0 = fp_add(a[0], a[1], p);
        let s1 = fp_add(b[0], b[1], p);
        let v2 = fp_mul(s0, s1, p);
        let dv1 = fp_mul(self.d, v1, p);
        c.fp_muls += 4;
        c.fp_adds += 5;
        let c0 = fp_add(v0, dv1, p);
        let c1 = fp_sub(fp_sub(v2, v0, p), v1, p);
        [c0, c1]
    }

    #[inline]
    pub fn sqr(&self, a: Fp2, c: &mut OpCounter) -> Fp2 {
        let p = self.p;
        let a0_sq = fp_mul(a[0], a[0], p);
        let a1_sq = fp_mul(a[1], a[1], p);
        let da1_sq = fp_mul(self.d, a1_sq, p);
        let ab = fp_mul(a[0], a[1], p);
        c.fp_muls += 4;
        c.fp_adds += 2;
        [fp_add(a0_sq, da1_sq, p), fp_add(ab, ab, p)]
    }

    #[inline]
    pub fn inv(&self, a: Fp2, c: &mut OpCounter) -> Fp2 {
        let p = self.p;
        let n0 = fp_mul(a[0], a[0], p);
        let n1 = fp_mul(self.d, fp_mul(a[1], a[1], p), p);
        let norm = fp_sub(n0, n1, p);
        let inv_n = fp_inv(norm, p);
        let r0 = fp_mul(a[0], inv_n, p);
        let r1 = fp_mul(fp_neg(a[1], p), inv_n, p);
        c.fp_muls += 5;
        c.fp_invs += 1;
        c.fp_adds += 1;
        [r0, r1]
    }

    /// Exact Frobenius automorphism pi(a0 + a1*u) = a0 - a1*u.
    #[inline]
    pub fn frobenius(&self, a: Fp2) -> Fp2 {
        [a[0], fp_neg(a[1], self.p)]
    }

    #[cfg(test)]
    pub fn pow_u128(&self, mut base: Fp2, mut exp: u128) -> Fp2 {
        let mut acc = self.one();
        let mut dummy = OpCounter::default();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base, &mut dummy);
            }
            base = self.sqr(base, &mut dummy);
            exp >>= 1;
        }
        acc
    }

    /// Exact square root in F_{p^2} via norm reduction.
    pub fn sqrt(&self, a: Fp2) -> Option<Fp2> {
        let p = self.p;
        if self.is_zero(a) {
            return Some([0, 0]);
        }
        if a[1] == 0 {
            if let Some(r) = fp_sqrt(a[0], p) {
                return Some([r, 0]);
            }
            // a0 is QNR => a0 / d is QR => sqrt(a0) = sqrt(a0/d) * u
            let q = fp_mul(a[0], fp_inv(self.d, p), p);
            let r = fp_sqrt(q, p)?;
            return Some([0, r]);
        }
        // Norm N(a) = a0^2 - d*a1^2 must be a QR in F_p
        let norm = fp_sub(
            fp_mul(a[0], a[0], p),
            fp_mul(self.d, fp_mul(a[1], a[1], p), p),
            p,
        );
        let delta = fp_sqrt(norm, p)?;
        let inv2 = p.div_ceil(2);
        // Try both signs of delta: x0^2 = (a0 +/- delta) / 2
        for &cand in &[fp_add(a[0], delta, p), fp_sub(a[0], delta, p)] {
            let x0_sq = fp_mul(cand, inv2, p);
            if let Some(x0) = fp_sqrt(x0_sq, p) {
                if x0 != 0 {
                    let x1 = fp_mul(a[1], fp_inv(fp_add(x0, x0, p), p), p);
                    let mut dummy = OpCounter::default();
                    let chk = self.sqr([x0, x1], &mut dummy);
                    if chk == a {
                        return Some([x0, x1]);
                    }
                }
            }
        }
        None
    }

    /// Canonical sign choice for Fp2: ensure canonical (y0, y1) ordering.
    pub fn canonical_sign(&self, y: Fp2) -> Fp2 {
        let half = (self.p - 1) / 2;
        if y[1] != 0 {
            if y[1] <= half { y } else { self.neg(y) }
        } else if y[0] <= half {
            y
        } else {
            self.neg(y)
        }
    }
}

/// Cubic extension F_{p^3} = F_p[v] / (v^3 - c1*v - c0).
/// Whenever p == 1 (mod 3), c1 == 0 so this is exact binomial F_p[v]/(v^3 - c0).
pub type Fp3 = [u64; 3];

#[derive(Clone, Copy, Debug)]
pub struct Fp3Ctx {
    pub p: u64,
    pub c0: u64,
    pub c1: u64,
    /// Precomputed Frobenius images: v^p and v^{2p} in basis (1, v, v^2).
    pub vp: Fp3,
    pub v2p: Fp3,
    /// Primitive cube root of unity when c1 == 0 (for fast binomial Frobenius).
    pub omega: u64,
    pub omega2: u64,
}

impl Fp3Ctx {
    pub fn new(p: u64) -> Self {
        if p % 3 == 1 {
            // Exact binomial v^3 - c0 with smallest cubic non-residue c0.
            for c0 in 2..p {
                let w = fp_pow(c0, (p - 1) / 3, p);
                if w != 1 {
                    let w2 = fp_mul(w, w, p);
                    return Self {
                        p,
                        c0,
                        c1: 0,
                        vp: [0, w, 0],
                        v2p: [0, 0, w2],
                        omega: w,
                        omega2: w2,
                    };
                }
            }
            panic!("no cubic non-residue mod {p}");
        }
        // For p == 2 (mod 3) (e.g. p in {11, 17} positive control):
        // find smallest irreducible cubic v^3 - c1*v - c0 over F_p (no root in F_p).
        for c1 in 1..p {
            for c0 in 1..p {
                let mut has_root = false;
                for x in 0..p {
                    let x2 = fp_mul(x, x, p);
                    let x3 = fp_mul(x2, x, p);
                    let rhs = fp_add(fp_mul(c1, x, p), c0, p);
                    if x3 == rhs {
                        has_root = true;
                        break;
                    }
                }
                if !has_root {
                    let mut ctx = Self {
                        p,
                        c0,
                        c1,
                        vp: [0, 1, 0],
                        v2p: [0, 0, 1],
                        omega: 0,
                        omega2: 0,
                    };
                    let vp = ctx.pow_u128([0, 1, 0], p as u128);
                    let mut dummy = OpCounter::default();
                    let v2p = ctx.sqr(vp, &mut dummy);
                    ctx.vp = vp;
                    ctx.v2p = v2p;
                    return ctx;
                }
            }
        }
        panic!("no irreducible cubic found mod {p}");
    }

    #[inline]
    pub fn one(&self) -> Fp3 {
        [1, 0, 0]
    }

    #[inline]
    pub fn embed_fp(&self, a: u64) -> Fp3 {
        [a % self.p, 0, 0]
    }

    #[inline]
    pub fn is_zero(&self, a: Fp3) -> bool {
        a[0] == 0 && a[1] == 0 && a[2] == 0
    }

    #[inline]
    pub fn is_base(&self, a: Fp3) -> bool {
        a[1] == 0 && a[2] == 0
    }

    #[inline]
    pub fn add(&self, a: Fp3, b: Fp3, c: &mut OpCounter) -> Fp3 {
        c.fp_adds += 3;
        [
            fp_add(a[0], b[0], self.p),
            fp_add(a[1], b[1], self.p),
            fp_add(a[2], b[2], self.p),
        ]
    }

    #[inline]
    pub fn sub(&self, a: Fp3, b: Fp3, c: &mut OpCounter) -> Fp3 {
        c.fp_adds += 3;
        [
            fp_sub(a[0], b[0], self.p),
            fp_sub(a[1], b[1], self.p),
            fp_sub(a[2], b[2], self.p),
        ]
    }

    #[inline]
    pub fn neg(&self, a: Fp3) -> Fp3 {
        [
            fp_neg(a[0], self.p),
            fp_neg(a[1], self.p),
            fp_neg(a[2], self.p),
        ]
    }

    /// Exact F_{p^3} multiplication mod (v^3 - c1*v - c0).
    /// Schoolbook 9 F_p muls + reduction muls by c0 (and c1 if nonzero).
    #[inline]
    pub fn mul(&self, a: Fp3, b: Fp3, c: &mut OpCounter) -> Fp3 {
        let p = self.p;
        let t0 = fp_mul(a[0], b[0], p);
        let t1 = fp_add(fp_mul(a[0], b[1], p), fp_mul(a[1], b[0], p), p);
        let t2 = fp_add(
            fp_add(fp_mul(a[0], b[2], p), fp_mul(a[1], b[1], p), p),
            fp_mul(a[2], b[0], p),
            p,
        );
        let t3 = fp_add(fp_mul(a[1], b[2], p), fp_mul(a[2], b[1], p), p);
        let t4 = fp_mul(a[2], b[2], p);
        // Reduce v^3 = c1*v + c0, v^4 = c1*v^2 + c0*v
        if self.c1 == 0 {
            let r0 = fp_add(t0, fp_mul(self.c0, t3, p), p);
            let r1 = fp_add(t1, fp_mul(self.c0, t4, p), p);
            let r2 = t2;
            c.fp_muls += 11;
            c.fp_adds += 6;
            [r0, r1, r2]
        } else {
            let r0 = fp_add(t0, fp_mul(self.c0, t3, p), p);
            let r1 = fp_add(
                fp_add(t1, fp_mul(self.c1, t3, p), p),
                fp_mul(self.c0, t4, p),
                p,
            );
            let r2 = fp_add(t2, fp_mul(self.c1, t4, p), p);
            c.fp_muls += 13;
            c.fp_adds += 8;
            [r0, r1, r2]
        }
    }

    #[inline]
    pub fn sqr(&self, a: Fp3, c: &mut OpCounter) -> Fp3 {
        self.mul(a, a, c)
    }

    /// Exact F_{p^3} inversion via 3x3 multiplication-matrix adjugate (1 F_p inv).
    #[inline]
    pub fn inv(&self, a: Fp3, c: &mut OpCounter) -> Fp3 {
        let p = self.p;
        // Columns of M for multiplication by a in basis (1, v, v^2):
        let m00 = a[0];
        let m10 = a[1];
        let m20 = a[2];

        let m01 = fp_mul(self.c0, a[2], p);
        let m11 = fp_add(a[0], fp_mul(self.c1, a[2], p), p);
        let m21 = a[1];

        let m02 = fp_mul(self.c0, a[1], p);
        let m12 = fp_add(fp_mul(self.c0, a[2], p), fp_mul(self.c1, a[1], p), p);
        let m22 = fp_add(a[0], fp_mul(self.c1, a[2], p), p);

        // Cofactors of column 0 of M^T (i.e., first column of M^{-1}):
        let cof0 = fp_sub(fp_mul(m11, m22, p), fp_mul(m12, m21, p), p);
        let cof1 = fp_sub(fp_mul(m12, m20, p), fp_mul(m10, m22, p), p);
        let cof2 = fp_sub(fp_mul(m10, m21, p), fp_mul(m11, m20, p), p);

        let det = fp_add(
            fp_add(fp_mul(m00, cof0, p), fp_mul(m01, cof1, p), p),
            fp_mul(m02, cof2, p),
            p,
        );
        let inv_det = fp_inv(det, p);
        c.fp_muls += 15;
        c.fp_invs += 1;
        c.fp_adds += 8;
        [
            fp_mul(cof0, inv_det, p),
            fp_mul(cof1, inv_det, p),
            fp_mul(cof2, inv_det, p),
        ]
    }

    /// Exact Frobenius automorphism pi(a) = a^p in F_{p^3}.
    #[inline]
    pub fn frobenius(&self, a: Fp3, c: &mut OpCounter) -> Fp3 {
        let p = self.p;
        if self.c1 == 0 {
            c.fp_muls += 2;
            [a[0], fp_mul(a[1], self.omega, p), fp_mul(a[2], self.omega2, p)]
        } else {
            c.fp_muls += 6;
            c.fp_adds += 6;
            [
                fp_add(
                    fp_add(a[0], fp_mul(a[1], self.vp[0], p), p),
                    fp_mul(a[2], self.v2p[0], p),
                    p,
                ),
                fp_add(fp_mul(a[1], self.vp[1], p), fp_mul(a[2], self.v2p[1], p), p),
                fp_add(fp_mul(a[1], self.vp[2], p), fp_mul(a[2], self.v2p[2], p), p),
            ]
        }
    }

    pub fn pow_u128(&self, mut base: Fp3, mut exp: u128) -> Fp3 {
        let mut acc = self.one();
        let mut dummy = OpCounter::default();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base, &mut dummy);
            }
            base = self.sqr(base, &mut dummy);
            exp >>= 1;
        }
        acc
    }

    /// Exact Tonelli-Shanks square root in F_{p^3}* (order p^3 - 1 < 2^64 for p < 2^21).
    pub fn sqrt(&self, a: Fp3) -> Option<Fp3> {
        if self.is_zero(a) {
            return Some([0, 0, 0]);
        }
        let p = self.p as u128;
        let ord = p * p * p - 1;
        if self.pow_u128(a, ord / 2) != self.one() {
            return None;
        }
        if ord % 4 == 2 {
            // p^3 == 3 (mod 4)
            return Some(self.pow_u128(a, (ord + 2) / 4));
        }
        let mut q = ord;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        // Find a quadratic non-residue z in F_{p^3}*
        let mut z = [2 % self.p, 0, 0];
        let mut found = false;
        for t0 in 0..self.p.min(64) {
            for t1 in 0..self.p.min(8) {
                let cand = [t0, t1, 0];
                if self.is_zero(cand) {
                    continue;
                }
                if self.pow_u128(cand, ord / 2) != self.one() {
                    z = cand;
                    found = true;
                    break;
                }
            }
            if found {
                break;
            }
        }
        if !found {
            return None;
        }
        let mut m = s;
        let mut c = self.pow_u128(z, q);
        let mut t = self.pow_u128(a, q);
        let mut r = self.pow_u128(a, q.div_ceil(2));
        let mut dummy = OpCounter::default();
        for _ in 0..128 {
            if t == self.one() {
                return Some(r);
            }
            let mut i = 1u32;
            let mut t2i = self.sqr(t, &mut dummy);
            while i < m && t2i != self.one() {
                t2i = self.sqr(t2i, &mut dummy);
                i += 1;
            }
            let b = self.pow_u128(c, 1u128 << (m - i - 1));
            m = i;
            c = self.sqr(b, &mut dummy);
            t = self.mul(t, c, &mut dummy);
            r = self.mul(r, b, &mut dummy);
        }
        None
    }

    /// Canonical sign choice for Fp3.
    pub fn canonical_sign(&self, y: Fp3) -> Fp3 {
        let half = (self.p - 1) / 2;
        if y[2] != 0 {
            if y[2] <= half { y } else { self.neg(y) }
        } else if y[1] != 0 {
            if y[1] <= half { y } else { self.neg(y) }
        } else if y[0] <= half {
            y
        } else {
            self.neg(y)
        }
    }
}
