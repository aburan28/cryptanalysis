//! Deterministic SplitMix64 PRNG and exact F_p, F_{p^2}, F_{p^3}, F_{p^4} finite-field towers.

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
    if p < (1u64 << 62) {
        let s = a + b;
        if s >= p { s - p } else { s }
    } else {
        let s = a as u128 + b as u128;
        let p128 = p as u128;
        (if s >= p128 { s - p128 } else { s }) as u64
    }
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
    if p < (1u64 << 31) {
        (a * b) % p
    } else {
        ((a as u128 * b as u128) % (p as u128)) as u64
    }
}

#[inline]
pub fn mul_mod_c(a: u64, b: u64, p: u64, muls: &mut u64) -> u64 {
    *muls += 1;
    mul_mod(a, b, p)
}

pub fn pow_mod(mut base: u64, mut exp: u128, p: u64) -> u64 {
    let mut res = 1u64 % p;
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

pub fn pow_mod_c(mut base: u64, mut exp: u64, p: u64, muls: &mut u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod_c(res, base, p, muls);
        }
        base = mul_mod_c(base, base, p, muls);
        exp >>= 1;
    }
    res
}

/// Extended Euclidean inverse mod p (returns None if gcd(a, p) != 1).
pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (p as i128, a as i128);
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

/// Counted F_p inverse using exact extended Euclidean algorithm, charged at the standard
/// Montgomery-batched cost of 3 F_p-multiplications per inversion.
#[inline]
pub fn inv_mod_c(a: u64, p: u64, muls: &mut u64) -> Option<u64> {
    if a.is_multiple_of(p) {
        return None;
    }
    *muls += 3;
    inv_mod(a, p)
}

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn gcd_i128(a: i128, b: i128) -> u128 {
    gcd_u128(a.unsigned_abs(), b.unsigned_abs())
}

/// Deterministic Miller-Rabin primality test for all u64.
pub fn is_prime_u64(n: u64) -> bool {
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
        let mut x = pow_mod(a, d as u128, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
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

/// Legendre symbol (a/p) in {-1, 0, 1} for odd prime p.
pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, ((p - 1) / 2) as u128, p);
    if r == 1 { 1 } else { -1 }
}

/// Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, ((p + 1) / 4) as u128, p));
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
    let mut c = pow_mod(z, q as u128, p);
    let mut t = pow_mod(n, q as u128, p);
    let mut r = pow_mod(n, q.div_ceil(2) as u128, p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2i = mul_mod(t, t, p);
        while t2i != 1 {
            t2i = mul_mod(t2i, t2i, p);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = mul_mod(b, b, p);
        }
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

/// F_{p^2} = F_p[u] / (u^2 - delta), with delta a verified quadratic non-residue in F_p.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2Ctx {
    pub p: u64,
    pub delta: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2Ctx {
    pub fn new(p: u64) -> Self {
        let mut d = 2u64;
        while legendre(d, p) != -1 {
            d += 1;
        }
        Self { p, delta: d }
    }

    #[inline]
    pub fn zero(&self) -> Fp2 {
        Fp2 { c0: 0, c1: 0 }
    }

    #[inline]
    pub fn one(&self) -> Fp2 {
        Fp2 { c0: 1, c1: 0 }
    }

    #[inline]
    pub fn from_fp(&self, x: u64) -> Fp2 {
        Fp2 { c0: x % self.p, c1: 0 }
    }

    #[inline]
    pub fn add(&self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2 {
            c0: add_mod(a.c0, b.c0, self.p),
            c1: add_mod(a.c1, b.c1, self.p),
        }
    }

    #[inline]
    pub fn sub(&self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2 {
            c0: sub_mod(a.c0, b.c0, self.p),
            c1: sub_mod(a.c1, b.c1, self.p),
        }
    }

    #[inline]
    pub fn neg(&self, a: Fp2) -> Fp2 {
        Fp2 {
            c0: neg_mod(a.c0, self.p),
            c1: neg_mod(a.c1, self.p),
        }
    }

    /// Karatsuba F_{p^2} multiplication: 3 F_p-muls + 1 mul by delta.
    #[inline]
    pub fn mul_c(&self, a: Fp2, b: Fp2, muls: &mut u64) -> Fp2 {
        let v0 = mul_mod_c(a.c0, b.c0, self.p, muls);
        let v1 = mul_mod_c(a.c1, b.c1, self.p, muls);
        let s_a = add_mod(a.c0, a.c1, self.p);
        let s_b = add_mod(b.c0, b.c1, self.p);
        let v2 = mul_mod_c(s_a, s_b, self.p, muls);
        let dv1 = mul_mod_c(v1, self.delta, self.p, muls);
        let c0 = add_mod(v0, dv1, self.p);
        let c1 = sub_mod(sub_mod(v2, v0, self.p), v1, self.p);
        Fp2 { c0, c1 }
    }

    #[inline]
    pub fn mul(&self, a: Fp2, b: Fp2) -> Fp2 {
        let mut dummy = 0u64;
        self.mul_c(a, b, &mut dummy)
    }

    #[inline]
    pub fn sqr_c(&self, a: Fp2, muls: &mut u64) -> Fp2 {
        self.mul_c(a, a, muls)
    }

    #[inline]
    pub fn norm(&self, a: Fp2) -> u64 {
        let a0 = mul_mod(a.c0, a.c0, self.p);
        let a1 = mul_mod(self.delta, mul_mod(a.c1, a.c1, self.p), self.p);
        sub_mod(a0, a1, self.p)
    }

    /// Frobenius endomorphism (c0 + c1 u)^p = c0 - c1 u since u^(p-1) = delta^((p-1)/2) = -1.
    #[inline]
    pub fn frob(&self, a: Fp2) -> Fp2 {
        Fp2 {
            c0: a.c0,
            c1: neg_mod(a.c1, self.p),
        }
    }

    pub fn inv_c(&self, a: Fp2, muls: &mut u64) -> Option<Fp2> {
        let a0 = mul_mod_c(a.c0, a.c0, self.p, muls);
        let a1_sq = mul_mod_c(a.c1, a.c1, self.p, muls);
        let da1 = mul_mod_c(self.delta, a1_sq, self.p, muls);
        let n = sub_mod(a0, da1, self.p);
        let n_inv = inv_mod_c(n, self.p, muls)?;
        Some(Fp2 {
            c0: mul_mod_c(a.c0, n_inv, self.p, muls),
            c1: mul_mod_c(neg_mod(a.c1, self.p), n_inv, self.p, muls),
        })
    }

    pub fn inv(&self, a: Fp2) -> Option<Fp2> {
        let n = self.norm(a);
        let n_inv = inv_mod(n, self.p)?;
        Some(Fp2 {
            c0: mul_mod(a.c0, n_inv, self.p),
            c1: mul_mod(neg_mod(a.c1, self.p), n_inv, self.p),
        })
    }

    pub fn pow(&self, mut base: Fp2, mut exp: u128) -> Fp2 {
        let mut res = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        res
    }

    /// Exact algebraic square test in F_{p^2}: z = c0 + c1*u is a square in F_{p^2}^* iff
    /// N(z) = c0^2 - delta*c1^2 is a square in F_p^* (since N(z)^((p-1)/2) = z^((p^2-1)/2)).
    pub fn is_square(&self, z: Fp2) -> bool {
        if z.c0 == 0 && z.c1 == 0 {
            return true;
        }
        legendre(self.norm(z), self.p) == 1
    }

    /// Exact square root in F_{p^2} via algebraic reduction to F_p.
    pub fn sqrt(&self, z: Fp2) -> Option<Fp2> {
        if z.c0 == 0 && z.c1 == 0 {
            return Some(self.zero());
        }
        let inv2 = self.p.div_ceil(2);
        if z.c1 == 0 {
            if let Some(r) = sqrt_mod(z.c0, self.p) {
                return Some(Fp2 { c0: r, c1: 0 });
            } else {
                let d_inv = inv_mod(self.delta, self.p)?;
                let r = sqrt_mod(mul_mod(z.c0, d_inv, self.p), self.p)?;
                return Some(Fp2 { c0: 0, c1: r });
            }
        }
        let n = self.norm(z);
        let t = sqrt_mod(n, self.p)?;
        let cand1 = mul_mod(add_mod(z.c0, t, self.p), inv2, self.p);
        let r = if let Some(sr) = sqrt_mod(cand1, self.p) {
            sr
        } else {
            let cand2 = mul_mod(sub_mod(z.c0, t, self.p), inv2, self.p);
            sqrt_mod(cand2, self.p)?
        };
        let two_r_inv = inv_mod(add_mod(r, r, self.p), self.p)?;
        let s = mul_mod(z.c1, two_r_inv, self.p);
        let res = Fp2 { c0: r, c1: s };
        debug_assert_eq!(self.mul(res, res), z);
        Some(res)
    }
}

/// F_{p^3} = F_p[v] / (v^3 - c1*v - c0), verified irreducible over F_p.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp3Ctx {
    pub p: u64,
    pub c0: u64,
    pub c1: u64,
    /// Precomputed Frobenius images v^p and v^{2p} in F_{p^3}.
    pub vp: Fp3,
    pub v2p: Fp3,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp3 {
    pub c: [u64; 3],
}

impl Fp3Ctx {
    /// Deterministically find an irreducible depressed cubic v^3 - c1*v - c0 over F_p
    /// using Rabin's exact O(log p) irreducibility test: gcd(v^3 - c1*v - c0, v^p - v) == 1.
    pub fn new(p: u64) -> Self {
        for c1 in 1..p {
            for c0 in 1..p {
                let tmp = Self {
                    p,
                    c0,
                    c1,
                    vp: Fp3 { c: [0, 0, 0] },
                    v2p: Fp3 { c: [0, 0, 0] },
                };
                let v = Fp3 { c: [0, 1, 0] };
                let vp = tmp.pow(v, p as u128);
                let vp_minus_v = tmp.sub(vp, v);
                if vp_minus_v == tmp.zero() {
                    continue;
                }
                // If v^3 - c1*v - c0 has a root in F_p, then v^p - v shares a non-constant
                // factor with it, so vp_minus_v is a zero divisor => norm_to_fp(vp_minus_v) == 0!
                if tmp.norm_to_fp(vp_minus_v) != 0 {
                    let v2p = tmp.mul(vp, vp);
                    return Self {
                        p,
                        c0,
                        c1,
                        vp,
                        v2p,
                    };
                }
            }
        }
        panic!("no irreducible cubic found over F_{p}");
    }

    #[inline]
    pub fn zero(&self) -> Fp3 {
        Fp3 { c: [0, 0, 0] }
    }

    #[inline]
    pub fn one(&self) -> Fp3 {
        Fp3 { c: [1, 0, 0] }
    }

    #[inline]
    pub fn from_fp(&self, x: u64) -> Fp3 {
        Fp3 { c: [x % self.p, 0, 0] }
    }

    #[inline]
    pub fn is_in_fp(&self, a: Fp3) -> bool {
        a.c[1] == 0 && a.c[2] == 0
    }

    #[inline]
    pub fn add(&self, a: Fp3, b: Fp3) -> Fp3 {
        Fp3 {
            c: [
                add_mod(a.c[0], b.c[0], self.p),
                add_mod(a.c[1], b.c[1], self.p),
                add_mod(a.c[2], b.c[2], self.p),
            ],
        }
    }

    #[inline]
    pub fn sub(&self, a: Fp3, b: Fp3) -> Fp3 {
        Fp3 {
            c: [
                sub_mod(a.c[0], b.c[0], self.p),
                sub_mod(a.c[1], b.c[1], self.p),
                sub_mod(a.c[2], b.c[2], self.p),
            ],
        }
    }

    #[inline]
    pub fn neg(&self, a: Fp3) -> Fp3 {
        Fp3 {
            c: [
                neg_mod(a.c[0], self.p),
                neg_mod(a.c[1], self.p),
                neg_mod(a.c[2], self.p),
            ],
        }
    }

    /// Schoolbook F_{p^3} multiplication (9 F_p-muls + reduction by v^3 = c1*v + c0).
    #[inline]
    pub fn mul_c(&self, a: Fp3, b: Fp3, muls: &mut u64) -> Fp3 {
        let p = self.p;
        let mut t = [0u64; 5];
        for i in 0..3 {
            for j in 0..3 {
                let prod = mul_mod_c(a.c[i], b.c[j], p, muls);
                t[i + j] = add_mod(t[i + j], prod, p);
            }
        }
        // Reduce v^4 = c1*v^2 + c0*v
        if t[4] != 0 {
            let r2 = mul_mod_c(t[4], self.c1, p, muls);
            let r1 = mul_mod_c(t[4], self.c0, p, muls);
            t[2] = add_mod(t[2], r2, p);
            t[1] = add_mod(t[1], r1, p);
        }
        // Reduce v^3 = c1*v + c0
        if t[3] != 0 {
            let r1 = mul_mod_c(t[3], self.c1, p, muls);
            let r0 = mul_mod_c(t[3], self.c0, p, muls);
            t[1] = add_mod(t[1], r1, p);
            t[0] = add_mod(t[0], r0, p);
        }
        Fp3 { c: [t[0], t[1], t[2]] }
    }

    #[inline]
    pub fn mul(&self, a: Fp3, b: Fp3) -> Fp3 {
        let mut dummy = 0u64;
        self.mul_c(a, b, &mut dummy)
    }

    #[inline]
    pub fn sqr_c(&self, a: Fp3, muls: &mut u64) -> Fp3 {
        self.mul_c(a, a, muls)
    }

    #[inline]
    pub fn scale_fp(&self, a: Fp3, s: u64) -> Fp3 {
        Fp3 {
            c: [
                mul_mod(a.c[0], s, self.p),
                mul_mod(a.c[1], s, self.p),
                mul_mod(a.c[2], s, self.p),
            ],
        }
    }

    /// Frobenius endomorphism a -> a^p = a0 + a1*v^p + a2*v^{2p}.
    #[inline]
    pub fn frob(&self, a: Fp3) -> Fp3 {
        let mut r = self.from_fp(a.c[0]);
        r = self.add(r, self.scale_fp(self.vp, a.c[1]));
        r = self.add(r, self.scale_fp(self.v2p, a.c[2]));
        r
    }

    /// Exact norm N_{F_{p^3}/F_p}(a) = a * a^p * a^{p^2} in F_p, computed as det of 3x3 mul matrix.
    pub fn norm_to_fp(&self, a: Fp3) -> u64 {
        let p = self.p;
        // Columns of multiplication by a on basis {1, v, v^2}:
        // col0 = a = (a0, a1, a2)
        // col1 = a*v = (a2*c0, a0 + a2*c1, a1)
        // col2 = a*v^2 = (a1*c0, a1*c1 + a2*c0, a0 + a2*c1)
        let (a0, a1, a2) = (a.c[0], a.c[1], a.c[2]);
        let m00 = a0;
        let m10 = a1;
        let m20 = a2;

        let a2c0 = mul_mod(a2, self.c0, p);
        let a2c1 = mul_mod(a2, self.c1, p);
        let a1c0 = mul_mod(a1, self.c0, p);
        let a1c1 = mul_mod(a1, self.c1, p);

        let m01 = a2c0;
        let m11 = add_mod(a0, a2c1, p);
        let m21 = a1;

        let m02 = a1c0;
        let m12 = add_mod(a1c1, a2c0, p);
        let m22 = m11;

        // 3x3 determinant
        let d0 = sub_mod(mul_mod(m11, m22, p), mul_mod(m12, m21, p), p);
        let d1 = sub_mod(mul_mod(m10, m22, p), mul_mod(m12, m20, p), p);
        let d2 = sub_mod(mul_mod(m10, m21, p), mul_mod(m11, m20, p), p);

        let t0 = mul_mod(m00, d0, p);
        let t1 = mul_mod(m01, d1, p);
        let t2 = mul_mod(m02, d2, p);
        add_mod(sub_mod(t0, t1, p), t2, p)
    }

    /// Exact inverse via adjugate / norm (using Frobenius a^(p+p^2) / N(a) or 3x3 adjugate).
    pub fn inv_c(&self, a: Fp3, muls: &mut u64) -> Option<Fp3> {
        let p = self.p;
        if a.c == [0, 0, 0] {
            return None;
        }
        // Build 3x3 multiplication matrix and compute first column of inverse (= adjugate row0 / det).
        let (a0, a1, a2) = (a.c[0], a.c[1], a.c[2]);
        let a2c0 = mul_mod_c(a2, self.c0, p, muls);
        let a2c1 = mul_mod_c(a2, self.c1, p, muls);
        let a1c0 = mul_mod_c(a1, self.c0, p, muls);
        let a1c1 = mul_mod_c(a1, self.c1, p, muls);

        let m00 = a0;
        let m10 = a1;
        let m20 = a2;
        let m01 = a2c0;
        let m11 = add_mod(a0, a2c1, p);
        let m21 = a1;
        let m02 = a1c0;
        let m12 = add_mod(a1c1, a2c0, p);
        let m22 = m11;

        // Cofactors of column 0 give row 0 of adjugate, wait: M * x = e_0 => x_j = C_{0,j} / det!
        // C_{0,0} = +(m11*m22 - m12*m21)
        // C_{0,1} = -(m10*m22 - m12*m20)
        // C_{0,2} = +(m10*m21 - m11*m20)
        let c00 = sub_mod(
            mul_mod_c(m11, m22, p, muls),
            mul_mod_c(m12, m21, p, muls),
            p,
        );
        let c01_neg = sub_mod(
            mul_mod_c(m10, m22, p, muls),
            mul_mod_c(m12, m20, p, muls),
            p,
        );
        let c01 = neg_mod(c01_neg, p);
        let c02 = sub_mod(
            mul_mod_c(m10, m21, p, muls),
            mul_mod_c(m11, m20, p, muls),
            p,
        );

        let det = add_mod(
            add_mod(
                mul_mod_c(m00, c00, p, muls),
                mul_mod_c(m01, c01, p, muls),
                p,
            ),
            mul_mod_c(m02, c02, p, muls),
            p,
        );
        let det_inv = inv_mod_c(det, p, muls)?;
        Some(Fp3 {
            c: [
                mul_mod_c(c00, det_inv, p, muls),
                mul_mod_c(c01, det_inv, p, muls),
                mul_mod_c(c02, det_inv, p, muls),
            ],
        })
    }

    pub fn inv(&self, a: Fp3) -> Option<Fp3> {
        let mut dummy = 0u64;
        self.inv_c(a, &mut dummy)
    }

    pub fn pow(&self, mut base: Fp3, mut exp: u128) -> Fp3 {
        let mut res = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        res
    }

    /// Because p^2 + p + 1 is odd for every odd prime p, z in F_{p^3}^* is a square iff
    /// N_{F_{p^3}/F_p}(z) is a square in F_p^*.
    #[inline]
    pub fn is_square(&self, z: Fp3) -> bool {
        if z.c == [0, 0, 0] {
            return true;
        }
        legendre(self.norm_to_fp(z), self.p) == 1
    }

    /// Tonelli-Shanks square root in F_{p^3}.
    pub fn sqrt(&self, n: Fp3) -> Option<Fp3> {
        if n.c == [0, 0, 0] {
            return Some(self.zero());
        }
        if !self.is_square(n) {
            return None;
        }
        let q_ord = (self.p as u128).pow(3);
        if q_ord % 4 == 3 {
            return Some(self.pow(n, (q_ord + 1) / 4));
        }
        let mut q = q_ord - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        // Find a non-square z in F_{p^3}
        let mut z = Fp3 { c: [1, 1, 0] };
        let mut idx = 0u64;
        while self.is_square(z) {
            idx += 1;
            z = Fp3 {
                c: [idx % self.p, (idx / self.p + 1) % self.p, (idx / (self.p * self.p)) % self.p],
            };
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(n, q);
        let mut r = self.pow(n, q.div_ceil(2));
        let one = self.one();
        while t != one {
            let mut i = 1u32;
            let mut t2i = self.mul(t, t);
            while t2i != one {
                t2i = self.mul(t2i, t2i);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.mul(b, b);
            }
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
}

/// F_{p^4} = F_{p^2}[w] / (w^2 - gamma), where gamma in F_{p^2} is a verified non-square.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp4Ctx {
    pub fp2: Fp2Ctx,
    pub gamma: Fp2,
    pub wp: Fp4,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp4 {
    pub d0: Fp2,
    pub d1: Fp2,
}

impl Fp4Ctx {
    pub fn new(p: u64) -> Self {
        let fp2 = Fp2Ctx::new(p);
        let mut gamma = Fp2 { c0: 1, c1: 1 };
        let mut found = false;
        'outer: for c1 in 1..p {
            for c0 in 0..p {
                let cand = Fp2 { c0, c1 };
                if !fp2.is_square(cand) {
                    gamma = cand;
                    found = true;
                    break 'outer;
                }
            }
        }
        assert!(found, "no quadratic non-residue found in F_{{p^2}}");
        let mut ctx = Self {
            fp2,
            gamma,
            wp: Fp4 {
                d0: fp2.zero(),
                d1: fp2.zero(),
            },
        };
        let w = Fp4 {
            d0: fp2.zero(),
            d1: fp2.one(),
        };
        ctx.wp = ctx.pow(w, p as u128);
        ctx
    }

    #[inline]
    pub fn zero(&self) -> Fp4 {
        Fp4 {
            d0: self.fp2.zero(),
            d1: self.fp2.zero(),
        }
    }

    #[inline]
    pub fn one(&self) -> Fp4 {
        Fp4 {
            d0: self.fp2.one(),
            d1: self.fp2.zero(),
        }
    }

    #[inline]
    pub fn from_fp(&self, x: u64) -> Fp4 {
        Fp4 {
            d0: self.fp2.from_fp(x),
            d1: self.fp2.zero(),
        }
    }

    #[inline]
    pub fn from_fp2(&self, x: Fp2) -> Fp4 {
        Fp4 {
            d0: x,
            d1: self.fp2.zero(),
        }
    }

    #[inline]
    pub fn add(&self, a: Fp4, b: Fp4) -> Fp4 {
        Fp4 {
            d0: self.fp2.add(a.d0, b.d0),
            d1: self.fp2.add(a.d1, b.d1),
        }
    }

    #[inline]
    pub fn sub(&self, a: Fp4, b: Fp4) -> Fp4 {
        Fp4 {
            d0: self.fp2.sub(a.d0, b.d0),
            d1: self.fp2.sub(a.d1, b.d1),
        }
    }

    #[inline]
    pub fn neg(&self, a: Fp4) -> Fp4 {
        Fp4 {
            d0: self.fp2.neg(a.d0),
            d1: self.fp2.neg(a.d1),
        }
    }

    #[inline]
    pub fn mul(&self, a: Fp4, b: Fp4) -> Fp4 {
        let a0b0 = self.fp2.mul(a.d0, b.d0);
        let a1b1 = self.fp2.mul(a.d1, b.d1);
        let ga1b1 = self.fp2.mul(self.gamma, a1b1);
        let a0b1 = self.fp2.mul(a.d0, b.d1);
        let a1b0 = self.fp2.mul(a.d1, b.d0);
        Fp4 {
            d0: self.fp2.add(a0b0, ga1b1),
            d1: self.fp2.add(a0b1, a1b0),
        }
    }

    pub fn inv(&self, a: Fp4) -> Option<Fp4> {
        let n = self.fp2.sub(
            self.fp2.mul(a.d0, a.d0),
            self.fp2.mul(self.gamma, self.fp2.mul(a.d1, a.d1)),
        );
        let n_inv = self.fp2.inv(n)?;
        Some(Fp4 {
            d0: self.fp2.mul(a.d0, n_inv),
            d1: self.fp2.mul(self.fp2.neg(a.d1), n_inv),
        })
    }

    #[inline]
    pub fn frob(&self, a: Fp4) -> Fp4 {
        // (d0 + d1*w)^p = frob_fp2(d0) + frob_fp2(d1) * w^p
        let f0 = self.from_fp2(self.fp2.frob(a.d0));
        let f1 = self.mul(self.from_fp2(self.fp2.frob(a.d1)), self.wp);
        self.add(f0, f1)
    }

    pub fn pow(&self, mut base: Fp4, mut exp: u128) -> Fp4 {
        let mut res = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        res
    }

    pub fn is_square(&self, z: Fp4) -> bool {
        if z == self.zero() {
            return true;
        }
        let n_fp2 = self.fp2.sub(
            self.fp2.mul(z.d0, z.d0),
            self.fp2.mul(self.gamma, self.fp2.mul(z.d1, z.d1)),
        );
        self.fp2.is_square(n_fp2)
    }

    pub fn sqrt(&self, z: Fp4) -> Option<Fp4> {
        if z == self.zero() {
            return Some(self.zero());
        }
        let inv2 = self.fp2.from_fp(self.fp2.p.div_ceil(2));
        if z.d1 == self.fp2.zero() {
            if let Some(r) = self.fp2.sqrt(z.d0) {
                return Some(Fp4 {
                    d0: r,
                    d1: self.fp2.zero(),
                });
            } else {
                let g_inv = self.fp2.inv(self.gamma)?;
                let r = self.fp2.sqrt(self.fp2.mul(z.d0, g_inv))?;
                return Some(Fp4 {
                    d0: self.fp2.zero(),
                    d1: r,
                });
            }
        }
        let n = self.fp2.sub(
            self.fp2.mul(z.d0, z.d0),
            self.fp2.mul(self.gamma, self.fp2.mul(z.d1, z.d1)),
        );
        let t = self.fp2.sqrt(n)?;
        let c1 = self.fp2.mul(self.fp2.add(z.d0, t), inv2);
        let r = if let Some(sr) = self.fp2.sqrt(c1) {
            sr
        } else {
            let c2 = self.fp2.mul(self.fp2.sub(z.d0, t), inv2);
            self.fp2.sqrt(c2)?
        };
        let two_r_inv = self.fp2.inv(self.fp2.add(r, r))?;
        let s = self.fp2.mul(z.d1, two_r_inv);
        let res = Fp4 { d0: r, d1: s };
        debug_assert_eq!(self.mul(res, res), z);
        Some(res)
    }
}
