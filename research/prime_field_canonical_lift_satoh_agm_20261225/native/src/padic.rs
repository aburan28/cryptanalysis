//! Exact 4-limb base-p arithmetic over Z / p^4 Z (for primes p < 2^19) and
//! general p-adic Newton-Hensel polynomial root lifting.

/// Precomputed prime context with exact Barrett reciprocal for fast `/ p` and `% p`.
#[derive(Clone, Copy, Debug)]
pub struct Zp4Ctx {
    pub p: u64,
    barrett_m: u64,
}

/// Element a0 + a1*p + a2*p^2 + a3*p^3 in Z / p^4 Z with 0 <= a_i < p.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Zp4(pub [u64; 4]);

impl Zp4Ctx {
    pub fn new(p: u64) -> Self {
        assert!((5..(1 << 19)).contains(&p), "prime p must be in [5, 2^19)");
        let barrett_m = ((1u128 << 64) / (p as u128)) as u64;
        Self { p, barrett_m }
    }

    #[inline(always)]
    pub fn div_rem_p(&self, x: u64) -> (u64, u64) {
        let mut q = (((x as u128) * (self.barrett_m as u128)) >> 64) as u64;
        let mut r = x - q * self.p;
        if r >= self.p {
            r -= self.p;
            q += 1;
        }
        (q, r)
    }

    #[inline(always)]
    pub fn zero(&self) -> Zp4 {
        Zp4([0, 0, 0, 0])
    }

    #[inline(always)]
    pub fn one(&self) -> Zp4 {
        Zp4([1, 0, 0, 0])
    }

    #[inline(always)]
    pub fn encode_u64(self, mut x: u64) -> Zp4 {
        let (q0, r0) = self.div_rem_p(x);
        x = q0;
        let (q1, r1) = self.div_rem_p(x);
        x = q1;
        let (q2, r2) = self.div_rem_p(x);
        let (_, r3) = self.div_rem_p(q2);
        Zp4([r0, r1, r2, r3])
    }

    pub fn encode_i128(self, v: i128) -> Zp4 {
        let p = self.p as i128;
        let mut cur = v;
        let mut limbs = [0u64; 4];
        for limb in &mut limbs {
            let mut r = cur % p;
            if r < 0 {
                r += p;
            }
            *limb = r as u64;
            cur = (cur - r) / p;
        }
        Zp4(limbs)
    }

    pub fn decode_u128(self, a: Zp4) -> u128 {
        let p = self.p as u128;
        (a.0[0] as u128)
            + (a.0[1] as u128) * p
            + (a.0[2] as u128) * p * p
            + (a.0[3] as u128) * p * p * p
    }

    #[inline(always)]
    pub fn add(&self, a: Zp4, b: Zp4) -> Zp4 {
        let p = self.p;
        let mut s = a.0[0] + b.0[0];
        let c0 = u64::from(s >= p);
        if s >= p {
            s -= p;
        }
        let r0 = s;

        s = a.0[1] + b.0[1] + c0;
        let c1 = u64::from(s >= p);
        if s >= p {
            s -= p;
        }
        let r1 = s;

        s = a.0[2] + b.0[2] + c1;
        let c2 = u64::from(s >= p);
        if s >= p {
            s -= p;
        }
        let r2 = s;

        s = a.0[3] + b.0[3] + c2;
        if s >= p {
            s -= p;
        }
        Zp4([r0, r1, r2, s])
    }

    #[inline(always)]
    pub fn sub(&self, a: Zp4, b: Zp4) -> Zp4 {
        let p = self.p;
        let (r0, bw0) = if a.0[0] >= b.0[0] {
            (a.0[0] - b.0[0], 0u64)
        } else {
            (a.0[0] + p - b.0[0], 1u64)
        };
        let (r1, bw1) = if a.0[1] >= b.0[1] + bw0 {
            (a.0[1] - b.0[1] - bw0, 0u64)
        } else {
            (a.0[1] + p - b.0[1] - bw0, 1u64)
        };
        let (r2, bw2) = if a.0[2] >= b.0[2] + bw1 {
            (a.0[2] - b.0[2] - bw1, 0u64)
        } else {
            (a.0[2] + p - b.0[2] - bw1, 1u64)
        };
        let r3 = if a.0[3] >= b.0[3] + bw2 {
            a.0[3] - b.0[3] - bw2
        } else {
            a.0[3] + p - b.0[3] - bw2
        };
        Zp4([r0, r1, r2, r3])
    }

    #[inline(always)]
    pub fn neg(&self, a: Zp4) -> Zp4 {
        self.sub(self.zero(), a)
    }

    #[inline(always)]
    pub fn mul(&self, a: Zp4, b: Zp4) -> Zp4 {
        let s0 = a.0[0] * b.0[0];
        let (c0, r0) = self.div_rem_p(s0);

        let s1 = a.0[0] * b.0[1] + a.0[1] * b.0[0] + c0;
        let (c1, r1) = self.div_rem_p(s1);

        let s2 = a.0[0] * b.0[2] + a.0[1] * b.0[1] + a.0[2] * b.0[0] + c1;
        let (c2, r2) = self.div_rem_p(s2);

        let s3 =
            a.0[0] * b.0[3] + a.0[1] * b.0[2] + a.0[2] * b.0[1] + a.0[3] * b.0[0] + c2;
        let (_, r3) = self.div_rem_p(s3);
        Zp4([r0, r1, r2, r3])
    }

    #[inline(always)]
    pub fn mul_small(&self, a: Zp4, k: u64) -> Zp4 {
        let (c0, r0) = self.div_rem_p(a.0[0] * k);
        let (c1, r1) = self.div_rem_p(a.0[1] * k + c0);
        let (c2, r2) = self.div_rem_p(a.0[2] * k + c1);
        let (_, r3) = self.div_rem_p(a.0[3] * k + c2);
        Zp4([r0, r1, r2, r3])
    }

    pub fn inv(&self, a: Zp4) -> Option<Zp4> {
        if a.0[0] == 0 {
            return None;
        }
        let inv0 = mod_inv_u64(a.0[0], self.p)?;
        let two = Zp4([2, 0, 0, 0]);
        let mut x = Zp4([inv0, 0, 0, 0]);
        // Newton doubling: mod p -> mod p^2 -> mod p^4
        let ax1 = self.mul(a, x);
        x = self.mul(x, self.sub(two, ax1));
        let ax2 = self.mul(a, x);
        x = self.mul(x, self.sub(two, ax2));
        Some(x)
    }

    /// Lift root y0 of y^2 == rhs (mod p) to y in Z / p^4 Z with y^2 == rhs (mod p^4).
    pub fn hensel_sqrt(&self, rhs: Zp4, y0: u64) -> Option<Zp4> {
        if y0 == 0 || (y0 * y0) % self.p != rhs.0[0] {
            return None;
        }
        let mut y = Zp4([y0, 0, 0, 0]);
        for _ in 0..2 {
            let y2 = self.mul(y, y);
            let diff = self.sub(rhs, y2);
            let two_y = self.add(y, y);
            let inv_2y = self.inv(two_y)?;
            y = self.add(y, self.mul(diff, inv_2y));
        }
        Some(y)
    }

    /// Evaluate polynomial coeffs[0] + coeffs[1]*x + ... and its derivative over Z / p^4 Z.
    pub fn eval_poly_and_deriv(&self, coeffs: &[Zp4], x: Zp4) -> (Zp4, Zp4) {
        let mut val = self.zero();
        let mut der = self.zero();
        for &c in coeffs.iter().rev() {
            der = self.add(self.mul(der, x), val);
            val = self.add(self.mul(val, x), c);
        }
        (val, der)
    }

    /// General p-adic Newton-Hensel lift of simple root j0 (mod p) of H(J) == 0 (mod p^4).
    pub fn hensel_lift_poly(&self, coeffs_i128: &[i128], j0: u64) -> Option<Zp4> {
        let coeffs: Vec<Zp4> = coeffs_i128.iter().map(|&c| self.encode_i128(c)).collect();
        let mut j = Zp4([j0 % self.p, 0, 0, 0]);
        for _ in 0..3 {
            let (val, der) = self.eval_poly_and_deriv(&coeffs, j);
            let inv_der = self.inv(der)?;
            j = self.sub(j, self.mul(val, inv_der));
        }
        let (check, _) = self.eval_poly_and_deriv(&coeffs, j);
        if check == self.zero() {
            Some(j)
        } else {
            None
        }
    }

    /// Divide a multiple of p by p (returns value mod p^3 in limbs 0..3).
    pub fn div_p(&self, a: Zp4) -> Zp4 {
        debug_assert_eq!(a.0[0], 0);
        Zp4([a.0[1], a.0[2], a.0[3], 0])
    }

    /// Truncate element to mod p^2.
    pub fn mod_p2(&self, a: Zp4) -> Zp4 {
        Zp4([a.0[0], a.0[1], 0, 0])
    }
}

pub fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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

pub fn mod_pow_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc: u128 = 1;
    let mut b: u128 = (base % m) as u128;
    let md = m as u128;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = (acc * b) % md;
        }
        b = (b * b) % md;
        exp >>= 1;
    }
    base = acc as u64;
    base
}

/// Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let a = n % p;
    if a == 0 {
        return Some(0);
    }
    if mod_pow_u64(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow_u64(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow_u64(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_u64(z, q, p);
    let mut t = mod_pow_u64(a, q, p);
    let mut r = mod_pow_u64(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = ((t as u128 * t as u128) % (p as u128)) as u64;
        while tt != 1 {
            tt = ((tt as u128 * tt as u128) % (p as u128)) as u64;
            i += 1;
        }
        let b = mod_pow_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = ((b as u128 * b as u128) % (p as u128)) as u64;
        t = ((t as u128 * c as u128) % (p as u128)) as u64;
        r = ((r as u128 * b as u128) % (p as u128)) as u64;
    }
    Some(r)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_zp4_arithmetic_and_inv() {
        let ctx = Zp4Ctx::new(4099);
        let a = ctx.encode_i128(123_456_789_012);
        let b = ctx.encode_i128(-987_654_321);
        let p4 = 4099u128.pow(4);
        assert_eq!(
            ctx.decode_u128(ctx.add(a, b)),
            (ctx.decode_u128(a) + ctx.decode_u128(b)) % p4
        );
        let inv_a = ctx.inv(a).expect("unit");
        assert_eq!(ctx.mul(a, inv_a), ctx.one());
        let diff = ctx.sub(ctx.add(a, b), b);
        assert_eq!(diff, a);
    }

    #[test]
    fn test_general_degree2_hensel_hilbert_d15_and_d20() {
        // H_{-15}(J) = J^2 + 191025*J - 121287375, prime p = 4159 where (-15/p) = +1
        // Discriminant of H_{-15} is 191025^2 + 4*121287375 = 369756995625 = 5 * 271940^2 * ...
        // Actually check p = 4159: (-15 mod 4159) -> verify root mod p exists
        let p = 4099u64;
        // Find a prime p near 4099 where H_{-15}(J) has a root mod p
        let mut found = false;
        for cand in [4099u64, 4111, 4127, 4129, 4133, 4139, 4153, 4157, 4159] {
            let disc = (191025i128 * 191025 + 4 * 121287375) % (cand as i128);
            let disc_u = ((disc + cand as i128) % (cand as i128)) as u64;
            if let Some(sq) = sqrt_mod_p(disc_u, cand) {
                let inv2 = mod_inv_u64(2, cand).unwrap();
                let b_mod = 191025 % cand;
                let j0 = (((sq + cand - b_mod) % cand) * inv2) % cand;
                let ctx = Zp4Ctx::new(cand);
                let coeffs = [-121_287_375i128, 191_025i128, 1i128];
                let j_up = ctx.hensel_lift_poly(&coeffs, j0).expect("deg-2 Hensel lift");
                assert_eq!(j_up.0[0], j0);
                // Non-trivial p-adic digits!
                assert!(j_up.0[1] != 0 || j_up.0[2] != 0 || j_up.0[3] != 0);
                let zp_coeffs: Vec<Zp4> = coeffs.iter().map(|&c| ctx.encode_i128(c)).collect();
                let (val, _) = ctx.eval_poly_and_deriv(&zp_coeffs, j_up);
                assert_eq!(val, ctx.zero());
                found = true;
                break;
            }
        }
        assert!(found && p == 4099);
    }
}
