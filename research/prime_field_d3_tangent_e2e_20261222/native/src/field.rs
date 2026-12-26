#![forbid(unsafe_code)]

pub fn fp_add_raw(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

pub fn fp_sub_raw(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

pub fn fp_mul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

pub fn fp_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul_raw(acc, base, p);
        }
        base = fp_mul_raw(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn fp_inv_raw(a: u64, p: u64) -> u64 {
    assert!(a != 0 && a < p, "division by zero mod {p}");
    fp_pow_raw(a, p - 2, p)
}

pub fn bit_len(n: u64) -> u64 {
    if n == 0 {
        0
    } else {
        (64 - n.leading_zeros()) as u64
    }
}

/// Prime-field arithmetic meter counting every F_q mul, sqr, and inv in FPM.
#[derive(Clone, Debug)]
pub struct FpmField {
    pub p: u64,
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
    pub inv_weight: u64,
}

impl FpmField {
    pub fn new(p: u64) -> Self {
        Self {
            p,
            muls: 0,
            sqrs: 0,
            invs: 0,
            inv_weight: bit_len(p),
        }
    }

    pub fn total_fpm(&self) -> u64 {
        self.muls + self.sqrs + self.invs * self.inv_weight
    }

    #[allow(dead_code)]
    pub fn reset(&mut self) {
        self.muls = 0;
        self.sqrs = 0;
        self.invs = 0;
    }

    pub fn add(&self, a: u64, b: u64) -> u64 {
        fp_add_raw(a, b, self.p)
    }

    pub fn sub(&self, a: u64, b: u64) -> u64 {
        fp_sub_raw(a, b, self.p)
    }

    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    pub fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.muls += 1;
        fp_mul_raw(a, b, self.p)
    }

    pub fn sqr(&mut self, a: u64) -> u64 {
        self.sqrs += 1;
        fp_mul_raw(a, a, self.p)
    }

    pub fn inv(&mut self, a: u64) -> u64 {
        assert!(a != 0 && a < self.p, "division by zero mod {}", self.p);
        self.invs += 1;
        fp_inv_raw(a, self.p)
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

    /// Legendre symbol check charged in FPM. Returns 0, 1, or -1.
    pub fn legendre(&mut self, a: u64) -> i8 {
        if a == 0 {
            return 0;
        }
        let v = self.pow(a, (self.p - 1) / 2);
        if v == 1 {
            1
        } else {
            -1
        }
    }

    /// Tonelli-Shanks square root charged in FPM.
    pub fn sqrt(&mut self, n: u64) -> Option<u64> {
        if n == 0 {
            return Some(0);
        }
        if self.legendre(n) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow(n, (self.p + 1) / 4));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(n, q);
        let mut r = self.pow(n, q.div_ceil(2));
        while t != 1 {
            let mut i = 1u32;
            let mut t2 = self.sqr(t);
            while t2 != 1 && i < m {
                t2 = self.sqr(t2);
                i += 1;
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            m = i;
            c = self.sqr(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }

    /// Exact cubic residuosity check for 3 | (p - 1), charged in FPM.
    pub fn is_cube(&mut self, a: u64) -> bool {
        if a == 0 {
            return true;
        }
        self.pow(a, (self.p - 1) / 3) == 1
    }

    /// Exact cube root in F_p when 3 | (p - 1), charged in FPM.
    /// Uses closed form when p ≡ 4, 7 (mod 9) and Adleman-Manders-Miller / Tonelli-Shanks for p ≡ 1 (mod 9).
    pub fn cbrt(&mut self, a: u64) -> Option<u64> {
        if a == 0 {
            return Some(0);
        }
        if !self.is_cube(a) {
            return None;
        }
        if self.p % 9 == 4 {
            // (2p + 1) / 9 satisfies 3 * ((2p + 1) / 9) = 2(p-1)/3 + 1
            let e = (2 * self.p + 1) / 9;
            let r = self.pow(a, e);
            return Some(r);
        }
        if self.p % 9 == 7 {
            let e = (self.p + 2) / 9;
            let r = self.pow(a, e);
            return Some(r);
        }
        // General Tonelli-Shanks for cube roots (p ≡ 1 mod 9).
        let mut s = 0u32;
        let mut q = self.p - 1;
        while q.is_multiple_of(3) {
            q /= 3;
            s += 1;
        }
        // Find a cubic non-residue z
        let mut z = 2u64;
        while self.is_cube(z) {
            z += 1;
        }
        let c = self.pow(z, q); // primitive 3^s-th root of unity
        // We need e such that 3*e ≡ 1 (mod q) -> either q ≡ 1 (mod 3) or q ≡ 2 (mod 3)
        let (exp_a, negate_r) = if q % 3 == 2 {
            ((q + 1) / 3, false)
        } else {
            ((2 * q + 1) / 3, true)
        };
        let r0 = self.pow(a, exp_a);
        let r = r0;
        let mut t = if negate_r {
            // r0^3 = a^{2q+1} = a * a^{2q}, so cancel a^{2q}
            let aq = self.pow(a, q);
            let aq2 = self.sqr(aq);
            self.inv(aq2)
        } else {
            // r0^3 = a^{q+1} = a * a^q, so cancel a^q
            let aq = self.pow(a, q);
            self.inv(aq)
        };
        let mut r = r;
        // Now c is a primitive 3^s-th root of unity, and t is a 3^{s-1}-th root of unity.
        let mut m = s;
        let mut cur_c = c;
        let cur_c_inv = self.inv(cur_c);
        let _ = cur_c_inv;
        while t != 1 {
            // Find smallest i >= 1 such that t^{3^i} == 1
            let mut i = 1u32;
            let mut tmp = t;
            loop {
                let tmp2 = self.sqr(tmp);
                tmp = self.mul(tmp2, tmp);
                if tmp == 1 || i >= m {
                    break;
                }
                i += 1;
            }
            // b = cur_c^{3^{m - i - 1}} has order 3^{i+1}, b^3 has order 3^i
            let shift = 3u64.pow(m - i - 1);
            let b = self.pow(cur_c, shift);
            let b3 = {
                let b2 = self.sqr(b);
                self.mul(b2, b)
            };
            // Check whether b3 or b3^2 matches t^{3^{i-1}}
            let t_top = self.pow(t, 3u64.pow(i - 1));
            let b3_top = self.pow(b3, 3u64.pow(i - 1));
            let chosen_b = if b3_top == t_top {
                b
            } else {
                self.sqr(b)
            };
            let chosen_b3 = {
                let cb2 = self.sqr(chosen_b);
                self.mul(cb2, chosen_b)
            };
            let inv_b3 = self.inv(chosen_b3);
            r = self.mul(r, chosen_b);
            t = self.mul(t, inv_b3);
            cur_c = b3;
            m = i;
        }
        // Verify r^3 == a
        let r2 = self.sqr(r);
        let r3 = self.mul(r2, r);
        assert_eq!(r3, a, "cbrt failed for a={a} mod {}", self.p);
        Some(r)
    }
}
