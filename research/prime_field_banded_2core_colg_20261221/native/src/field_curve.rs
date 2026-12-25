//! Counted prime-field arithmetic (`F_p` and `F_r`), Montgomery batch inversion,
//! deterministic SplitMix64 PRNG, and certified strictly-ordinary non-special prime-order
//! elliptic curve `E(F_p)` arithmetic.

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        self.next_u64() % bound
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpMetrics {
    pub fmul: u64,
    pub fsqr: u64,
    pub finv: u64,
    pub fadd: u64,
}

impl OpMetrics {
    #[inline]
    pub const fn fpm(&self) -> u64 {
        self.fmul + self.fsqr + 10 * self.finv
    }

    #[inline]
    pub const fn total_ops(&self) -> u64 {
        self.fmul + self.fsqr + self.finv + self.fadd
    }

    #[inline]
    pub fn merge(&mut self, other: &OpMetrics) {
        self.fmul += other.fmul;
        self.fsqr += other.fsqr;
        self.finv += other.finv;
        self.fadd += other.fadd;
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Fp {
    pub p: u64,
}

impl Fp {
    pub const fn new(p: u64) -> Self {
        Self { p }
    }

    #[inline]
    pub fn norm(&self, x: i128) -> u64 {
        let m = self.p as i128;
        let r = x % m;
        if r < 0 {
            (r + m) as u64
        } else {
            r as u64
        }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64, m: &mut OpMetrics) -> u64 {
        m.fadd += 1;
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64, m: &mut OpMetrics) -> u64 {
        m.fadd += 1;
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    #[inline]
    pub fn neg(&self, a: u64, m: &mut OpMetrics) -> u64 {
        m.fadd += 1;
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64, m: &mut OpMetrics) -> u64 {
        m.fmul += 1;
        ((a as u128 * b as u128) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn sqr(&self, a: u64, m: &mut OpMetrics) -> u64 {
        m.fsqr += 1;
        ((a as u128 * a as u128) % (self.p as u128)) as u64
    }

    pub fn pow(&self, mut base: u64, mut exp: u64, m: &mut OpMetrics) -> u64 {
        let mut acc = 1u64;
        base %= self.p;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base, m);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, m);
            }
        }
        acc
    }

    pub fn inv(&self, a: u64, m: &mut OpMetrics) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return None;
        }
        m.finv += 1;
        let mut t: i128 = 0;
        let mut new_t: i128 = 1;
        let mut r: i128 = self.p as i128;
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
            t += self.p as i128;
        }
        Some(t as u64)
    }

    /// Montgomery's simultaneous inversion of `vals` modulo prime `p`.
    /// Zero entries remain `0` in the output without aborting the batch.
    pub fn batch_inv(&self, vals: &[u64], out: &mut [u64], m: &mut OpMetrics) {
        assert_eq!(vals.len(), out.len());
        let k = vals.len();
        if k == 0 {
            return;
        }
        let mut acc = 1u64;
        let mut any_nz = false;
        for i in 0..k {
            out[i] = acc;
            let v = vals[i] % self.p;
            if v != 0 {
                acc = self.mul(acc, v, m);
                any_nz = true;
            }
        }
        if !any_nz {
            out.fill(0);
            return;
        }
        let mut inv_acc = self.inv(acc, m).expect("prime modulus p");
        for i in (0..k).rev() {
            let v = vals[i] % self.p;
            if v == 0 {
                out[i] = 0;
            } else {
                out[i] = self.mul(inv_acc, out[i], m);
                if i > 0 {
                    inv_acc = self.mul(inv_acc, v, m);
                }
            }
        }
    }

    pub fn legendre(&self, a: u64, m: &mut OpMetrics) -> i8 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        let e = self.pow(a, (self.p - 1) / 2, m);
        if e == 1 {
            1
        } else {
            -1
        }
    }

    pub fn sqrt(&self, a: u64, m: &mut OpMetrics) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if self.legendre(a, m) != 1 {
            return None;
        }
        if (self.p & 3) == 3 {
            return Some(self.pow(a, (self.p + 1) / 4, m));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while (q & 1) == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z, m) != -1 {
            z += 1;
        }
        let mut c = self.pow(z, q, m);
        let mut r = self.pow(a, q.div_ceil(2), m);
        let mut t = self.pow(a, q, m);
        let mut m_exp = s;
        while t != 1 {
            let mut i = 1u32;
            let mut tt = self.sqr(t, m);
            while tt != 1 {
                tt = self.sqr(tt, m);
                i += 1;
            }
            let b = self.pow(c, 1u64 << (m_exp - i - 1), m);
            r = self.mul(r, b, m);
            c = self.sqr(b, m);
            t = self.mul(t, c, m);
            m_exp = i;
        }
        Some(r)
    }
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n % 2 == 0 {
        return n == 2;
    }
    if n % 3 == 0 {
        return n == 3;
    }
    let mut d = 5u64;
    while d.saturating_mul(d) <= n {
        if n % d == 0 || n % (d + 2) == 0 {
            return false;
        }
        d += 6;
    }
    true
}

pub fn is_perfect_square_i128(k: i128) -> bool {
    if k < 0 {
        return false;
    }
    let u = k as u128;
    let mut x = (u as f64).sqrt() as u128;
    while (x + 1) * (x + 1) <= u {
        x += 1;
    }
    while x * x > u {
        x -= 1;
    }
    x * x == u
}

pub type EcPoint = Option<(u64, u64)>;

#[derive(Clone, Debug)]
pub struct OrdinaryCurve {
    pub fp: Fp,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub j: u64,
    pub trace: i64,
    pub gen: (u64, u64),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CurveGuardError {
    NonPrimeField(u64),
    NonPrimeOrder(u64),
    SingularDiscriminant,
    ExcludedJZero,
    ExcludedJ1728,
    Supersingular,
    Anomalous,
    IsogenousToJ1728,
    IsogenousToJZero,
    LowMovEmbeddingDegree(u64),
    PointCountMismatch { expected: u64, actual: u64 },
    GeneratorInvalid,
}

impl OrdinaryCurve {
    pub fn new_certified(
        p: u64,
        a_signed: i64,
        b_signed: i64,
        n: u64,
        gen: (u64, u64),
        verify_exact_point_count: bool,
    ) -> Result<Self, CurveGuardError> {
        if !is_prime_u64(p) || p <= 5 {
            return Err(CurveGuardError::NonPrimeField(p));
        }
        if !is_prime_u64(n) || (n & 1) == 0 {
            return Err(CurveGuardError::NonPrimeOrder(n));
        }
        let fp = Fp::new(p);
        let mut m = OpMetrics::default();
        let a = fp.norm(a_signed as i128);
        let b = fp.norm(b_signed as i128);

        let a2 = fp.sqr(a, &mut m);
        let a3 = fp.mul(a2, a, &mut m);
        let four_a3 = fp.mul(4 % p, a3, &mut m);
        let b2 = fp.sqr(b, &mut m);
        let t27_b2 = fp.mul(27 % p, b2, &mut m);
        let denom = fp.add(four_a3, t27_b2, &mut m);
        if denom == 0 {
            return Err(CurveGuardError::SingularDiscriminant);
        }
        let inv_den = fp.inv(denom, &mut m).ok_or(CurveGuardError::SingularDiscriminant)?;
        let c1728 = 1728 % p;
        let j = fp.mul(c1728, fp.mul(four_a3, inv_den, &mut m), &mut m);
        if j == 0 {
            return Err(CurveGuardError::ExcludedJZero);
        }
        if j == c1728 {
            return Err(CurveGuardError::ExcludedJ1728);
        }

        let trace = (p as i128 + 1 - n as i128) as i64;
        if (trace as i128).rem_euclid(p as i128) == 0 {
            return Err(CurveGuardError::Supersingular);
        }
        if n == p {
            return Err(CurveGuardError::Anomalous);
        }

        let d_abs = 4 * (p as i128) - (trace as i128) * (trace as i128);
        if d_abs <= 0 || is_perfect_square_i128(d_abs) {
            return Err(CurveGuardError::IsogenousToJ1728);
        }
        if d_abs % 3 == 0 && is_perfect_square_i128(d_abs / 3) {
            return Err(CurveGuardError::IsogenousToJZero);
        }

        let k_cap = (n - 1).min(24);
        let fp_mod_n = Fp::new(n);
        let mut m_n = OpMetrics::default();
        for k in 1..=k_cap {
            if fp_mod_n.pow(p % n, k, &mut m_n) == 1 {
                return Err(CurveGuardError::LowMovEmbeddingDegree(k));
            }
        }

        if verify_exact_point_count {
            let mut cnt = 1u64;
            for x in 0..p {
                let rhs = fp.add(
                    fp.add(fp.mul(fp.sqr(x, &mut m), x, &mut m), fp.mul(a, x, &mut m), &mut m),
                    b,
                    &mut m,
                );
                if rhs == 0 {
                    cnt += 1;
                } else if fp.legendre(rhs, &mut m) == 1 {
                    cnt += 2;
                }
            }
            if cnt != n {
                return Err(CurveGuardError::PointCountMismatch {
                    expected: n,
                    actual: cnt,
                });
            }
        }

        let curve = Self {
            fp,
            a,
            b,
            n,
            j,
            trace,
            gen,
        };
        if !curve.is_on_curve(Some(gen)) || curve.ec_mul(n, Some(gen), &mut m).is_some() {
            return Err(CurveGuardError::GeneratorInvalid);
        }
        Ok(curve)
    }

    /// Deterministically selects the smallest `b in 1..p` yielding a certified strictly-ordinary
    /// non-special prime-order curve `y^2 = x^3 - 3 x + b` over `F_p`, with canonical generator
    /// `G = (x_G, y_G)` (`0 < y_G <= (p - 1) / 2`) at the smallest valid `x_G`.
    pub fn find_first_ordinary_a_neg3(p: u64) -> Self {
        assert!(is_prime_u64(p) && p > 5);
        let fp = Fp::new(p);
        let a = fp.norm(-3);
        let mut m = OpMetrics::default();
        // Precompute x^3 - 3x mod p across x in 0..p once so scanning b on p up to 10^6 is fast.
        let mut f0 = Vec::with_capacity(p as usize);
        for x in 0..p {
            let x2 = ((x as u128 * x as u128) % p as u128) as u64;
            let x3 = ((x2 as u128 * x as u128) % p as u128) as u64;
            let ax = ((a as u128 * x as u128) % p as u128) as u64;
            let sum = x3 + ax;
            f0.push(if sum >= p { sum - p } else { sum });
        }
        // Precompute quadratic residue table mod p in O(p) squarings instead of O(p log p) pow per b!
        let mut qr = vec![0i8; p as usize];
        for y in 1..=((p - 1) / 2) {
            let sq = ((y as u128 * y as u128) % p as u128) as usize;
            qr[sq] = 1;
        }
        for v in qr.iter_mut().skip(1) {
            if *v == 0 {
                *v = -1;
            }
        }

        for b in 1..p {
            let mut cnt = 1u64;
            let mut first_x: Option<u64> = None;
            for (x_idx, &base_val) in f0.iter().enumerate() {
                let mut rhs = base_val + b;
                if rhs >= p {
                    rhs -= p;
                }
                if rhs == 0 {
                    cnt += 1;
                } else if qr[rhs as usize] == 1 {
                    cnt += 2;
                    if first_x.is_none() {
                        first_x = Some(x_idx as u64);
                    }
                }
            }
            if !is_prime_u64(cnt) || (cnt & 1) == 0 {
                continue;
            }
            if let Some(gx) = first_x {
                let rhs = fp.add(f0[gx as usize], b, &mut m);
                if let Some(mut gy) = fp.sqrt(rhs, &mut m) {
                    if gy > (p - 1) / 2 {
                        gy = p - gy;
                    }
                    if let Ok(c) = Self::new_certified(p, -3, b as i64, cnt, (gx, gy), false) {
                        return c;
                    }
                }
            }
        }
        panic!("No certified ordinary prime-order curve found for p={p}");
    }

    #[inline]
    pub fn eval_f(&self, x: u64, m: &mut OpMetrics) -> u64 {
        let x2 = self.fp.sqr(x, m);
        let x3 = self.fp.mul(x2, x, m);
        let ax = self.fp.mul(self.a, x, m);
        self.fp.add(self.fp.add(x3, ax, m), self.b, m)
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            None => true,
            Some((x, y)) => {
                let mut m = OpMetrics::default();
                x < self.fp.p && y < self.fp.p && self.fp.sqr(y, &mut m) == self.eval_f(x, &mut m)
            }
        }
    }

    #[inline]
    pub fn ec_neg(&self, pt: EcPoint, m: &mut OpMetrics) -> EcPoint {
        pt.map(|(x, y)| (x, self.fp.neg(y, m)))
    }

    pub fn ec_add(&self, p1: EcPoint, p2: EcPoint, m: &mut OpMetrics) -> EcPoint {
        let (x1, y1) = match p1 {
            None => return p2,
            Some(v) => v,
        };
        let (x2, y2) = match p2 {
            None => return Some((x1, y1)),
            Some(v) => v,
        };
        let lam = if x1 == x2 {
            if self.fp.add(y1, y2, m) == 0 {
                return None;
            }
            let num = self
                .fp
                .add(self.fp.mul(3 % self.fp.p, self.fp.sqr(x1, m), m), self.a, m);
            let den = self.fp.add(y1, y1, m);
            let inv_den = self.fp.inv(den, m)?;
            self.fp.mul(num, inv_den, m)
        } else {
            let num = self.fp.sub(y2, y1, m);
            let den = self.fp.sub(x2, x1, m);
            let inv_den = self.fp.inv(den, m)?;
            self.fp.mul(num, inv_den, m)
        };
        let x3 = self.fp.sub(self.fp.sub(self.fp.sqr(lam, m), x1, m), x2, m);
        let y3 = self
            .fp
            .sub(self.fp.mul(lam, self.fp.sub(x1, x3, m), m), y1, m);
        Some((x3, y3))
    }

    pub fn ec_mul(&self, mut k: u64, mut cur: EcPoint, m: &mut OpMetrics) -> EcPoint {
        let mut acc: EcPoint = None;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.ec_add(acc, cur, m);
            }
            k >>= 1;
            if k > 0 {
                cur = self.ec_add(cur, cur, m);
            }
        }
        acc
    }

    /// Builds the canonical factor base `B` of size `fb_size`: the first `fb_size` affine points
    /// `(x, y)` in ascending `x` with `0 < y <= (p - 1) / 2`, charging setup `F_p` operations.
    /// Returns `(fb_points, x_lookup)` where `x_lookup[x] = Some(idx)` iff `x = x(P_idx)`.
    pub fn build_canonical_factor_base(
        &self,
        fb_size: usize,
        ops: &mut OpMetrics,
    ) -> (Vec<(u64, u64)>, Vec<u16>) {
        assert!(fb_size < u16::MAX as usize);
        let p = self.fp.p;
        let mut fb = Vec::with_capacity(fb_size);
        let mut x_lookup = vec![u16::MAX; p as usize];
        for x in 0..p {
            let rhs = self.eval_f(x, ops);
            if rhs != 0 && self.fp.legendre(rhs, ops) == 1 {
                let mut y = self.fp.sqrt(rhs, ops).expect("QR has sqrt");
                if y > (p - 1) / 2 {
                    y = self.fp.neg(y, ops);
                }
                let idx = fb.len() as u16;
                fb.push((x, y));
                x_lookup[x as usize] = idx;
                if fb.len() == fb_size {
                    break;
                }
            }
        }
        assert_eq!(
            fb.len(),
            fb_size,
            "Curve over F_{p} does not have {fb_size} affine points with y != 0"
        );
        (fb, x_lookup)
    }
}
