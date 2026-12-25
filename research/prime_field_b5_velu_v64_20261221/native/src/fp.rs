//! Instrumented prime-field arithmetic over `F_p` (`p < 2^31`) and univariate polynomials `F_p[X]`.

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct FpCounter {
    pub add: u64,
    pub mul: u64,
    pub sqr: u64,
    pub inv: u64,
}

impl FpCounter {
    /// Exact Fermat inversion multiplication+squaring count for prime `p`:
    /// binary exponentiation for `a^{p-2}` performs `floor(log2(p-2))` squarings and `popcount(p-2) - 1` multiplications.
    pub fn inv_mul_equiv_cost(p: u64) -> u64 {
        let e = p.saturating_sub(2);
        if e <= 1 {
            return 1;
        }
        let bits = 63 - e.leading_zeros() as u64;
        let ones = e.count_ones() as u64;
        bits + ones.saturating_sub(1)
    }

    pub fn priced_mul_equiv(&self, p: u64) -> u64 {
        self.mul + self.sqr + self.inv * Self::inv_mul_equiv_cost(p)
    }

    pub fn merge(&mut self, other: &FpCounter) {
        self.add += other.add;
        self.mul += other.mul;
        self.sqr += other.sqr;
        self.inv += other.inv;
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Fp {
    pub p: u64,
}

impl Fp {
    pub const fn new(p: u64) -> Self {
        Self { p }
    }

    #[inline]
    pub fn norm(self, x: i128) -> u64 {
        let m = x.rem_euclid(self.p as i128);
        m as u64
    }

    #[inline]
    pub fn add(self, a: u64, b: u64, c: &mut FpCounter) -> u64 {
        c.add += 1;
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline]
    pub fn sub(self, a: u64, b: u64, c: &mut FpCounter) -> u64 {
        c.add += 1;
        if a >= b { a - b } else { self.p - (b - a) }
    }

    #[inline]
    pub fn neg(self, a: u64, c: &mut FpCounter) -> u64 {
        if a == 0 {
            0
        } else {
            c.add += 1;
            self.p - a
        }
    }

    #[inline]
    pub fn mul(self, a: u64, b: u64, c: &mut FpCounter) -> u64 {
        c.mul += 1;
        (((a as u128) * (b as u128)) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn sqr(self, a: u64, c: &mut FpCounter) -> u64 {
        c.sqr += 1;
        (((a as u128) * (a as u128)) % (self.p as u128)) as u64
    }

    /// Raw modular power (charges exact squarings and multiplications into `c`).
    pub fn pow_counted(self, mut base: u64, mut exp: u64, c: &mut FpCounter) -> u64 {
        let mut res = 1u64;
        base %= self.p;
        while exp > 0 {
            if (exp & 1) == 1 {
                res = self.mul(res, base, c);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, c);
            }
        }
        res
    }

    /// Field inverse: increments `c.inv` by 1 without double-charging `c.mul`/`c.sqr`
    /// so `priced_mul_equiv` and raw `(mul, sqr, inv)` remain strictly non-overlapping.
    pub fn inv(self, a: u64, c: &mut FpCounter) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return None;
        }
        c.inv += 1;
        let mut dummy = FpCounter::default();
        Some(self.pow_counted(a, self.p - 2, &mut dummy))
    }

    /// Montgomery's simultaneous batch inversion on nonzero elements `xs`:
    /// costs exactly `1` field inversion and `3 * (k - 1)` multiplications for `k` nonzero entries.
    pub fn batch_inv(self, xs: &[u64], c: &mut FpCounter) -> Vec<Option<u64>> {
        let n = xs.len();
        let mut out = vec![None; n];
        let mut prefix = Vec::with_capacity(n);
        let mut idx_map = Vec::with_capacity(n);
        let mut acc = 1u64;
        for (i, &x) in xs.iter().enumerate() {
            let xm = x % self.p;
            if xm != 0 {
                if prefix.is_empty() {
                    acc = xm;
                } else {
                    acc = self.mul(acc, xm, c);
                }
                prefix.push(acc);
                idx_map.push(i);
            }
        }
        if prefix.is_empty() {
            return out;
        }
        let mut inv_acc = self.inv(*prefix.last().unwrap(), c).expect("nonzero product");
        for k in (1..prefix.len()).rev() {
            let orig_idx = idx_map[k];
            let x_val = xs[orig_idx] % self.p;
            let inv_k = self.mul(inv_acc, prefix[k - 1], c);
            out[orig_idx] = Some(inv_k);
            inv_acc = self.mul(inv_acc, x_val, c);
        }
        out[idx_map[0]] = Some(inv_acc);
        out
    }

    pub fn legendre(self, a: u64, c: &mut FpCounter) -> i32 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        let ls = self.pow_counted(a, (self.p - 1) / 2, c);
        if ls == 1 { 1 } else { -1 }
    }

    /// Tonelli-Shanks square root in `F_p` (canonical root `<= (p - 1) / 2`), charging all field ops.
    pub fn sqrt(self, n: u64, c: &mut FpCounter) -> Option<u64> {
        let n = n % self.p;
        if n == 0 {
            return Some(0);
        }
        if self.legendre(n, c) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            let r = self.pow_counted(n, (self.p + 1) / 4, c);
            return Some(r.min(self.p - r));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while (q & 1) == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z, c) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut cc = self.pow_counted(z, q, c);
        let mut t = self.pow_counted(n, q, c);
        let mut r = self.pow_counted(n, q.div_ceil(2), c);
        while t != 1 {
            let mut i = 1u32;
            let mut tmp = self.sqr(t, c);
            while tmp != 1 {
                tmp = self.sqr(tmp, c);
                i += 1;
            }
            let mut b = cc;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b, c);
            }
            m = i;
            cc = self.sqr(b, c);
            t = self.mul(t, cc, c);
            r = self.mul(r, b, c);
        }
        Some(r.min(self.p - r))
    }
}

/// Univariate polynomial over `F_p` in ascending degree (`coeffs[d]` is coeff of `X^d`), normalized.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PolyFp {
    pub coeffs: Vec<u64>,
}

impl PolyFp {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn from_vec(mut coeffs: Vec<u64>, p: u64) -> Self {
        for v in &mut coeffs {
            *v %= p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn degree(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    pub fn eval(&self, fp: Fp, x: u64, c: &mut FpCounter) -> u64 {
        let mut acc = 0u64;
        for &coef in self.coeffs.iter().rev() {
            acc = fp.mul(acc, x, c);
            acc = fp.add(acc, coef, c);
        }
        acc
    }

    pub fn add(&self, other: &Self, fp: Fp, c: &mut FpCounter) -> Self {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            out.push(fp.add(a, b, c));
        }
        Self::from_vec(out, fp.p)
    }

    pub fn sub(&self, other: &Self, fp: Fp, c: &mut FpCounter) -> Self {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            out.push(fp.sub(a, b, c));
        }
        Self::from_vec(out, fp.p)
    }

    pub fn mul(&self, other: &Self, fp: Fp, c: &mut FpCounter) -> Self {
        if self.coeffs.is_empty() || other.coeffs.is_empty() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let prod = fp.mul(a, b, c);
                out[i + j] = fp.add(out[i + j], prod, c);
            }
        }
        Self::from_vec(out, fp.p)
    }

    /// Build `prod_{v in roots} (X - v)` over `F_p`.
    pub fn from_roots(roots: &[u64], fp: Fp, c: &mut FpCounter) -> Self {
        let mut acc = Self::from_vec(vec![1], fp.p);
        for &r in roots {
            let neg_r = fp.neg(r % fp.p, c);
            let lin = Self::from_vec(vec![neg_r, 1], fp.p);
            acc = acc.mul(&lin, fp, c);
        }
        acc
    }

    pub fn rem(&self, divisor: &Self, fp: Fp, c: &mut FpCounter) -> Self {
        assert!(!divisor.coeffs.is_empty(), "division by zero polynomial");
        let mut r = self.coeffs.clone();
        let d_deg = divisor.coeffs.len() - 1;
        let lc_inv = fp
            .inv(*divisor.coeffs.last().unwrap(), c)
            .expect("nonzero leading coeff");
        while r.len() > d_deg {
            if *r.last().unwrap() == 0 {
                r.pop();
                continue;
            }
            let cur_deg = r.len() - 1;
            let shift = cur_deg - d_deg;
            let factor = fp.mul(r[cur_deg], lc_inv, c);
            for (j, &dc) in divisor.coeffs.iter().enumerate() {
                if dc != 0 {
                    let sub_val = fp.mul(factor, dc, c);
                    r[shift + j] = fp.sub(r[shift + j], sub_val, c);
                }
            }
            while r.last() == Some(&0) {
                r.pop();
            }
        }
        Self::from_vec(r, fp.p)
    }

    pub fn gcd(&self, other: &Self, fp: Fp, c: &mut FpCounter) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.coeffs.is_empty() {
            let r = a.rem(&b, fp, c);
            a = b;
            b = r;
        }
        if let Some(&lc) = a.coeffs.last() {
            if lc != 1 {
                let inv_lc = fp.inv(lc, c).unwrap();
                for coef in &mut a.coeffs {
                    *coef = fp.mul(*coef, inv_lc, c);
                }
            }
        }
        a
    }
}
