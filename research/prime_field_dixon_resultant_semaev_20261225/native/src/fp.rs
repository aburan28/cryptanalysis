#![forbid(unsafe_code)]

//! Exact prime-field arithmetic, dense polynomials, Newton interpolation,
//! Cantor-Zassenhaus root-finding, and linear algebra over F_p.

/// Deterministic SplitMix64 PRNG matching SEEDS.json (`splitmix64-v1`).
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
        if bound <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % bound);
        for _ in 0..1024 {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
        self.next_u64() % bound
    }
}

/// Prime-field arithmetic context with explicit field-multiplication counter.
#[derive(Clone, Debug)]
pub struct FpCtx {
    pub p: u64,
    pub fmuls: u64,
}

impl FpCtx {
    pub fn new(p: u64) -> Self {
        assert!(p >= 3, "prime p must be odd >= 3");
        Self { p, fmuls: 0 }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.fmuls += 1;
        (((a as u128) * (b as u128)) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn sqr(&mut self, a: u64) -> u64 {
        self.mul(a, a)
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
        assert!(a != 0, "division by zero in F_p");
        // Fermat inverse counts exact field multiplications cleanly.
        self.pow(a, self.p - 2)
    }

    #[cfg(test)]
    pub fn is_qr(&mut self, a: u64) -> bool {
        let v = a % self.p;
        if v == 0 {
            return true;
        }
        self.pow(v, (self.p - 1) / 2) == 1
    }

    /// Exact Tonelli-Shanks square root in F_p (returns None if non-residue).
    pub fn sqrt(&mut self, n: u64) -> Option<u64> {
        let a = n % self.p;
        if a == 0 {
            return Some(0);
        }
        if self.pow(a, (self.p - 1) / 2) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow(a, (self.p + 1) / 4));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q & 1 == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while self.pow(z, (self.p - 1) / 2) != self.p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, q.div_ceil(2));
        for _ in 0..128 {
            if t == 1 {
                return Some(r);
            }
            let mut i = 1u32;
            let mut t2 = self.sqr(t);
            while t2 != 1 && i < m {
                t2 = self.sqr(t2);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b);
            }
            m = i;
            c = self.sqr(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        None
    }

    /// Solve quadratic a*x^2 + b*x + c = 0 over F_p (returns sorted distinct roots).
    pub fn solve_quadratic(&mut self, a: u64, b: u64, c: u64) -> Vec<u64> {
        let a = a % self.p;
        let b = b % self.p;
        let c = c % self.p;
        if a == 0 {
            if b == 0 {
                return Vec::new();
            }
            let inv_b = self.inv(b);
            let r = self.mul(self.neg(c), inv_b);
            return vec![r];
        }
        let b2 = self.sqr(b);
        let ac = self.mul(a, c);
        let four_ac = self.mul(4 % self.p, ac);
        let disc = self.sub(b2, four_ac);
        let Some(sq) = self.sqrt(disc) else {
            return Vec::new();
        };
        let two_a = self.add(a, a);
        let inv_2a = self.inv(two_a);
        let nb = self.neg(b);
        let r1 = self.mul(self.add(nb, sq), inv_2a);
        let r2 = self.mul(self.sub(nb, sq), inv_2a);
        if r1 == r2 {
            vec![r1]
        } else if r1 < r2 {
            vec![r1, r2]
        } else {
            vec![r2, r1]
        }
    }
}

/// Dense univariate polynomial over F_p: coeffs[i] is coefficient of x^i.
/// Invariant: no trailing zeros (zero polynomial is empty vec).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub coeffs: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let v = c % p;
        if v == 0 {
            Self::zero()
        } else {
            Self { coeffs: vec![v] }
        }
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

    pub fn deg(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    pub fn lead(&self) -> u64 {
        *self.coeffs.last().unwrap_or(&0)
    }

    pub fn eval(&self, ctx: &mut FpCtx, x: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = ctx.mul(acc, x);
            acc = ctx.add(acc, c);
        }
        acc
    }

    pub fn monic(&self, ctx: &mut FpCtx) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let inv = ctx.inv(self.lead());
        let coeffs = self.coeffs.iter().map(|&c| ctx.mul(c, inv)).collect();
        Self { coeffs }
    }

    pub fn add(&self, other: &Self, ctx: &FpCtx) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *slot = ctx.add(a, b);
        }
        Self::from_coeffs(out, ctx.p)
    }

    pub fn sub(&self, other: &Self, ctx: &FpCtx) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *slot = ctx.sub(a, b);
        }
        Self::from_coeffs(out, ctx.p)
    }

    pub fn mul(&self, other: &Self, ctx: &mut FpCtx) -> Self {
        if self.is_zero() || other.is_zero() {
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
                let prod = ctx.mul(a, b);
                out[i + j] = ctx.add(out[i + j], prod);
            }
        }
        Self::from_coeffs(out, ctx.p)
    }

    pub fn div_rem(&self, divisor: &Self, ctx: &mut FpCtx) -> (Self, Self) {
        assert!(!divisor.is_zero(), "polynomial division by zero");
        let mut rem = self.coeffs.clone();
        let d_deg = divisor.coeffs.len() - 1;
        if rem.len() < divisor.coeffs.len() {
            return (Self::zero(), self.clone());
        }
        let inv_lead = ctx.inv(divisor.lead());
        let mut quot = vec![0u64; rem.len() - d_deg];
        for i in (d_deg..rem.len()).rev() {
            let c = rem[i];
            if c == 0 {
                continue;
            }
            let q = ctx.mul(c, inv_lead);
            quot[i - d_deg] = q;
            for j in 0..=d_deg {
                let prod = ctx.mul(q, divisor.coeffs[j]);
                rem[i - d_deg + j] = ctx.sub(rem[i - d_deg + j], prod);
            }
        }
        (
            Self::from_coeffs(quot, ctx.p),
            Self::from_coeffs(rem, ctx.p),
        )
    }

    pub fn rem(&self, divisor: &Self, ctx: &mut FpCtx) -> Self {
        self.div_rem(divisor, ctx).1
    }

    pub fn gcd(&self, other: &Self, ctx: &mut FpCtx) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let r = a.rem(&b, ctx);
            a = b;
            b = r;
        }
        a.monic(ctx)
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, ctx: &mut FpCtx) -> Self {
        if modulus.deg() == Some(0) {
            return Self::zero();
        }
        let mut acc = Self::constant(1, ctx.p);
        let mut base = self.rem(modulus, ctx);
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(&base, ctx).rem(modulus, ctx);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base, ctx).rem(modulus, ctx);
            }
        }
        acc
    }

    pub fn from_roots(roots: &[u64], ctx: &mut FpCtx) -> Self {
        let mut acc = Self::constant(1, ctx.p);
        for &r in roots {
            let factor = Self::from_coeffs(vec![ctx.neg(r % ctx.p), 1], ctx.p);
            acc = acc.mul(&factor, ctx);
        }
        acc
    }

    /// Exact Newton divided-difference interpolation from (xs[i], ys[i]).
    pub fn newton_interpolate(xs: &[u64], ys: &[u64], ctx: &mut FpCtx) -> Self {
        assert_eq!(xs.len(), ys.len());
        let n = xs.len();
        if n == 0 {
            return Self::zero();
        }
        let mut dd = ys.to_vec();
        for j in 1..n {
            for i in (j..n).rev() {
                let num = ctx.sub(dd[i], dd[i - 1]);
                let den = ctx.sub(xs[i], xs[i - j]);
                let inv_den = ctx.inv(den);
                dd[i] = ctx.mul(num, inv_den);
            }
        }
        let mut poly = Self::constant(dd[n - 1], ctx.p);
        for i in (0..(n - 1)).rev() {
            let lin = Self::from_coeffs(vec![ctx.neg(xs[i]), 1], ctx.p);
            poly = poly.mul(&lin, ctx);
            poly = poly.add(&Self::constant(dd[i], ctx.p), ctx);
        }
        poly
    }

    /// Exact Cantor-Zassenhaus root extraction returning all distinct roots in F_p (sorted).
    pub fn find_all_fp_roots(&self, ctx: &mut FpCtx, rng: &mut SplitMix64) -> Vec<u64> {
        if self.is_zero() {
            return Vec::new();
        }
        let f = self.monic(ctx);
        let Some(d) = f.deg() else {
            return Vec::new();
        };
        if d == 0 {
            return Vec::new();
        }
        let x_poly = Self::from_coeffs(vec![0, 1], ctx.p);
        let xp = x_poly.pow_mod(ctx.p, &f, ctx);
        let xp_minus_x = xp.sub(&x_poly, ctx);
        let split_part = f.gcd(&xp_minus_x, ctx);
        let mut roots = Vec::new();
        let mut stack = vec![split_part];
        let half = (ctx.p - 1) / 2;

        while let Some(cur) = stack.pop() {
            let Some(deg) = cur.deg() else {
                continue;
            };
            if deg == 0 {
                continue;
            }
            if deg == 1 {
                let r = ctx.neg(cur.coeffs[0]);
                roots.push(r);
                continue;
            }
            if deg == 2 {
                let r2 = ctx.solve_quadratic(cur.coeffs[2], cur.coeffs[1], cur.coeffs[0]);
                roots.extend(r2);
                continue;
            }
            let mut split_done = false;
            for _ in 0..256 {
                let a = rng.gen_range(ctx.p);
                let xa = Self::from_coeffs(vec![a, 1], ctx.p);
                if cur.eval(ctx, ctx.neg(a)) == 0 {
                    let root_fac = Self::from_coeffs(vec![a, 1], ctx.p);
                    let (q, _) = cur.div_rem(&root_fac, ctx);
                    roots.push(ctx.neg(a));
                    stack.push(q.monic(ctx));
                    split_done = true;
                    break;
                }
                let t = xa.pow_mod(half, &cur, ctx);
                let t_minus_1 = t.sub(&Self::constant(1, ctx.p), ctx);
                let g = cur.gcd(&t_minus_1, ctx);
                if let Some(gd) = g.deg() {
                    if gd > 0 && gd < deg {
                        let (q, _) = cur.div_rem(&g, ctx);
                        stack.push(g);
                        stack.push(q.monic(ctx));
                        split_done = true;
                        break;
                    }
                }
            }
            assert!(
                split_done,
                "Cantor-Zassenhaus failed to split degree-{} polynomial",
                deg
            );
        }
        roots.sort_unstable();
        roots.dedup();
        roots
    }
}

/// Exact determinant of a dense n x n matrix over F_p via Gaussian elimination.
pub fn det_mod(mat: &[Vec<u64>], ctx: &mut FpCtx) -> u64 {
    let n = mat.len();
    if n == 0 {
        return 1;
    }
    let mut a = mat.to_vec();
    let mut det = 1u64;
    for col in 0..n {
        let mut piv = None;
        for (r, row) in a.iter().enumerate().skip(col) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(p_row) = piv else {
            return 0;
        };
        if p_row != col {
            a.swap(col, p_row);
            det = ctx.neg(det);
        }
        let pv = a[col][col];
        det = ctx.mul(det, pv);
        let inv = ctx.inv(pv);
        let piv_tail: Vec<u64> = a[col][(col + 1)..n].to_vec();
        for row in a.iter_mut().skip(col + 1) {
            let v = row[col];
            if v != 0 {
                let fac = ctx.mul(v, inv);
                for (dst, &src) in row[(col + 1)..n].iter_mut().zip(piv_tail.iter()) {
                    if src != 0 {
                        let prod = ctx.mul(fac, src);
                        *dst = ctx.sub(*dst, prod);
                    }
                }
            }
        }
    }
    det
}

/// Exact rank and maximal linearly independent (pivot_rows, pivot_cols) over F_p.
pub fn pivot_rows_cols(mat: &[Vec<u64>], ctx: &mut FpCtx) -> (Vec<usize>, Vec<usize>) {
    let nr = mat.len();
    if nr == 0 {
        return (Vec::new(), Vec::new());
    }
    let nc = mat[0].len();
    let mut a = mat.to_vec();
    let mut row_perm: Vec<usize> = (0..nr).collect();
    let mut prows = Vec::new();
    let mut pcols = Vec::new();
    let mut rk = 0usize;

    for col in 0..nc {
        let mut piv = None;
        for (r, row) in a.iter().enumerate().skip(rk) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(p_row) = piv else {
            continue;
        };
        a.swap(rk, p_row);
        row_perm.swap(rk, p_row);
        prows.push(row_perm[rk]);
        pcols.push(col);
        let inv = ctx.inv(a[rk][col]);
        let piv_tail: Vec<u64> = a[rk][col..nc].to_vec();
        for row in a.iter_mut().skip(rk + 1) {
            let v = row[col];
            if v != 0 {
                let fac = ctx.mul(v, inv);
                for (dst, &src) in row[col..nc].iter_mut().zip(piv_tail.iter()) {
                    if src != 0 {
                        let prod = ctx.mul(fac, src);
                        *dst = ctx.sub(*dst, prod);
                    }
                }
            }
        }
        rk += 1;
        if rk == nr {
            break;
        }
    }
    (prows, pcols)
}
