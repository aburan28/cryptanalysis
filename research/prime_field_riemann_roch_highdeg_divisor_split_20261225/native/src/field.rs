#![forbid(unsafe_code)]

use crate::rng::Rng;

/// Canonical field-operation cost counter: `ops30 = muls + sqrs + 30 * invs`.
#[derive(Clone, Copy, Debug, Default)]
pub struct CostCounter {
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
}

impl CostCounter {
    pub fn ops30(&self) -> u64 {
        self.muls + self.sqrs + 30 * self.invs
    }
}

/// Exact prime field `F_p` (for odd prime `p < 2^62`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp {
    pub p: u64,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        debug_assert!(p > 2);
        Self { p }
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
            self.p - (b - a)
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
    pub fn mul(&self, a: u64, b: u64, c: &mut CostCounter) -> u64 {
        c.muls += 1;
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    #[inline]
    pub fn mul_raw(&self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    #[inline]
    pub fn sqr(&self, a: u64, c: &mut CostCounter) -> u64 {
        c.sqrs += 1;
        ((a as u128 * a as u128) % self.p as u128) as u64
    }

    #[inline]
    pub fn sqr_raw(&self, a: u64) -> u64 {
        ((a as u128 * a as u128) % self.p as u128) as u64
    }

    pub fn pow(&self, mut base: u64, mut exp: u64, c: &mut CostCounter) -> u64 {
        let mut acc = 1u64;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base, c);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, c);
            }
        }
        acc
    }

    pub fn pow_raw(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut acc = 1u64;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul_raw(acc, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr_raw(base);
            }
        }
        acc
    }

    pub fn inv(&self, a: u64, c: &mut CostCounter) -> Option<u64> {
        if a == 0 {
            return None;
        }
        c.invs += 1;
        self.inv_raw(a)
    }

    pub fn inv_raw(&self, a: u64) -> Option<u64> {
        if a == 0 {
            return None;
        }
        let mut t: i128 = 0;
        let mut newt: i128 = 1;
        let mut r: i128 = self.p as i128;
        let mut newr: i128 = (a % self.p) as i128;
        while newr != 0 {
            let q = r / newr;
            let tmp_t = t - q * newt;
            t = newt;
            newt = tmp_t;
            let tmp_r = r - q * newr;
            r = newr;
            newr = tmp_r;
        }
        if r != 1 {
            return None;
        }
        if t < 0 {
            t += self.p as i128;
        }
        Some(t as u64)
    }

    /// Legendre symbol: `0` if `a == 0`, `1` if QR, `-1` if QNR.
    pub fn legendre(&self, a: u64, c: &mut CostCounter) -> i8 {
        if a == 0 {
            return 0;
        }
        let v = self.pow(a, (self.p - 1) / 2, c);
        if v == 1 {
            1
        } else {
            -1
        }
    }

    pub fn legendre_raw(&self, a: u64) -> i8 {
        if a == 0 {
            return 0;
        }
        let v = self.pow_raw(a, (self.p - 1) / 2);
        if v == 1 {
            1
        } else {
            -1
        }
    }

    /// Tonelli–Shanks square root mod `p`.
    pub fn sqrt(&self, n: u64, c: &mut CostCounter) -> Option<u64> {
        let n = n % self.p;
        if n == 0 {
            return Some(0);
        }
        if self.legendre(n, c) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow(n, (self.p + 1) / 4, c));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q & 1 == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre_raw(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut cv = self.pow(z, q, c);
        let mut t = self.pow(n, q, c);
        let mut r = self.pow(n, q.div_ceil(2), c);
        while t != 1 {
            let mut i = 1u32;
            let mut tmp = self.sqr(t, c);
            while tmp != 1 {
                tmp = self.sqr(tmp, c);
                i += 1;
            }
            let b = self.pow(cv, 1u64 << (m - i - 1), c);
            m = i;
            cv = self.sqr(b, c);
            t = self.mul(t, cv, c);
            r = self.mul(r, b, c);
        }
        Some(r)
    }

    /// Montgomery batch inversion: inverts all nonzero elements in `xs` with 1 inversion.
    pub fn batch_inv(&self, xs: &[u64], c: &mut CostCounter) -> Vec<u64> {
        let n = xs.len();
        if n == 0 {
            return Vec::new();
        }
        let mut prefix = vec![1u64; n];
        let mut acc = 1u64;
        for i in 0..n {
            prefix[i] = acc;
            if xs[i] != 0 {
                acc = self.mul(acc, xs[i], c);
            }
        }
        let mut inv_acc = self.inv(acc, c).unwrap_or(0);
        let mut out = vec![0u64; n];
        for i in (0..n).rev() {
            if xs[i] != 0 {
                out[i] = self.mul(inv_acc, prefix[i], c);
                inv_acc = self.mul(inv_acc, xs[i], c);
            }
        }
        out
    }
}

/// Deterministic Miller–Rabin primality test exact for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    let f = Fp::new(n);
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = f.pow_raw(a, d);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = f.sqr_raw(x);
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

/// Univariate polynomial over `F_p`, stored low-degree first (`coeffs[i]` is coeff of `x^i`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub coeffs: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>) -> Self {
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

    pub fn eval(&self, x: u64, f: Fp, c: &mut CostCounter) -> u64 {
        let mut acc = 0u64;
        for &a in self.coeffs.iter().rev() {
            acc = f.mul(acc, x, c);
            acc = f.add(acc, a);
        }
        acc
    }

    pub fn add(&self, other: &Poly, f: Fp) -> Poly {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = f.add(a, b);
        }
        Poly::from_coeffs(out)
    }

    pub fn sub(&self, other: &Poly, f: Fp) -> Poly {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = f.sub(a, b);
        }
        Poly::from_coeffs(out)
    }

    pub fn scale(&self, s: u64, f: Fp, c: &mut CostCounter) -> Poly {
        if s == 0 || self.is_zero() {
            return Poly::zero();
        }
        let out = self.coeffs.iter().map(|&a| f.mul(a, s, c)).collect();
        Poly::from_coeffs(out)
    }

    pub fn mul(&self, other: &Poly, f: Fp, c: &mut CostCounter) -> Poly {
        if self.is_zero() || other.is_zero() {
            return Poly::zero();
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
                let prod = f.mul(a, b, c);
                out[i + j] = f.add(out[i + j], prod);
            }
        }
        Poly::from_coeffs(out)
    }

    pub fn make_monic(&self, f: Fp, c: &mut CostCounter) -> Poly {
        if self.is_zero() {
            return Poly::zero();
        }
        let lead = self.lead();
        if lead == 1 {
            return self.clone();
        }
        let inv_l = f.inv(lead, c).expect("nonzero lead");
        self.scale(inv_l, f, c)
    }

    /// Exact Euclidean division `self = q * divisor + r`.
    pub fn div_rem(&self, divisor: &Poly, f: Fp, c: &mut CostCounter) -> (Poly, Poly) {
        assert!(!divisor.is_zero(), "division by zero polynomial");
        let d_deg = divisor.coeffs.len() - 1;
        if self.coeffs.len() < divisor.coeffs.len() {
            return (Poly::zero(), self.clone());
        }
        let mut rem = self.coeffs.clone();
        let inv_lead = if divisor.coeffs[d_deg] == 1 {
            1
        } else {
            f.inv(divisor.coeffs[d_deg], c).expect("nonzero lead")
        };
        let mut quot = vec![0u64; rem.len() - d_deg];
        for i in (d_deg..rem.len()).rev() {
            let coef = rem[i];
            if coef == 0 {
                continue;
            }
            let q = if inv_lead == 1 {
                coef
            } else {
                f.mul(coef, inv_lead, c)
            };
            quot[i - d_deg] = q;
            for j in 0..=d_deg {
                let prod = f.mul(q, divisor.coeffs[j], c);
                rem[i - d_deg + j] = f.sub(rem[i - d_deg + j], prod);
            }
        }
        (Poly::from_coeffs(quot), Poly::from_coeffs(rem))
    }

    pub fn gcd(a: &Poly, b: &Poly, f: Fp, c: &mut CostCounter) -> Poly {
        let mut x = a.clone();
        let mut y = b.clone();
        while !y.is_zero() {
            let (_, r) = x.div_rem(&y, f, c);
            x = y;
            y = r;
        }
        x.make_monic(f, c)
    }

    /// Computes `base^exp mod modulus`.
    pub fn pow_mod(base: &Poly, mut exp: u64, modulus: &Poly, f: Fp, c: &mut CostCounter) -> Poly {
        let mut acc = Poly::from_coeffs(vec![1]);
        let (_, mut b) = base.div_rem(modulus, f, c);
        while exp > 0 {
            if exp & 1 == 1 {
                let prod = acc.mul(&b, f, c);
                acc = prod.div_rem(modulus, f, c).1;
            }
            exp >>= 1;
            if exp > 0 {
                let sq = b.mul(&b, f, c);
                b = sq.div_rem(modulus, f, c).1;
            }
        }
        acc
    }

    /// Returns all `F_p`-roots with multiplicities as `(root, mult)` and a flag indicating
    /// whether the polynomial splits completely into linear factors over `F_p`.
    pub fn roots_with_multiplicity(
        &self,
        f: Fp,
        rng: &mut Rng,
        c: &mut CostCounter,
    ) -> (Vec<(u64, usize)>, bool) {
        if self.is_zero() {
            return (Vec::new(), false);
        }
        let d = self.coeffs.len() - 1;
        if d == 0 {
            return (Vec::new(), true);
        }
        let mut cur = self.make_monic(f, c);
        if d == 1 {
            let r = f.neg(cur.coeffs[0]);
            return (vec![(r, 1)], true);
        }
        if d == 2 {
            // x^2 + b x + c_0 = 0
            let b = cur.coeffs[1];
            let c0 = cur.coeffs[0];
            let b2 = f.sqr(b, c);
            let four_c = f.add(f.add(c0, c0), f.add(c0, c0));
            let disc = f.sub(b2, four_c);
            let inv2 = f.p.div_ceil(2);
            if disc == 0 {
                let r = f.mul(f.neg(b), inv2, c);
                return (vec![(r, 2)], true);
            }
            if let Some(s) = f.sqrt(disc, c) {
                let r1 = f.mul(f.sub(s, b), inv2, c);
                let r2 = f.mul(f.sub(f.neg(s), b), inv2, c);
                return (vec![(r1, 1), (r2, 1)], true);
            }
            return (Vec::new(), false);
        }

        // General degree >= 3: compute g = gcd(cur, x^p - x) for distinct F_p-roots.
        let poly_x = Poly::from_coeffs(vec![0, 1]);
        let xp = Poly::pow_mod(&poly_x, f.p, &cur, f, c);
        let xp_minus_x = xp.sub(&poly_x, f);
        let g = Poly::gcd(&cur, &xp_minus_x, f, c);
        if g.deg().unwrap_or(0) == 0 {
            return (Vec::new(), false);
        }

        // Cantor–Zassenhaus split of square-free product of linear factors `g`.
        let mut distinct_roots = Vec::new();
        let mut stack = vec![g];
        let half_pm1 = (f.p - 1) / 2;
        while let Some(poly) = stack.pop() {
            let pd = poly.deg().unwrap_or(0);
            if pd == 0 {
                continue;
            }
            if pd == 1 {
                distinct_roots.push(f.neg(poly.coeffs[0]));
                continue;
            }
            if pd == 2 {
                let (r2, ok) = poly.roots_with_multiplicity(f, rng, c);
                debug_assert!(ok);
                for (rt, _) in r2 {
                    distinct_roots.push(rt);
                }
                continue;
            }
            // Split using (x + a)^{(p-1)/2} - 1 mod poly
            loop {
                let a = rng.gen_range(f.p);
                let x_plus_a = Poly::from_coeffs(vec![a, 1]);
                let pwr = Poly::pow_mod(&x_plus_a, half_pm1, &poly, f, c);
                let one = Poly::from_coeffs(vec![1]);
                let h = Poly::gcd(&poly, &pwr.sub(&one, f), f, c);
                let hd = h.deg().unwrap_or(0);
                if hd > 0 && hd < pd {
                    let (q, rem) = poly.div_rem(&h, f, c);
                    debug_assert!(rem.is_zero());
                    stack.push(h);
                    stack.push(q);
                    break;
                }
            }
        }

        // Extract exact multiplicities from `cur`.
        let mut out = Vec::with_capacity(distinct_roots.len());
        let mut total_mult = 0usize;
        for r in distinct_roots {
            let lin = Poly::from_coeffs(vec![f.neg(r), 1]);
            let mut mult = 0usize;
            loop {
                if cur.eval(r, f, c) == 0 {
                    let (q, rem) = cur.div_rem(&lin, f, c);
                    debug_assert!(rem.is_zero());
                    cur = q;
                    mult += 1;
                } else {
                    break;
                }
            }
            if mult > 0 {
                out.push((r, mult));
                total_mult += mult;
            }
        }
        (out, total_mult == d)
    }
}

/// Computes exact RREF of `rows x cols` matrix over `F_p`, returning `(rank, kernel_basis)`.
pub fn right_kernel_mod_p(
    mut mat: Vec<Vec<u64>>,
    cols: usize,
    f: Fp,
    c: &mut CostCounter,
) -> (usize, Vec<Vec<u64>>) {
    let rows = mat.len();
    let mut pivot_cols = Vec::new();
    let mut is_pivot = vec![false; cols];
    let mut r = 0usize;

    for col in 0..cols {
        if r >= rows {
            break;
        }
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r) {
            if row[col] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(p_row) = piv else { continue };
        mat.swap(r, p_row);
        let inv_p = f.inv(mat[r][col], c).expect("nonzero pivot");
        if mat[r][col] != 1 {
            for val in mat[r].iter_mut().skip(col) {
                if *val != 0 {
                    *val = f.mul(*val, inv_p, c);
                }
            }
        }
        for i in 0..rows {
            if i == r {
                continue;
            }
            let factor = mat[i][col];
            if factor == 0 {
                continue;
            }
            mat[i][col] = 0;
            let (left, right) = if i < r {
                let (a, b) = mat.split_at_mut(r);
                (&mut a[i], &b[0])
            } else {
                let (a, b) = mat.split_at_mut(i);
                (&mut b[0], &a[r])
            };
            for (li, &mj) in left.iter_mut().zip(right.iter()).skip(col + 1) {
                if mj != 0 {
                    let prod = f.mul(factor, mj, c);
                    *li = f.sub(*li, prod);
                }
            }
        }
        pivot_cols.push(col);
        is_pivot[col] = true;
        r += 1;
    }

    let rank = r;
    let mut basis = Vec::with_capacity(cols - rank);
    for (free_col, &piv_flag) in is_pivot.iter().enumerate() {
        if piv_flag {
            continue;
        }
        let mut v = vec![0u64; cols];
        v[free_col] = 1;
        for (row_idx, &p_col) in pivot_cols.iter().enumerate() {
            let entry = mat[row_idx][free_col];
            if entry != 0 {
                v[p_col] = f.neg(entry);
            }
        }
        basis.push(v);
    }
    (rank, basis)
}

/// Exact rank of a dense matrix over `F_p` (used for small-curve rank audit).
pub fn matrix_rank_mod_p(mat: Vec<Vec<u64>>, cols: usize, f: Fp, c: &mut CostCounter) -> usize {
    right_kernel_mod_p(mat, cols, f, c).0
}
