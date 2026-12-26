//! Exact univariate polynomial arithmetic over F_p, Cantor-Zassenhaus root-finding,
//! and Montgomery-batched Newton divided-difference interpolation.

use crate::arith::{batch_inv, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, SplitMix64};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub coeffs: Vec<u64>,
    pub p: u64,
}

impl PolyFp {
    pub fn zero(p: u64) -> Self {
        Self {
            coeffs: Vec::new(),
            p,
        }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let r = c % p;
        if r == 0 {
            Self::zero(p)
        } else {
            Self {
                coeffs: vec![r],
                p,
            }
        }
    }

    pub fn x(p: u64) -> Self {
        Self {
            coeffs: vec![0, 1 % p],
            p,
        }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        let mut poly = Self { coeffs, p };
        poly.trim();
        poly
    }

    pub fn trim(&mut self) {
        while matches!(self.coeffs.last(), Some(&0)) {
            self.coeffs.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn degree(&self) -> usize {
        if self.coeffs.is_empty() {
            0
        } else {
            self.coeffs.len() - 1
        }
    }

    pub fn nnz(&self) -> usize {
        self.coeffs.iter().filter(|&&c| c != 0).count()
    }

    pub fn eval(&self, x: u64) -> u64 {
        let mut acc = 0u64;
        let x = x % self.p;
        for &c in self.coeffs.iter().rev() {
            acc = mod_add(mod_mul(acc, x, self.p), c, self.p);
        }
        acc
    }

    pub fn add(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = mod_add(a, b, self.p);
        }
        Self::from_coeffs(out, self.p)
    }

    pub fn sub(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = mod_sub(a, b, self.p);
        }
        Self::from_coeffs(out, self.p)
    }

    pub fn mul(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        if self.is_zero() || other.is_zero() {
            return Self::zero(self.p);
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
                out[i + j] = mod_add(out[i + j], mod_mul(a, b, self.p), self.p);
            }
        }
        Self::from_coeffs(out, self.p)
    }

    pub fn monic(&self) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let lc = *self.coeffs.last().expect("nonempty");
        let inv = mod_inv(lc, self.p).expect("prime field");
        let coeffs = self.coeffs.iter().map(|&c| mod_mul(c, inv, self.p)).collect();
        Self::from_coeffs(coeffs, self.p)
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert_eq!(self.p, divisor.p);
        assert!(!divisor.is_zero());
        if self.is_zero() || self.coeffs.len() < divisor.coeffs.len() {
            return (Self::zero(self.p), self.clone());
        }
        let d_deg = divisor.degree();
        let d_lc_inv = mod_inv(*divisor.coeffs.last().expect("nonempty"), self.p).expect("prime");
        let mut rem = self.coeffs.clone();
        let mut q = vec![0u64; self.coeffs.len() - divisor.coeffs.len() + 1];
        while rem.len() >= divisor.coeffs.len() {
            let cur_deg = rem.len() - 1;
            let coeff = mod_mul(rem[cur_deg], d_lc_inv, self.p);
            let shift = cur_deg - d_deg;
            q[shift] = coeff;
            for j in 0..=d_deg {
                let prod = mod_mul(coeff, divisor.coeffs[j], self.p);
                rem[shift + j] = mod_sub(rem[shift + j], prod, self.p);
            }
            while matches!(rem.last(), Some(&0)) {
                rem.pop();
            }
        }
        (Self::from_coeffs(q, self.p), Self::from_coeffs(rem, self.p))
    }

    pub fn gcd(&self, other: &Self) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        a.monic()
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self) -> Self {
        let mut res = Self::constant(1, self.p);
        let (_, mut base) = self.div_rem(modulus);
        while exp > 0 {
            if (exp & 1) == 1 {
                let prod = res.mul(&base);
                res = prod.div_rem(modulus).1;
            }
            let sq = base.mul(&base);
            base = sq.div_rem(modulus).1;
            exp >>= 1;
        }
        res
    }

    /// Find all distinct roots of `self` in F_p via Cantor-Zassenhaus.
    /// Returns (sorted distinct roots, counted field mul/poly ops proxy).
    pub fn find_roots_fp(&self, rng: &mut SplitMix64) -> (Vec<u64>, u64) {
        assert!(!self.is_zero());
        let p = self.p;
        let f = self.monic();
        if f.degree() == 0 {
            return (Vec::new(), 0);
        }
        // g = gcd(f, X^p - X mod f)
        let x_poly = Self::x(p);
        let xp_mod = x_poly.pow_mod(p, &f);
        let xp_minus_x = xp_mod.sub(&x_poly);
        let mut g = f.gcd(&xp_minus_x);
        let mut ops = (f.degree() as u64) * (f.degree() as u64) * u64::from(64 - p.leading_zeros());
        let mut roots = Vec::new();
        if g.degree() == 0 {
            return (roots, ops);
        }
        if g.eval(0) == 0 {
            roots.push(0);
            g = g.div_rem(&x_poly).0.monic();
        }
        let mut stack = Vec::new();
        if g.degree() > 0 {
            stack.push(g);
        }
        let half_p = (p - 1) / 2;
        while let Some(cur) = stack.pop() {
            if cur.degree() == 0 {
                continue;
            }
            if cur.degree() == 1 {
                let r = mod_neg(cur.coeffs[0], p);
                roots.push(r);
                continue;
            }
            let shift = rng.gen_range(p);
            let lin = Self::from_coeffs(vec![shift, 1], p);
            let h = lin.pow_mod(half_p, &cur).sub(&Self::constant(1, p));
            let d = cur.gcd(&h);
            ops += (cur.degree() as u64) * (cur.degree() as u64) * u64::from(64 - p.leading_zeros());
            if d.degree() > 0 && d.degree() < cur.degree() {
                let q = cur.div_rem(&d).0.monic();
                stack.push(d);
                stack.push(q);
            } else {
                stack.push(cur);
            }
        }
        roots.sort_unstable();
        roots.dedup();
        for &r in &roots {
            assert_eq!(self.eval(r), 0, "Cantor-Zassenhaus root failed evaluation");
        }
        (roots, ops)
    }
}

/// Exact Newton divided-difference interpolation over F_p for multiple target vectors sharing
/// the same pairwise-distinct abscissas `xs`. Uses Montgomery batch inversion so total inversions
/// across all `M` points is `M - 1` instead of `M^2 / 2`.
pub fn newton_interpolate_multi(xs: &[u64], ys_list: &[Vec<u64>], p: u64) -> Vec<PolyFp> {
    let m = xs.len();
    assert!(m >= 1);
    for ys in ys_list {
        assert_eq!(ys.len(), m);
    }
    let k_targets = ys_list.len();
    let mut dd: Vec<Vec<u64>> = ys_list
        .iter()
        .map(|ys| ys.iter().map(|&v| v % p).collect())
        .collect();

    let mut diffs = Vec::with_capacity(m);
    for j in 1..m {
        diffs.clear();
        for i in j..m {
            diffs.push(mod_sub(xs[i], xs[i - j], p));
        }
        let invs = batch_inv(&diffs, p);
        for d_vec in &mut dd {
            for i in (j..m).rev() {
                let num = mod_sub(d_vec[i], d_vec[i - 1], p);
                d_vec[i] = mod_mul(num, invs[i - j], p);
            }
        }
    }

    // Convert each Newton vector `dd[t]` to monomial basis via Horner:
    // poly = poly * (X - xs[i]) + dd[t][i] for i = m-1 down to 0.
    let mut polys = Vec::with_capacity(k_targets);
    for d_vec in dd {
        let mut c = vec![0u64; m];
        c[0] = d_vec[m - 1];
        for (cur_len, i) in (1usize..).zip((0..m - 1).rev()) {
            let neg_xi = mod_neg(xs[i], p);
            // Multiply current poly of len `cur_len` by (X + neg_xi) in-place, then add d_vec[i].
            c[cur_len] = c[cur_len - 1];
            for k in (1..cur_len).rev() {
                c[k] = mod_add(c[k - 1], mod_mul(c[k], neg_xi, p), p);
            }
            c[0] = mod_add(mod_mul(c[0], neg_xi, p), d_vec[i], p);
        }
        polys.push(PolyFp::from_coeffs(c, p));
    }
    polys
}
