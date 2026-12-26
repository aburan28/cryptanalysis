#![forbid(unsafe_code)]

use crate::fp::{mod_add, mod_inv, mod_inv_raw, mod_mul, mod_mul_raw, mod_neg, mod_sub, FmulCounter};
use crate::prng::SplitMix64;

/// Dense univariate polynomial in `F_p[X]` stored least-significant degree first.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub coeffs: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn one() -> Self {
        Self { coeffs: vec![1] }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        let mut r = Self { coeffs };
        r.trim();
        r
    }

    pub fn trim(&mut self) {
        while matches!(self.coeffs.last(), Some(&0)) {
            self.coeffs.pop();
        }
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

    /// Number of nonzero monomials `||P||_0`.
    pub fn sparsity(&self) -> usize {
        self.coeffs.iter().filter(|&&c| c != 0).count()
    }

    pub fn eval_raw(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = mod_add(mod_mul_raw(acc, x, p), c, p);
        }
        acc
    }

    pub fn eval(&self, x: u64, p: u64, cnt: &mut FmulCounter) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = mod_add(mod_mul(acc, x, p, cnt), c, p);
        }
        acc
    }

    pub fn derivative(&self, p: u64) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(mod_mul_raw(c, (i as u64) % p, p));
        }
        let mut r = Self { coeffs: out };
        r.trim();
        r
    }

    pub fn make_monic(&self, p: u64, cnt: &mut FmulCounter) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let inv = mod_inv(self.lead(), p, cnt).expect("nonzero leading coeff");
        let coeffs = self.coeffs.iter().map(|&c| mod_mul(c, inv, p, cnt)).collect();
        let mut r = Self { coeffs };
        r.trim();
        r
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *slot = mod_sub(a, b, p);
        }
        let mut r = Self { coeffs: out };
        r.trim();
        r
    }

    pub fn mul(&self, other: &Self, p: u64, cnt: &mut FmulCounter) -> Self {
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
                let prod = mod_mul(a, b, p, cnt);
                out[i + j] = mod_add(out[i + j], prod, p);
            }
        }
        let mut r = Self { coeffs: out };
        r.trim();
        r
    }

    pub fn div_rem(&self, divisor: &Self, p: u64, cnt: &mut FmulCounter) -> (Self, Self) {
        assert!(!divisor.is_zero(), "division by zero polynomial");
        let mut rem = self.clone();
        let d_deg = divisor.coeffs.len() - 1;
        if rem.coeffs.len() < divisor.coeffs.len() {
            return (Self::zero(), rem);
        }
        let inv_lead = mod_inv(divisor.lead(), p, cnt).expect("nonzero divisor lead");
        let mut q = vec![0u64; rem.coeffs.len() - d_deg];
        while rem.coeffs.len() >= divisor.coeffs.len() {
            let shift = rem.coeffs.len() - divisor.coeffs.len();
            let factor = mod_mul(rem.lead(), inv_lead, p, cnt);
            q[shift] = factor;
            for (i, &dc) in divisor.coeffs.iter().enumerate() {
                let prod = mod_mul(factor, dc, p, cnt);
                rem.coeffs[shift + i] = mod_sub(rem.coeffs[shift + i], prod, p);
            }
            rem.trim();
        }
        let mut q_poly = Self { coeffs: q };
        q_poly.trim();
        (q_poly, rem)
    }

    pub fn rem(&self, divisor: &Self, p: u64, cnt: &mut FmulCounter) -> Self {
        self.div_rem(divisor, p, cnt).1
    }

    pub fn gcd(a: &Self, b: &Self, p: u64, cnt: &mut FmulCounter) -> Self {
        let mut x = a.clone();
        let mut y = b.clone();
        while !y.is_zero() {
            let r = x.rem(&y, p, cnt);
            x = y;
            y = r;
        }
        x.make_monic(p, cnt)
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, p: u64, cnt: &mut FmulCounter) -> Self {
        let mut acc = Self::one().rem(modulus, p, cnt);
        let mut base = self.rem(modulus, p, cnt);
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(&base, p, cnt).rem(modulus, p, cnt);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base, p, cnt).rem(modulus, p, cnt);
            }
        }
        acc
    }

    /// Exact synthetic division by monic linear factor `(X - root)` in `O(d)`.
    pub fn div_by_linear(&self, root: u64, p: u64, cnt: &mut FmulCounter) -> (Self, u64) {
        let d = match self.deg() {
            None => return (Self::zero(), 0),
            Some(0) => return (Self::zero(), self.coeffs[0]),
            Some(d) => d,
        };
        let mut q = vec![0u64; d];
        let mut carry = self.coeffs[d];
        q[d - 1] = carry;
        for i in (1..d).rev() {
            carry = mod_add(self.coeffs[i], mod_mul(carry, root, p, cnt), p);
            q[i - 1] = carry;
        }
        let rem = mod_add(self.coeffs[0], mod_mul(carry, root, p, cnt), p);
        let mut qp = Self { coeffs: q };
        qp.trim();
        (qp, rem)
    }
}

/// Cantor-Zassenhaus root finder over `F_p`: returns all distinct roots of `f` in `F_p`, sorted.
pub fn find_roots_fp(f: &Poly, p: u64, rng: &mut SplitMix64, cnt: &mut FmulCounter) -> Vec<u64> {
    if f.is_zero() || f.deg().unwrap_or(0) == 0 {
        return Vec::new();
    }
    let mut roots = Vec::new();
    let f_monic = f.make_monic(p, cnt);
    // Extract root 0 if present.
    let mut g = if f_monic.coeffs.first().copied().unwrap_or(0) == 0 {
        roots.push(0);
        let mut stripped = f_monic.clone();
        while !stripped.is_zero() && stripped.coeffs[0] == 0 {
            stripped.coeffs.remove(0);
        }
        stripped
    } else {
        f_monic
    };
    if g.deg().unwrap_or(0) == 0 {
        return roots;
    }
    // Restrict to square-free product of distinct linear factors over F_p via gcd(X^p - X, g).
    let x_poly = Poly { coeffs: vec![0, 1] };
    let xp = x_poly.pow_mod(p, &g, p, cnt);
    let xp_minus_x = xp.sub(&x_poly, p);
    g = Poly::gcd(&g, &xp_minus_x, p, cnt);

    let mut stack = vec![g];
    let half = (p - 1) / 2;
    while let Some(cur) = stack.pop() {
        let d = cur.deg().unwrap_or(0);
        if d == 0 {
            continue;
        }
        if d == 1 {
            // cur = X + c => root = -c mod p.
            roots.push(mod_neg(cur.coeffs[0], p));
            continue;
        }
        // Equal-degree splitting via gcd(cur, (X + s)^{(p-1)/2} - 1).
        loop {
            let s = rng.gen_range(p);
            let shifted = Poly { coeffs: vec![s, 1] };
            let pw = shifted.pow_mod(half, &cur, p, cnt);
            let pw_minus_1 = pw.sub(&Poly::one(), p);
            let factor = Poly::gcd(&cur, &pw_minus_1, p, cnt);
            let fd = factor.deg().unwrap_or(0);
            if fd > 0 && fd < d {
                let (other, rem) = cur.div_rem(&factor, p, cnt);
                debug_assert!(rem.is_zero());
                stack.push(factor);
                stack.push(other.make_monic(p, cnt));
                break;
            }
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Exact `O(M^2)` Newton divided-difference interpolation over `F_p`.
/// Returns the unique polynomial `P(x)` of degree `< xs.len()` satisfying `P(xs[i]) == ys[i] mod p`.
pub fn newton_interpolate(xs: &[u64], ys: &[u64], p: u64) -> Poly {
    let m = xs.len();
    assert_eq!(m, ys.len());
    if m == 0 {
        return Poly::zero();
    }
    // Divided differences table `dd[j]` updated in-place.
    let mut dd: Vec<u64> = ys.iter().map(|&y| y % p).collect();
    for j in 1..m {
        for i in (j..m).rev() {
            let num = mod_sub(dd[i], dd[i - 1], p);
            let den = mod_sub(xs[i], xs[i - j], p);
            let inv = mod_inv_raw(den, p).expect("distinct interpolation nodes");
            dd[i] = mod_mul_raw(num, inv, p);
        }
    }
    // Convert Newton basis sum_{k=0}^{m-1} dd[k] * prod_{j<k} (x - xs[j]) into monomial basis via Horner.
    let mut coeffs = vec![0u64; m];
    coeffs[0] = dd[m - 1];
    for (cur_len, k) in (1usize..).zip((0..m - 1).rev()) {
        // Multiply current polynomial by (x - xs[k]) and add dd[k].
        let neg_xk = mod_neg(xs[k], p);
        coeffs[cur_len] = coeffs[cur_len - 1];
        for i in (1..cur_len).rev() {
            coeffs[i] = mod_add(coeffs[i - 1], mod_mul_raw(coeffs[i], neg_xk, p), p);
        }
        coeffs[0] = mod_add(dd[k], mod_mul_raw(coeffs[0], neg_xk, p), p);
    }
    let mut poly = Poly { coeffs };
    poly.trim();
    poly
}

/// Exact `O(d^2)` polynomial shift: given `P(x)`, returns `Q(u) = P(u + shift)`
/// so that `P(x) = Q(x - shift)` expressed in the shifted basis `(x - shift)^j`.
pub fn poly_shift_basis(poly: &Poly, shift: u64, p: u64) -> Poly {
    if poly.is_zero() {
        return Poly::zero();
    }
    let shift = shift % p;
    if shift == 0 {
        return poly.clone();
    }
    let n = poly.coeffs.len();
    // Horner evaluation in polynomial ring F_p[u]: Q(u) = (...(a_{n-1}(u+c) + a_{n-2})(u+c) + ... + a_0).
    let mut q = vec![0u64; n];
    q[0] = poly.coeffs[n - 1];
    for (cur_len, k) in (1usize..).zip((0..n - 1).rev()) {
        q[cur_len] = q[cur_len - 1];
        for i in (1..cur_len).rev() {
            q[i] = mod_add(q[i - 1], mod_mul_raw(q[i], shift, p), p);
        }
        q[0] = mod_add(poly.coeffs[k], mod_mul_raw(q[0], shift, p), p);
    }
    let mut r = Poly { coeffs: q };
    r.trim();
    r
}
