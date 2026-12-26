#![forbid(unsafe_code)]

use crate::fp::{Fp, OpCounter};

/// Dense univariate polynomial over F_p: coeffs[i] is coefficient of x^i.
/// Normalized so the trailing coefficient is non-zero (empty vec represents 0).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub coeffs: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn constant(c: u64, f: Fp) -> Self {
        let c = f.norm(c);
        if c == 0 {
            Self::zero()
        } else {
            Self { coeffs: vec![c] }
        }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, f: Fp) -> Self {
        for c in &mut coeffs {
            *c = f.norm(*c);
        }
        let mut p = Self { coeffs };
        p.trim();
        p
    }

    pub fn trim(&mut self) {
        while matches!(self.coeffs.last(), Some(&0)) {
            self.coeffs.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    /// Returns degree as Option<usize>; None for the zero polynomial.
    pub fn deg(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    pub fn lc(&self) -> u64 {
        self.coeffs.last().copied().unwrap_or(0)
    }

    pub fn eval(&self, x: u64, f: Fp) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = f.add(f.mul(acc, x), c);
        }
        acc
    }

    pub fn scale(&self, s: u64, f: Fp, ctr: &mut OpCounter) -> Self {
        let s = f.norm(s);
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        let coeffs = self.coeffs.iter().map(|&c| f.mul_c(c, s, ctr)).collect();
        let mut p = Self { coeffs };
        p.trim();
        p
    }

    pub fn make_monic(&self, f: Fp, ctr: &mut OpCounter) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let inv_lc = f.inv_c(self.lc(), ctr).expect("nonzero lc");
        self.scale(inv_lc, f, ctr)
    }

    #[cfg(test)]
    pub fn add(&self, other: &Self, f: Fp) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = f.add(a, b);
        }
        let mut p = Self { coeffs: out };
        p.trim();
        p
    }

    pub fn sub(&self, other: &Self, f: Fp) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = f.sub(a, b);
        }
        let mut p = Self { coeffs: out };
        p.trim();
        p
    }

    pub fn mul(&self, other: &Self, f: Fp, ctr: &mut OpCounter) -> Self {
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
                let prod = f.mul_c(a, b, ctr);
                out[i + j] = f.add(out[i + j], prod);
            }
        }
        let mut p = Self { coeffs: out };
        p.trim();
        p
    }

    /// Euclidean division: self = q * other + r with deg(r) < deg(other).
    pub fn div_rem(&self, other: &Self, f: Fp, ctr: &mut OpCounter) -> (Self, Self) {
        assert!(!other.is_zero(), "polynomial division by zero");
        let Some(db) = other.deg() else {
            unreachable!();
        };
        if self.coeffs.len() <= db {
            return (Self::zero(), self.clone());
        }
        let mut rem = self.coeffs.clone();
        let inv_lc = f.inv_c(other.lc(), ctr).expect("nonzero divisor lc");
        let mut q = vec![0u64; rem.len() - db];
        for k in (db..rem.len()).rev() {
            let lead = rem[k];
            if lead == 0 {
                continue;
            }
            let factor = f.mul_c(lead, inv_lc, ctr);
            let shift = k - db;
            q[shift] = factor;
            for (j, &bc) in other.coeffs.iter().enumerate() {
                if bc != 0 {
                    let sub_term = f.mul_c(factor, bc, ctr);
                    rem[shift + j] = f.sub(rem[shift + j], sub_term);
                }
            }
        }
        let mut qp = Self { coeffs: q };
        qp.trim();
        let mut rp = Self { coeffs: rem };
        rp.trim();
        (qp, rp)
    }

    pub fn gcd(&self, other: &Self, f: Fp, ctr: &mut OpCounter) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b, f, ctr);
            a = b;
            b = r;
        }
        a.make_monic(f, ctr)
    }
}

/// Build vanishing polynomial M(x) = prod_i (x - xs[i]).
pub fn vanishing_poly(xs: &[u64], f: Fp, ctr: &mut OpCounter) -> Poly {
    let mut m = Poly::constant(1, f);
    for &x in xs {
        let mut next = vec![0u64; m.coeffs.len() + 1];
        let neg_x = f.neg(x);
        for (i, &c) in m.coeffs.iter().enumerate() {
            next[i + 1] = f.add(next[i + 1], c);
            let term = f.mul_c(c, neg_x, ctr);
            next[i] = f.add(next[i], term);
        }
        m = Poly { coeffs: next };
        m.trim();
    }
    m
}

/// Exact Newton interpolating polynomial H(x) with deg(H) < n and H(xs[i]) = ys[i].
pub fn newton_interpolate(xs: &[u64], ys: &[u64], f: Fp, ctr: &mut OpCounter) -> Poly {
    let n = xs.len();
    assert_eq!(n, ys.len());
    if n == 0 {
        return Poly::zero();
    }
    // Divided differences
    let mut dd = ys.to_vec();
    for j in 1..n {
        for i in (j..n).rev() {
            let num = f.sub(dd[i], dd[i - 1]);
            let den = f.sub(xs[i], xs[i - j]);
            let inv_den = f.inv_c(den, ctr).expect("distinct interpolation nodes");
            dd[i] = f.mul_c(num, inv_den, ctr);
        }
    }
    // Horner expansion from Newton form to monomial basis
    let mut h = Poly::constant(dd[n - 1], f);
    for i in (0..n - 1).rev() {
        let neg_xi = f.neg(xs[i]);
        let mut next = vec![0u64; h.coeffs.len() + 1];
        for (k, &c) in h.coeffs.iter().enumerate() {
            next[k + 1] = f.add(next[k + 1], c);
            let term = f.mul_c(c, neg_xi, ctr);
            next[k] = f.add(next[k], term);
        }
        next[0] = f.add(next[0], dd[i]);
        h = Poly { coeffs: next };
        h.trim();
    }
    h
}

/// Output of Cauchy-Pade EEA rational reconstruction.
#[derive(Clone, Debug)]
pub struct RationalRecon {
    pub num: Poly,
    pub den: Poly,
    pub coprime: bool,
    pub pole_free_on_train: bool,
}

/// Exact Cauchy-Pade EEA rational function reconstruction:
/// Given n distinct points (xs[i], ys[i]) and numerator degree threshold `d_num`,
/// computes M(x) = prod (x - xs[i]), Newton interpolant H(x), and runs EEA on (M, H)
/// stopping at the first step where deg(r_k) <= d_num.
/// Normalizes denominator t_k to be monic.
pub fn cauchy_pade_reconstruct(
    xs: &[u64],
    ys: &[u64],
    d_num: usize,
    f: Fp,
    ctr: &mut OpCounter,
) -> RationalRecon {
    let m_poly = vanishing_poly(xs, f, ctr);
    let h_poly = newton_interpolate(xs, ys, f, ctr);

    let mut r_prev = m_poly;
    let mut r_curr = h_poly;
    let mut t_prev = Poly::zero();
    let mut t_curr = Poly::constant(1, f);

    while let Some(dr) = r_curr.deg() {
        if dr <= d_num {
            break;
        }
        let (q, r_next) = r_prev.div_rem(&r_curr, f, ctr);
        let qt = q.mul(&t_curr, f, ctr);
        let t_next = t_prev.sub(&qt, f);
        r_prev = r_curr;
        r_curr = r_next;
        t_prev = t_curr;
        t_curr = t_next;
    }

    // Normalize denominator t_curr to monic
    let (num, den) = if t_curr.is_zero() {
        (r_curr, t_curr)
    } else {
        let inv_lc = f.inv_c(t_curr.lc(), ctr).expect("nonzero t_curr lc");
        (r_curr.scale(inv_lc, f, ctr), t_curr.scale(inv_lc, f, ctr))
    };

    let mut aux_ctr = OpCounter::default();
    let g = num.gcd(&den, f, &mut aux_ctr);
    let coprime = g.deg() == Some(0);
    let pole_free_on_train = !den.is_zero() && xs.iter().all(|&x| den.eval(x, f) != 0);

    RationalRecon {
        num,
        den,
        coprime,
        pole_free_on_train,
    }
}

/// Evaluate rational function P(x) / Q(x) at x; returns None if Q(x) == 0.
pub fn eval_rational(num: &Poly, den: &Poly, x: u64, f: Fp) -> Option<u64> {
    let qx = den.eval(x, f);
    if qx == 0 {
        return None;
    }
    let px = num.eval(x, f);
    let inv_q = f.inv(qx)?;
    Some(f.mul(px, inv_q))
}

/// Summary of exhaustive full-trace EEA over all convergents on M nodes.
#[derive(Clone, Debug)]
pub struct FullTraceSummary {
    pub interp_deg: usize,
    pub interp_verified: usize,
    pub valid_convergents: usize,
    pub min_max_deg: usize,
    pub min_sum_deg: usize,
    pub max_quotient_deg: usize,
    pub eea_fmuls: u64,
}

/// Run exact full-trace EEA on (M(x), H(x)) across ALL steps until r_k == 0.
/// By the Cauchy-Pade EEA completeness theorem, ANY valid coprime rational
/// representation P(x)/Q(x) on all M nodes with deg(P) + deg(Q) < M appears
/// (up to a nonzero scalar) as a convergent (r_j, t_j) with gcd(r_j, t_j) == 1
/// and t_j(x_i) != 0 for all i.
pub fn cauchy_pade_full_trace(xs: &[u64], ys: &[u64], f: Fp) -> FullTraceSummary {
    let mut ctr = OpCounter::default();
    let m_poly = vanishing_poly(xs, f, &mut ctr);
    let h_poly = newton_interpolate(xs, ys, f, &mut ctr);
    let interp_deg = h_poly.deg().unwrap_or(0);

    // Verify 100% interpolation accuracy before tracing EEA
    let mut interp_verified = 0usize;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        if h_poly.eval(x, f) == y {
            interp_verified += 1;
        }
    }

    let mut r_prev = m_poly;
    let mut r_curr = h_poly;
    let mut t_prev = Poly::zero();
    let mut t_curr = Poly::constant(1, f);

    let mut valid_convergents = 0usize;
    let mut min_max_deg = usize::MAX;
    let mut min_sum_deg = usize::MAX;
    let mut max_quotient_deg = 0usize;

    let mut aux_ctr = OpCounter::default();
    loop {
        if !t_curr.is_zero() {
            let dr = r_curr.deg().unwrap_or(0);
            let dt = t_curr.deg().unwrap_or(0);
            // Check validity: pole-free on all M nodes and coprime
            let pole_free = xs.iter().all(|&x| t_curr.eval(x, f) != 0);
            if pole_free {
                let g = r_curr.gcd(&t_curr, f, &mut aux_ctr);
                if g.deg() == Some(0) {
                    valid_convergents += 1;
                    let mx = dr.max(dt);
                    let sm = dr + dt;
                    if mx < min_max_deg {
                        min_max_deg = mx;
                    }
                    if sm < min_sum_deg {
                        min_sum_deg = sm;
                    }
                }
            }
        }
        if r_curr.is_zero() {
            break;
        }
        let (q, r_next) = r_prev.div_rem(&r_curr, f, &mut ctr);
        let dq = q.deg().unwrap_or(0);
        if dq > max_quotient_deg {
            max_quotient_deg = dq;
        }
        let qt = q.mul(&t_curr, f, &mut ctr);
        let t_next = t_prev.sub(&qt, f);
        r_prev = r_curr;
        r_curr = r_next;
        t_prev = t_curr;
        t_curr = t_next;
    }

    FullTraceSummary {
        interp_deg,
        interp_verified,
        valid_convergents,
        min_max_deg,
        min_sum_deg,
        max_quotient_deg,
        eea_fmuls: ctr.fmuls,
    }
}
