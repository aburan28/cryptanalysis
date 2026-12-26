//! Exact polynomial arithmetic, modular bivariate Sylvester resultant, and
//! Cantor-Zassenhaus root finding over `F_q` with `q = 2^61 - 1`.

pub const Q_MOD: u64 = (1u64 << 61) - 1; // 2305843009213693951 (Mersenne prime)

#[inline]
pub fn fq_add(a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= Q_MOD {
        s - Q_MOD
    } else {
        s
    }
}

#[inline]
pub fn fq_sub(a: u64, b: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        Q_MOD - (b - a)
    }
}

#[inline]
pub fn fq_mul(a: u64, b: u64) -> u64 {
    let prod = (a as u128) * (b as u128);
    // Fast Mersenne reduction for q = 2^61 - 1
    let lo = (prod & (Q_MOD as u128)) as u64;
    let hi = (prod >> 61) as u64;
    let s = lo + hi;
    if s >= Q_MOD {
        s - Q_MOD
    } else {
        s
    }
}

pub fn fq_pow(mut base: u64, mut exp: u64) -> u64 {
    let mut acc = 1u64;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fq_mul(acc, base);
        }
        base = fq_mul(base, base);
        exp >>= 1;
    }
    acc
}

pub fn fq_inv(a: u64) -> u64 {
    debug_assert!(a != 0);
    fq_pow(a, Q_MOD - 2)
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFq {
    /// Coefficients `c[i]` for `x^i`, trimmed so leading coeff != 0.
    pub coeffs: Vec<u64>,
}

impl PolyFq {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn one() -> Self {
        Self { coeffs: vec![1] }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>) -> Self {
        for c in &mut coeffs {
            *c %= Q_MOD;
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

    pub fn lc(&self) -> u64 {
        *self.coeffs.last().unwrap_or(&0)
    }

    pub fn monic(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let inv = fq_inv(self.lc());
        Self::from_coeffs(self.coeffs.iter().map(|&c| fq_mul(c, inv)).collect())
    }

    pub fn eval(&self, x: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = fq_add(fq_mul(acc, x), c);
        }
        acc
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, cell) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *cell = fq_add(a, b);
        }
        Self::from_coeffs(out)
    }

    pub fn sub(&self, other: &Self) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, cell) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *cell = fq_sub(a, b);
        }
        Self::from_coeffs(out)
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b != 0 {
                    out[i + j] = fq_add(out[i + j], fq_mul(a, b));
                }
            }
        }
        Self::from_coeffs(out)
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero(), "division by zero polynomial");
        let Some(db) = divisor.deg() else {
            unreachable!()
        };
        let mut rem = self.coeffs.clone();
        if rem.len() <= db {
            return (Self::zero(), self.clone());
        }
        let inv_lc = fq_inv(divisor.lc());
        let mut q = vec![0u64; rem.len() - db];
        for i in (db..rem.len()).rev() {
            let c = rem[i];
            if c == 0 {
                continue;
            }
            let factor = fq_mul(c, inv_lc);
            q[i - db] = factor;
            for j in 0..=db {
                let sub_val = fq_mul(factor, divisor.coeffs[j]);
                rem[i - db + j] = fq_sub(rem[i - db + j], sub_val);
            }
        }
        (Self::from_coeffs(q), Self::from_coeffs(rem))
    }

    pub fn gcd(a: &Self, b: &Self) -> Self {
        let mut x = a.clone();
        let mut y = b.clone();
        while !y.is_zero() {
            let (_, r) = x.div_rem(&y);
            x = y;
            y = r;
        }
        x.monic()
    }

    pub fn mul_mod(&self, other: &Self, modulus: &Self) -> Self {
        let (_, r) = self.mul(other).div_rem(modulus);
        r
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self) -> Self {
        let mut base = self.div_rem(modulus).1;
        let mut acc = Self::one().div_rem(modulus).1;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul_mod(&base, modulus);
            }
            base = base.mul_mod(&base, modulus);
            exp >>= 1;
        }
        acc
    }
}

/// Exact univariate resultant `Res(f, g) mod Q_MOD`.
pub fn resultant_univariate_fq(f: &PolyFq, g: &PolyFq) -> u64 {
    if f.is_zero() || g.is_zero() {
        return 0;
    }
    let mut a = f.clone();
    let mut b = g.clone();
    let mut res = 1u64;
    loop {
        let da = a.deg().unwrap();
        let db = b.deg().unwrap();
        if db == 0 {
            return fq_mul(res, fq_pow(b.lc(), da as u64));
        }
        let (_, r) = a.div_rem(&b);
        if r.is_zero() {
            return 0;
        }
        let dr = r.deg().unwrap();
        if (da & 1 == 1) && (db & 1 == 1) {
            res = fq_sub(0, res);
        }
        res = fq_mul(res, fq_pow(b.lc(), (da - dr) as u64));
        a = b;
        b = r;
    }
}

/// Bivariate polynomial over `F_q`: list of `(deg_x, deg_y, coeff_mod_q)`.
pub type BivarPolyFq = Vec<(usize, usize, u64)>;

fn eval_bivar_at_x(poly: &BivarPolyFq, x_val: u64, max_y: usize) -> PolyFq {
    let mut y_coeffs = vec![0u64; max_y + 1];
    // Precompute powers of x_val up to max_x
    let max_x = poly.iter().map(|&(i, _, _)| i).max().unwrap_or(0);
    let mut x_pows = vec![1u64; max_x + 1];
    for i in 1..=max_x {
        x_pows[i] = fq_mul(x_pows[i - 1], x_val);
    }
    for &(ix, iy, c) in poly {
        y_coeffs[iy] = fq_add(y_coeffs[iy], fq_mul(c, x_pows[ix]));
    }
    PolyFq::from_coeffs(y_coeffs)
}

/// Newton interpolation over `F_q` from `(xs, ys)`.
pub fn interpolate_newton_fq(xs: &[u64], ys: &[u64]) -> PolyFq {
    let n = xs.len();
    assert_eq!(n, ys.len());
    let mut dd = ys.to_vec();
    for j in 1..n {
        for i in (j..n).rev() {
            let num = fq_sub(dd[i], dd[i - 1]);
            let den = fq_sub(xs[i], xs[i - j]);
            dd[i] = fq_mul(num, fq_inv(den));
        }
    }
    let mut poly = PolyFq::zero();
    let mut basis = PolyFq::one();
    for i in 0..n {
        if dd[i] != 0 {
            let scaled = PolyFq::from_coeffs(basis.coeffs.iter().map(|&c| fq_mul(c, dd[i])).collect());
            poly = poly.add(&scaled);
        }
        let lin = PolyFq::from_coeffs(vec![fq_sub(0, xs[i]), 1]);
        basis = basis.mul(&lin);
    }
    poly
}

/// Exact modular bivariate resultant `Res_y(h1(x, y), h2(x, y)) in F_q[x]` via
/// evaluation-interpolation at non-degenerate points `x`.
pub fn bivariate_resultant_y_fq(h1: &BivarPolyFq, h2: &BivarPolyFq) -> PolyFq {
    if h1.is_empty() || h2.is_empty() {
        return PolyFq::zero();
    }
    let dx1 = h1.iter().map(|&(i, _, _)| i).max().unwrap_or(0);
    let dy1 = h1.iter().map(|&(_, j, _)| j).max().unwrap_or(0);
    let dx2 = h2.iter().map(|&(i, _, _)| i).max().unwrap_or(0);
    let dy2 = h2.iter().map(|&(_, j, _)| j).max().unwrap_or(0);
    if dy1 == 0 && dy2 == 0 {
        return PolyFq::zero();
    }
    let bound_deg = dx1 * dy2 + dx2 * dy1 + 1;
    let mut xs = Vec::with_capacity(bound_deg + 1);
    let mut ys = Vec::with_capacity(bound_deg + 1);
    let mut x_cand = 1u64;
    while xs.len() <= bound_deg && x_cand < 10_000 {
        let p1 = eval_bivar_at_x(h1, x_cand, dy1);
        let p2 = eval_bivar_at_x(h2, x_cand, dy2);
        if p1.deg() == Some(dy1) && p2.deg() == Some(dy2) {
            let r = resultant_univariate_fq(&p1, &p2);
            xs.push(x_cand);
            ys.push(r);
        }
        x_cand += 1;
    }
    if xs.len() <= bound_deg {
        return PolyFq::zero();
    }
    interpolate_newton_fq(&xs, &ys)
}

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, upper: u64) -> u64 {
        if upper <= 1 {
            return 0;
        }
        self.next_u64() % upper
    }
}

/// Find all distinct roots in `F_q` of `poly` via Cantor-Zassenhaus (zero brute force).
pub fn find_roots_fq(poly: &PolyFq, rng: &mut SplitMix64) -> Vec<u64> {
    if poly.is_zero() {
        return Vec::new();
    }
    let f = poly.monic();
    let Some(df) = f.deg() else {
        return Vec::new();
    };
    if df == 0 {
        return Vec::new();
    }
    let mut roots = Vec::new();
    // Check x = 0 explicitly
    let mut cur = f.clone();
    if cur.coeffs[0] == 0 {
        roots.push(0);
        while !cur.is_zero() && cur.coeffs[0] == 0 {
            cur.coeffs.remove(0);
        }
    }
    if cur.deg().unwrap_or(0) == 0 {
        return roots;
    }
    // Compute g = gcd(cur, x^q - x)
    let x_poly = PolyFq::from_coeffs(vec![0, 1]);
    let xq = x_poly.pow_mod(Q_MOD, &cur);
    let xq_minus_x = xq.sub(&x_poly.div_rem(&cur).1);
    let g = PolyFq::gcd(&cur, &xq_minus_x);
    if g.deg().unwrap_or(0) == 0 {
        return roots;
    }

    let mut stack = vec![g];
    let half_qm1 = (Q_MOD - 1) >> 1;
    let mut guard = 0usize;
    while let Some(h) = stack.pop() {
        let dh = h.deg().unwrap_or(0);
        if dh == 0 {
            continue;
        }
        if dh == 1 {
            let r = fq_sub(0, h.coeffs[0]);
            roots.push(r);
            continue;
        }
        guard += 1;
        if guard > 400 {
            break;
        }
        let a = rng.next_u64() % Q_MOD;
        let x_plus_a = PolyFq::from_coeffs(vec![a, 1]);
        let p_half = x_plus_a.pow_mod(half_qm1, &h);
        let p_m1 = p_half.sub(&PolyFq::one());
        let d = PolyFq::gcd(&h, &p_m1);
        let dd = d.deg().unwrap_or(0);
        if dd > 0 && dd < dh {
            let (q_part, _) = h.div_rem(&d);
            stack.push(d);
            stack.push(q_part);
        } else {
            stack.push(h);
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots.retain(|&r| poly.eval(r) == 0);
    roots
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cantor_zassenhaus_and_bivar_resultant() {
        let mut rng = SplitMix64::new(12345);
        // (x - 7)(x - 101)(x - 99991)
        let p = PolyFq::from_coeffs(vec![fq_sub(0, 7), 1])
            .mul(&PolyFq::from_coeffs(vec![fq_sub(0, 101), 1]))
            .mul(&PolyFq::from_coeffs(vec![fq_sub(0, 99991), 1]));
        let r = find_roots_fq(&p, &mut rng);
        assert_eq!(r, vec![7, 101, 99991]);

        // h1 = y - x - 3, h2 = y^2 - x^2 - 21 -> Res_y = (x+3)^2 - x^2 - 21 = 6x - 12 -> root x = 2
        let h1 = vec![(0, 1, 1), (1, 0, Q_MOD - 1), (0, 0, Q_MOD - 3)];
        let h2 = vec![(0, 2, 1), (2, 0, Q_MOD - 1), (0, 0, Q_MOD - 21)];
        let res = bivariate_resultant_y_fq(&h1, &h2);
        let xr = find_roots_fq(&res, &mut rng);
        assert_eq!(xr, vec![2]);
    }
}
