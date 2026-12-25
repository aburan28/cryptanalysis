#![forbid(unsafe_code)]

//! Exact GF(2^n) polynomial-basis arithmetic for 1 <= n <= 62, Rabin irreducibility
//! checking, SplitMix64 deterministic PRNG, and prime Frobenius orbit spectrum.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Gf2n {
    pub n: usize,
    pub mod_poly: u64,
}

impl Gf2n {
    pub fn new(n: usize, mod_poly: u64) -> Self {
        assert!((2..=62).contains(&n), "n must be in 2..=62");
        assert!(((mod_poly >> n) & 1) == 1, "modulus must have degree n");
        assert!((mod_poly >> (n + 1)) == 0, "modulus degree exceeds n");
        Self { n, mod_poly }
    }

    #[inline]
    pub fn mask(&self) -> u64 {
        (1u64 << self.n) - 1
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        a ^ b
    }

    #[inline]
    pub fn mul(&self, mut a: u64, mut b: u64) -> u64 {
        let mut res = 0u64;
        let top = 1u64 << self.n;
        let red = self.mod_poly;
        while b != 0 {
            if (b & 1) != 0 {
                res ^= a;
            }
            b >>= 1;
            a <<= 1;
            if (a & top) != 0 {
                a ^= red;
            }
        }
        res
    }

    #[inline]
    pub fn square(&self, a: u64) -> u64 {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut acc = 1u64;
        while exp > 0 {
            if (exp & 1) != 0 {
                acc = self.mul(acc, base);
            }
            base = self.square(base);
            exp >>= 1;
        }
        acc
    }

    /// Multiplicative inverse in GF(2^n)* via Fermat's little theorem a^(2^n - 2).
    pub fn inv(&self, a: u64) -> u64 {
        assert!(a != 0, "cannot invert zero in GF(2^n)");
        let exp = ((1u64 << self.n) - 1) - 1;
        self.pow(a, exp)
    }

    /// Rabin irreducibility test for self.mod_poly over GF(2).
    pub fn is_irreducible(&self) -> bool {
        let mut prime_divs = Vec::new();
        let mut rem = self.n;
        let mut d = 2usize;
        while d * d <= rem {
            if rem.is_multiple_of(d) {
                prime_divs.push(d);
                while rem.is_multiple_of(d) {
                    rem /= d;
                }
            }
            d += 1;
        }
        if rem > 1 {
            prime_divs.push(rem);
        }

        let checks: Vec<usize> = prime_divs.into_iter().map(|q| self.n / q).collect();
        let x = 2u64;
        let mut cur = x;
        for step in 1..=self.n {
            cur = self.square(cur);
            if checks.contains(&step) && poly_gcd(cur ^ x, self.mod_poly) != 1 {
                return false;
            }
        }
        cur == x
    }
}

pub fn poly_gcd(mut a: u64, mut b: u64) -> u64 {
    let mut steps = 0usize;
    while b != 0 && steps < 256 {
        steps += 1;
        if a == 0 {
            return b;
        }
        let da = 63 - a.leading_zeros();
        let db = 63 - b.leading_zeros();
        if da < db {
            std::mem::swap(&mut a, &mut b);
            continue;
        }
        a ^= b << (da - db);
    }
    a
}

/// Deterministic SplitMix64 PRNG matching SEEDS.json.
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

    pub fn next_nonzero_field(&mut self, field: Gf2n) -> u64 {
        let mask = field.mask();
        for _ in 0..1024 {
            let v = self.next_u64() & mask;
            if v != 0 {
                return v;
            }
        }
        1
    }

    /// Generate an F_2-linearly independent basis of dimension `dim` in GF(2^n).
    pub fn random_subspace_basis(&mut self, field: Gf2n, dim: usize) -> Vec<u64> {
        assert!(dim <= field.n);
        let mut basis = Vec::with_capacity(dim);
        let mut pivots: Vec<(usize, u64)> = Vec::with_capacity(dim);
        let mut attempts = 0usize;
        while basis.len() < dim && attempts < 100_000 {
            attempts += 1;
            let cand = self.next_nonzero_field(field);
            let mut reduced = cand;
            for &(bit, piv) in &pivots {
                if ((reduced >> bit) & 1) != 0 {
                    reduced ^= piv;
                }
            }
            if reduced != 0 {
                let top = 63 - reduced.leading_zeros() as usize;
                pivots.push((top, reduced));
                basis.push(cand);
            }
        }
        assert_eq!(basis.len(), dim, "failed to sample full-rank subspace");
        basis
    }
}

/// Ordinary binary elliptic curve E(GF(2^n)): y^2 + x y = x^3 + a x^2 + b (b != 0).
#[cfg(test)]
#[derive(Clone, Copy, Debug)]
pub struct BinaryCurve {
    pub field: Gf2n,
    pub a: u64,
    pub b: u64,
}

#[cfg(test)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurvePoint {
    Infinity,
    Affine(u64, u64),
}

#[cfg(test)]
impl BinaryCurve {
    pub fn new(field: Gf2n, a: u64, b: u64) -> Self {
        assert!(b != 0, "ordinary binary curve requires b != 0");
        Self { field, a, b }
    }

    pub fn is_on_curve(&self, p: CurvePoint) -> bool {
        match p {
            CurvePoint::Infinity => true,
            CurvePoint::Affine(x, y) => {
                let f = self.field;
                let lhs = f.add(f.square(y), f.mul(x, y));
                let x2 = f.square(x);
                let x3 = f.mul(x2, x);
                let rhs = f.add(f.add(x3, f.mul(self.a, x2)), self.b);
                lhs == rhs
            }
        }
    }

    #[allow(dead_code)]
    pub fn neg(&self, p: CurvePoint) -> CurvePoint {
        match p {
            CurvePoint::Infinity => CurvePoint::Infinity,
            CurvePoint::Affine(x, y) => CurvePoint::Affine(x, self.field.add(x, y)),
        }
    }

    pub fn add(&self, p: CurvePoint, q: CurvePoint) -> CurvePoint {
        let f = self.field;
        match (p, q) {
            (CurvePoint::Infinity, other) | (other, CurvePoint::Infinity) => other,
            (CurvePoint::Affine(x1, y1), CurvePoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if f.add(y1, y2) == x1 || x1 == 0 {
                        return CurvePoint::Infinity;
                    }
                    // Point doubling: lambda = x1 + y1 / x1
                    let lam = f.add(x1, f.mul(y1, f.inv(x1)));
                    let x3 = f.add(f.add(f.square(lam), lam), self.a);
                    let y3 = f.add(f.square(x1), f.mul(f.add(lam, 1), x3));
                    CurvePoint::Affine(x3, y3)
                } else {
                    let lam = f.mul(f.add(y1, y2), f.inv(f.add(x1, x2)));
                    let x3 = f.add(f.add(f.add(f.square(lam), lam), f.add(x1, x2)), self.a);
                    let y3 = f.add(f.mul(lam, f.add(x1, x3)), f.add(x3, y1));
                    CurvePoint::Affine(x3, y3)
                }
            }
        }
    }

    /// Solve y^2 + x y = rhs for y in GF(2^n) using half-trace (odd n).
    pub fn find_point_with_x(&self, x: u64) -> Option<CurvePoint> {
        if x == 0 {
            return None;
        }
        let f = self.field;
        let x2 = f.square(x);
        let x3 = f.mul(x2, x);
        let rhs = f.add(f.add(x3, f.mul(self.a, x2)), self.b);
        // Set y = x * z => z^2 + z = rhs / x^2 = c
        let c = f.mul(rhs, f.inv(x2));
        if f.n % 2 == 1 {
            // Trace(c) must be 0
            let mut tr = 0u64;
            let mut cur = c;
            for _ in 0..f.n {
                tr ^= cur;
                cur = f.square(cur);
            }
            if tr != 0 {
                return None;
            }
            // Half-trace: sum_{i=0}^{(n-1)/2} c^(2^(2i))
            let mut z = 0u64;
            let mut t = c;
            for _ in 0..=((f.n - 1) / 2) {
                z ^= t;
                t = f.square(f.square(t));
            }
            let y = f.mul(x, z);
            let pt = CurvePoint::Affine(x, y);
            debug_assert!(self.is_on_curve(pt));
            Some(pt)
        } else {
            None
        }
    }
}

/// Primality test for small odd integers (used for prime crossover sweep).
pub fn is_prime(n: usize) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5usize;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

/// Exact multiplicative order of 2 modulo odd prime n.
pub fn mult_order_2_mod_prime(n: usize) -> usize {
    assert!(n >= 3 && is_prime(n), "n must be an odd prime");
    let mut cur = 2 % n;
    let mut k = 1usize;
    while cur != 1 {
        cur = (cur * 2) % n;
        k += 1;
        assert!(k <= n, "order exceeded n");
    }
    k
}

/// Exact Frobenius orbit reduction factor R(n, l) for prime degree n over F_2.
///
/// Over F_2, x^n - 1 = (x - 1) * prod g_i(x) where every g_i has degree d = ord_n(2).
/// Hence Frobenius-stable subspaces of GF(2^n) exist iff l = k*d or l = k*d + 1.
/// For 1 < l < n with faithful Frobenius action (k >= 1):
///   - if l = k*d: 1 fixed point (0), remaining 2^l - 1 elements form orbits of size n,
///     so R = 2^l / (1 + (2^l - 1) / n) = n / (1 + (n - 1) * 2^{-l}).
///   - if l = k*d + 1: 2 fixed points (0, 1), remaining 2^l - 2 elements form orbits of size n,
///     so R = 2^l / (2 + (2^l - 2) / n) = n / (1 + 2 * (n - 1) * 2^{-l}).
///
/// Matches EV-ICPERF-784b25 / EV-FROB-d336b0 to 16 significant digits.
pub fn frobenius_orbit_reduction(n: usize, l: usize) -> f64 {
    if l <= 1 || l >= n {
        return 1.0;
    }
    let d = mult_order_2_mod_prime(n);
    let nf = n as f64;
    if l.is_multiple_of(d) {
        let corr = (nf - 1.0) * 2.0f64.powi(-(l as i32));
        nf / (1.0 + corr)
    } else if (l - 1).is_multiple_of(d) {
        let corr = 2.0 * (nf - 1.0) * 2.0f64.powi(-(l as i32));
        nf / (1.0 + corr)
    } else {
        1.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_frozen_polynomials_irreducible() {
        let polys: &[(usize, u64)] = &[
            (8, 0x11b),
            (9, 0x211),
            (12, 0x1053),
            (13, 0x201b),
            (15, 0x8003),
            (16, 0x1002b),
            (17, 0x20009),
            (23, 0x800021),
            (29, 0x2000_0005),
            (37, 0x20_0000_0053),
            (43, 0x800_0000_0059),
        ];
        for &(n, poly) in polys {
            let f = Gf2n::new(n, poly);
            assert!(f.is_irreducible(), "n={n} poly={poly:#x} failed Rabin test");
            let a = 0x55u64 & f.mask();
            let inv = f.inv(a);
            assert_eq!(f.mul(a, inv), 1);
        }
    }

    #[test]
    fn test_frobenius_orbit_reduction_matches_ev784() {
        assert!((frobenius_orbit_reduction(113, 29) - 112.99995285274565).abs() < 1e-11);
        assert!((frobenius_orbit_reduction(127, 22) - 126.99237011020952).abs() < 1e-11);
        assert!((frobenius_orbit_reduction(127, 35) - 126.9999995342805).abs() < 1e-11);
        assert!((frobenius_orbit_reduction(131, 29) - 1.0).abs() < 1e-12);
        assert!((frobenius_orbit_reduction(163, 37) - 1.0).abs() < 1e-12);
        assert!((frobenius_orbit_reduction(233, 59) - 233.0).abs() < 1e-10);
        assert!((frobenius_orbit_reduction(571, 115) - 571.0).abs() < 1e-10);
    }
}
