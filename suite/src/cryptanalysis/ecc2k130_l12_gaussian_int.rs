//! Port of the Gaussian-integer modular/centered recovery definitions from
//! Lean `certified/auxiliary/Moment.lean`: `bits`, `amplitude`,
//! `Centered`, and modular arithmetic in `Z[i]/(2^k)`.

use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{One, Signed, Zero};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GaussianInt {
    pub re: BigInt,
    pub im: BigInt,
}

impl GaussianInt {
    pub fn new(re: BigInt, im: BigInt) -> Self { Self { re, im } }
    pub fn zero() -> Self { Self { re: BigInt::zero(), im: BigInt::zero() } }
    pub fn one() -> Self { Self { re: BigInt::one(), im: BigInt::zero() } }
    pub fn add(&self, o: &Self) -> Self { Self { re: &self.re + &o.re, im: &self.im + &o.im } }
    pub fn sub(&self, o: &Self) -> Self { Self { re: &self.re - &o.re, im: &self.im - &o.im } }
    pub fn mul(&self, o: &Self) -> Self {
        Self {
            re: &self.re * &o.re - &self.im * &o.im,
            im: &self.re * &o.im + &self.im * &o.re,
        }
    }
    pub fn norm(&self) -> f64 {
        let r = self.re.to_string().parse::<f64>().unwrap_or(0.0);
        let i = self.im.to_string().parse::<f64>().unwrap_or(0.0);
        (r * r + i * i).sqrt()
    }
}

/// `Nat.clog 2 D`: least `b` with `D <= 2^b`.
pub fn nat_clog2(d: u64) -> u64 {
    if d <= 1 { 0 } else { 64 - (d - 1).leading_zeros() as u64 }
}

/// Lean `Moment.bits s h D = h*(s+1) + ceil(log2 D) + 4`.
pub fn recovery_bits(s: u64, h: u64, d: u64) -> u64 {
    h * (s + 1) + nat_clog2(d) + 4
}

/// Lean `Moment.amplitude s h D = 2^(h*(s+1)) * D`.
pub fn recovery_amplitude(s: u64, h: u64, d: u64) -> BigUint {
    (BigUint::one() << (h * (s + 1))) * BigUint::from(d)
}

/// Lean `Moment.Centered k z`: strict centred signed range in both parts.
pub fn centered(k: u64, z: &GaussianInt) -> bool {
    let bound = BigInt::one() << k;
    let two = BigInt::from(2i64);
    &two * z.re.abs() < bound && &two * z.im.abs() < bound
}

/// Reduced representative in `Z[i]/(2^k)`.
pub fn reduce_gaussian(k: u64, z: &GaussianInt) -> GaussianInt {
    let m = BigInt::one() << k;
    GaussianInt { re: z.re.modpow(&BigInt::one(), &m), im: z.im.modpow(&BigInt::one(), &m) }
}

/// Lean `Moment.amplitude_bound`: `2 * (amplitude * 2) < 2^bits`.
pub fn amplitude_bound_holds(s: u64, h: u64, d: u64) -> bool {
    let amp = recovery_amplitude(s, h, d);
    let lhs = BigUint::from(4u8) * amp;
    let rhs = BigUint::one() << recovery_bits(s, h, d);
    lhs < rhs
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lean_moment_bits_and_amplitude_bounds() {
        for &(s, h, d) in &[(1u64, 0u64, 1u64), (4, 3, 17), (11, 20, 12345)] {
            assert!(amplitude_bound_holds(s, h, d), "s={s} h={h} d={d}");
            let amp = recovery_amplitude(s, h, d);
            let bits = recovery_bits(s, h, d);
            assert_eq!(bits, h * (s + 1) + nat_clog2(d) + 4);
            assert!(BigUint::from(4u8) * &amp < (BigUint::one() << bits));
        }
        // Centered range check and Gaussian multiplication/mod reduction.
        let z = GaussianInt::new(BigInt::from(-3i64), BigInt::from(2i64));
        assert!(centered(4, &z)); // 2*3=6<16
        assert!(!centered(2, &z)); // 6 !< 4
        let w = GaussianInt::new(BigInt::from(1i64), BigInt::from(-1i64));
        let prod = z.mul(&w); // (-3+2i)(1-i)= -1+5i
        assert_eq!(prod.re, BigInt::from(-1i64));
        assert_eq!(prod.im, BigInt::from(5u8));
        let r = reduce_gaussian(3, &prod); // mod 8
        assert_eq!(r.re, BigInt::from(7u8));
        assert_eq!(r.im, BigInt::from(5u8));
    }
}
