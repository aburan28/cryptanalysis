//! Known-order instances over prime fields up to `2^256` from
//! supersingular Jacobians, for the `ic hec` source `supersingular`.
//!
//! Two closed forms, both checked against exact point counts at small `p`
//! (the tests below, through [`super::zeta`]):
//!
//! - hyperelliptic `y² = x^ℓ + a`, `ℓ = 2g + 1` prime, `p` a primitive root
//!   modulo `ℓ`: `L(T) = 1 + p^g T^{2g}` and `#Jac(F_p) = p^g + 1` for every
//!   `a ≠ 0` (Fermat-quotient curve; `p^g ≡ −1 mod ℓ` makes every Jacobi
//!   sum a root of unity times `p^{g}`, and twists keep `L(T)`);
//! - plane quartics `y³ = x⁴ + a` (Picard) and `y⁴ = x³ + a`, genus 3, with
//!   `p ≡ 11 (mod 12)`: `L(T) = (1 + pT²)³` and `#Jac(F_p) = (p + 1)³`. The
//!   `N`-part for a prime `N ‖ p + 1` is `(Z/N)³`, not cyclic; a planted
//!   `D₂ = k·D₁` still has a unique logarithm and index calculus still pins
//!   `x` (the factor-base logarithms are then not unique, `x` is).
//!
//! The prime subgroup order `N` comes first when it is well below `p`: a
//! prime `N ≡ 1 (mod 2g)`, a residue `r` with `r^g ≡ −1 (mod N)`, then a
//! prime `p ≡ r (mod N)` of the requested size that is a primitive root mod
//! `ℓ`, so that `N | p^g + 1` (quartics: `p ≡ −1 mod 12N`). When `N` must be
//! as large as `p` or larger, `p` comes first and `N` is the prime cofactor
//! of a cyclotomic factor `Φ_d(p)` of `p^g + 1` (`d | 2g`, `d ∤ g`) after
//! trial division and a short Pollard rho.
//!
//! These are test instances with exactly known orders, not hard ones: a
//! supersingular Jacobian has embedding degree at most `2g` (pairings move
//! the logarithm to `F_{p^{2g}}^*`). The caller still checks `h·R = 0` on
//! random classes and `N·D₁ = 0` before it plants.

use num_bigint::BigUint;
use num_integer::Integer;
use num_traits::{One, ToPrimitive, Zero};
use rand::rngs::StdRng;
use rand::{RngCore, SeedableRng};

use super::fp::is_probable_prime;
use super::poly::mobius;

/// A known-order curve: `y^m = x^deg + a` over `F_p`, `#Jac = order`, and a
/// prime `n` with `n^valuation ‖ order`.
#[derive(Clone, Debug)]
pub struct SsCurve {
    pub p: BigUint,
    pub a: BigUint,
    pub m: u32,
    pub deg: u32,
    pub genus: u32,
    pub order: BigUint,
    pub n: BigUint,
    pub valuation: u32,
    /// `n-first` or `p-first`.
    pub construction: &'static str,
    /// The closed form used, for reports.
    pub formula: &'static str,
}

/// Genera `g ≤ max` with `2g + 1` prime (the hyperelliptic family).
pub fn hyperelliptic_genera(max: u32) -> Vec<u32> {
    (2..=max)
        .filter(|&g| is_probable_prime(&BigUint::from(2 * g + 1)))
        .collect()
}

/// `p` is a primitive root modulo the prime `l`.
fn primitive_root_mod(p: &BigUint, l: u32) -> bool {
    let r = (p % l).to_u32().expect("below l");
    if r == 0 {
        return false;
    }
    let mut x = 1u64;
    for k in 1..l {
        x = x * r as u64 % l as u64;
        if x == 1 {
            return k == l - 1;
        }
    }
    false
}

/// The family needs `2g + 1` prime.
fn check_genus(genus: u32) -> Result<(), String> {
    let l = 2 * genus + 1;
    if genus >= 2 && is_probable_prime(&BigUint::from(l)) {
        Ok(())
    } else {
        Err(format!(
            "usage: the supersingular hyperelliptic family needs 2g + 1 prime; genus {genus} \
             gives {l} (genera up to 32: {:?})",
            hyperelliptic_genera(32)
        ))
    }
}

/// `#Jac(F_p)` of `y² = x^{2g+1} + a` when the closed form applies.
pub fn hyperelliptic_order(genus: u32, p: &BigUint) -> Result<BigUint, String> {
    check_genus(genus)?;
    let l = 2 * genus + 1;
    if !primitive_root_mod(p, l) {
        return Err(format!(
            "usage: p = {p} is not a primitive root modulo {l}; the closed form #Jac = p^g + 1 \
             needs one"
        ));
    }
    Ok(p.pow(genus) + 1u32)
}

/// `#Jac(F_p)` of `y³ = x⁴ + a` / `y⁴ = x³ + a` when `p ≡ 11 (mod 12)`.
pub fn quartic_order(p: &BigUint) -> Result<BigUint, String> {
    if (p % 12u32) != BigUint::from(11u32) {
        return Err(format!(
            "usage: the supersingular quartics need p = 11 mod 12 (p = {p} is {} mod 12)",
            p % 12u32
        ));
    }
    Ok((p + 1u32).pow(3))
}

/// A uniform integer with exactly `bits` bits.
fn random_bits(bits: u32, rng: &mut impl RngCore) -> BigUint {
    let bytes = bits.div_ceil(8) as usize;
    let mut buf = vec![0u8; bytes];
    rng.fill_bytes(&mut buf);
    let mut x = BigUint::from_bytes_le(&buf);
    x &= (BigUint::one() << bits) - 1u32;
    x | (BigUint::one() << (bits - 1))
}

/// A uniform integer in `[lo, hi]`.
fn random_range(lo: &BigUint, hi: &BigUint, rng: &mut impl RngCore) -> BigUint {
    lo + super::rho::random_below(rng, &(hi - lo + 1u32))
}

/// A prime of exactly `bits` bits, `≡ 1 (mod modulus)`.
fn prime_one_mod(bits: u32, modulus: u32, rng: &mut impl RngCore) -> Option<BigUint> {
    for _ in 0..200_000 {
        let x = random_bits(bits, rng);
        let n = &x - (&x % modulus) + 1u32;
        if n.bits() == bits as u64 && n > BigUint::from(3u32) && is_probable_prime(&n) {
            return Some(n);
        }
    }
    None
}

/// Primes below `2^16`.
pub(crate) fn trial_primes() -> Vec<u32> {
    let n = 1usize << 16;
    let mut sieve = vec![true; n];
    let mut out = Vec::new();
    for i in 2..n {
        if sieve[i] {
            out.push(i as u32);
            let mut k = i * i;
            while k < n {
                sieve[k] = false;
                k += i;
            }
        }
    }
    out
}

/// Prime factors of `c` found by trial division below `2^16`, a primality
/// test on the cofactor and a Pollard rho of at most `budget` steps.
pub(crate) fn light_factors(mut c: BigUint, small: &[u32], budget: u64, out: &mut Vec<BigUint>) {
    for &q in small {
        if c.is_one() {
            return;
        }
        if (&c % q).is_zero() {
            out.push(BigUint::from(q));
            while (&c % q).is_zero() {
                c /= q;
            }
        }
    }
    let mut budget = budget;
    let mut stack = vec![c];
    while let Some(c) = stack.pop() {
        if c.is_one() {
            continue;
        }
        if is_probable_prime(&c) {
            out.push(c);
            continue;
        }
        if let Some(d) = super::jacobi::rho_brent(&c, &mut budget) {
            let e = &c / &d;
            stack.push(d);
            stack.push(e);
        }
    }
}

/// `Φ_d(x)` at an integer `x > 1`.
fn cyclotomic_value(d: u32, x: &BigUint) -> BigUint {
    let mut num = BigUint::one();
    let mut den = BigUint::one();
    for e in 1..=d {
        if !d.is_multiple_of(e) {
            continue;
        }
        let term = x.pow(e) - 1u32;
        match mobius((d / e) as usize) {
            1 => num *= term,
            -1 => den *= term,
            _ => {}
        }
    }
    num / den
}

/// Exponent of the prime `n` in `h`.
pub(crate) fn valuation(h: &BigUint, n: &BigUint) -> u32 {
    let mut v = 0;
    let mut h = h.clone();
    while !h.is_zero() && (&h % n).is_zero() {
        h /= n;
        v += 1;
    }
    v
}

pub(crate) fn in_range(n: &BigUint, n_bits: (u32, u32)) -> bool {
    let b = n.bits();
    b >= n_bits.0 as u64 && b <= n_bits.1 as u64 && *n > BigUint::from(3u32)
}

/// `N`-first needs room for `p ≡ r (mod N)`: at least `2^12` candidates.
const N_FIRST_SLACK: u32 = 12;

/// Primes `p` the `p`-first search examines before it gives up.
const P_FIRST_PRIMES: usize = 1_500;

/// Rho steps per factor piece: only small `N` can come from rho; a large
/// `N` must be the cofactor left after trial division.
pub(crate) fn rho_budget(n_bits: (u32, u32)) -> u64 {
    if n_bits.0 > 40 {
        0
    } else {
        200_000
    }
}

/// The supersingular hyperelliptic curve of genus `g` over a `p_bits`-bit
/// prime (or the given `p`) with a prime `N` of `n_bits` bits dividing
/// `p^g + 1`.
pub fn hyperelliptic(
    genus: u32,
    p_given: Option<&BigUint>,
    p_bits: u32,
    n_bits: (u32, u32),
    seed: u64,
) -> Result<SsCurve, String> {
    check_genus(genus)?;
    let l = 2 * genus + 1;
    let mut rng = StdRng::seed_from_u64(seed ^ 0x55_5e11);
    let pieces = |p: &BigUint| -> Vec<BigUint> {
        (1..=2 * genus)
            .filter(|d| (2 * genus).is_multiple_of(*d) && !genus.is_multiple_of(*d))
            .map(|d| cyclotomic_value(d, p))
            .collect()
    };
    let finish =
        |p: BigUint, n: BigUint, construction: &'static str, rng: &mut StdRng| -> SsCurve {
            let order = p.pow(genus) + 1u32;
            let valuation = valuation(&order, &n);
            let a = random_range(&BigUint::one(), &(&p - 1u32), rng);
            SsCurve {
                p,
                a,
                m: 2,
                deg: l,
                genus,
                order,
                n,
                valuation,
                construction,
                formula:
                    "#Jac = p^g + 1 (y^2 = x^(2g+1) + a, 2g+1 prime, p a primitive root mod 2g+1)",
            }
        };
    if let Some(p) = p_given {
        hyperelliptic_order(genus, p)?;
        let n = best_factor(&pieces(p), &(p.pow(genus) + 1u32), n_bits, 2_000_000)
            .ok_or_else(|| no_factor(p, n_bits))?;
        return Ok(finish(p.clone(), n, "given p", &mut rng));
    }
    check_p_bits(p_bits)?;
    if n_bits.1 + N_FIRST_SLACK <= p_bits {
        // N first: N ≡ 1 mod 2g prime, r^g ≡ −1 mod N, p ≡ r mod N.
        let nb = n_bits.1;
        if (nb as f64) < (2.0 * genus as f64).log2() + 2.0 {
            return Err(format!(
                "usage: N of {nb} bits is too small for N = 1 mod {}",
                2 * genus
            ));
        }
        for _ in 0..64 {
            let n = prime_one_mod(nb, 2 * genus, &mut rng)
                .ok_or("no prime N = 1 mod 2g of the requested size")?;
            let nm1 = &n - 1u32;
            let r = loop {
                let h = random_range(&BigUint::from(2u32), &nm1, &mut rng);
                if h.modpow(&(&nm1 >> 1u32), &n) == nm1 {
                    break h.modpow(&(&nm1 / (2 * genus)), &n);
                }
            };
            debug_assert_eq!(r.modpow(&BigUint::from(genus), &n), nm1);
            let lo = BigUint::one() << (p_bits - 1);
            let hi = (BigUint::one() << p_bits) - 1u32;
            let t_lo = (&lo - &r).div_ceil(&n);
            let t_hi = (&hi - &r) / &n;
            if t_hi <= t_lo {
                continue;
            }
            for _ in 0..200_000 {
                let t = random_range(&t_lo, &t_hi, &mut rng);
                let p = &r + &t * &n;
                if p.is_even() || !primitive_root_mod(&p, l) || !is_probable_prime(&p) {
                    continue;
                }
                let order = p.pow(genus) + 1u32;
                if valuation(&order, &n) != 1 {
                    continue;
                }
                return Ok(finish(p, n, "n-first", &mut rng));
            }
        }
        return Err("no prime p = r mod N found; try another --seed".into());
    }
    // p first: N is a prime factor of a cyclotomic piece of p^g + 1.
    let small = trial_primes();
    let budget = rho_budget(n_bits);
    let mut tried = 0;
    for _ in 0..2_000_000 {
        if tried >= P_FIRST_PRIMES {
            break;
        }
        let p = random_bits(p_bits, &mut rng) | BigUint::one();
        if p.bits() != p_bits as u64 || !primitive_root_mod(&p, l) || !is_probable_prime(&p) {
            continue;
        }
        tried += 1;
        let order = p.pow(genus) + 1u32;
        let mut found = Vec::new();
        for c in pieces(&p) {
            light_factors(c, &small, budget, &mut found);
        }
        if let Some(n) = found
            .into_iter()
            .filter(|n| in_range(n, n_bits) && (&order % n).is_zero())
            .max()
        {
            return Ok(finish(p, n, "p-first", &mut rng));
        }
    }
    let n_first = if p_bits > N_FIRST_SLACK + 2 {
        format!(
            "an N of at most {} bits is built first; ",
            p_bits - N_FIRST_SLACK
        )
    } else {
        String::new()
    };
    Err(format!(
        "no {p_bits}-bit p with a prime factor of p^{genus} + 1 of {}..={} bits found: \
         {n_first}a larger N must be the prime part of a cyclotomic factor Phi_d(p) of \
         p^{genus} + 1 (d | {}, d not dividing {genus}), about phi(d)·{p_bits} bits; try \
         another --p-bits, --n-bits or --seed",
        n_bits.0,
        n_bits.1,
        2 * genus
    ))
}

/// The supersingular quartic `y³ = x⁴ + a` (`m = 3`) or `y⁴ = x³ + a`
/// (`m = 4`) with a prime `N ‖ p + 1` of `n_bits` bits.
pub fn quartic(
    m: u32,
    p_given: Option<&BigUint>,
    p_bits: u32,
    n_bits: (u32, u32),
    seed: u64,
) -> Result<SsCurve, String> {
    let deg = match m {
        3 => 4,
        4 => 3,
        _ => return Err("internal: quartic exponent must be 3 or 4".into()),
    };
    let mut rng = StdRng::seed_from_u64(seed ^ 0x9a_5e11 ^ m as u64);
    let finish =
        |p: BigUint, n: BigUint, construction: &'static str, rng: &mut StdRng| -> SsCurve {
            let order = (&p + 1u32).pow(3);
            let valuation = valuation(&order, &n);
            let a = random_range(&BigUint::one(), &(&p - 1u32), rng);
            SsCurve {
                p,
                a,
                m,
                deg,
                genus: 3,
                order,
                n,
                valuation,
                construction,
                formula: "#Jac = (p + 1)^3 (y^3 = x^4 + a or y^4 = x^3 + a, p = 11 mod 12)",
            }
        };
    if let Some(p) = p_given {
        let order = quartic_order(p)?;
        let n = best_factor(&[p + 1u32], &order, n_bits, 2_000_000)
            .ok_or_else(|| no_factor(p, n_bits))?;
        return Ok(finish(p.clone(), n, "given p", &mut rng));
    }
    check_p_bits(p_bits)?;
    if p_bits < 4 {
        return Err("usage: --p-bits must be at least 4 for p = 11 mod 12".into());
    }
    if n_bits.1 + N_FIRST_SLACK <= p_bits {
        let lo = BigUint::one() << (p_bits - 1);
        let hi = (BigUint::one() << p_bits) - 1u32;
        for _ in 0..64 {
            let n = loop {
                let n = random_bits(n_bits.1, &mut rng) | BigUint::one();
                if n > BigUint::from(3u32) && is_probable_prime(&n) {
                    break n;
                }
            };
            let step = &n * 12u32;
            // p = 12 N t − 1.
            let t_lo = (&lo + 1u32).div_ceil(&step);
            let t_hi = (&hi + 1u32) / &step;
            if t_hi <= t_lo {
                continue;
            }
            for _ in 0..200_000 {
                let t = random_range(&t_lo, &t_hi, &mut rng);
                if (&t % &n).is_zero() {
                    continue;
                }
                let p = &step * &t - 1u32;
                if is_probable_prime(&p) {
                    return Ok(finish(p, n, "n-first", &mut rng));
                }
            }
        }
        return Err("no prime p = -1 mod 12N found; try another --seed".into());
    }
    if n_bits.0 as u64 > p_bits as u64 + 1 {
        return Err(format!(
            "usage: N divides p + 1 for the supersingular quartics, so N has at most {} bits \
             here (--n-bits {},{})",
            p_bits + 1,
            n_bits.0,
            n_bits.1
        ));
    }
    let small = trial_primes();
    let budget = rho_budget(n_bits);
    let mut tried = 0;
    for _ in 0..2_000_000 {
        if tried >= P_FIRST_PRIMES {
            break;
        }
        let x = random_bits(p_bits, &mut rng);
        let p = &x - (&x % 12u32) + 11u32;
        if p.bits() != p_bits as u64 || !is_probable_prime(&p) {
            continue;
        }
        tried += 1;
        let order = (&p + 1u32).pow(3);
        let mut found = Vec::new();
        light_factors(&p + 1u32, &small, budget, &mut found);
        if let Some(n) = found
            .into_iter()
            .filter(|n| in_range(n, n_bits) && valuation(&order, n) == 3)
            .max()
        {
            return Ok(finish(p, n, "p-first", &mut rng));
        }
    }
    Err(format!(
        "no {p_bits}-bit p = 11 mod 12 with a prime factor of p + 1 of {}..={} bits found",
        n_bits.0, n_bits.1
    ))
}

fn check_p_bits(p_bits: u32) -> Result<(), String> {
    if (3..=256).contains(&p_bits) {
        Ok(())
    } else {
        Err(format!("usage: --p-bits must be 3..=256 (got {p_bits})"))
    }
}

fn no_factor(p: &BigUint, n_bits: (u32, u32)) -> String {
    format!(
        "the order at p = {p} has no prime factor of {}..={} bits that a short factorization \
         finds; choose --p-bits instead of --p, or another --n-bits",
        n_bits.0, n_bits.1
    )
}

/// The largest prime factor in range of the pieces of `order`.
fn best_factor(
    pieces: &[BigUint],
    order: &BigUint,
    n_bits: (u32, u32),
    budget: u64,
) -> Option<BigUint> {
    let small = trial_primes();
    let mut found = Vec::new();
    for c in pieces {
        light_factors(c.clone(), &small, budget, &mut found);
    }
    found
        .into_iter()
        .filter(|n| in_range(n, n_bits) && (order % n).is_zero())
        .max()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::highgenus::fp::Fp;
    use crate::highgenus::poly::Poly;
    use crate::highgenus::zeta::l_polynomial;

    fn f_coeffs(c: &SsCurve) -> Vec<u64> {
        let mut v = vec![0u64; c.deg as usize + 1];
        v[0] = c.a.to_u64().unwrap();
        v[c.deg as usize] = 1;
        v
    }

    /// The closed forms against exact L-polynomials at small p.
    #[test]
    fn closed_forms_match_point_counts() {
        let cases: &[(u32, u64)] = &[(2, 7), (2, 13), (3, 5), (3, 17), (5, 7), (6, 7), (8, 3)];
        for &(g, p) in cases {
            let pb = BigUint::from(p);
            let h = hyperelliptic_order(g, &pb).unwrap();
            let field = Fp::new(p).unwrap();
            for a in [1u64, 2, p - 1] {
                let mut c = vec![0u64; 2 * g as usize + 2];
                c[0] = a;
                c[2 * g as usize + 1] = 1;
                let f = Poly::from_coeffs(c, &field);
                let z = l_polynomial(&field, 2, &f, g, 2_000_000_000).unwrap();
                assert_eq!(z.jacobian_order, h, "g = {g}, p = {p}, a = {a}");
            }
        }
        for p in [11u64, 23, 47] {
            let h = quartic_order(&BigUint::from(p)).unwrap();
            let field = Fp::new(p).unwrap();
            for a in [1u64, 2, 3, p - 1] {
                let picard = Poly::from_coeffs(vec![a, 0, 0, 0, 1], &field);
                let z = l_polynomial(&field, 3, &picard, 3, 2_000_000_000).unwrap();
                assert_eq!(z.jacobian_order, h, "picard p = {p}, a = {a}");
                let y4 = Poly::from_coeffs(vec![a, 0, 0, 1], &field);
                let z = l_polynomial(&field, 4, &y4, 3, 2_000_000_000).unwrap();
                assert_eq!(z.jacobian_order, h, "y4 p = {p}, a = {a}");
            }
        }
    }

    #[test]
    fn refuses_outside_the_closed_forms() {
        assert!(hyperelliptic_order(4, &BigUint::from(7u32)).is_err()); // 9 not prime
        assert!(hyperelliptic_order(2, &BigUint::from(11u32)).is_err()); // 11 = 1 mod 5
        assert!(quartic_order(&BigUint::from(13u32)).is_err());
        assert!(hyperelliptic(4, None, 64, (16, 32), 1).is_err());
    }

    #[test]
    fn n_first_and_p_first_constructions() {
        for (g, p_bits, n_bits) in [
            (2u32, 64u32, (30u32, 40u32)),
            (3, 128, (60, 100)),
            (8, 256, (100, 200)),
            (2, 100, (150, 200)), // p-first: Φ4(p) = p² + 1
            (3, 128, (100, 128)), // p-first: Φ2(p) = p + 1 or Φ6(p)
        ] {
            let c = hyperelliptic(g, None, p_bits, n_bits, 5).unwrap();
            assert_eq!(c.p.bits(), p_bits as u64, "g {g}");
            assert!(is_probable_prime(&c.p));
            assert_eq!(c.order, c.p.pow(g) + 1u32);
            assert!((&c.order % &c.n).is_zero());
            assert!(in_range(&c.n, n_bits), "g {g}: N has {} bits", c.n.bits());
            assert!(is_probable_prime(&c.n));
            assert!(c.valuation >= 1);
        }
        for m in [3u32, 4] {
            for (p_bits, n_bits) in [(80u32, (30u32, 60u32)), (256, (200, 240)), (64, (40, 64))] {
                let c = quartic(m, None, p_bits, n_bits, 3).unwrap();
                assert_eq!(c.p.bits(), p_bits as u64);
                assert_eq!(&c.p % 12u32, BigUint::from(11u32));
                assert!(((&c.p + 1u32) % &c.n).is_zero());
                assert!(in_range(&c.n, n_bits));
                assert_eq!(c.valuation, 3);
            }
        }
    }

    /// p-first instances small enough to count: the counted order agrees.
    #[test]
    fn small_instances_have_the_counted_order() {
        for (g, p_bits, n_bits) in [(2u32, 10u32, (8u32, 20u32)), (3, 7, (6, 21))] {
            let c = hyperelliptic(g, None, p_bits, n_bits, 2).unwrap();
            let p = c.p.to_u64().unwrap();
            let field = Fp::new(p).unwrap();
            let f = Poly::from_coeffs(f_coeffs(&c), &field);
            let z = l_polynomial(&field, 2, &f, g, 2_000_000_000).unwrap();
            assert_eq!(z.jacobian_order, c.order, "g = {g}, p = {p}");
        }
        for m in [3u32, 4] {
            // 8-bit p = 11 mod 12 with a prime N >= 8 exactly dividing p + 1
            // (131: 11, 227: 19); no 7-bit p has one.
            let c = quartic(m, None, 8, (4, 5), 2).unwrap();
            let p = c.p.to_u64().unwrap();
            let field = Fp::new(p).unwrap();
            let f = Poly::from_coeffs(f_coeffs(&c), &field);
            let z = l_polynomial(&field, m, &f, 3, 20_000_000_000).unwrap();
            assert_eq!(z.jacobian_order, c.order, "m = {m}, p = {p}");
        }
    }
}
