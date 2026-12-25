//! Planted DLP instances at a requested genus, with a known prime
//! subgroup order, on both engines.
//!
//! Known-order curves come from the Jacobi-sum families ([`super::jacobi`]):
//!
//! - hyperelliptic, any genus `g`: `y² = x^{2g+1} + a` over `p ≡ 1 (mod 2(2g+1))`;
//! - non-hyperelliptic, `g = (m−1)(n−1)/2` with `gcd(m,n) = 1`, `m ≥ 3`:
//!   `y^m = x^n + a` over `p ≡ 1 (mod mn)`;
//! - non-hyperelliptic, any odd `m = 2g+1`: `y^m = x (1−x)^b` over
//!   `p ≡ 1 (mod m)` (rank-`m` ideal arithmetic, slow but general).
//!
//! An instance is `(curve, D₁, D₂ = k·D₁, N, k)` with `D₁` of prime order
//! `N` chosen inside a requested bit range; `k` is kept so a solver's
//! answer can be checked by the caller as well as by the solver.

use num_bigint::BigUint;
use num_traits::{One, Zero};
use rand::rngs::StdRng;
use rand::{RngCore, SeedableRng};

use super::cantor::{Divisor, HyperellipticCurve};
use super::fp::{next_prime_congruent, Fe, Fp};
use super::jacobi::{find_prime_subgroup_order, jacobian_order_with_orbit_norms, JacobiSumCurve};
use super::kummer::{Ideal, SuperellipticCurve};
use super::poly::Poly;
use super::rho::random_below;
use super::{HgError, JacobianGroup};

/// A planted instance on a group `G`.
#[derive(Clone, Debug)]
pub struct Instance<G: JacobianGroup> {
    pub group: G,
    pub d1: G::Elem,
    pub d2: G::Elem,
    /// Prime order of `D₁`.
    pub n: BigUint,
    /// `#Jac(F_p)`.
    pub jacobian_order: BigUint,
    /// The planted logarithm.
    pub k: BigUint,
    pub p: u64,
    pub genus: u32,
    pub description: String,
}

/// Hasse–Witt data for an odd-degree hyperelliptic model over a prime field.
///
/// `matrix[i][j]` is `c_(p(i+1)-(j+1))` for `f^((p-1)/2) = Σ c_k x^k`.
/// The p-rank is the *stable* rank of the Frobenius-semilinear operator,
/// which over `F_p` is `rank(matrix^g)`; a one-step rank can be larger.
/// `l_mod_p` is the ascending coefficient vector of `det(I - T matrix)`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CartierManinProfile {
    pub matrix: Vec<Vec<u64>>,
    pub one_step_rank: usize,
    pub p_rank: usize,
    pub l_mod_p: Vec<u64>,
}

fn mat_mul(a: &[Vec<Fe>], b: &[Vec<Fe>], field: &Fp) -> Vec<Vec<Fe>> {
    let n = a.len();
    let mut out = vec![vec![Fe::ZERO; n]; n];
    for i in 0..n {
        for k in 0..n {
            for j in 0..n {
                out[i][j] = field.add(out[i][j], field.mul(a[i][k], b[k][j]));
            }
        }
    }
    out
}

fn matrix_rank(a: &[Vec<Fe>], field: &Fp) -> usize {
    let n = a.len();
    let mut m = a.to_vec();
    let mut rank = 0;
    for col in 0..n {
        let Some(pivot) = (rank..n).find(|&r| !m[r][col].is_zero()) else {
            continue;
        };
        m.swap(rank, pivot);
        let inv = field.inv(m[rank][col]).expect("nonzero pivot in a field");
        for j in col..n {
            m[rank][j] = field.mul(m[rank][j], inv);
        }
        for r in 0..n {
            if r == rank {
                continue;
            }
            let factor = m[r][col];
            for j in col..n {
                m[r][j] = field.sub(m[r][j], field.mul(factor, m[rank][j]));
            }
        }
        rank += 1;
    }
    rank
}

fn determinant(a: &[Vec<Fe>], field: &Fp) -> Fe {
    if a.is_empty() {
        return Fe::ONE;
    }
    if a.len() == 1 {
        return a[0][0];
    }
    let mut acc = Fe::ZERO;
    for j in 0..a.len() {
        let minor: Vec<Vec<Fe>> = a[1..]
            .iter()
            .map(|row| {
                row.iter()
                    .enumerate()
                    .filter_map(|(k, &x)| (k != j).then_some(x))
                    .collect()
            })
            .collect();
        let term = field.mul(a[0][j], determinant(&minor, field));
        acc = if j % 2 == 0 {
            field.add(acc, term)
        } else {
            field.sub(acc, term)
        };
    }
    acc
}

/// Compute a small-genus prime-field Cartier–Manin instance filter.
///
/// The current dense polynomial-power implementation is intentionally bounded
/// to p <= 101 and g = 2..4. A production-size counter needs a different
/// coefficient-extraction algorithm; this function makes no timing claim.
pub fn cartier_manin_profile(f: &Poly, field: &Fp) -> Result<CartierManinProfile, HgError> {
    let degree = f
        .degree()
        .ok_or(HgError::BadCurve("zero defining polynomial"))?;
    if !(5..=9).contains(&degree) || degree.is_multiple_of(2) {
        return Err(HgError::Unsupported("odd-degree genus 2..4 model required"));
    }
    let Some(p) = field.p_u64().filter(|&p| p <= 101) else {
        return Err(HgError::Unsupported(
            "dense Cartier–Manin filter is limited to p <= 101",
        ));
    };
    if !f.is_squarefree(field) {
        return Err(HgError::BadCurve("defining polynomial is not squarefree"));
    }
    let g = (degree - 1) / 2;
    let mut power = Poly::one();
    let mut base = f.clone();
    let mut e = (p - 1) / 2;
    while e > 0 {
        if e & 1 == 1 {
            power = power.mul(&base, field);
        }
        e >>= 1;
        if e > 0 {
            base = base.sqr(field);
        }
    }
    let mut matrix = vec![vec![Fe::ZERO; g]; g];
    for i in 1..=g {
        for j in 1..=g {
            matrix[i - 1][j - 1] = power.coeff(i * p as usize - j);
        }
    }
    let one_step_rank = matrix_rank(&matrix, field);
    let mut stable = matrix.clone();
    for _ in 1..g {
        stable = mat_mul(&stable, &matrix, field);
    }
    let p_rank = matrix_rank(&stable, field);
    let mut l_mod_p = vec![Fe::ZERO; g + 1];
    l_mod_p[0] = Fe::ONE;
    for mask in 1usize..(1usize << g) {
        let indices: Vec<usize> = (0..g).filter(|&i| mask & (1 << i) != 0).collect();
        let sub: Vec<Vec<Fe>> = indices
            .iter()
            .map(|&i| indices.iter().map(|&j| matrix[i][j]).collect())
            .collect();
        let k = indices.len();
        let det = determinant(&sub, field);
        l_mod_p[k] = if k.is_multiple_of(2) {
            field.add(l_mod_p[k], det)
        } else {
            field.sub(l_mod_p[k], det)
        };
    }
    Ok(CartierManinProfile {
        matrix: matrix
            .iter()
            .map(|r| r.iter().map(|x| x.lo()).collect())
            .collect(),
        one_step_rank,
        p_rank,
        l_mod_p: l_mod_p.iter().map(|x| x.lo()).collect(),
    })
}

fn pick_subgroup(
    order: &BigUint,
    norms: &[BigUint],
    n_bits: (u32, u32),
) -> Result<(BigUint, BigUint), HgError> {
    let lo = BigUint::one() << n_bits.0;
    let hi = BigUint::one() << n_bits.1;
    find_prime_subgroup_order(order, norms, &lo, &hi, 2_000_000).ok_or(HgError::Exhausted(
        "no prime subgroup order in the requested bit range",
    ))
}

pub(crate) fn plant<G: JacobianGroup>(
    group: &G,
    random: impl Fn(&mut StdRng) -> G::Elem,
    n: &BigUint,
    cofactor: &BigUint,
    rng: &mut StdRng,
) -> Result<(G::Elem, G::Elem, BigUint), HgError> {
    // Strip N from the cofactor: when N² | #Jac (a split Jacobian, such as
    // the Klein quartic's ~ E³), `cofactor·R` would kill the whole N-part.
    // `cof·R` then has order N^j, j ≤ v + 1, and is stepped down to order N.
    // With N ∤ cofactor (v = 0) this is one product and one check, as before.
    let mut cof = cofactor.clone();
    let mut v = 0u32;
    while !n.is_one() && (&cof % n).is_zero() {
        cof /= n;
        v += 1;
    }
    for _ in 0..64 {
        let r = random(rng);
        let mut d1 = group.scalar_mul(&cof, &r);
        if group.is_identity(&d1) {
            continue;
        }
        let mut steps = 0u32;
        loop {
            let nd = group.scalar_mul(n, &d1);
            if group.is_identity(&nd) {
                break;
            }
            steps += 1;
            if steps > v {
                return Err(HgError::BadCurve("N·D₁ ≠ 0: the group order is wrong"));
            }
            d1 = nd;
        }
        let mut k = random_below(rng, n);
        if k.is_zero() {
            k = BigUint::one();
        }
        let d2 = group.scalar_mul(&k, &d1);
        return Ok((d1, d2, k));
    }
    Err(HgError::Exhausted("cofactor multiples were all zero"))
}

/// Smallest usable prime `p ≥ start` with `p ≡ 1 (mod modulus)`.
pub fn prime_one_mod(modulus: u64, start: u64) -> Result<u64, HgError> {
    next_prime_congruent(start.max(3), modulus, 1)
        .ok_or(HgError::Unsupported("no prime ≡ 1 mod modulus below 2^32"))
}

/// Attempts of a Jacobi-sum search, and again after its restart.
const JACOBI_ATTEMPTS: usize = 64;

fn phi(mut n: u32) -> u32 {
    let mut out = n;
    let mut d = 2;
    while d * d <= n {
        if n.is_multiple_of(d) {
            while n.is_multiple_of(d) {
                n /= d;
            }
            out -= out / d;
        }
        d += 1;
    }
    if n > 1 {
        out -= out / n;
    }
    out
}

/// Where a Jacobi-sum search of `y^m = x^n + a` starts again when its first
/// [`JACOBI_ATTEMPTS`] primes gave no subgroup in range. Its Jacobian is
/// isogenous to a product whose largest factor, the new part of the curve
/// itself, has dimension `φ(m)φ(n)/2`. That can be below the genus: the
/// Picard curve `y³ = x⁴ + a` has the elliptic quotient `y³ = u² + a`
/// (`u = x²`) and a surface. Prime factors grow like `p^dim`, so a start
/// sized by the genus can stay below the range (`--n-bits 24,32` on Picard
/// curves found nothing). `None` when the new part has full dimension.
fn jacobi_restart(m: u32, n: u32, genus: u32, n_bits: (u32, u32)) -> Option<u64> {
    let dim = phi(m) * phi(n) / 2;
    (dim > 0 && dim < genus).then(|| 2f64.powf((n_bits.0 as f64 + 2.0) / dim as f64).ceil() as u64)
}

/// Hyperelliptic planted instance of genus `g`: `y² = x^{2g+1} + a` over the
/// smallest prime `p ≥ min_p`, `p ≡ 1 (mod 2(2g+1))`, with `N` of
/// `n_bits.0 ..= n_bits.1` bits.
pub fn hyperelliptic_instance(
    genus: u32,
    min_p: u64,
    n_bits: (u32, u32),
    seed: u64,
) -> Result<Instance<HyperellipticCurve>, HgError> {
    let n_exp = 2 * genus + 1;
    let mut rng = StdRng::seed_from_u64(seed);
    let mut p = prime_one_mod(2 * n_exp as u64, min_p)?;
    let restart = jacobi_restart(2, n_exp, genus, n_bits);
    for attempt in 0..2 * JACOBI_ATTEMPTS {
        if attempt == JACOBI_ATTEMPTS {
            match restart {
                Some(start) if start > p => p = prime_one_mod(2 * n_exp as u64, start)?,
                _ => break,
            }
        }
        let field = Fp::new(p)?;
        let a = 1 + rng.next_u64() % (p - 1);
        let curve = JacobiSumCurve::PowerSum { m: 2, n: n_exp, a };
        curve.validate(p)?;
        let (order, norms) = jacobian_order_with_orbit_norms(&curve, p)?;
        if let Ok((n, cof)) = pick_subgroup(&order, &norms, n_bits) {
            let f = Poly::from_coeffs(curve.rhs_poly(p), &field);
            let group = HyperellipticCurve::new(field, f)?;
            let g2 = genus as usize;
            let (d1, d2, k) = plant(
                &group,
                |r| group.random_element(g2.min(3), r),
                &n,
                &cof,
                &mut rng,
            )?;
            return Ok(Instance {
                group,
                d1,
                d2,
                n,
                jacobian_order: order,
                k,
                p,
                genus,
                description: format!("y^2 = x^{n_exp} + {a} over F_{p}"),
            });
        }
        p = prime_one_mod(2 * n_exp as u64, p + 1)?;
    }
    Err(HgError::Exhausted(
        "no hyperelliptic Jacobi-sum instance with a subgroup in range",
    ))
}

/// Non-hyperelliptic planted instance `y^m = x^n + a` (`m ≥ 3`, `gcd(m,n)=1`).
pub fn superelliptic_power_instance(
    m: u32,
    n_exp: u32,
    min_p: u64,
    n_bits: (u32, u32),
    seed: u64,
) -> Result<Instance<SuperellipticCurve>, HgError> {
    let (c, mut rng) = superelliptic_power_curve(m, n_exp, min_p, n_bits, seed)?;
    let field = Fp::new(c.p)?;
    let curve = JacobiSumCurve::PowerSum {
        m,
        n: n_exp,
        a: c.a,
    };
    let f = Poly::from_coeffs(curve.rhs_poly(c.p), &field);
    let group = SuperellipticCurve::from_squarefree(field, m, f)?;
    let (d1, d2, k) = plant(
        &group,
        |r| group.random_element(2, r),
        &c.n,
        &c.cofactor,
        &mut rng,
    )?;
    Ok(Instance {
        group,
        d1,
        d2,
        n: c.n,
        jacobian_order: c.order,
        k,
        p: c.p,
        genus: c.genus,
        description: format!("y^{m} = x^{n_exp} + {} over F_{}", c.a, c.p),
    })
}

/// The curve `y^m = x^n + a` over `F_p` of [`superelliptic_power_instance`]
/// with its exact order and a prime `N` in range, before anything is
/// planted, and the generator as the instance continues it (the planting
/// draws from it).
pub struct PowerCurve {
    pub p: u64,
    pub a: u64,
    pub genus: u32,
    /// `#Jac(F_p)`.
    pub order: BigUint,
    pub n: BigUint,
    pub cofactor: BigUint,
}

/// The search of [`superelliptic_power_instance`] without the planting:
/// the `n = 2` shape plants on its hyperelliptic model instead.
pub fn superelliptic_power_curve(
    m: u32,
    n_exp: u32,
    min_p: u64,
    n_bits: (u32, u32),
    seed: u64,
) -> Result<(PowerCurve, StdRng), HgError> {
    if m < 3 {
        return Err(HgError::Unsupported(
            "m ≥ 3 for the non-hyperelliptic family",
        ));
    }
    let mut rng = StdRng::seed_from_u64(seed);
    let modulus = m as u64 * n_exp as u64;
    let mut p = prime_one_mod(modulus, min_p)?;
    let restart = jacobi_restart(m, n_exp, (m - 1) * (n_exp - 1) / 2, n_bits);
    for attempt in 0..2 * JACOBI_ATTEMPTS {
        if attempt == JACOBI_ATTEMPTS {
            match restart {
                Some(start) if start > p => p = prime_one_mod(modulus, start)?,
                _ => break,
            }
        }
        let a = 1 + rng.next_u64() % (p - 1);
        let curve = JacobiSumCurve::PowerSum { m, n: n_exp, a };
        curve.validate(p)?;
        let genus = curve.genus()?;
        let (order, norms) = jacobian_order_with_orbit_norms(&curve, p)?;
        if let Ok((n, cofactor)) = pick_subgroup(&order, &norms, n_bits) {
            return Ok((
                PowerCurve {
                    p,
                    a,
                    genus,
                    order,
                    n,
                    cofactor,
                },
                rng,
            ));
        }
        p = prime_one_mod(modulus, p + 1)?;
    }
    Err(HgError::Exhausted(
        "no superelliptic Jacobi-sum instance with a subgroup in range",
    ))
}

/// Attempts of [`three_point_instance`]: 64 consecutive primes, then 64
/// from `2^(lo+5)` with `p` growing by 5% each time (below
/// [`THREE_POINT_MAX_P`]).
const THREE_POINT_ATTEMPTS: usize = 128;
/// Largest prime the three-point search tries (Jacobi sums cost `O(p)`).
const THREE_POINT_MAX_P: u64 = 1 << 32;

/// Non-hyperelliptic planted instance of genus `g` from the three-point
/// family `y^{2g+1} = x (1−x)^b` with `b` chosen coprime as required;
/// rank-`(2g+1)` ideal arithmetic.
pub fn three_point_instance(
    genus: u32,
    min_p: u64,
    n_bits: (u32, u32),
    seed: u64,
) -> Result<Instance<SuperellipticCurve>, HgError> {
    let m = 2 * genus + 1;
    if m < 5 {
        return Err(HgError::Unsupported("genus ≥ 2 for the three-point family"));
    }
    // b with gcd(b, m) = gcd(b+1, m) = 1 and (1, b, −(1+b)) pairwise distinct up to scaling.
    let b = (2..m)
        .find(|&b| {
            gcd(b, m) == 1
                && gcd(b + 1, m) == 1
                && gcd(b - 1, m) == 1
                && gcd(b + 2, m) == 1
                && gcd(2 * b + 1, m) == 1
        })
        .ok_or(HgError::Unsupported("no admissible exponent b for this m"))?;
    let mut rng = StdRng::seed_from_u64(seed);
    let mut p = prime_one_mod(m as u64, min_p)?;
    // 64 consecutive primes, then from p ≥ 2^(lo+5) upward by 5% per
    // attempt: a Jacobian that splits (m = 7, b = 2 is the Klein quartic,
    // isogenous to E³) has no prime factor above #E ≈ p, and #E carries a
    // torsion cofactor (about 28 at m = 7), so a p sized by p^g is too small
    // for N ≥ 2^lo.
    for attempt in 0..THREE_POINT_ATTEMPTS {
        let field = Fp::new(p)?;
        let curve = JacobiSumCurve::ThreePoint { m, a: 1, b };
        curve.validate(p)?;
        let (order, norms) = jacobian_order_with_orbit_norms(&curve, p)?;
        if let Ok((n, cof)) = pick_subgroup(&order, &norms, n_bits) {
            let x = Poly::from_coeffs(vec![0, 1], &field);
            let x_minus_one = Poly::from_coeffs(vec![p - 1, 1], &field);
            let group = SuperellipticCurve::new(field, m, vec![(x, 1), (x_minus_one, b)])?;
            let (d1, d2, k) = plant(&group, |r| group.random_element(1, r), &n, &cof, &mut rng)?;
            return Ok(Instance {
                group,
                d1,
                d2,
                n,
                jacobian_order: order,
                k,
                p,
                genus,
                description: format!("y^{m} = x (1-x)^{b} over F_{p}"),
            });
        }
        let next = match attempt {
            0..63 => p + 1,
            63 => (p + 1).max(1u64 << (n_bits.0 + 5).min(40)),
            _ => p + p / 20 + 1,
        };
        if next >= THREE_POINT_MAX_P {
            break;
        }
        p = prime_one_mod(m as u64, next)?;
    }
    Err(HgError::Exhausted(
        "no three-point instance with a subgroup in range",
    ))
}

fn gcd(mut a: u32, mut b: u32) -> u32 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Convenience: the Mumford divisor type of hyperelliptic instances.
pub type HyperellipticInstance = Instance<HyperellipticCurve>;
/// Convenience: the ideal type of superelliptic instances.
pub type SuperellipticInstance = Instance<SuperellipticCurve>;

#[allow(dead_code)]
fn _types(_: &Divisor, _: &Ideal) {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn jacobi_searches_restart_where_the_new_part_reaches_the_range() {
        assert_eq!((phi(1), phi(4), phi(9), phi(12), phi(13)), (1, 2, 6, 4, 12));
        // Picard y^3 = x^4 + a and y^4 = x^3 + a: a surface and an elliptic
        // curve, primes like p^2.
        assert_eq!(jacobi_restart(3, 4, 3, (24, 32)), Some(8192));
        assert_eq!(jacobi_restart(4, 3, 3, (24, 32)), Some(8192));
        // y^2 = x^7 + a is simple of dimension 3: no restart.
        assert_eq!(jacobi_restart(2, 7, 3, (24, 32)), None);
        // y^2 = x^9 + a (genus 4) has the genus-1 quotient from x^3.
        assert_eq!(jacobi_restart(2, 9, 4, (24, 32)), Some(407));
    }

    #[test]
    fn plants_small_instances_on_both_engines() {
        let inst = hyperelliptic_instance(5, 3, (8, 24), 1).unwrap();
        assert_eq!(inst.genus, 5);
        assert_eq!(inst.group.scalar_mul(&inst.k, &inst.d1), inst.d2);
        assert!(inst
            .group
            .is_identity(&inst.group.scalar_mul(&inst.n, &inst.d1)));
        let inst = superelliptic_power_instance(3, 4, 3, (4, 20), 1).unwrap();
        assert_eq!(inst.genus, 3);
        assert_eq!(inst.group.scalar_mul(&inst.k, &inst.d1), inst.d2);
        let inst = three_point_instance(5, 3, (4, 20), 1).unwrap();
        assert_eq!(inst.genus, 5);
        assert_eq!(inst.group.scalar_mul(&inst.k, &inst.d1), inst.d2);
    }
}
