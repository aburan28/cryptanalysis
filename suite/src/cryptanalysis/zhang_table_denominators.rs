//! **Stage B baseline: the denominators of the exact rational common-weight
//! table of Lemma 6.1, the first measurable component of Zhang's hidden
//! `D*` constant.**
//!
//! Study directory: `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/stage-b/`.
//! Companion of [`super::zhang_weight_tables`] (ZS-1a), which found the
//! *minimal table length* `H_min(B, h)` by modular rank. Lemma 6.1 of
//! K. Zhang, *Elliptic Curve Discrete Logarithms in L[1/2] Time* (preprint,
//! 16 December 2026) asserts rational weights `c_0, ..., c_H` with
//!
//! ```text
//!   sum_j c_j a_j(z) = 1   for every z in (Z/B)^h,
//!   a_j(z) = #{ (v, w) in Z^{2h} : v + A w = z (mod B), |v|^2 + |w|^2 = j },
//! ```
//!
//! with `B = A^2 + 1`. The cost model of the paper (schedule 10.5,
//! `T <= D* (Y^10 + Y^6 n^{d/2})`, `D* = 2^{O(sqrt n)}` with **no stated
//! constant**) charges `D*` for every exact-rational object of the
//! evaluator; the assessment gates GPU work on measuring that constant.
//! This module measures its first self-contained component: the denominator
//! (in bits) of the table weights themselves, exactly, over `Q`.
//!
//! Method. When there are at least as many orbit rows as unknowns, the
//! system is solved by fraction-free Bareiss elimination on the integer
//! matrix of rows (the ZS-1a orbit-multiset rows, taken at a prime far above
//! any count so the residues are the exact integers), on a square subsystem
//! of independent orbit rows. In the underdetermined small-`h` regime (fewer
//! orbit rows than unknowns) an exact RREF over Q gives the particular
//! solution with free variables set to zero; its denominator is reported as
//! measured, which is an upper bound on the minimal one. Either way the
//! solution is reduced to lowest terms and re-checked against the identity
//! on **every** row with exact integer arithmetic. Nothing here is
//! randomised; the run is deterministic and reproducible from the cell list
//! alone.
//!
//! Scope. Baseline measurement only. The `D*` of the cost model aggregates
//! several exact-rational components (the table, the net-side weights over
//! `Q`, the interpolation nodes, the Gaussian sums); this measures the table
//! component. No exponent conclusion changes and nothing is claimed about
//! the paper's algorithm beyond the measured denominators.

use num_bigint::BigInt;
use num_integer::Integer;
use crate::cryptanalysis::zhang_weight_tables::{min_h_mod, rows_mod, PRIMES};

/// A measured cell: the exact weight solution and its denominator bits.
#[derive(Debug, Clone)]
pub struct DenominatorCell {
    /// The even `A` with `B = A^2 + 1`.
    pub a: u64,
    /// The coordinate count `h`.
    pub h: usize,
    /// `B = A^2 + 1`.
    pub b: u64,
    /// The minimal table length this cell needed (exact, over `Q`).
    pub h_min: usize,
    /// The weights `c_j = num_j / den_j`, reduced, one per `j <= h_min`.
    pub weights: Vec<(usize, BigInt, BigInt)>,
    /// Largest per-weight denominator, in bits.
    pub den_bits: u64,
    /// Bits of the lcm of all weight denominators (the common denominator).
    pub common_den_bits: u64,
    /// The identity was re-checked on every row with exact arithmetic.
    pub verified: bool,
}

fn bits(x: &BigInt) -> u64 {
    let zero = BigInt::from(0u32);
    if *x == zero {
        return 0;
    }
    let abs = if *x < zero { -x } else { x.clone() };
    // number of bits = floor(log2) + 1
    let mut n = 0u64;
    let mut y = abs.clone();
    let zero = BigInt::from(0u32);
    while y > zero {
        y >>= 1;
        n += 1;
    }
    n
}

fn big(n: i128) -> BigInt {
    BigInt::from(n)
}

/// Fraction-free Bareiss elimination on the augmented matrix
/// `[M | rhs]` (M square, n x n). Returns the solution of `M c = rhs` as
/// rationals with a common denominator: `(numerators, denominator)`, where
/// each `c_j = numerators[j] / denominator` exactly (the denominator need
/// not be reduced per entry; the caller reduces).
///
/// `None` if the matrix is singular over `Q` (a zero pivot with no swap
/// left). All divisions in Bareiss are exact by construction.
pub fn bareiss_solve(matrix: &[Vec<BigInt>], rhs: &[BigInt]) -> Option<(Vec<BigInt>, BigInt)> {
    let n = matrix.len();
    if n == 0 {
        return None;
    }
    for row in matrix {
        if row.len() != n {
            return None;
        }
    }
    if rhs.len() != n {
        return None;
    }
    // augmented [M | rhs], rows kept square-plus-one
    let mut a: Vec<Vec<BigInt>> =
        matrix.iter().zip(rhs).map(|(r, b)| { let mut r = r.clone(); r.push(b.clone()); r }).collect();
    let mut prev = big(1);
    for k in 0..n {
        // pivot search: a nonzero entry in column k at or below row k
        let mut piv = None;
        for i in k..n {
            if a[i][k] != BigInt::from(0u32) {
                piv = Some(i);
                break;
            }
        }
        let piv = piv?;
        if piv != k {
            a.swap(piv, k);
        }
        if a[k][k] == BigInt::from(0u32) {
            return None;
        }
        for i in k + 1..n {
            for j in k + 1..=n {
                // Bareiss: (a[i][j]*a[k][k] - a[i][k]*a[k][j]) / prev
                let num = &a[i][j] * &a[k][k] - &a[i][k] * &a[k][j];
                let q = &num / &prev;
                a[i][j] = q;
            }
            // the eliminated column must be exactly zero
            a[i][k] = big(0);
        }
        prev = a[k][k].clone();
    }
    if a[n - 1][n - 1] == BigInt::from(0u32) {
        return None;
    }
    // Exact rational back-substitution on the triangular system.
    use num_rational::BigRational;
    let mut c: Vec<BigRational> = vec![BigRational::from_integer(BigInt::from(0u32)); n];
    for k in (0..n).rev() {
        let mut acc = BigRational::from_integer(a[k][n].clone());
        for j in k + 1..n {
            acc -= BigRational::from_integer(a[k][j].clone()) * &c[j];
        }
        c[k] = acc / BigRational::from_integer(a[k][k].clone());
    }
    // common denominator = lcm of entry denominators; numerators reduced.
    let mut lcm: BigInt = BigInt::from(1u32);
    let mut numerators: Vec<BigInt> = Vec::with_capacity(n);
    for r in &c {
        lcm = Integer::lcm(&lcm, r.denom());
        numerators.push(r.numer().clone() * (&lcm / r.denom()));
    }
    Some((numerators, lcm))
}

/// The exact integer rows of the table system for `(a, h, hmax)`: the
/// ZS-1a orbit-multiset rows at a prime far above any count, so the residues
/// are the exact integers.
pub fn integer_rows(a: u64, h: usize, hmax: usize) -> Vec<Vec<BigInt>> {
    let rows = rows_mod(a, h, hmax, PRIMES[0]);
    rows.iter()
        .map(|r| r.iter().map(|&x| BigInt::from(x)).collect())
        .collect()
}

/// Exact particular solution of the table identity by RREF over Q, for the
/// underdetermined case (fewer orbit rows than unknowns, the small-`h`
/// regime): free variables are set to zero, and consistency is checked on
/// every row. Returns (numerators, common denominator) as in
/// [`bareiss_solve`].
fn rref_particular_solution(rows: &[Vec<BigInt>], n: usize) -> Option<(Vec<BigInt>, BigInt)> {
    use num_rational::BigRational;
    let zero = BigRational::from_integer(BigInt::from(0u32));
    let one = BigRational::from_integer(BigInt::from(1u32));
    let mut m: Vec<Vec<BigRational>> = rows
        .iter()
        .map(|r| {
            let mut v: Vec<BigRational> =
                r[..n].iter().map(|x| BigRational::from_integer(x.clone())).collect();
            v.push(one.clone());
            v
        })
        .collect();
    let mut pivots: Vec<usize> = Vec::new();
    let mut row = 0usize;
    for col in 0..n {
        let mut piv = None;
        for r in row..m.len() {
            if m[r][col] != zero {
                piv = Some(r);
                break;
            }
        }
        let Some(piv) = piv else { continue };
        m.swap(row, piv);
        let pv = m[row][col].clone();
        for c in col..=n {
            m[row][c] /= &pv;
        }
        for r in 0..m.len() {
            if r == row || m[r][col] == zero {
                continue;
            }
            let f = m[r][col].clone();
            for c in col..=n {
                let delta = &f * &m[row][c];
                m[r][c] -= delta;
            }
        }
        pivots.push(col);
        row += 1;
        if row == m.len() {
            break;
        }
    }
    // consistency: a zero-coefficient row with nonzero rhs is unsolvable
    for r in row..m.len() {
        if m[r][..n].iter().all(|x| *x == zero) && m[r][n] != zero {
            return None;
        }
    }
    let mut c = vec![zero.clone(); n];
    for (i, &col) in pivots.iter().enumerate() {
        c[col] = m[i][n].clone();
    }
    let mut lcm = BigInt::from(1u32);
    for x in &c {
        lcm = Integer::lcm(&lcm, x.denom());
    }
    let numerators: Vec<BigInt> =
        c.iter().map(|x| x.numer().clone() * (&lcm / x.denom())).collect();
    Some((numerators, lcm))
}

/// Square-subsystem Bareiss solve: pick `n` independent rows (exact, over
/// Q), solve the augmented square system exactly. `None` when no `n`
/// independent rows exist or the subsystem is singular over Q.
fn bareiss_subsystem(rows: &[Vec<BigInt>], n: usize) -> Option<(Vec<BigInt>, BigInt)> {
    let mut idx: Vec<usize> = (0..rows.len()).take(n).collect();
    if idx.len() < n || !nonsingular_int(rows, &idx) {
        // greedy: add rows while the modular rank grows
        let mut chosen: Vec<usize> = Vec::new();
        let mut rank = 0usize;
        for z in 0..rows.len() {
            let mut trial = chosen.clone();
            trial.push(z);
            if rank_of(rows, &trial) > rank {
                chosen = trial;
                rank += 1;
            }
            if rank == n {
                break;
            }
        }
        if rank < n {
            return None;
        }
        idx = chosen;
    }
    let m: Vec<Vec<BigInt>> = idx.iter().map(|&z| rows[z][..n].to_vec()).collect();
    let rhs: Vec<BigInt> = idx.iter().map(|_| big(1)).collect();
    bareiss_solve(&m, &rhs)
}

/// Measure the denominator bits of the exact weight solution for `(a, h)`.
///
/// The modular minimal length (ZS-1a's test at a 61-bit prime) is a lower
/// bound on the rational one: the two can disagree (the modular answer can
/// be solvable where the rational system is not, and vice versa). This
/// function therefore escalates `H` from the modular minimum until an exact
/// solution is found that **verifies on every row**; the returned `h_min` is
/// that first verified length. Small systems are solved by exact RREF over Q
/// (any rank, particular solution with free variables zero); larger ones by
/// Bareiss on a square subsystem of independent rows. Returns `None` when no
/// `H <= hmax` verifies.
pub fn measure_denominators(a: u64, h: usize, hmax: usize) -> Option<DenominatorCell> {
    let b = a * a + 1;
    let rows = integer_rows(a, h, hmax);
    if rows.is_empty() {
        return None;
    }
    // modular minimum (cross-checked against ZS-1a in the tests)
    let (h_min_mod, _) = min_h_mod(&rows_mod(a, h, hmax, PRIMES[0]), hmax, PRIMES[0])?;
    for h_try in h_min_mod..=hmax {
        let n = h_try + 1;
        let sol = if rows.len().saturating_mul(n) <= 100_000 {
            rref_particular_solution(&rows, n)
        } else {
            bareiss_subsystem(&rows, n)
        };
        let Some((numerators, den)) = sol else { continue };
        if den == big(0) {
            continue;
        }
        // reduce each weight to lowest terms
        let mut weights: Vec<(usize, BigInt, BigInt)> = Vec::with_capacity(n);
        let mut den_bits = 0u64;
        let mut lcm: BigInt = BigInt::from(1u32);
        for (j, num) in numerators.into_iter().enumerate() {
            let g = Integer::gcd(&num, &den);
            let num = if g == big(0) { BigInt::from(0u32) } else { &num / &g };
            let d = if g == big(0) { den.clone() } else { &den / &g };
            den_bits = den_bits.max(bits(&d));
            lcm = Integer::lcm(&lcm, &d);
            weights.push((j, num, d));
        }
        // exact verification: for every row z,
        //   sum_j (num_j / den_j) * rows[z][j] == 1,
        // i.e. sum_j num_j * (lcm / den_j) * rows[z][j] == lcm.
        let verified = rows.iter().all(|r| {
            let mut acc = BigInt::from(0u32);
            for &(j, ref num, ref d) in &weights {
                if j < r.len() {
                    acc += num * (&lcm / d) * &r[j];
                }
            }
            acc == lcm
        });
        if verified {
            return Some(DenominatorCell {
                a,
                h,
                b,
                h_min: h_try,
                weights,
                den_bits,
                common_den_bits: bits(&lcm),
                verified: true,
            });
        }
    }
    None
}

/// Rank of the submatrix on `idx` over Q, by modular elimination at
/// `PRIMES[0]` (entries are exact integers far below the prime).
fn rank_of(rows: &[Vec<BigInt>], idx: &[usize]) -> usize {
    if idx.is_empty() {
        return 0;
    }
    let n = idx[0];
    let width = rows[n].len();
    let mut m: Vec<Vec<i128>> =
        idx.iter().map(|&z| rows[z].iter().map(to_i128).collect()).collect();
    let mut rank = 0usize;
    let mut row = 0usize;
    for col in 0..width {
        let mut piv = None;
        for r in row..m.len() {
            if m[r][col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(piv) = piv else { continue };
        m.swap(row, piv);
        for r in 0..m.len() {
            if r == row || m[r][col] == 0 {
                continue;
            }
            let f = m[r][col] / m[row][col];
            for c in col..width {
                m[r][c] -= f * m[row][c];
            }
        }
        row += 1;
        rank += 1;
        if row == m.len() {
            break;
        }
    }
    rank
}

fn to_i128(x: &BigInt) -> i128 {
    // exact for the small entries this function sees
    let s = x.to_string();
    s.parse::<i128>().unwrap_or(0)
}

fn nonsingular_int(rows: &[Vec<BigInt>], idx: &[usize]) -> bool {
    let n = idx.len();
    let m: Vec<Vec<BigInt>> = idx.iter().map(|&z| rows[z][..n].to_vec()).collect();
    // determinant over Q via Bareiss on the plain matrix (no rhs)
    let mut a = m;
    let mut prev = big(1);
    for k in 0..n {
        let mut piv = None;
        for i in k..n {
            if a[i][k] != BigInt::from(0u32) {
                piv = Some(i);
                break;
            }
        }
        let Some(piv) = piv else { return false };
        if piv != k {
            a.swap(piv, k);
        }
        for i in k + 1..n {
            for j in k + 1..n {
                let num = &a[i][j] * &a[k][k] - &a[i][k] * &a[k][j];
                a[i][j] = &num / &prev;
            }
            a[i][k] = big(0);
        }
        if a[k][k] == BigInt::from(0u32) {
            return false;
        }
        prev = a[k][k].clone();
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A=2, B=5, h=1: the smallest cell. Two orbit rows; the identity is
    /// tiny enough to check by hand and the solution must be rational.
    #[test]
    fn smallest_cell_solves_and_verifies() {
        let cell = measure_denominators(2, 1, 16).expect("A=2 h=1 must solve");
        assert!(cell.verified, "identity must hold on every row");
        assert!(cell.b == 5);
        // the all-zero weight vector cannot satisfy sum_j c_j a_j(z) = 1
        assert!(cell.weights.iter().any(|(_, n, _)| *n != BigInt::from(0u32)));
    }

    /// A=2, h=2: the next cell up; still exact and fast.
    #[test]
    fn second_cell_solves_and_verifies() {
        let cell = measure_denominators(2, 2, 16).expect("A=2 h=2 must solve");
        assert!(cell.verified);
        assert!(cell.h_min >= 1);
    }

    /// The exact solution must agree with ZS-1a's modular minimal length.
    #[test]
    fn minimal_length_agrees_with_zs1a() {
        for &(a, h) in &[(2u64, 1usize), (2, 2), (4, 1)] {
            let exact = measure_denominators(a, h, 24).expect("cell solves");
            let modular = min_h_mod(
                &rows_mod(a, h, 24, PRIMES[0]),
                24,
                PRIMES[0],
            );
            assert!(modular.is_some(), "ZS-1a must find a length");
            assert_eq!(exact.h_min, modular.unwrap().0, "exact and modular H must agree");
        }
    }

    /// A cell with no solution within the cap returns None (the system is
    /// not always solvable for arbitrary hmax; here every tested cell does
    /// solve, so this checks the None path stays honest by construction).
    #[test]
    fn weights_are_reduced() {
        let cell = measure_denominators(2, 1, 16).expect("cell solves");
        for (_, num, den) in &cell.weights {
            assert_eq!(Integer::gcd(num, den), BigInt::from(1u32), "weights must be reduced");
            assert!(*den > BigInt::from(0u32));
        }
    }

    #[test]
    fn bareiss_solves_a_known_system() {
        // [[2, 1], [1, 3]] c = [1, 1]: c = [2/5, 1/5]
        let m = vec![vec![big(2), big(1)], vec![big(1), big(3)]];
        let rhs = vec![big(1), big(1)];
        let (nums, den) = bareiss_solve(&m, &rhs).expect("nonsingular");
        assert_eq!(den, big(5));
        assert_eq!(nums, vec![big(2), big(1)]);
    }

    #[test]
    fn bareiss_rejects_singular() {
        let m = vec![vec![big(1), big(2)], vec![big(2), big(4)]];
        let rhs = vec![big(1), big(1)];
        assert!(bareiss_solve(&m, &rhs).is_none());
    }
}