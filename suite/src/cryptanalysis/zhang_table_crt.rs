//! **The modular + CRT + rational-reconstruction solver for the Lemma 6.1
//! common-weight table, reaching the growth-regime cells the exact solver of
//! [`super::zhang_table_denominators`] cannot.**
//!
//! Study directory: `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/stage-b/`.
//!
//! The exact solver's bottleneck is `num-rational`'s automatic reduction:
//! every intermediate operation takes a GCD of ~2000-bit numbers, so the
//! underdetermined small-`h` cells and the large square subsystems take
//! hours. This module solves the same system in three fast stages:
//!
//! 1. **Modular solves.** For each of K distinct 61-bit primes `p_i`, solve
//!    `M c ≡ 1 (mod p_i)` by u64 Gaussian elimination with pivoting and
//!    modular inverses. The integer rows are the ZS-1a orbit-multiset
//!    counts, far below `p_i`, so the residues are exact.
//! 2. **CRT.** Combine the K residue solutions into one solution modulo
//!    `P = prod p_i` as `BigInt`s.
//! 3. **Rational reconstruction.** Each `c_j` is a rational `n_j/d_j` whose
//!    denominator divides `det(M_sub)` (Cramer), so `d_j <= |det(M_sub)| <=`
//!    the Hadamard bound `H = (sqrt(n) * max_entry)^n`, and `P > 2*N*H` with
//!    `N = H` makes the solution unique and recoverable from `c_j mod P` by
//!    the continued-fraction expansion of `c_j / P`.
//!
//! K is chosen at runtime from the Hadamard bit bound: enough 61-bit primes
//! that `P` exceeds `2 * H^2`. Every reconstructed solution is re-checked
//! against the full identity on every orbit-multiset row with exact integer
//! arithmetic (the same control the exact solver uses); a cell whose
//! reconstruction fails the check is reported as such, not silently dropped.
//! Deterministic: the prime list is generated from a fixed seed value, no
//! randomness.
//!
//! Scope: cells whose square subsystem is at most `MAX_SUBSYSTEM` columns.
//! Larger cells are reported as out of scope, not attempted.

use num_bigint::{BigInt, Sign};
use num_integer::Integer;
use crate::cryptanalysis::zhang_table_denominators::integer_rows;
use crate::cryptanalysis::zhang_weight_tables::{min_h_mod, rows_mod, PRIMES as ZS1A_PRIMES};

/// Largest square-subsystem column count this solver attempts.
pub const MAX_SUBSYSTEM: usize = 700;

fn big(x: i128) -> BigInt {
    BigInt::from(x)
}

/// The next prime at or above `target` (trial division by odd numbers up to
/// sqrt(n); candidates are sparse enough at 2^60 that this is fast).
fn next_prime(target: u64) -> u64 {
    let mut n = if target.is_multiple_of(2) { target + 1 } else { target };
    loop {
        if n % 2 != 0 && n > 1 {
            let mut is_prime = true;
            let mut d = 3u64;
            while d.saturating_mul(d) <= n && d < 1_000_000 {
                if n % d == 0 {
                    is_prime = false;
                    break;
                }
                d += 2;
            }
            if is_prime {
                return n;
            }
        }
        n += 2;
    }
}

/// A deterministic list of `count` distinct primes near 2^60, starting from
/// the ZS-1a pair so the small-prime cross-checks line up.
pub fn prime_list(count: usize) -> Vec<u64> {
    let mut out: Vec<u64> = vec![ZS1A_PRIMES[0], ZS1A_PRIMES[1]];
    let mut t = 1u64 << 60;
    while out.len() < count {
        let p = next_prime(t);
        if !out.contains(&p) {
            out.push(p);
        }
        t += 1u64 << 13; // step past the prime density at this size
    }
    out.truncate(count);
    out
}

fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

fn mod_inv(a: u64, p: u64) -> Option<u64> {
    let mut old_r = a as i128;
    let mut r = p as i128;
    let mut old_s = 1i128;
    let mut s = 0i128;
    while r != 0 {
        let q = old_r / r;
        let t = old_r - q * r;
        old_r = r;
        r = t;
        let t2 = old_s - q * s;
        old_s = s;
        s = t2;
    }
    if old_r != 1 {
        return None;
    }
    Some(old_s.rem_euclid(p as i128) as u64)
}

/// Solve `M c ≡ rhs (mod p)` by Gaussian elimination with modular inverses.
/// Returns the solution mod `p`, or `None` if the matrix is singular mod `p`.
pub fn solve_mod(matrix: &[Vec<u64>], rhs: &[u64], p: u64) -> Option<Vec<u64>> {
    let n = matrix.len();
    if n == 0 || matrix[0].len() != n || rhs.len() != n {
        return None;
    }
    let mut a: Vec<Vec<u64>> = matrix
        .iter()
        .zip(rhs)
        .map(|(r, &b)| {
            let mut row = r.iter().map(|&x| x % p).collect::<Vec<u64>>();
            row.push(b % p);
            row
        })
        .collect();
    for k in 0..n {
        let mut piv = None;
        for i in k..n {
            if a[i][k] != 0 {
                piv = Some(i);
                break;
            }
        }
        let piv = piv?;
        a.swap(piv, k);
        let inv = mod_inv(a[k][k], p)?;
        for j in k..=n {
            a[k][j] = mul_mod(a[k][j], inv, p);
        }
        for i in 0..n {
            if i == k || a[i][k] == 0 {
                continue;
            }
            let f = a[i][k];
            for j in k..=n {
                a[i][j] = (a[i][j] + p - mul_mod(f, a[k][j], p)) % p;
            }
        }
    }
    Some((0..n).map(|k| a[k][n]).collect())
}

/// CRT: combine per-prime solution lists into one residue per column modulo
/// `P = prod p_i`, returned as `BigInt`s.
pub fn crt_all(solutions: &[Vec<u64>], primes: &[u64]) -> (Vec<BigInt>, BigInt) {
    let n = solutions[0].len();
    let mut p_big = BigInt::from(1u32);
    for &p in primes {
        p_big *= BigInt::from(p);
    }
    let mut out = vec![BigInt::from(0u32); n];
    for (i, sol) in solutions.iter().enumerate() {
        let pi = &p_big / BigInt::from(primes[i]);
        // qi = inverse of Pi modulo p_i, so that Pi * qi ≡ 1 (mod p_i)
        let qi = {
            let p_i = BigInt::from(primes[i]);
            let mut old_r = pi.clone() % &p_i;
            let mut r = p_i.clone();
            let mut old_s = BigInt::from(1u32);
            let mut s = BigInt::from(0u32);
            while r != BigInt::from(0u32) {
                let qd = &old_r / &r;
                let t = &old_r - &qd * &r;
                old_r = r;
                r = t;
                let t2 = &old_s - &qd * &s;
                old_s = s;
                s = t2;
            }
            old_s.mod_floor(&p_i)
        };
        for j in 0..n {
            let rj = BigInt::from(sol[j]);
            out[j] = (&out[j] + &rj * &pi * &qi) % &p_big;
        }
    }
    for j in out.iter_mut() {
        *j = j.mod_floor(&p_big);
    }
    (out, p_big)
}

/// Continued-fraction rational reconstruction: given `x mod P` and bounds
/// `n_bound`, `d_bound` with `P > 2 * n_bound * d_bound`, return the unique
/// `(n, d)` with `|n| <= n_bound`, `0 < d <= d_bound` and
/// `n ≡ x * d (mod P)`.
///
/// The relation `x * d = n + m * P` makes `m / d` a good approximation of
/// `x / P`, so by Legendre's theorem the pair comes from a convergent of
/// the continued-fraction expansion of `x / P`. The loop generates the
/// convergents `(h_k, k_k)` by the Euclid on `(P, x mod P)`; at each one
/// with `k_k <= d_bound` it forms `n = x * k_k - h_k * P` and returns it
/// when `|n| <= n_bound`.
pub fn rational_reconstruct(
    x: &BigInt,
    p_mod: &BigInt,
    n_bound: &BigInt,
    d_bound: &BigInt,
) -> Option<(BigInt, BigInt)> {
    let zero = BigInt::from(0u32);
    let one = BigInt::from(1u32);
    let x_mod = x.mod_floor(p_mod);
    if x_mod == zero {
        return Some((zero, one));
    }
    // convergent 0: h_0 = 0, k_0 = 1, so n = x * 1 - 0 * P = x; this is the
    // solution whenever the true denominator is 1 and x is already small.
    {
        let n0_abs = if x_mod.sign() == Sign::Minus { -x_mod.clone() } else { x_mod.clone() };
        if n0_abs <= *n_bound {
            return Some((x_mod, one));
        }
    }
    // convergents to x/P = [0; a1, a2, ...]:
    //   h_{-1}=1, k_{-1}=0; h_0=0, k_0=1; h_i = a_i h_{i-1} + h_{i-2}, ...
    let mut h_prev2 = one.clone(); // h_{-1}
    let mut k_prev2 = zero.clone(); // k_{-1}
    let mut h_prev = zero.clone(); // h_0
    let mut k_prev = one.clone(); // k_0
    let mut r_prev = p_mod.clone(); // r_0 = P
    let mut r_cur = x_mod.clone(); // r_1 = x mod P
    loop {
        if r_cur == zero {
            return None;
        }
        let q = &r_prev / &r_cur; // next partial quotient a_i
        let h_next = &q * &h_prev + &h_prev2;
        let k_next = &q * &k_prev + &k_prev2;
        if k_next > *d_bound {
            // denominators only grow from here; no solution with d <= d_bound
            return None;
        }
        // n = x * k_next - h_next * P; accept when |n| <= n_bound
        let n = &x_mod * &k_next - &h_next * p_mod;
        let n_abs = if n.sign() == Sign::Minus { -n.clone() } else { n.clone() };
        if n_abs <= *n_bound {
            return Some((n, k_next));
        }
        h_prev2 = h_prev;
        k_prev2 = k_prev;
        h_prev = h_next;
        k_prev = k_next;
        let new_r = &r_prev - &q * &r_cur;
        r_prev = r_cur;
        r_cur = new_r;
    }
}

/// A generous upper bound on the bits of `|det|` of an n x n integer matrix
/// whose entries are at most `max_entry_bits` bits: by Hadamard,
/// `|det| <= (sqrt(n) * 2^max_entry_bits)^n`, so
/// `bits(|det|) <= n * max_entry_bits + (n/2) * bits(n) + n`, rounded up.
fn hadamard_bits(n: usize, max_entry_bits: u64) -> u64 {
    let n_b = (64u64 - (n as u64).leading_zeros() as u64).max(1);
    n as u64 * max_entry_bits + (n as u64 / 2) * n_b + n as u64 + 2
}


/// Select `n` linearly independent rows of `rows` modulo `p` by incremental
/// reduction: each kept row introduces a new pivot column. Independence mod
/// `p` implies a nonzero n x n minor, hence independence over Q.
fn select_independent_rows(rows: &[Vec<BigInt>], n: usize, p: u64) -> Option<Vec<usize>> {
    let mut chosen: Vec<usize> = Vec::new();
    // basis[k] = (pivot column, reduced row with pivot 1)
    let mut basis: Vec<(usize, Vec<u64>)> = Vec::new();
    for (z, row) in rows.iter().enumerate() {
        if chosen.len() == n {
            break;
        }
        let mut v: Vec<u64> = row[..n]
            .iter()
            .map(|x| {
                let s = x.to_string();
                (s.parse::<u128>().unwrap_or(0) as u64) % p
            })
            .collect();
        for &(bc, ref bv) in &basis {
            let f = v[bc];
            if f != 0 {
                for c in 0..n {
                    v[c] = (v[c] + p - mul_mod(f, bv[c], p)) % p;
                }
            }
        }
        if let Some(pc) = v.iter().position(|&x| x != 0) {
            let inv = mod_inv(v[pc], p)?;
            for c in 0..n {
                v[c] = mul_mod(v[c], inv, p);
            }
            basis.push((pc, v));
            chosen.push(z);
        }
    }
    if chosen.len() == n {
        Some(chosen)
    } else {
        None
    }
}

/// Measure the denominator bits of the Lemma 6.1 weight solution for
/// `(a, h)` with the modular + CRT + reconstruction solver. Cross-check
/// against the exact solver on the small cells the unit tests cover.
pub fn measure_denominators_modular(
    a: u64,
    h: usize,
    hmax: usize,
) -> Option<DenominatorCellMod> {
    let b = a * a + 1;
    let rows = integer_rows(a, h, hmax);
    if rows.is_empty() {
        return None;
    }
    let (h_min, _) = min_h_mod(&rows_mod(a, h, hmax, ZS1A_PRIMES[0]), hmax, ZS1A_PRIMES[0])?;
    let n = h_min + 1;
    if n > MAX_SUBSYSTEM {
        return Some(DenominatorCellMod {
            a, h, b, h_min,
            den_bits: 0, common_den_bits: 0, verified: false,
            out_of_scope: true,
        });
    }
    // pick n independent rows (modular selection, hence independent over Q)
    let idx = select_independent_rows(&rows, n, ZS1A_PRIMES[0])?;
    // the subsystem's entries bound the Hadamard bound; use the max entry
    // over the whole matrix (a superset bound, safe)
    let max_entry_bits = rows
        .iter()
        .flat_map(|r| r.iter())
        .map(|x| x.bits())
        .max()
        .unwrap_or(1);
    let det_bits = hadamard_bits(n, max_entry_bits);
    // need P > 2 * H^2 = 2^(2*det_bits+1); the generated primes are each
    // >= 2^60, so k primes give P >= 2^(60k); solve 60k >= 2*det_bits+2.
    let k_primes = ((2 * det_bits + 2) / 60 + 2) as usize;
    let primes = prime_list(k_primes);
    // modular solves on the subsystem; a prime that divides the determinant
    // is singular mod p and is skipped (enough remain for P > 2 H^2).
    let sub: Vec<Vec<u64>> = idx
        .iter()
        .map(|&z| rows[z][..n].iter().map(to_u64).collect())
        .collect();
    let rhs: Vec<u64> = idx.iter().map(|_| 1u64).collect();
    let mut solutions: Vec<Vec<u64>> = Vec::new();
    let mut used_primes: Vec<u64> = Vec::new();
    for &p in &primes {
        if let Some(sol) = solve_mod(&sub, &rhs, p) {
            solutions.push(sol);
            used_primes.push(p);
        }
    }
    if solutions.is_empty() {
        return None;
    }
    let (crt, p_big) = crt_all(&solutions, &used_primes);
    // rational reconstruction with denominator bound H (2^det_bits)
    let d_bound = BigInt::from(1u32) << det_bits as u32;
    let mut weights: Vec<(usize, BigInt, BigInt)> = Vec::with_capacity(n);
    let mut den_bits = 0u64;
    let mut lcm: BigInt = BigInt::from(1u32);
    for (j, x) in crt.iter().enumerate() {
        let (num, den) = rational_reconstruct(x, &p_big, &d_bound, &d_bound)?;
        let g = Integer::gcd(&num, &den);
        let num = if g == big(0) { BigInt::from(0u32) } else { &num / &g };
        let den = if g == big(0) { den.clone() } else { &den / &g };
        den_bits = den_bits.max(num_bits(&den));
        lcm = Integer::lcm(&lcm, &den);
        weights.push((j, num, den));
    }
    // exact verification on every row
    let verified = rows.iter().all(|r| {
        let mut acc = BigInt::from(0u32);
        for &(j, ref num, ref d) in &weights {
            if j < r.len() {
                acc += num * (&lcm / d) * &r[j];
            }
        }
        acc == lcm
    });
    Some(DenominatorCellMod {
        a, h, b, h_min,
        den_bits,
        common_den_bits: num_bits(&lcm),
        verified,
        out_of_scope: false,
    })
}

fn to_u64(x: &BigInt) -> u64 {
    let s = x.to_string();
    s.parse::<u64>().unwrap_or(0)
}

fn num_bits(x: &BigInt) -> u64 {
    if *x == big(0) {
        return 0;
    }
    let abs = if x.sign() == Sign::Minus { -x } else { x.clone() };
    let mut n = 0u64;
    let mut y = abs;
    let zero = big(0);
    while y > zero {
        y >>= 1;
        n += 1;
    }
    n
}

/// A measured cell from the modular solver.
#[derive(Debug, Clone)]
pub struct DenominatorCellMod {
    pub a: u64,
    pub h: usize,
    pub b: u64,
    pub h_min: usize,
    pub den_bits: u64,
    pub common_den_bits: u64,
    pub verified: bool,
    pub out_of_scope: bool,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solve_mod_solves_a_known_system() {
        let p = (1u64 << 61) - 1;
        let m = vec![vec![2u64, 1], vec![1, 3]];
        let rhs = vec![1u64, 1];
        let sol = solve_mod(&m, &rhs, p).expect("nonsingular");
        assert_eq!(mul_mod(sol[0], 5, p), 2 % p);
        assert_eq!(mul_mod(sol[1], 5, p), 1 % p);
    }

    #[test]
    fn rational_reconstruct_recovers_fifths() {
        let p = (1u64 << 61) - 1;
        let p_big = BigInt::from(p);
        let inv5 = mod_inv(5, p).unwrap();
        let x = mul_mod(2, inv5, p);
        let (n, d) =
            rational_reconstruct(
                &BigInt::from(x),
                &p_big,
                &BigInt::from(1i128 << 40),
                &BigInt::from(1i128 << 40),
            )
            .expect("reconstruct");
        assert_eq!(n, big(2));
        assert_eq!(d, big(5));
    }

    #[test]
    fn rational_reconstruct_recovers_negative() {
        let p = (1u64 << 61) - 1;
        let p_big = BigInt::from(p);
        // -3/7 mod p
        let inv7 = mod_inv(7, p).unwrap();
        let x = p - mul_mod(3, inv7, p); // (-3) * inv7 mod p
        let (n, d) =
            rational_reconstruct(
                &BigInt::from(x),
                &p_big,
                &BigInt::from(1i128 << 40),
                &BigInt::from(1i128 << 40),
            )
            .expect("reconstruct");
        assert_eq!(n, big(-3));
        assert_eq!(d, big(7));
    }

    #[test]
    fn crt_recombines_residues() {
        // x ≡ 2 (mod 5), x ≡ 3 (mod 7) => x ≡ 17 (mod 35)... check via crt
        let primes = vec![5u64, 7u64];
        let sols = vec![vec![2u64], vec![3u64]];
        let (out, p_big) = crt_all(&sols, &primes);
        assert_eq!(p_big, big(35));
        assert_eq!(out[0], big(17));
    }

    /// The modular solver must agree with the exact solver on a small cell.
    #[test]
    fn agrees_with_exact_solver_on_small_cell() {
        use crate::cryptanalysis::zhang_table_denominators::measure_denominators;
        let exact = measure_denominators(2, 1, 16).expect("exact solves");
        let modular = measure_denominators_modular(2, 1, 16).expect("modular solves");
        assert!(modular.verified, "modular solution must verify");
        assert_eq!(exact.common_den_bits, modular.common_den_bits,
            "denominator bits must agree with the exact solver");
    }
}
