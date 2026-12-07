//! Exact `#Jac(F_p)` for the Jacobi-sum families of [`super::jacobi`] at
//! large primes (`p` up to `2^256` and beyond), where the `O(p)` character
//! sums of [`super::jacobi::jacobian_order`] cannot run.
//!
//! The Frobenius eigenvalues are the Jacobi sums of [`super::jacobi`]
//! (`α = −χ(a) ψ(−a) J(ψ, χ)` for `y^m = x^n + a`, `α = −J(χ^a, χ^b)` for
//! `y^m = x^a (1 − x)^b`). Instead of summing characters, every Jacobi sum
//! is recovered from its ideal (Stickelberger) as a short vector of a
//! lattice, and its root-of-unity ambiguity is removed by congruences.
//!
//! ## Characters
//!
//! Fix a primitive `L`-th root of unity `r` mod `p` (`L` =
//! [`JacobiSumCurve::required_modulus`]). The character is the `L`-th
//! power-residue symbol of the prime `P = (p, ζ_L − r)` of `Z[ζ_L]`:
//! `ω(x) = ζ_L^k` where `x^{(p−1)/L} ≡ r^k (mod p)`. For a level `M | L`
//! the character `ω_M = ω^{L/M}` takes values `ζ_M^k` with
//! `x^{(p−1)/M} ≡ r_M^k`, `r_M = r^{L/M}`. Changing `r` replaces `ω` by
//! another generator `ω^u`, which permutes the eigenvalue index set (it is
//! stable under `(Z/L)^*`), so the order does not depend on `r` (tested).
//!
//! ## Stickelberger (convention checked numerically, see the tests)
//!
//! For `c1, c2 ∈ Z/M` with `c1, c2, c1 + c2 ≢ 0` and `gcd(c1, c2, M) = 1`:
//!
//! `(J(ω_M^{c1}, ω_M^{c2})) = ∏_{t ∈ T} (p, ζ_M − r_M^t)`,
//! `T = {t ∈ (Z/M)^* : (t·c1 mod M) + (t·c2 mod M) < M}`,
//!
//! i.e. `J(ζ_M ↦ r_M^t) ≡ 0 (mod p)` exactly for `t ∈ T` (`|T| = φ(M)/2`).
//! Reason: `ω_M^c(x) ≡ x^{c(p−1)/M}` modulo `(p, ζ_M − r_M)`, so
//! `J ≡ Σ_x x^{A}(1 − x)^{B}` with `A + B < p − 1` exactly when
//! `c1 + c2 < M`, and that sum vanishes mod `p`; then apply `σ_t`.
//!
//! ## Lattice
//!
//! The ideal is `I = (p, h(ζ_M))`, `h = ∏_{t∈T} (x − r_M^t) mod p`, with
//! the triangular `Z`-basis `{p·x^i, x^i·h(x)}_{i < φ(M)/2}` in the power
//! basis. It is reduced by an exact integral LLL (Cohen, Algorithm 2.6.7)
//! under the trace form `⟨x, y⟩ = Tr(x ȳ)`, whose Gram matrix in the power
//! basis is the Ramanujan sum `c_M(i − j)`. (A floating-point LLL in the
//! style of Nguyen–Stehlé's L², on the exact basis and Gram matrix, runs
//! first; the exact integral LLL is the fallback.) For `x ∈ I`, AM–GM gives
//! `Tr(x x̄) ≥ φ(M)·N(x)^{2/φ(M)} ≥ φ(M)·p`, with equality exactly for the
//! generators of trace norm `φ(M)·p`, i.e. `ε·J` with `ε` a root of unity.
//! LLL usually returns such a vector as a basis vector; otherwise a
//! Fincke–Pohst enumeration on the reduced basis finds it. The result is
//! checked exactly (`x·x̄ = p`).
//!
//! ## Root of unity
//!
//! The `|μ(Q(ζ_M))|` choices of `ε` are filtered by two congruences
//! (both proved below or classical, and checked numerically):
//!
//! - (R1) for each prime `ℓ | M`, `M = ℓ^e·M'` with `ℓ ∤ M'`:
//!   `J(χ1, χ2) ≡ J*(χ1', χ2')` modulo every prime of `Z[ζ_M]` above `ℓ`,
//!   where `χ'` is the prime-to-`ℓ` part of `χ` and
//!   `J*(χ1', χ2') = Σ_{t ∉ {0, 1}} χ1'(t) χ2'(1 − t)` (`p − 2` if both
//!   are trivial, `−1` if exactly one is, `−χ1'(−1)` if they are inverse,
//!   else a Jacobi sum of level `M'`, computed recursively). Proof:
//!   roots of unity of `ℓ`-power order are `≡ 1` modulo every prime above
//!   `ℓ`, and the sum runs over `t ∉ {0, 1}` in both cases. Since `J` is
//!   prime to `ℓ`, (R1) fixes `ε` up to its `ℓ`-power part.
//! - (R2) for `M = ℓ^e` with `ℓ` odd: `J ≡ −1 (mod (1 − ζ_M)^2)`
//!   (classical; holds even mod `(1 − ζ_M)^3` for `M ≥ 5` in the tests).
//!
//! When two or more primes divide `M` and every sub-sum `J*` is pinned,
//! (R1) pins `ε` uniquely. For characters of coprime orders the sub-sums
//! are again of that kind or constants, so every orbit of the `PowerSum`
//! family (`ψ^n = χ^m = 1`, `gcd(m, n) = 1`, both nontrivial) is pinned
//! and every `PowerSum` curve gets exactly one candidate. For `ThreePoint`
//! with `m = ℓ` prime, (R2) pins `ε`. Not pinned: levels `M = ℓ^e`,
//! `e ≥ 2` (`ℓ^{e−1}` choices remain, e.g. 3 for `m = 9`), levels `2^e`
//! (quartic sums: 4 choices), and levels whose sub-sums are of those kinds;
//! all remaining choices are returned. [`candidate_orders_all_units`] skips
//! the congruences and returns all `|μ|`-fold choices per orbit, as a
//! fallback for callers that test candidates by scalar multiplication.
//!
//! The order is the product over the Galois orbits of the eigenvalue
//! index set of `N_{Q(ζ_M)/Q}(1 − α)`, computed exactly in `Z[x]/Φ_M`.
//!
//! Everything here is `[pcc:unverified]`: the outputs are candidates that
//! the caller confirms (for example `N·D = 0` on random classes).

use super::jacobi::{is_probable_prime_big, JacobiSumCurve};
use super::HgError;
use num_bigint::{BigInt, BigUint, Sign};
use num_integer::Integer;
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::collections::{BTreeSet, HashMap};

/// Largest `φ(M)` (lattice dimension) accepted.
const MAX_PHI: u64 = 96;
/// Largest number of candidate orders formed from the per-orbit sets.
const MAX_CANDIDATES: usize = 1 << 20;
/// Node budget of the Fincke–Pohst fallback.
const ENUM_BUDGET: u64 = 50_000_000;

/// An element of `Z[Z/M]` (index = exponent of `ζ_M`), standing for its
/// image in `Z[ζ_M]`.
type Gr = Vec<BigInt>;

// ---------------------------------------------------------------- integers

fn factor_small(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut q = 2u64;
    while q * q <= n {
        if n.is_multiple_of(q) {
            let mut e = 0;
            while n.is_multiple_of(q) {
                n /= q;
                e += 1;
            }
            out.push((q, e));
        }
        q += 1;
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

fn euler_phi(m: u64) -> u64 {
    factor_small(m)
        .iter()
        .fold(m, |acc, &(q, _)| acc / q * (q - 1))
}

fn mobius(n: u64) -> i64 {
    let f = factor_small(n);
    if f.iter().any(|&(_, e)| e > 1) {
        0
    } else if f.len().is_multiple_of(2) {
        1
    } else {
        -1
    }
}

/// `(Z/m)^*` as residues in `[1, m)` (`m ≥ 2`), starting with `1`.
fn units(m: u64) -> Vec<u64> {
    (1..m).filter(|&t| t.gcd(&m) == 1).collect()
}

/// Ramanujan sum `c_m(k) = Tr_{Q(ζ_m)/Q}(ζ_m^k)`.
fn ramanujan_sum(m: u64, k: i64) -> i64 {
    let k = k.rem_euclid(m as i64) as u64;
    let g = if k == 0 { m } else { k.gcd(&m) };
    mobius(m / g) * (euler_phi(m) / euler_phi(m / g)) as i64
}

/// `Φ_m` as ascending integer coefficients, from
/// `Φ_m = ∏_{d | m} (x^d − 1)^{μ(m/d)}`.
fn cyclotomic(m: u64) -> Vec<i64> {
    let mut num: Vec<i128> = vec![1];
    let mut den = Vec::new();
    for d in 1..=m {
        if m.is_multiple_of(d) {
            match mobius(m / d) {
                1 => {
                    let d = d as usize;
                    let mut out = vec![0i128; num.len() + d];
                    for (k, &c) in num.iter().enumerate() {
                        out[k + d] += c;
                        out[k] -= c;
                    }
                    num = out;
                }
                -1 => den.push(d as usize),
                _ => {}
            }
        }
    }
    for d in den {
        // q·(x^d − 1) = num, solved from the top: q[i] = num[i + d] + q[i + d].
        let qlen = num.len() - d;
        let mut q = vec![0i128; qlen];
        for i in (0..qlen).rev() {
            q[i] = num[i + d] + if i + d < qlen { q[i + d] } else { 0 };
        }
        debug_assert!((0..d).all(|k| num[k] == -q[k]));
        num = q;
    }
    num.into_iter().map(|c| c as i64).collect()
}

// -------------------------------------------------------------- group ring

/// `ζ^k · a`.
fn gr_shift(a: &[BigInt], k: u64) -> Gr {
    let m = a.len();
    let k = k as usize % m;
    (0..m).map(|e| a[(e + m - k) % m].clone()).collect()
}

/// `σ_t(a)`: `ζ ↦ ζ^t`.
fn gr_sigma(a: &[BigInt], t: u64) -> Gr {
    let m = a.len();
    let mut out = vec![BigInt::zero(); m];
    for (e, c) in a.iter().enumerate() {
        if !c.is_zero() {
            out[(e * t as usize) % m] += c;
        }
    }
    out
}

/// Complex conjugation `ζ ↦ ζ^{−1}`.
fn gr_conj(a: &[BigInt]) -> Gr {
    let m = a.len();
    (0..m).map(|e| a[(m - e) % m].clone()).collect()
}

/// The image of `a ∈ Z[ζ_from]` in `Z[ζ_to]` (`from | to`), via
/// `ζ_from = ζ_to^{to/from}`.
fn gr_embed(a: &[BigInt], to: u64) -> Gr {
    let from = a.len();
    let s = to as usize / from;
    let mut out = vec![BigInt::zero(); to as usize];
    for (e, c) in a.iter().enumerate() {
        out[e * s] += c;
    }
    out
}

/// `c` at exponent `e` in `Z[Z/m]`.
fn gr_monomial(m: u64, e: u64, c: BigInt) -> Gr {
    let mut out = vec![BigInt::zero(); m as usize];
    out[(e % m) as usize] = c;
    out
}

/// Reduce a polynomial (any length) modulo the monic `Φ`; returns the
/// remainder of length `deg Φ`.
fn reduce_mod_phi(a: &[BigInt], phi: &[i64]) -> Vec<BigInt> {
    let d = phi.len() - 1;
    let mut r: Vec<BigInt> = a.to_vec();
    if r.len() < d {
        r.resize(d, BigInt::zero());
    }
    for k in (d..r.len()).rev() {
        if r[k].is_zero() {
            continue;
        }
        let c = std::mem::take(&mut r[k]);
        for (t, &ph) in phi[..d].iter().enumerate() {
            if ph != 0 {
                r[k - d + t] -= &c * ph;
            }
        }
    }
    r.truncate(d);
    r
}

/// Product of two reduced elements modulo `Φ`.
fn mul_mod_phi(a: &[BigInt], b: &[BigInt], phi: &[i64]) -> Vec<BigInt> {
    let mut prod = vec![BigInt::zero(); a.len() + b.len()];
    for (i, x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            if !y.is_zero() {
                prod[i + j] += x * y;
            }
        }
    }
    reduce_mod_phi(&prod, phi)
}

fn is_rational(r: &[BigInt]) -> bool {
    r.iter().skip(1).all(|c| c.is_zero())
}

/// Whether `x ∈ Z[ζ_M]` (any representative) lies in every prime above
/// `ℓ`, i.e. in the kernel of `Z[ζ_M] → F_ℓ[y]/Φ_{M'}(y)`, `ζ_M ↦ y`
/// (`M = ℓ^e·M'`; well defined because `Φ_M ≡ Φ_{M'}^{φ(ℓ^e)} mod ℓ`).
fn in_radical(x: &[BigInt], l: u64, phi_mp: &[i64]) -> bool {
    let lb = BigInt::from(l);
    let mut f: Vec<u64> = x
        .iter()
        .map(|c| c.mod_floor(&lb).to_u64().unwrap_or(0))
        .collect();
    let d = phi_mp.len() - 1;
    let ph: Vec<u64> = phi_mp
        .iter()
        .map(|&c| c.rem_euclid(l as i64) as u64)
        .collect();
    for k in (d..f.len()).rev() {
        let c = f[k] % l;
        if c == 0 {
            continue;
        }
        f[k] = 0;
        for t in 0..d {
            let sub = (c * ph[t]) % l;
            f[k - d + t] = (f[k - d + t] + l - sub) % l;
        }
    }
    f.iter().take(d).all(|&c| c % l == 0)
}

/// Whether `x ≡ −1 (mod (1 − ζ_M)^2)` for `M = ℓ^e`, `ℓ` odd: with
/// `π = 1 − ζ`, `x + 1 = Σ_j (−π)^j D_j` (`D_j` the Hasse derivatives at
/// `1`), and `ℓ ∈ (π)^2`, so the test is `D_0 ≡ D_1 ≡ 0 (mod ℓ)`.
fn minus_one_mod_lambda_sq(x: &[BigInt], l: u64) -> bool {
    let lb = BigInt::from(l);
    let mut d0 = BigInt::one();
    let mut d1 = BigInt::zero();
    for (e, c) in x.iter().enumerate() {
        d0 += c;
        d1 += c * BigInt::from(e);
    }
    d0.mod_floor(&lb).is_zero() && d1.mod_floor(&lb).is_zero()
}

// ---------------------------------------------------------------- lattice

/// `x^T G y`.
fn form(gram: &[Vec<i64>], x: &[BigInt], y: &[BigInt]) -> BigInt {
    let n = x.len();
    let mut total = BigInt::zero();
    for i in 0..n {
        if x[i].is_zero() {
            continue;
        }
        let mut row = BigInt::zero();
        for j in 0..n {
            if gram[i][j] != 0 && !y[j].is_zero() {
                row += &y[j] * gram[i][j];
            }
        }
        total += &x[i] * row;
    }
    total
}

/// Exact integral LLL (Cohen, Algorithm 2.6.7) of `basis` under the
/// positive definite form `gram`, `δ = 99/100`.
fn lll_gram(basis: &mut [Vec<BigInt>], gram: &[Vec<i64>]) -> Result<(), HgError> {
    let n = basis.len();
    if n <= 1 {
        return Ok(());
    }
    // d[0] = 1, d[i + 1] = Gram determinant of the first i + 1 vectors.
    let mut d = vec![BigInt::zero(); n + 1];
    d[0] = BigInt::one();
    let mut lam = vec![vec![BigInt::zero(); n]; n];

    fn incr(
        k: usize,
        basis: &[Vec<BigInt>],
        gram: &[Vec<i64>],
        d: &mut [BigInt],
        lam: &mut [Vec<BigInt>],
    ) -> Result<(), HgError> {
        for j in 0..=k {
            let mut u = form(gram, &basis[k], &basis[j]);
            for i in 0..j {
                u = (&d[i + 1] * &u - &lam[k][i] * &lam[j][i]) / &d[i];
            }
            if j < k {
                lam[k][j] = u;
            } else {
                if !u.is_positive() {
                    return Err(HgError::Exhausted("LLL: dependent or indefinite basis"));
                }
                d[k + 1] = u;
            }
        }
        Ok(())
    }

    fn red(k: usize, l: usize, basis: &mut [Vec<BigInt>], d: &[BigInt], lam: &mut [Vec<BigInt>]) {
        let two_lam: BigInt = &lam[k][l] << 1;
        if two_lam.abs() <= d[l + 1] {
            return;
        }
        let q = (two_lam + &d[l + 1]).div_floor(&(&d[l + 1] << 1));
        let (lo, hi) = basis.split_at_mut(k);
        for (bk, bl) in hi[0].iter_mut().zip(&lo[l]) {
            *bk -= &q * bl;
        }
        lam[k][l] -= &q * &d[l + 1];
        for i in 0..l {
            let t = &q * &lam[l][i];
            lam[k][i] -= t;
        }
    }

    incr(0, basis, gram, &mut d, &mut lam)?;
    let mut k = 1usize;
    let mut kmax = 0usize;
    let mut iters = 0u64;
    let cap = 1_000_000u64 + 2000 * (n as u64).pow(3);
    while k < n {
        iters += 1;
        if iters > cap {
            return Err(HgError::Exhausted("LLL iteration cap"));
        }
        if k > kmax {
            kmax = k;
            incr(k, basis, gram, &mut d, &mut lam)?;
        }
        red(k, k - 1, basis, &d, &mut lam);
        let lhs: BigInt = BigInt::from(100) * &d[k + 1] * &d[k - 1];
        let rhs: BigInt =
            BigInt::from(99) * &d[k] * &d[k] - BigInt::from(100) * &lam[k][k - 1] * &lam[k][k - 1];
        if lhs < rhs {
            basis.swap(k, k - 1);
            for j in 0..k - 1 {
                let (a, b) = lam.split_at_mut(k);
                std::mem::swap(&mut a[k - 1][j], &mut b[0][j]);
            }
            let lk = lam[k][k - 1].clone();
            let bnew = (&d[k - 1] * &d[k + 1] + &lk * &lk) / &d[k];
            for i in k + 1..=kmax {
                let t = lam[i][k].clone();
                lam[i][k] = (&d[k + 1] * &lam[i][k - 1] - &lk * &t) / &d[k];
                lam[i][k - 1] = (&bnew * &t + &lk * &lam[i][k]) / &d[k + 1];
            }
            d[k] = bnew;
            k = k.saturating_sub(1).max(1);
        } else {
            for l in (0..k - 1).rev() {
                red(k, l, basis, &d, &mut lam);
            }
            k += 1;
        }
    }
    Ok(())
}

/// `b_k ← b_k − X·b_j` on the basis and its exact Gram matrix `a`.
fn sub_multiple(basis: &mut [Vec<BigInt>], a: &mut [Vec<BigInt>], k: usize, j: usize, x: &BigInt) {
    let n = basis.len();
    let (bk, bj) = if k > j {
        let (lo, hi) = basis.split_at_mut(k);
        (&mut hi[0], &lo[j])
    } else {
        let (lo, hi) = basis.split_at_mut(j);
        (&mut lo[k], &hi[0])
    };
    for (c, d) in bk.iter_mut().zip(bj.iter()) {
        if !d.is_zero() {
            *c -= x * d;
        }
    }
    // a_kk ← a_kk − 2X a_kj + X² a_jj, then a_ki ← a_ki − X a_ji (i ≠ k).
    let akk = &a[k][k] - ((x * &a[k][j]) << 1) + x * x * &a[j][j];
    for i in 0..n {
        if i != k {
            let v = &a[k][i] - x * &a[j][i];
            a[k][i] = v.clone();
            a[i][k] = v;
        }
    }
    a[k][k] = akk;
}

/// Floating-point LLL (`δ = 0.99`, `η = 0.51`) in the style of
/// Nguyen–Stehlé's L²: exact integer basis and exact Gram matrix, `f64`
/// Cholesky coefficients recomputed from the exact Gram entries, lazy size
/// reduction. The precision it needs grows with the dimension, not with the
/// entry size; on failure (non-finite values, a stuck size reduction, the
/// iteration cap) it returns an error and the caller falls back to
/// [`lll_gram`].
fn lll_gram_float(basis: &mut [Vec<BigInt>], gram: &[Vec<i64>]) -> Result<(), HgError> {
    let n = basis.len();
    if n <= 1 {
        return Ok(());
    }
    let fail = HgError::Exhausted("floating-point LLL failed");
    let mut a: Vec<Vec<BigInt>> = (0..n)
        .map(|i| (0..n).map(|j| form(gram, &basis[i], &basis[j])).collect())
        .collect();
    let f = |v: &BigInt| -> Result<f64, HgError> {
        let x = v.to_f64().unwrap_or(f64::NAN);
        if x.is_finite() {
            Ok(x)
        } else {
            Err(HgError::Exhausted(
                "floating-point LLL: entry out of f64 range",
            ))
        }
    };
    let mut r = vec![vec![0.0f64; n]; n];
    let mut mu = vec![vec![0.0f64; n]; n];
    r[0][0] = f(&a[0][0])?;
    let mut k = 1usize;
    let mut iters = 0u64;
    let cap = 1_000_000u64 + 2000 * (n as u64).pow(3);
    while k < n {
        iters += 1;
        if iters > cap {
            return Err(fail);
        }
        // Lazy size reduction of b_k against b_0..b_{k−1}.
        let mut rounds = 0;
        loop {
            for j in 0..k {
                let mut t = f(&a[k][j])?;
                for i in 0..j {
                    t -= mu[j][i] * r[k][i];
                }
                r[k][j] = t;
                mu[k][j] = t / r[j][j];
            }
            if (0..k).all(|j| mu[k][j].abs() <= 0.51) {
                break;
            }
            rounds += 1;
            if rounds > 64 {
                return Err(fail);
            }
            for j in (0..k).rev() {
                let xr = mu[k][j].round();
                if xr == 0.0 {
                    continue;
                }
                if !xr.is_finite() {
                    return Err(fail);
                }
                let x = if xr.abs() < 9.0e15 {
                    BigInt::from(xr as i64)
                } else {
                    // Exact integer conversion of a large rounded double.
                    let (mant, exp, sign) = num_traits::float::FloatCore::integer_decode(xr);
                    let mut v = BigInt::from(mant);
                    if exp >= 0 {
                        v <<= exp as usize;
                    } else {
                        v >>= (-exp) as usize;
                    }
                    if sign < 0 {
                        -v
                    } else {
                        v
                    }
                };
                sub_multiple(basis, &mut a, k, j, &x);
                for i in 0..j {
                    mu[k][i] -= xr * mu[j][i];
                }
            }
        }
        let mut rkk = f(&a[k][k])?;
        for j in 0..k {
            rkk -= mu[k][j] * r[k][j];
        }
        let m1 = mu[k][k - 1];
        if 0.99 * r[k - 1][k - 1] > rkk + m1 * m1 * r[k - 1][k - 1] {
            basis.swap(k, k - 1);
            a.swap(k, k - 1);
            for row in a.iter_mut() {
                row.swap(k, k - 1);
            }
            if k == 1 {
                r[0][0] = f(&a[0][0])?;
            } else {
                k -= 1;
            }
        } else {
            if rkk.is_nan() || rkk <= 0.0 {
                return Err(fail);
            }
            r[k][k] = rkk;
            k += 1;
        }
    }
    Ok(())
}

struct EnumState<'a> {
    basis: &'a [Vec<BigInt>],
    gram: &'a [Vec<i64>],
    target: &'a BigInt,
    mu: Vec<Vec<f64>>,
    bs: Vec<f64>,
    x: Vec<i64>,
    bound: f64,
    nodes: u64,
    exhausted: bool,
    found: Option<Vec<BigInt>>,
}

fn enum_rec(level: usize, partial: f64, st: &mut EnumState) -> bool {
    let n = st.x.len();
    let c: f64 = -(level + 1..n)
        .map(|j| st.mu[j][level] * st.x[j] as f64)
        .sum::<f64>();
    let rem = st.bound - partial;
    if rem < 0.0 {
        return false;
    }
    let w = (rem / st.bs[level]).sqrt();
    let (lo, hi) = ((c - w).ceil() as i64, (c + w).floor() as i64);
    for v in lo..=hi {
        st.nodes += 1;
        if st.nodes > ENUM_BUDGET {
            st.exhausted = true;
            return true;
        }
        st.x[level] = v;
        let y = v as f64 - c;
        let np = partial + y * y * st.bs[level];
        if np > st.bound {
            continue;
        }
        if level == 0 {
            if st.x.iter().any(|&t| t != 0) {
                let dim = st.basis[0].len();
                let mut vec = vec![BigInt::zero(); dim];
                for (xi, b) in st.x.iter().zip(st.basis) {
                    if *xi != 0 {
                        for (o, bc) in vec.iter_mut().zip(b) {
                            *o += bc * *xi;
                        }
                    }
                }
                if &form(st.gram, &vec, &vec) == st.target {
                    st.found = Some(vec);
                    return true;
                }
            }
        } else if enum_rec(level - 1, np, st) {
            return true;
        }
    }
    st.x[level] = 0;
    false
}

/// Fincke–Pohst search for a lattice vector of form value exactly `target`
/// (the minimum, when it exists) on an LLL-reduced basis.
fn enumerate_norm(
    basis: &[Vec<BigInt>],
    gram: &[Vec<i64>],
    target: &BigInt,
) -> Result<Option<Vec<BigInt>>, HgError> {
    let n = basis.len();
    let scale = target.to_f64().unwrap_or(f64::INFINITY);
    if !scale.is_finite() || scale <= 0.0 {
        return Err(HgError::Unsupported("norm target out of f64 range"));
    }
    let a: Vec<Vec<f64>> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    form(gram, &basis[i], &basis[j])
                        .to_f64()
                        .unwrap_or(f64::NAN)
                        / scale
                })
                .collect()
        })
        .collect();
    let mut mu = vec![vec![0.0f64; n]; n];
    let mut bs = vec![0.0f64; n];
    for i in 0..n {
        for j in 0..i {
            let mut s = a[i][j];
            for k in 0..j {
                s -= mu[j][k] * mu[i][k] * bs[k];
            }
            mu[i][j] = s / bs[j];
        }
        let mut s = a[i][i];
        for k in 0..i {
            s -= mu[i][k] * mu[i][k] * bs[k];
        }
        if s.is_nan() || s <= 0.0 {
            return Err(HgError::Exhausted(
                "enumeration: Gram–Schmidt lost precision",
            ));
        }
        bs[i] = s;
    }
    let mut st = EnumState {
        basis,
        gram,
        target,
        mu,
        bs,
        x: vec![0; n],
        bound: 1.0 + 1e-6,
        nodes: 0,
        exhausted: false,
        found: None,
    };
    enum_rec(n - 1, 0.0, &mut st);
    if st.found.is_none() && st.exhausted {
        return Err(HgError::Exhausted("enumeration node budget"));
    }
    Ok(st.found)
}

// ------------------------------------------------------------ Jacobi sums

/// Shared state for one `(curve, p, r)`.
struct Ctx {
    p: BigUint,
    l: u64,
    /// Primitive `L`-th root of unity mod `p`.
    r: BigUint,
    /// Apply the congruences (R1), (R2).
    pin: bool,
    cache: HashMap<(u64, u64, u64), Vec<Gr>>,
    cyclo: HashMap<u64, Vec<i64>>,
    /// Lattice statistics: (level, φ, route).
    stats: LatticeStats,
}

impl Ctx {
    fn root(&self, m: u64) -> BigUint {
        self.r.modpow(&BigUint::from(self.l / m), &self.p)
    }

    /// `k` with `x^{(p−1)/m} ≡ r_m^k (mod p)`, i.e. `ω_m(x) = ζ_m^k`.
    fn klog(&self, m: u64, x: &BigUint) -> Result<u64, HgError> {
        let e = (&self.p - 1u32) / m;
        let y = (x % &self.p).modpow(&e, &self.p);
        let rm = self.root(m);
        let mut acc = BigUint::one();
        for k in 0..m {
            if acc == y {
                return Ok(k);
            }
            acc = acc * &rm % &self.p;
        }
        Err(HgError::BadCurve("character argument is 0 mod p"))
    }

    fn cyclo(&mut self, m: u64) -> Vec<i64> {
        self.cyclo.entry(m).or_insert_with(|| cyclotomic(m)).clone()
    }
}

/// `J*(ω_m^{c1}, ω_m^{c2}) = Σ_{t ∉ {0,1}} ω_m^{c1}(t) ω_m^{c2}(1 − t)`
/// (candidates, in `Z[Z/m]`), for any `c1, c2 ∈ Z/m`.
fn jstar(ctx: &mut Ctx, m: u64, c1: u64, c2: u64) -> Result<Vec<Gr>, HgError> {
    let (c1, c2) = (c1 % m, c2 % m);
    if c1 == 0 && c2 == 0 {
        let pm2 = BigInt::from(ctx.p.clone()) - 2;
        return Ok(vec![gr_monomial(m, 0, pm2)]);
    }
    if c1 == 0 || c2 == 0 {
        return Ok(vec![gr_monomial(m, 0, -BigInt::one())]);
    }
    if (c1 + c2) % m == 0 {
        let pm1 = &ctx.p - 1u32;
        let e = (c1 * ctx.klog(m, &pm1)?) % m;
        return Ok(vec![gr_monomial(m, e, -BigInt::one())]);
    }
    jacobi_candidates(ctx, m, c1, c2)
}

/// Whether a candidate `J` of level `m` satisfies (R1) and (R2).
fn congruences_hold(
    ctx: &mut Ctx,
    m: u64,
    c1: u64,
    c2: u64,
    cand: &[BigInt],
) -> Result<bool, HgError> {
    let fac = factor_small(m);
    for &(l, e) in &fac {
        let le = l.pow(e);
        let mp = m / le;
        // a' = le·k ≡ 0 mod ℓ^e, ≡ 1 mod M'; χ' = ω^{c a'} = ω_{M'}^{c k}.
        let k = (0..mp).find(|&k| (le * k) % mp == 1 % mp).unwrap_or(0);
        let subs = jstar(ctx, mp, c1 * k, c2 * k)?;
        let phi_mp = ctx.cyclo(mp);
        let ok = subs.iter().any(|s| {
            let up = gr_embed(s, m);
            let diff: Vec<BigInt> = cand.iter().zip(&up).map(|(a, b)| a - b).collect();
            in_radical(&diff, l, &phi_mp)
        });
        if !ok {
            return Ok(false);
        }
    }
    if fac.len() == 1 && fac[0].0 > 2 && !minus_one_mod_lambda_sq(cand, fac[0].0) {
        return Ok(false);
    }
    Ok(true)
}

/// The ideal lattice of `J(ω_m^{c1}, ω_m^{c2})`: its triangular basis in
/// the power basis, the trace-form Gram matrix and the target norm
/// `φ(m)·p`.
fn ideal_lattice(
    ctx: &Ctx,
    m: u64,
    c1: u64,
    c2: u64,
) -> Result<(Vec<Vec<BigInt>>, Vec<Vec<i64>>, BigInt), HgError> {
    let n = euler_phi(m);
    if n > MAX_PHI {
        return Err(HgError::Unsupported("phi(M) above the lattice limit"));
    }
    let n = n as usize;
    let ts: Vec<u64> = units(m)
        .into_iter()
        .filter(|&t| (t * c1) % m + (t * c2) % m < m)
        .collect();
    if 2 * ts.len() != n {
        return Err(HgError::BadCurve("Stickelberger set has the wrong size"));
    }
    let p = &ctx.p;
    let rm = ctx.root(m);
    // h = ∏ (x − r_m^t) mod p, ascending, monic of degree n/2.
    let mut h: Vec<BigUint> = vec![BigUint::one()];
    for &t in &ts {
        let s = rm.modpow(&BigUint::from(t), p);
        let neg_s = p - &s;
        let mut next = vec![BigUint::zero(); h.len() + 1];
        for (i, c) in h.iter().enumerate() {
            next[i + 1] += c;
            next[i] = (&next[i] + c * &neg_s) % p;
        }
        next.iter_mut().for_each(|c| *c %= p);
        h = next;
    }
    let pi = BigInt::from(p.clone());
    let half = n / 2;
    let mut basis: Vec<Vec<BigInt>> = Vec::with_capacity(n);
    for i in 0..half {
        let mut row = vec![BigInt::zero(); n];
        for (k, c) in h.iter().enumerate() {
            row[i + k] = BigInt::from(c.clone());
        }
        basis.push(row);
    }
    for i in 0..half {
        let mut row = vec![BigInt::zero(); n];
        row[i] = pi.clone();
        basis.push(row);
    }
    let gram: Vec<Vec<i64>> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| ramanujan_sum(m, i as i64 - j as i64))
                .collect()
        })
        .collect();
    let target = BigInt::from(n) * &pi;
    Ok((basis, gram, target))
}

/// `J(ω_m^{c1}, ω_m^{c2})` up to a root of unity, from the lattice
/// (`c1, c2, c1 + c2 ≢ 0`, `gcd(c1, c2, m) = 1`).
fn jacobi_generator(ctx: &mut Ctx, m: u64, c1: u64, c2: u64) -> Result<Gr, HgError> {
    let (mut basis, gram, target) = ideal_lattice(ctx, m, c1, c2)?;
    let n = gram.len();
    let pi = BigInt::from(ctx.p.clone());
    let find = |b: &[Vec<BigInt>]| b.iter().find(|v| form(&gram, v, v) == target).cloned();
    // Fast path: floating-point LLL; then exact integral LLL. Each is
    // followed by enumeration when no basis vector has the target norm.
    let mut route = "float-LLL";
    let mut found = None;
    let mut fb = basis.clone();
    if lll_gram_float(&mut fb, &gram).is_ok() {
        found = find(&fb);
        if found.is_none() {
            route = "float-LLL+enum";
            found = enumerate_norm(&fb, &gram, &target).ok().flatten();
        }
    }
    if found.is_none() {
        lll_gram(&mut basis, &gram)?;
        route = "exact-LLL";
        found = find(&basis);
        if found.is_none() {
            route = "exact-LLL+enum";
            found = enumerate_norm(&basis, &gram, &target)?;
        }
    }
    ctx.stats.push((m, n as u64, route));
    let x = found.ok_or(HgError::Exhausted(
        "no lattice vector of trace norm phi(M)*p",
    ))?;
    let mut j: Gr = x;
    j.resize(m as usize, BigInt::zero());
    // Exact check x·x̄ = p in Z[ζ_m].
    let phi = ctx.cyclo(m);
    let prod = mul_mod_phi(
        &reduce_mod_phi(&j, &phi),
        &reduce_mod_phi(&gr_conj(&j), &phi),
        &phi,
    );
    if !is_rational(&prod) || prod[0] != pi {
        return Err(HgError::BadCurve("lattice vector is not a Jacobi sum"));
    }
    Ok(j)
}

/// Candidates for `J(ω_m^{c1}, ω_m^{c2})` in `Z[Z/m]`
/// (`c1, c2, c1 + c2 ≢ 0 mod m`).
fn jacobi_candidates(ctx: &mut Ctx, m: u64, c1: u64, c2: u64) -> Result<Vec<Gr>, HgError> {
    let (c1, c2) = (c1 % m, c2 % m);
    if c1 == 0 || c2 == 0 || (c1 + c2) % m == 0 {
        return Err(HgError::BadCurve("Jacobi sum of a trivial character"));
    }
    if let Some(v) = ctx.cache.get(&(m, c1, c2)) {
        return Ok(v.clone());
    }
    let d = c1.gcd(&c2).gcd(&m);
    let out: Vec<Gr> = if d > 1 {
        jacobi_candidates(ctx, m / d, c1 / d, c2 / d)?
            .iter()
            .map(|v| gr_embed(v, m))
            .collect()
    } else {
        let j0 = jacobi_generator(ctx, m, c1, c2)?;
        // μ(Q(ζ_m)) = {±ζ^k}; for even m, −1 = ζ^{m/2}.
        let signs: &[bool] = if m.is_multiple_of(2) {
            &[false]
        } else {
            &[false, true]
        };
        let mut out = Vec::new();
        for &neg in signs {
            for k in 0..m {
                let mut c = gr_shift(&j0, k);
                if neg {
                    c.iter_mut().for_each(|x| *x = -&*x);
                }
                if !ctx.pin || congruences_hold(ctx, m, c1, c2, &c)? {
                    out.push(c);
                }
            }
        }
        if out.is_empty() {
            return Err(HgError::BadCurve(
                "no root of unity satisfies the Jacobi-sum congruences",
            ));
        }
        out
    };
    ctx.cache.insert((m, c1, c2), out.clone());
    Ok(out)
}

/// `N_{Q(ζ_m)/Q}(β)` for `β ∈ Z[Z/m]`, exactly.
fn norm_down(beta: &[BigInt], phi: &[i64]) -> Result<BigInt, HgError> {
    let m = beta.len() as u64;
    let us = units(m.max(2));
    let mut acc = reduce_mod_phi(beta, phi);
    for &t in us.iter().skip(1) {
        acc = mul_mod_phi(&acc, &reduce_mod_phi(&gr_sigma(beta, t), phi), phi);
    }
    if !is_rational(&acc) {
        return Err(HgError::BadCurve("orbit norm is not rational"));
    }
    Ok(acc.into_iter().next().unwrap_or_default())
}

// ------------------------------------------------------------- the curves

fn validate_big(curve: &JacobiSumCurve, p: &BigUint) -> Result<u64, HgError> {
    curve.genus()?;
    if p < &BigUint::from(3u32) || !is_probable_prime_big(p) {
        return Err(HgError::BadPrime(p.to_string()));
    }
    let l = curve.required_modulus();
    if !((p - 1u32) % l).is_zero() {
        return Err(HgError::Unsupported("p is not 1 mod the required modulus"));
    }
    // p ≡ 1 mod L forces p > L ≥ m, n, so p ∤ m·n.
    if let JacobiSumCurve::PowerSum { a, .. } = *curve {
        if (BigUint::from(a) % p).is_zero() {
            return Err(HgError::BadCurve("PowerSum needs a != 0 mod p"));
        }
    }
    if euler_phi(l) > MAX_PHI {
        return Err(HgError::Unsupported("phi(L) above the lattice limit"));
    }
    Ok(l)
}

/// The eigenvalue index pairs `(i, j)` (characters `ω^i`, `ω^j`) and one
/// representative per Galois orbit under `(i, j) ↦ (u i, u j)`.
fn orbit_representatives(curve: &JacobiSumCurve, l: u64) -> Vec<(u64, u64)> {
    let pairs: Vec<(u64, u64)> = match *curve {
        JacobiSumCurve::PowerSum { m, n, .. } => {
            let (m, n) = (m as u64, n as u64);
            (1..n)
                .flat_map(|r| (1..m).map(move |s| ((m * r) % l, (n * s) % l)))
                .collect()
        }
        JacobiSumCurve::ThreePoint { m, a, b } => (1..m as u64)
            .map(|k| ((a as u64 * k) % l, (b as u64 * k) % l))
            .collect(),
    };
    let us = units(l);
    let mut seen: BTreeSet<(u64, u64)> = BTreeSet::new();
    let mut reps = Vec::new();
    for pr in pairs {
        if seen.contains(&pr) {
            continue;
        }
        for &u in &us {
            seen.insert(((u * pr.0) % l, (u * pr.1) % l));
        }
        reps.push(pr);
    }
    reps
}

/// The deterministic primitive `L`-th root of unity used by
/// [`candidate_orders`]: `h^{(p−1)/L}` for the least `h ≥ 2` of exact
/// order `L`.
pub fn primitive_root_of_unity(l: u64, p: &BigUint) -> Result<BigUint, HgError> {
    if l == 0 || !((p - 1u32) % l).is_zero() {
        return Err(HgError::Unsupported("p is not 1 mod the required modulus"));
    }
    let e = (p - 1u32) / l;
    let primes: Vec<u64> = factor_small(l).into_iter().map(|(q, _)| q).collect();
    for h in 2u64..100_000 {
        let r = BigUint::from(h).modpow(&e, p);
        if primes
            .iter()
            .all(|&q| !r.modpow(&BigUint::from(l / q), p).is_one())
        {
            return Ok(r);
        }
    }
    Err(HgError::Exhausted("no primitive root of unity found"))
}

/// Per Galois orbit of Frobenius eigenvalues: `(level M, orbit size φ(M),
/// sorted candidate norms N(1 − α))`.
pub type OrbitCandidates = Vec<(u64, u64, Vec<BigUint>)>;

/// Candidate orbit norms for `#Jac(F_p)` with an explicit primitive `L`-th
/// root of unity `r` mod `p`; `pinned` applies the congruences (R1), (R2).
pub fn candidate_orbit_norms_with_root(
    curve: &JacobiSumCurve,
    p: &BigUint,
    r: &BigUint,
    pinned: bool,
) -> Result<OrbitCandidates, HgError> {
    orbit_norms_impl(curve, p, r, pinned).map(|(o, _)| o)
}

/// Lattice statistics of one run: `(level M, φ(M), route)` per lattice
/// reduction, the route naming the reduction that produced the generator.
type LatticeStats = Vec<(u64, u64, &'static str)>;

fn orbit_norms_impl(
    curve: &JacobiSumCurve,
    p: &BigUint,
    r: &BigUint,
    pinned: bool,
) -> Result<(OrbitCandidates, LatticeStats), HgError> {
    let l = validate_big(curve, p)?;
    let primes: Vec<u64> = factor_small(l).into_iter().map(|(q, _)| q).collect();
    let r = r % p;
    if !r.modpow(&BigUint::from(l), p).is_one()
        || primes
            .iter()
            .any(|&q| r.modpow(&BigUint::from(l / q), p).is_one())
    {
        return Err(HgError::Unsupported(
            "r is not a primitive L-th root of unity mod p",
        ));
    }
    let mut ctx = Ctx {
        p: p.clone(),
        l,
        r,
        pin: pinned,
        cache: HashMap::new(),
        cyclo: HashMap::new(),
        stats: Vec::new(),
    };
    let mut out = Vec::new();
    for (i, j) in orbit_representatives(curve, l) {
        let d = i.gcd(&j).gcd(&l);
        let m = l / d;
        let (c1, c2) = (i / d, j / d);
        let e0 = match *curve {
            JacobiSumCurve::PowerSum { a, .. } => {
                let a = BigUint::from(a) % p;
                let neg_a = p - &a;
                // α = −ψ(−a) χ(a) J(ψ, χ), ψ = ω^i, χ = ω^j.
                (c1 * ctx.klog(m, &neg_a)? + c2 * ctx.klog(m, &a)?) % m
            }
            JacobiSumCurve::ThreePoint { .. } => 0,
        };
        let js = jacobi_candidates(&mut ctx, m, c1, c2)?;
        let phi = ctx.cyclo(m);
        let mut norms = BTreeSet::new();
        for jv in &js {
            // 1 − α = 1 + ζ^{e0} J.
            let mut beta = gr_shift(jv, e0);
            beta[0] += 1;
            let nm = norm_down(&beta, &phi)?;
            if nm.sign() != Sign::Plus {
                return Err(HgError::BadCurve("orbit norm is not positive"));
            }
            norms.insert(nm.magnitude().clone());
        }
        out.push((m, euler_phi(m), norms.into_iter().collect()));
    }
    Ok((out, ctx.stats))
}

fn products(orbits: &OrbitCandidates) -> Result<Vec<BigUint>, HgError> {
    let mut acc: BTreeSet<BigUint> = BTreeSet::from([BigUint::one()]);
    for (_, _, norms) in orbits {
        if acc.len().saturating_mul(norms.len()) > MAX_CANDIDATES {
            return Err(HgError::Exhausted("too many candidate orders"));
        }
        acc = acc
            .iter()
            .flat_map(|x| norms.iter().map(move |y| x * y))
            .collect();
    }
    Ok(acc.into_iter().collect())
}

/// Candidates for `#Jac(F_p)`, sorted and deduplicated, with an explicit
/// primitive `L`-th root of unity `r` (the result does not depend on it).
pub fn candidate_orders_with_root(
    curve: &JacobiSumCurve,
    p: &BigUint,
    r: &BigUint,
    pinned: bool,
) -> Result<Vec<BigUint>, HgError> {
    products(&candidate_orbit_norms_with_root(curve, p, r, pinned)?)
}

/// Candidate orbit norms (see [`candidate_orbit_norms_with_root`]) with the
/// congruences applied and the deterministic root of unity.
pub fn candidate_orbit_norms(
    curve: &JacobiSumCurve,
    p: &BigUint,
) -> Result<OrbitCandidates, HgError> {
    let l = validate_big(curve, p)?;
    let r = primitive_root_of_unity(l, p)?;
    candidate_orbit_norms_with_root(curve, p, &r, true)
}

/// Candidates for `#Jac(F_p)` of a Jacobi-sum curve, sorted and
/// deduplicated: the Jacobi sums are recovered by Stickelberger and LLL
/// and their roots of unity fixed by the congruences (R1), (R2) of the
/// module docs. One candidate for every `PowerSum` curve and for
/// `ThreePoint` with `m` prime (or, as tested, `m = 15`); a few when a
/// level `ℓ^e` with `e ≥ 2` occurs (3 for `m = 9`). Errors when `p` is not
/// a prime `≡ 1 mod L`,
/// the curve is invalid, or the lattice step finds no vector of trace norm
/// `φ(M)·p`.
pub fn candidate_orders(curve: &JacobiSumCurve, p: &BigUint) -> Result<Vec<BigUint>, HgError> {
    products(&candidate_orbit_norms(curve, p)?)
}

/// As [`candidate_orders`] without the congruences: every root of unity of
/// `Q(ζ_M)` per orbit (`2M` or `M` choices), all combinations. A superset
/// of [`candidate_orders`], for callers that want to confirm by scalar
/// multiplication without trusting the congruences.
pub fn candidate_orders_all_units(
    curve: &JacobiSumCurve,
    p: &BigUint,
) -> Result<Vec<BigUint>, HgError> {
    let l = validate_big(curve, p)?;
    let r = primitive_root_of_unity(l, p)?;
    candidate_orders_with_root(curve, p, &r, false)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::highgenus::cantor::HyperellipticCurve;
    use crate::highgenus::fp::Fp;
    use crate::highgenus::jacobi::{is_prime_u64, jacobian_order};
    use crate::highgenus::kummer::SuperellipticCurve;
    use crate::highgenus::poly::Poly;
    use crate::highgenus::JacobianGroup;
    use rand::rngs::StdRng;
    use rand::SeedableRng;
    use std::time::Instant;

    fn ps(m: u32, n: u32, a: u64) -> JacobiSumCurve {
        JacobiSumCurve::PowerSum { m, n, a }
    }
    fn tp(m: u32, a: u32, b: u32) -> JacobiSumCurve {
        JacobiSumCurve::ThreePoint { m, a, b }
    }

    fn powmod(mut b: u64, mut e: u64, m: u64) -> u64 {
        let mut r = 1 % m;
        b %= m;
        while e > 0 {
            if e & 1 == 1 {
                r = (r as u128 * b as u128 % m as u128) as u64;
            }
            b = (b as u128 * b as u128 % m as u128) as u64;
            e >>= 1;
        }
        r
    }

    /// `x ↦ k` with `x^{(p−1)/m} ≡ r_m^k` for `x = 1..p−1` (entry 0 unused).
    fn dlog_table(p: u64, m: u64, rm: u64) -> Vec<u64> {
        let pw: HashMap<u64, u64> = (0..m).map(|k| (powmod(rm, k, p), k)).collect();
        let e = (p - 1) / m;
        (0..p)
            .map(|x| if x == 0 { 0 } else { pw[&powmod(x, e, p)] })
            .collect()
    }

    /// Brute-force `J(ω_m^{c1}, ω_m^{c2})` in `Z[Z/m]` for small `p`.
    fn brute_jacobi(p: u64, m: u64, tab: &[u64], c1: u64, c2: u64) -> Vec<i64> {
        let mut h = vec![0i64; m as usize];
        for t in 2..p {
            h[((c1 * tab[t as usize] + c2 * tab[(p + 1 - t) as usize]) % m) as usize] += 1;
        }
        h
    }

    fn next_prime_1_mod(start: u64, l: u64) -> u64 {
        let mut p = start - (start % l) + 1;
        if p < start {
            p += l;
        }
        while !is_prime_u64(p) {
            p += l;
        }
        p
    }

    fn splitmix(mut z: u64) -> u64 {
        z = z.wrapping_add(0x9e37_79b9_7f4a_7c15);
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[test]
    fn helpers() {
        assert_eq!(cyclotomic(1), vec![-1, 1]);
        assert_eq!(cyclotomic(3), vec![1, 1, 1]);
        assert_eq!(cyclotomic(12), vec![1, 0, -1, 0, 1]);
        assert_eq!(cyclotomic(10), vec![1, -1, 1, -1, 1]);
        let c105 = cyclotomic(105);
        assert_eq!(c105.len(), 49);
        assert_eq!(c105[7], -2);
        assert_eq!(ramanujan_sum(10, 0), 4);
        assert_eq!(ramanujan_sum(10, 5), -4);
        assert_eq!(ramanujan_sum(10, 1), 1);
        assert_eq!(ramanujan_sum(12, 3), 0);
        assert_eq!(euler_phi(34), 16);
    }

    /// The prime set of `(J)` is `{(p, ζ − r^t) : (t c1 mod M) + (t c2 mod M) < M}`.
    #[test]
    fn stickelberger_convention() {
        let mut tested = 0;
        for m in [3u64, 5, 7, 9, 10, 12, 14, 15, 18] {
            let mut p = m + 1;
            for _ in 0..3 {
                p = next_prime_1_mod(p + 1, m);
                let rm = primitive_root_of_unity(m, &BigUint::from(p))
                    .unwrap()
                    .to_u64()
                    .unwrap();
                let tab = dlog_table(p, m, rm);
                for c1 in 1..m {
                    for c2 in 1..m {
                        if (c1 + c2) % m == 0 || c1.gcd(&c2).gcd(&m) != 1 {
                            continue;
                        }
                        let h = brute_jacobi(p, m, &tab, c1, c2);
                        for t in units(m) {
                            let s = powmod(rm, t, p);
                            let v = h.iter().enumerate().fold(0i128, |acc, (e, &c)| {
                                (acc + c as i128 * powmod(s, e as u64, p) as i128)
                                    .rem_euclid(p as i128)
                            });
                            let predicted = (t * c1) % m + (t * c2) % m < m;
                            assert_eq!(v == 0, predicted, "m={m} p={p} c=({c1},{c2}) t={t}");
                        }
                        tested += 1;
                    }
                }
            }
        }
        eprintln!("stickelberger: {tested} Jacobi sums checked");
    }

    /// With the congruences, the lattice Jacobi sum equals the brute-force
    /// one exactly whenever it is pinned uniquely, and is among the
    /// candidates otherwise.
    #[test]
    fn pinned_jacobi_sums_are_exact() {
        let mut unique = 0;
        let mut multi: std::collections::BTreeMap<(u64, usize), usize> = Default::default();
        for m in [
            5u64, 6, 7, 9, 10, 11, 12, 13, 14, 15, 18, 20, 21, 22, 26, 30,
        ] {
            let mut p = 1000;
            for _ in 0..2 {
                p = next_prime_1_mod(p + 1, m);
                let pb = BigUint::from(p);
                let r = primitive_root_of_unity(m, &pb).unwrap();
                let tab = dlog_table(p, m, r.to_u64().unwrap());
                let mut ctx = Ctx {
                    p: pb.clone(),
                    l: m,
                    r,
                    pin: true,
                    cache: HashMap::new(),
                    cyclo: HashMap::new(),
                    stats: Vec::new(),
                };
                let phi = cyclotomic(m);
                for c1 in 1..m {
                    for c2 in 1..m {
                        if (c1 + c2) % m == 0 {
                            continue;
                        }
                        let truth: Vec<BigInt> = brute_jacobi(p, m, &tab, c1, c2)
                            .into_iter()
                            .map(BigInt::from)
                            .collect();
                        let truth = reduce_mod_phi(&truth, &phi);
                        let cands = jacobi_candidates(&mut ctx, m, c1, c2).unwrap();
                        let hits = cands
                            .iter()
                            .filter(|c| reduce_mod_phi(c, &phi) == truth)
                            .count();
                        assert_eq!(hits, 1, "m={m} p={p} c=({c1},{c2})");
                        // Uniqueness is claimed for characters of coprime
                        // orders (every PowerSum orbit) and for odd prime
                        // levels (ThreePoint with m prime).
                        let d = c1.gcd(&c2).gcd(&m);
                        let level = m / d;
                        let (o1, o2) = (m / c1.gcd(&m), m / c2.gcd(&m));
                        if o1.gcd(&o2) == 1 || (level % 2 == 1 && is_prime_u64(level)) {
                            assert_eq!(cands.len(), 1, "m={m} p={p} c=({c1},{c2})");
                        }
                        if cands.len() == 1 {
                            unique += 1;
                        } else {
                            multi.entry((level, cands.len())).or_insert(0usize);
                            *multi.get_mut(&(level, cands.len())).unwrap() += 1;
                        }
                    }
                }
            }
        }
        eprintln!(
            "pinned Jacobi sums: {unique} unique; ambiguous (level, #candidates) -> count: {multi:?}"
        );
    }

    fn small_cases() -> Vec<(JacobiSumCurve, u64)> {
        let curves = [
            ps(2, 5, 1),
            ps(2, 5, 3),
            ps(2, 7, 2),
            ps(2, 9, 5),
            ps(2, 11, 1),
            ps(2, 13, 7),
            ps(2, 15, 3),
            ps(2, 17, 2),
            ps(3, 4, 1),
            ps(3, 4, 5),
            ps(4, 3, 2),
            ps(4, 3, 7),
            ps(3, 5, 2),
            ps(5, 2, 3),
            tp(5, 1, 2),
            tp(7, 1, 3),
            tp(9, 1, 1),
            tp(11, 1, 2),
            tp(15, 1, 7),
        ];
        let mut out = Vec::new();
        for (ci, c) in curves.iter().enumerate() {
            let l = c.required_modulus();
            // The smallest usable prime, then pseudo-random ones below 2^20.
            let mut first = next_prime_1_mod(l + 1, l);
            if let JacobiSumCurve::PowerSum { a, .. } = *c {
                while a % first == 0 {
                    first = next_prime_1_mod(first + 1, l);
                }
            }
            out.push((c.clone(), first));
            for k in 0..4u64 {
                let start = 1000 + splitmix((ci as u64) << 8 | k) % ((1 << 20) - 2000);
                out.push((c.clone(), next_prime_1_mod(start, l)));
            }
        }
        out
    }

    #[test]
    fn small_primes_match_reference() {
        let t = Instant::now();
        let mut max_pinned = 0;
        let mut max_all = 0;
        let mut n = 0;
        let mut max_by_family: HashMap<String, usize> = HashMap::new();
        for (c, p) in small_cases() {
            let reference = jacobian_order(&c, p).unwrap();
            let pb = BigUint::from(p);
            let pinned = candidate_orders(&c, &pb).unwrap();
            assert!(
                pinned.contains(&reference),
                "{c:?} p={p}: {pinned:?} vs {reference}"
            );
            assert!(pinned.windows(2).all(|w| w[0] < w[1]));
            let all = candidate_orders_all_units(&c, &pb).unwrap();
            assert!(all.contains(&reference), "{c:?} p={p}");
            assert!(pinned.iter().all(|x| all.contains(x)));
            if let JacobiSumCurve::PowerSum { .. } = c {
                assert_eq!(pinned.len(), 1, "{c:?} p={p}");
            }
            max_pinned = max_pinned.max(pinned.len());
            max_all = max_all.max(all.len());
            let e = max_by_family.entry(format!("{c:?}")).or_insert(0);
            *e = (*e).max(pinned.len());
            n += 1;
        }
        let mut fam: Vec<_> = max_by_family.into_iter().collect();
        fam.sort();
        eprintln!(
            "{n} (curve, p) cases match jacobian_order; max candidates pinned {max_pinned}, \
             all-units {max_all}; {:.2?}",
            t.elapsed()
        );
        for (f, k) in fam {
            eprintln!("  {f}: max pinned candidates {k}");
        }
    }

    /// Every primitive `L`-th root `r^u` gives the same candidate set.
    #[test]
    fn independent_of_root_choice() {
        for (c, p) in [
            (ps(2, 5, 3), 1_000_151u64),
            (ps(2, 7, 2), 1_000_189),
            (ps(3, 4, 1), 1_000_249),
            (ps(2, 9, 5), 1_000_099),
            (tp(9, 1, 1), 1_000_117),
        ] {
            let p = next_prime_1_mod(p, c.required_modulus());
            let pb = BigUint::from(p);
            let l = c.required_modulus();
            let r = primitive_root_of_unity(l, &pb).unwrap();
            let base = candidate_orders_with_root(&c, &pb, &r, true).unwrap();
            let reference = jacobian_order(&c, p).unwrap();
            assert!(base.contains(&reference));
            for u in units(l) {
                let ru = r.modpow(&BigUint::from(u), &pb);
                assert_eq!(
                    candidate_orders_with_root(&c, &pb, &ru, true).unwrap(),
                    base,
                    "{c:?} p={p} u={u}"
                );
                let all = candidate_orders_with_root(&c, &pb, &ru, false).unwrap();
                assert!(all.contains(&reference));
            }
        }
    }

    /// Both LLL variants reach a vector of trace norm `φ(M)·p` (directly or
    /// by enumeration), and the enumeration finds one from a basis that
    /// has none.
    #[test]
    fn lattice_routes() {
        for (m, c1, c2) in [
            (10u64, 2, 5),
            (14, 2, 7),
            (12, 3, 4),
            (22, 2, 11),
            (26, 4, 13),
        ] {
            let p = big_prime_1_mod(127, 11, m);
            let ctx = Ctx {
                r: primitive_root_of_unity(m, &p).unwrap(),
                p,
                l: m,
                pin: true,
                cache: HashMap::new(),
                cyclo: HashMap::new(),
                stats: Vec::new(),
            };
            let (basis, gram, target) = ideal_lattice(&ctx, m, c1, c2).unwrap();
            let norm = |v: &Vec<BigInt>| form(&gram, v, v);
            let mut fb = basis.clone();
            lll_gram_float(&mut fb, &gram).unwrap();
            let mut eb = basis.clone();
            lll_gram(&mut eb, &gram).unwrap();
            for b in [&fb, &eb] {
                let direct = b.iter().any(|v| norm(v) == target);
                let found = enumerate_norm(b, &gram, &target).unwrap().unwrap();
                assert_eq!(norm(&found), target);
                assert!(direct, "m={m}: LLL basis has no generator");
            }
            // Hide the generators: b_i ← b_i + b_{i+1} (or b_{i−1}) for every
            // basis vector of target norm, until none is left.
            let mut hidden = eb.clone();
            let len = hidden.len();
            for _ in 0..4 * len {
                let Some(i) = (0..len).find(|&i| norm(&hidden[i]) == target) else {
                    break;
                };
                let j = if i + 1 < len { i + 1 } else { i - 1 };
                let add = hidden[j].clone();
                for (x, y) in hidden[i].iter_mut().zip(&add) {
                    *x += y;
                }
            }
            assert!(hidden.iter().all(|v| norm(v) != target));
            let found = enumerate_norm(&hidden, &gram, &target).unwrap().unwrap();
            assert_eq!(norm(&found), target, "m={m}");
        }
    }

    /// The same at 128-bit `p`, for every primitive root `r^u`.
    #[test]
    fn independent_of_root_choice_large_p() {
        for c in [ps(2, 5, 3), ps(3, 4, 1), ps(2, 9, 2), tp(9, 1, 1)] {
            let l = c.required_modulus();
            let p = big_prime_1_mod(127, 3, l);
            let r = primitive_root_of_unity(l, &p).unwrap();
            let base = candidate_orders_with_root(&c, &p, &r, true).unwrap();
            let all = candidate_orders_with_root(&c, &p, &r, false).unwrap();
            assert!(base.iter().all(|x| all.contains(x)));
            for u in units(l) {
                let ru = r.modpow(&BigUint::from(u), &p);
                assert_eq!(
                    candidate_orders_with_root(&c, &p, &ru, true).unwrap(),
                    base,
                    "{c:?} u={u}"
                );
                assert_eq!(
                    candidate_orders_with_root(&c, &p, &ru, false).unwrap(),
                    all,
                    "{c:?} u={u}"
                );
            }
        }
    }

    #[test]
    fn rejects_bad_input() {
        let p = BigUint::from(13u32);
        assert!(matches!(
            candidate_orders(&ps(2, 5, 1), &p),
            Err(HgError::Unsupported(_))
        ));
        assert!(matches!(
            candidate_orders(&ps(2, 5, 1), &BigUint::from(21u32)),
            Err(HgError::BadPrime(_))
        ));
        assert!(matches!(
            candidate_orders(&ps(2, 5, 11), &BigUint::from(11u32)),
            Err(HgError::BadCurve(_))
        ));
        assert!(candidate_orders(&ps(3, 6, 1), &BigUint::from(19u32)).is_err());
        let pb = BigUint::from(41u32);
        assert!(candidate_orders_with_root(&ps(2, 5, 1), &pb, &BigUint::from(1u32), true).is_err());
    }

    /// The least prime `p ≡ 1 (mod l)` with `p ≥ 2^bits + offset`.
    fn big_prime_1_mod(bits: u32, offset: u64, l: u64) -> BigUint {
        let mut p: BigUint = (BigUint::one() << bits) + offset;
        let rem = (&p % l).to_u64().unwrap();
        p += (l + 1 - rem) % l;
        while !is_probable_prime_big(&p) {
            p += l;
        }
        p
    }

    /// `#Jac` of `y² = x^{2g+1} + a` at a large prime: exactly one of the
    /// all-units candidates kills random classes, and it is the pinned one.
    fn check_hyperelliptic(g: u32, a: u64, bits: u32, offset: u64, classes: usize) {
        let c = ps(2, 2 * g + 1, a);
        let p = big_prime_1_mod(bits, offset, c.required_modulus());
        let t = Instant::now();
        let pinned = candidate_orders(&c, &p).unwrap();
        let t_pin = t.elapsed();
        let all = candidate_orders_all_units(&c, &p).unwrap();
        let t_all = t.elapsed() - t_pin;
        assert_eq!(pinned.len(), 1, "g={g} bits={bits}");
        let field = Fp::new_big(&p).unwrap();
        let mut f = vec![0u64; 2 * g as usize + 2];
        f[0] = a;
        f[2 * g as usize + 1] = 1;
        let f = Poly::from_coeffs(f, &field);
        let curve = HyperellipticCurve::new(field, f).unwrap();
        let mut rng = StdRng::seed_from_u64(0xc0ffee ^ (g as u64) << 16 ^ bits as u64);
        let ds: Vec<_> = (0..classes)
            .map(|_| curve.random_element(2, &mut rng))
            .collect();
        let t2 = Instant::now();
        let killers: Vec<&BigUint> = all
            .iter()
            .filter(|n| {
                ds.iter()
                    .all(|d| curve.is_identity(&curve.scalar_mul(n, d)))
            })
            .collect();
        assert_eq!(killers, vec![&pinned[0]], "g={g} bits={bits}");
        eprintln!(
            "y^2 = x^{} + {a}, p of {} bits: pinned {:.2?}, all-units ({} candidates) {:.2?}, \
             scalar-mul check {:.2?}; #Jac has {} bits",
            2 * g + 1,
            p.bits(),
            t_pin,
            all.len(),
            t_all,
            t2.elapsed(),
            pinned[0].bits()
        );
    }

    #[test]
    fn genus2_large_primes() {
        check_hyperelliptic(2, 3, 127, 0, 3);
        check_hyperelliptic(2, 7, 255, 12345, 3);
    }

    #[test]
    fn genus3_large_primes() {
        check_hyperelliptic(3, 2, 127, 0, 3);
        check_hyperelliptic(3, 5, 255, 777, 3);
    }

    /// Pinned candidates (one each) for the other families at a 256-bit
    /// prime, with the order checked against Hasse–Weil and, for the
    /// hyperelliptic curves, by `N·D = 0` on a random class.
    #[test]
    fn other_families_256_bit() {
        for c in [
            ps(2, 9, 1),
            ps(2, 11, 2),
            ps(2, 13, 3),
            ps(2, 15, 1),
            ps(2, 17, 1),
            ps(3, 4, 2),
            ps(4, 3, 3),
            ps(3, 5, 1),
            tp(7, 1, 3),
            tp(11, 1, 2),
            tp(15, 1, 7),
        ] {
            let p = big_prime_1_mod(255, 99, c.required_modulus());
            let t = Instant::now();
            let orbits = candidate_orbit_norms(&c, &p).unwrap();
            let cands = products(&orbits).unwrap();
            let el = t.elapsed();
            assert_eq!(cands.len(), 1, "{c:?}");
            let g = c.genus().unwrap();
            let n = &cands[0];
            // (√p − 1)^{2g} ≤ N ≤ (√p + 1)^{2g}.
            let s = p.sqrt();
            assert!(n >= &(&s - 1u32).pow(2 * g));
            assert!(n <= &(&s + 2u32).pow(2 * g));
            let mut t_check = None;
            if let JacobiSumCurve::PowerSum { m: 2, n: deg, a } = c {
                let field = Fp::new_big(&p).unwrap();
                let mut f = vec![0u64; deg as usize + 1];
                f[0] = a;
                f[deg as usize] = 1;
                let curve = HyperellipticCurve::new(field, Poly::from_coeffs(f, &field)).unwrap();
                let mut rng = StdRng::seed_from_u64(deg as u64);
                let d = curve.random_element(2, &mut rng);
                let t2 = Instant::now();
                assert!(curve.is_identity(&curve.scalar_mul(n, &d)), "{c:?}");
                t_check = Some(t2.elapsed());
            }
            let levels: Vec<(u64, u64)> = orbits.iter().map(|(m, s, _)| (*m, *s)).collect();
            eprintln!(
                "{c:?} genus {g}, p of {} bits: orbits (level, size) {levels:?}, {:.2?}; \
                 #Jac {} bits; N·D check {t_check:.2?}",
                p.bits(),
                el,
                n.bits(),
            );
        }
    }

    /// Non-hyperelliptic families at a 128-bit prime: the pinned order
    /// kills a random class of the superelliptic engine. `y^m = x (x − 1)^b`
    /// stands for `y^m = x (1 − x)^b` (isomorphic by `y ↦ −y`, `m` odd).
    #[test]
    fn superelliptic_128_bit() {
        for c in [ps(3, 4, 2), ps(4, 3, 3), ps(3, 5, 1), tp(5, 1, 2)] {
            let p = big_prime_1_mod(127, 99, c.required_modulus());
            let cands = candidate_orders(&c, &p).unwrap();
            assert_eq!(cands.len(), 1, "{c:?}");
            let field = Fp::new_big(&p).unwrap();
            let (m, factors) = match c {
                JacobiSumCurve::PowerSum { m, n: deg, a } => {
                    let mut f = vec![0u64; deg as usize + 1];
                    f[0] = a;
                    f[deg as usize] = 1;
                    (m, vec![(Poly::from_coeffs(f, &field), 1)])
                }
                JacobiSumCurve::ThreePoint { m, a, b } => {
                    assert_eq!(m % 2, 1);
                    let xm1 = Poly::x().sub(&Poly::one(), &field);
                    (m, vec![(Poly::x(), a), (xm1, b)])
                }
            };
            let curve = SuperellipticCurve::new(field, m, factors).unwrap();
            let mut rng = StdRng::seed_from_u64(m as u64);
            let d = curve.random_element(2, &mut rng);
            let t = Instant::now();
            assert!(curve.is_identity(&curve.scalar_mul(&cands[0], &d)), "{c:?}");
            // A wrong order (the all-units neighbour) does not kill it.
            let wrong = &cands[0] + 1u32;
            assert!(!curve.is_identity(&curve.scalar_mul(&wrong, &d)), "{c:?}");
            eprintln!(
                "{c:?}, p of {} bits: #Jac {} bits, N·D = 0 in {:.2?}",
                p.bits(),
                cands[0].bits(),
                t.elapsed()
            );
        }
    }

    /// Exploratory (ignored): lattice dimension scaling for `y² = x^n + 1`
    /// (`n` prime, `φ(L) = n − 1`). Environment: `CM_JACOBI_MIN_N`,
    /// `CM_JACOBI_MAX_N` (default 5..31), `CM_JACOBI_BITS` (default
    /// `127,255`), `CM_JACOBI_CHECK=1` adds `N·D = 0` on one random class.
    #[test]
    #[ignore]
    fn lattice_scaling() {
        let env = |k: &str, d: u32| -> u32 {
            std::env::var(k)
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(d)
        };
        let (min_n, max_n) = (env("CM_JACOBI_MIN_N", 5), env("CM_JACOBI_MAX_N", 31));
        let bits: Vec<u32> = std::env::var("CM_JACOBI_BITS")
            .unwrap_or_else(|_| "127,255".into())
            .split(',')
            .filter_map(|b| b.trim().parse().ok())
            .collect();
        let check = std::env::var("CM_JACOBI_CHECK").is_ok_and(|v| v == "1");
        for n in (min_n..=max_n).filter(|&n| is_prime_u64(n as u64) && n >= 5) {
            for &b in &bits {
                let c = ps(2, n, 1);
                let p = big_prime_1_mod(b, 5, c.required_modulus());
                let r = primitive_root_of_unity(c.required_modulus(), &p).unwrap();
                let t = Instant::now();
                let res = orbit_norms_impl(&c, &p, &r, true);
                let el = t.elapsed();
                match res {
                    Ok((orbits, stats)) => {
                        let cands = products(&orbits).unwrap();
                        let mut verdict = String::new();
                        if check {
                            let field = Fp::new_big(&p).unwrap();
                            let mut f = vec![0u64; n as usize + 1];
                            f[0] = 1;
                            f[n as usize] = 1;
                            let curve =
                                HyperellipticCurve::new(field, Poly::from_coeffs(f, &field))
                                    .unwrap();
                            let mut rng = StdRng::seed_from_u64(n as u64);
                            let d = curve.random_element(2, &mut rng);
                            let t2 = Instant::now();
                            let ok = curve.is_identity(&curve.scalar_mul(&cands[0], &d));
                            verdict = format!(", N·D = 0: {ok} ({:.2?})", t2.elapsed());
                        }
                        eprintln!(
                            "n={n} phi={} bits={}: {} candidate(s), lattice stats \
                             (level, phi, route) {stats:?}, {el:.2?}{verdict}",
                            n - 1,
                            p.bits(),
                            cands.len()
                        );
                    }
                    Err(e) => eprintln!("n={n} bits={}: error {e}, {el:.2?}", p.bits()),
                }
            }
        }
    }
}
