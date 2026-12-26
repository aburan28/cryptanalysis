//! LLL lattice reduction.
//!
//! Lenstra–Lenstra–Lovász, "Factoring polynomials with rational
//! coefficients," Math. Annalen 1982.  The classical lattice
//! basis-reduction algorithm: given an integer lattice basis,
//! produce an equivalent basis whose vectors are nearly orthogonal
//! and the first vector approximates the shortest vector.
//!
//! This implementation pairs a `BigInt` basis with `f64`
//! Gram–Schmidt coefficients — the same hybrid that production
//! libraries (`fplll`, NTL's LLL_FP) use.  Floating-point GS is
//! sound at the dimensions and bit-sizes that matter for
//! cryptanalytic targets in this crate (≤ 30 dim, ≤ 256-bit
//! coefficients).  At higher dimensions or longer entries you'd
//! switch to `L²` (Nguyen–Stehlé 2005); we don't need that here.
//!
//! # Use case in this crate
//!
//! [`crate::cryptanalysis::hnp_ecdsa`] uses LLL to solve the
//! Hidden-Number Problem instance arising from ECDSA signatures
//! with biased per-signature nonces.  See that module for the
//! attack details; this module is the linear-algebra workhorse.

use num_bigint::{BigInt, ToBigInt};
use num_traits::{One, Signed, ToPrimitive, Zero};

// ── High-precision fixed-point arithmetic for GS ─────────────────────────────
//
// Represent each value as a BigInt where the implicit scale is 2^prec:
//   stored_int = actual_value × 2^prec
//
// `lll_reduce_hp` uses prec = HP_PREC = 2048 bits of mantissa precision,
// enough to avoid the catastrophic cancellation that f64 suffers on P-521
// HNP lattices (entries spanning 2^384 to 2^1042 → 658-bit dynamic range >
// f64's 53 bits).  [`lll_compress`] runs the same reducer on
// precision-truncated copies with a smaller `prec`.

const HP_PREC: usize = 2048;

/// Convert BigInt x to fixed point: result = x × 2^prec.
#[inline]
fn hp_from_bigint(x: &BigInt, prec: usize) -> BigInt {
    x << prec
}

/// Multiply two fixed-point values: hp(a) × hp(b) → hp(a×b).
/// (A × 2^P) × (B × 2^P) / 2^P = (A×B) × 2^P.
#[inline]
fn hp_mul(a: &BigInt, b: &BigInt, prec: usize) -> BigInt {
    (a * b) >> prec
}

/// Divide two fixed-point values: hp(a) / hp(b) → hp(a/b).
/// (A × 2^P) / (B × 2^P) = A/B; to return as fixed point: (A × 2^P × 2^P) / (B × 2^P) = (A/B) × 2^P.
#[inline]
fn hp_div(a: &BigInt, b: &BigInt, prec: usize) -> BigInt {
    if b.is_zero() {
        return BigInt::zero();
    }
    (a << prec) / b
}

/// Round a fixed-point value to the nearest integer (as plain BigInt).
fn hp_round(a: &BigInt, prec: usize) -> BigInt {
    // Add or subtract half (2^(P-1)) then arithmetic shift right by P.
    let half: BigInt = BigInt::one() << (prec - 1);
    if a.is_negative() {
        let neg_a = -a.clone();
        -((&neg_a + &half) >> prec)
    } else {
        (a + &half) >> prec
    }
}

/// High-precision Gram–Schmidt orthogonalization using `prec`-bit fixed-point.
///
/// Returns `(bstar_sq, mu)` where:
/// - `bstar_sq[i]` = ||b*_i||² as a fixed-point BigInt (= actual_norm² × 2^P)
/// - `mu[i][j]`    = μ_{i,j} as a fixed-point BigInt (= actual_μ × 2^P)
///
/// Unlike the f64 `gram_schmidt`, this function avoids the catastrophic
/// cancellation that occurs on the P-521 HNP lattice, where the GS
/// subtraction of nearly-equal ~2^1042 terms should yield exactly 0 but
/// f64 leaves a ~2^446 residual that buries the true ~2^384 GS component.
fn gram_schmidt_hp(basis: &[Vec<BigInt>], prec: usize) -> (Vec<BigInt>, Vec<Vec<BigInt>>) {
    let n = basis.len();
    let dim = if n > 0 { basis[0].len() } else { 0 };

    // bstar[i][k] = b*_i[k] in fixed point
    let mut bstar: Vec<Vec<BigInt>> = vec![vec![BigInt::zero(); dim]; n];
    // bstar_sq[i] = ||b*_i||² in fixed point
    let mut bstar_sq: Vec<BigInt> = vec![BigInt::zero(); n];
    // mu[i][j] = μ_{i,j} in fixed point
    let mut mu: Vec<Vec<BigInt>> = vec![vec![BigInt::zero(); n]; n];

    for i in 0..n {
        // Initialise b*_i ← b_i (converted to fixed point)
        for k in 0..dim {
            bstar[i][k] = hp_from_bigint(&basis[i][k], prec);
        }

        for j in 0..i {
            if bstar_sq[j].is_zero() {
                continue;
            }
            // dot = b_i · b*_j  (fixed-point scale)
            let dot: BigInt = (0..dim)
                .map(|k| hp_mul(&bstar[i][k], &bstar[j][k], prec))
                .sum();
            // μ_{i,j} = dot / ||b*_j||²  (fixed ÷ fixed → fixed)
            mu[i][j] = hp_div(&dot, &bstar_sq[j], prec);

            // b*_i -= μ_{i,j} × b*_j
            let mu_ij = mu[i][j].clone();
            for k in 0..dim {
                let sub = hp_mul(&mu_ij, &bstar[j][k], prec);
                bstar[i][k] -= sub;
            }
        }

        // ||b*_i||² = Σ_k (b*_i[k])² in fixed-point scale
        bstar_sq[i] = (0..dim)
            .map(|k| hp_mul(&bstar[i][k], &bstar[i][k], prec))
            .sum();
    }

    (bstar_sq, mu)
}

/// LLL-reduce `basis` using 2048-bit HP Gram–Schmidt.
///
/// Identical contract to [`lll_reduce`], but uses `gram_schmidt_hp`
/// internally.  Required for lattices whose entries exceed ~2^500,
/// where the standard f64 GS suffers catastrophic cancellation even
/// after overflow-scaling.  In particular, the P-521 HNP basis has
/// a ~2^658 dynamic range that f64 cannot handle.
///
/// Cost is higher than `lll_reduce` (~10-100× per GS call due to
/// BigInt arithmetic), but for cryptanalytic dimensions (≤ 30) this
/// is still milliseconds to seconds.
///
/// # Postcondition
///
/// On exit the result is certified with [`is_lll_reduced`] (one exact
/// integer Gram–Schmidt, no floating point).  `Ok(())` therefore means
/// the rows are linearly independent, size-reduced (`|μ| ≤ ½`) and
/// Lovász-reduced for `delta` (all-zero rows, which only a dependent input
/// can produce, are ignored).  Before this check the routine returned
/// `Ok(())` on unreduced bases (observed on Howgrave-Graham lattices with
/// entries above about 1.5k bits; the cause was not analysed).  If the
/// loop stopped on a stale test, the routine returns
/// `Err("basis not LLL-reduced at this precision")`.  In that case
/// `basis` is left exactly as computed (a unimodular image of the input,
/// not reduced); it is not rolled back.  Use [`lll_compress`], which
/// scales its precision with the entry size, for such lattices.
pub fn lll_reduce_hp(basis: &mut [Vec<BigInt>], delta: f64) -> Result<(), &'static str> {
    lll_reduce_hp_impl(basis, delta, HP_PREC, None)?;
    certify_reduced(basis, delta)
}

pub fn lll_reduce_hp_with_checkpoint(
    basis: &mut [Vec<BigInt>],
    delta: f64,
    checkpoint: &mut dyn FnMut() -> Result<(), &'static str>,
) -> Result<(), &'static str> {
    checkpoint()?;
    lll_reduce_hp_impl_with_checkpoint(basis, delta, HP_PREC, None, checkpoint)?;
    checkpoint()?;
    certify_reduced(basis, delta)
}

/// The exit check shared by [`lll_reduce`] and [`lll_reduce_hp`]: the exact
/// [`is_lll_reduced`] test, as an `Err` instead of a bool.
///
/// All-zero rows are skipped.  The row operations are exact integer
/// swaps and additions, so a zero row is proof that the *input* rows were
/// linearly dependent (a generating set, not a basis); [`bkz_reduce`]
/// relies on this when it inserts a vector and lets LLL cancel the
/// redundant row.  The non-zero rows must still be independent and reduced.
fn certify_reduced(basis: &[Vec<BigInt>], delta: f64) -> Result<(), &'static str> {
    let is_zero = |r: &Vec<BigInt>| r.iter().all(|x| x.is_zero());
    let ok = if basis.iter().any(is_zero) {
        let nonzero: Vec<Vec<BigInt>> = basis.iter().filter(|r| !is_zero(r)).cloned().collect();
        is_lll_reduced(&nonzero, delta)
    } else {
        is_lll_reduced(basis, delta)
    };
    if ok {
        Ok(())
    } else {
        Err("basis not LLL-reduced at this precision")
    }
}

/// The fixed-point LLL behind [`lll_reduce_hp`], with a selectable
/// fixed-point precision `prec` (bits) and an optional unimodular
/// `transform` (an `n × n` integer matrix) that receives every row swap
/// and row addition applied to `basis`.  With `transform = I` on entry,
/// on exit `basis_out = transform · basis_in`.
fn lll_reduce_hp_impl(
    basis: &mut [Vec<BigInt>],
    delta: f64,
    prec: usize,
    transform: Option<&mut Vec<Vec<BigInt>>>,
) -> Result<(), &'static str> {
    lll_reduce_hp_impl_with_checkpoint(basis, delta, prec, transform, &mut || Ok(()))
}

fn lll_reduce_hp_impl_with_checkpoint(
    basis: &mut [Vec<BigInt>],
    delta: f64,
    prec: usize,
    mut transform: Option<&mut Vec<Vec<BigInt>>>,
    checkpoint: &mut dyn FnMut() -> Result<(), &'static str>,
) -> Result<(), &'static str> {
    if !(0.25 < delta && delta < 1.0) {
        return Err("delta must be in (1/4, 1)");
    }
    let n = basis.len();
    if n == 0 {
        return Ok(());
    }
    let dim = basis[0].len();
    if dim == 0 {
        return Err("basis vectors must be non-empty");
    }
    if basis.iter().any(|v| v.len() != dim) {
        return Err("basis vectors must all have the same length");
    }
    if prec < 8 {
        return Err("fixed-point precision too small");
    }

    let max_iter = 500 * n * n * 8 + 10_000;
    let mut iter = 0;

    // delta as fixed point: floor(delta × 2^prec)
    // delta is in (0.25, 1.0); represent as ratio × 2^prec.
    let delta_hp: BigInt = {
        // Compute delta × 2^prec via integer arithmetic to avoid f64 issues.
        // delta = p/q where p = (delta × 2^53) as u64, q = 2^53.
        let p = (delta * (1u64 << 53) as f64) as u64;
        let q = 1u64 << 53;
        (BigInt::from(p) << prec) / BigInt::from(q)
    };
    let half_hp: BigInt = BigInt::one() << (prec - 1);

    let (mut bstar_sq, mut mu) = gram_schmidt_hp(basis, prec);
    let mut k = 1usize;

    while k < n {
        checkpoint()?;
        iter += 1;
        if iter > max_iter {
            return Err("LLL exceeded iteration cap (degenerate input?)");
        }

        // ── Size reduction ───────────────────────────────────────────
        for j in (0..k).rev() {
            checkpoint()?;
            // Check |μ_{k,j}| > 1/2 using fixed-point arithmetic
            let mu_abs = if mu[k][j].is_negative() {
                -mu[k][j].clone()
            } else {
                mu[k][j].clone()
            };
            if mu_abs > half_hp {
                let q_bi = hp_round(&mu[k][j], prec);
                if q_bi.is_zero() {
                    continue;
                }
                // basis[k] -= q × basis[j]
                for i in 0..dim {
                    let bji = basis[j][i].clone();
                    basis[k][i] -= &q_bi * &bji;
                }
                if let Some(tr) = transform.as_deref_mut() {
                    let rowj = tr[j].clone();
                    for (x, y) in tr[k].iter_mut().zip(rowj.iter()) {
                        *x -= &q_bi * y;
                    }
                }
                // Update μ: μ_{k,j} -= q (in fixed point)
                let q_hp = hp_from_bigint(&q_bi, prec);
                mu[k][j] -= &q_hp;
                for i in 0..j {
                    let qmu = hp_mul(&q_hp, &mu[j][i], prec);
                    mu[k][i] -= qmu;
                }
            }
        }

        // ── Lovász condition ─────────────────────────────────────────
        // Check: ||b*_k||² ≥ (δ − μ_{k,k-1}²) · ||b*_{k-1}||²
        let mu_sq = hp_mul(&mu[k][k - 1], &mu[k][k - 1], prec);
        // rhs = (delta_hp - mu_sq) × bstar_sq[k-1] / 2^prec
        let factor = &delta_hp - &mu_sq;
        let rhs = hp_mul(&factor, &bstar_sq[k - 1], prec);

        if bstar_sq[k] >= rhs {
            k += 1;
        } else {
            // Swap rows k-1 and k, then update GS values incrementally.
            //
            // After swapping b_{k-1} ↔ b_k, the new GS values are (Cohen §2.6.3):
            //   B̃ = ||b*_k||² + μ_{k,k-1}² × ||b*_{k-1}||²
            //   new ||b*_{k-1}||² = B̃
            //   new ||b*_k||²     = ||b*_k||² × ||b*_{k-1}||² / B̃
            //   new μ_{k,k-1}     = μ_{k,k-1} × ||b*_{k-1}||² / B̃
            //   new μ_{k-1,j}     = old μ_{k,j}      for j < k-1
            //   new μ_{k,j}       = old μ_{k-1,j}    for j < k-1
            //   new μ_{i,k-1}     = (μ_{i,k}×B_k + μ_{i,k-1}×μ̂×B_{k-1}) / B̃   for i > k
            //   new μ_{i,k}       = μ_{i,k-1} − μ̂×μ_{i,k}                        for i > k
            //
            // All division/multiplication in fixed point.
            let mu_hat = mu[k][k - 1].clone();
            let old_bkm1 = bstar_sq[k - 1].clone();
            let old_bk = bstar_sq[k].clone();

            basis.swap(k, k - 1);
            if let Some(tr) = transform.as_deref_mut() {
                tr.swap(k, k - 1);
            }

            let mu_hat_sq = hp_mul(&mu_hat, &mu_hat, prec);
            let b_tilde = &old_bk + &hp_mul(&mu_hat_sq, &old_bkm1, prec);

            if b_tilde.is_zero() {
                // Degenerate basis — fall back to full recompute.
                let (new_bstar_sq, new_mu) = gram_schmidt_hp(basis, prec);
                bstar_sq = new_bstar_sq;
                mu = new_mu;
            } else {
                bstar_sq[k - 1] = b_tilde.clone();
                bstar_sq[k] = (&old_bk * &old_bkm1) / &b_tilde;
                mu[k][k - 1] = (&mu_hat * &old_bkm1) / &b_tilde;

                // Swap μ rows k-1 and k for column indices j < k-1.
                {
                    let (rows_lo, rows_hi) = mu.split_at_mut(k);
                    let row_km1 = &mut rows_lo[k - 1];
                    let row_k = &mut rows_hi[0];
                    for j in 0..k - 1 {
                        std::mem::swap(&mut row_km1[j], &mut row_k[j]);
                    }
                }

                // Update μ_{i,k-1} and μ_{i,k} for i > k.
                for i in k + 1..n {
                    let old_mu_i_k = mu[i][k].clone();
                    let old_mu_i_km1 = mu[i][k - 1].clone();
                    let term1 = hp_mul(&old_mu_i_k, &old_bk, prec);
                    let term2 = hp_mul(&hp_mul(&old_mu_i_km1, &mu_hat, prec), &old_bkm1, prec);
                    let num = &term1 + &term2;
                    mu[i][k - 1] = hp_div(&num, &b_tilde, prec);
                    mu[i][k] = old_mu_i_km1 - hp_mul(&mu_hat, &old_mu_i_k, prec);
                }
            }

            k = if k > 1 { k - 1 } else { 1 };
        }
    }
    Ok(())
}

// ── Iterated-compression LLL ─────────────────────────────────────────────────
//
// In the spirit of Ryan–Heninger, "Fast practical lattice reduction through
// iterated compression" (CRYPTO 2023; the `flatter` tool).  Instead of
// running a high-precision LLL on the full-width basis, repeatedly
//   (a) take the exact bit-size profile of the current basis,
//   (b) round away the common low bits, so the working copy keeps a bounded
//       number of bits (a precision-truncated copy; dimension unchanged),
//   (c) reduce the copy with the fixed-point LLL while recording the
//       unimodular transform U,
//   (d) apply U to the full-precision basis,
// and stop when the exact (rational, no floating point) check of
// size-reduction and the Lovász condition passes.  The truncated copy only
// *guides* the choice of U: any unimodular U keeps the lattice, so
// soundness never depends on the truncation, and the exact potential
// ∏ d_i (a positive integer) must strictly drop for a pass to be kept,
// which also bounds the number of passes.
//
// This is an own implementation of the idea, not a port of `flatter`: it
// has no recursive slicing of the profile and no fast matrix multiplication.

/// Exact integral Gram–Schmidt data (Cohen, *A Course in Computational
/// Algebraic Number Theory*, Alg. 2.6.7): `d[i]` is the Gram determinant
/// of the first `i` rows (`d[0] = 1`) and `lambda[i][j] = d[j+1]·μ_{i,j}`.
struct IntGs {
    d: Vec<BigInt>,
    lambda: Vec<Vec<BigInt>>,
}

/// Exact integral Gram–Schmidt; `None` if the rows are linearly dependent.
fn int_gs(basis: &[Vec<BigInt>]) -> Option<IntGs> {
    let n = basis.len();
    let mut d = vec![BigInt::one(); n + 1];
    let mut lambda = vec![vec![BigInt::zero(); n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut u: BigInt = basis[i].iter().zip(&basis[j]).map(|(a, b)| a * b).sum();
            for k in 0..j {
                let num = &d[k + 1] * &u - &lambda[i][k] * &lambda[j][k];
                u = num / &d[k];
            }
            if j < i {
                lambda[i][j] = u;
            } else {
                if !u.is_positive() {
                    return None;
                }
                d[i + 1] = u;
            }
        }
    }
    Some(IntGs { d, lambda })
}

/// Exact check that the basis behind `gs` is size-reduced (|μ| ≤ 1/2) and
/// satisfies the Lovász condition for δ = `delta_num / delta_den`:
/// `δ·d_k² ≤ d_{k+1}·d_{k-1} + λ_{k,k-1}²` (0-based, `d` as in [`IntGs`]).
fn int_gs_is_reduced(gs: &IntGs, delta_num: &BigInt, delta_den: &BigInt) -> bool {
    let n = gs.d.len() - 1;
    for i in 1..n {
        for j in 0..i {
            let twice: BigInt = &gs.lambda[i][j] * 2;
            if twice.abs() > gs.d[j + 1] {
                return false;
            }
        }
    }
    for k in 1..n {
        let lhs =
            delta_den * (&gs.d[k + 1] * &gs.d[k - 1] + &gs.lambda[k][k - 1] * &gs.lambda[k][k - 1]);
        let rhs = delta_num * &gs.d[k] * &gs.d[k];
        if lhs < rhs {
            return false;
        }
    }
    true
}

/// The LLL potential ∏ d_i (a positive integer; each swap lowers it).
fn int_gs_potential(gs: &IntGs) -> BigInt {
    gs.d[1..].iter().product()
}

/// log2 of a positive BigInt as f64.
fn log2_big(x: &BigInt) -> f64 {
    let b = x.bits();
    if b <= 1000 {
        x.to_f64().unwrap_or(f64::MAX).log2()
    } else {
        let sh = (b - 64) as usize;
        (x >> sh).to_f64().unwrap_or(f64::MAX).log2() + sh as f64
    }
}

/// Round-to-nearest `x / 2^s` (half away from zero), the precision
/// truncation of one entry.
fn truncate_round(x: &BigInt, s: usize) -> BigInt {
    if s == 0 {
        return x.clone();
    }
    let half: BigInt = BigInt::one() << (s - 1);
    if x.is_negative() {
        -((-x + &half) >> s)
    } else {
        (x + &half) >> s
    }
}

/// `u · basis` for an integer matrix `u` (`n × n`) and `n` basis rows.
fn apply_transform(u: &[Vec<BigInt>], basis: &[Vec<BigInt>]) -> Vec<Vec<BigInt>> {
    let n = basis.len();
    let dim = basis[0].len();
    let mut out = vec![vec![BigInt::zero(); dim]; n];
    for i in 0..n {
        for j in 0..n {
            if u[i][j].is_zero() {
                continue;
            }
            for c in 0..dim {
                if !basis[j][c].is_zero() {
                    out[i][c] += &u[i][j] * &basis[j][c];
                }
            }
        }
    }
    out
}

/// Exact test (integer Gram determinants, no floating point) that the rows
/// of `basis` are linearly independent, size-reduced (`|μ_{i,j}| ≤ ½`) and
/// Lovász-reduced for `delta` (read as `⌊δ·2^53⌋ / 2^53`).  Use it to
/// certify the output of [`lll_reduce`], [`lll_reduce_hp`] or
/// [`lll_compress`].  [`lll_reduce`] and [`lll_reduce_hp`] run this test on
/// exit and return `Err` when it fails; [`lll_compress`] stops on it.
pub fn is_lll_reduced(basis: &[Vec<BigInt>], delta: f64) -> bool {
    if !(0.25 < delta && delta < 1.0) {
        return false;
    }
    let num = BigInt::from((delta * (1u64 << 53) as f64) as u64);
    let den = BigInt::from(1u64 << 53);
    int_gs(basis).is_some_and(|gs| int_gs_is_reduced(&gs, &num, &den))
}

/// Gram determinant `det(B·Bᵀ)` of the rows (the squared lattice volume),
/// `None` if the rows are linearly dependent.
pub fn gram_determinant(basis: &[Vec<BigInt>]) -> Option<BigInt> {
    int_gs(basis).map(|gs| gs.d[basis.len()].clone())
}

/// Fixed-point precision for a working copy whose entries have `t` bits:
/// the entry width plus a margin.  Not capped at `HP_PREC` (2048 bits is not
/// enough for entries of several thousand bits); a full-width pass that
/// fails to lower the exact potential is retried at double precision.
fn compress_prec(t: usize, dim: usize) -> usize {
    (t + 2 * dim + 64).max(256)
}

/// LLL-reduce `basis` in place by iterated compression (see the section
/// comment above); `delta ∈ (1/4, 1)` as for [`lll_reduce`].
///
/// Returns `Ok` only when an **exact** check (integer Gram determinants,
/// no floating point) shows the final basis size-reduced (`|μ_{i,j}| ≤ ½`)
/// and Lovász-reduced for `delta` (`delta` is read as `⌊δ·2^53⌋ / 2^53`).
/// The rows must be linearly independent (`n ≤ dim`); otherwise `Err`.
/// Terminates on every input: the number of passes is capped, and each kept
/// pass strictly lowers the positive-integer LLL potential; `Err` is
/// returned when the cap is hit or a full-width pass changes nothing.
pub fn lll_compress(basis: &mut [Vec<BigInt>], delta: f64) -> Result<(), &'static str> {
    if !(0.25 < delta && delta < 1.0) {
        return Err("delta must be in (1/4, 1)");
    }
    let n = basis.len();
    if n == 0 {
        return Ok(());
    }
    let dim = basis[0].len();
    if dim == 0 {
        return Err("basis vectors must be non-empty");
    }
    if basis.iter().any(|v| v.len() != dim) {
        return Err("basis vectors must all have the same length");
    }
    if n > dim {
        return Err("more basis vectors than coordinates");
    }
    let delta_num = BigInt::from((delta * (1u64 << 53) as f64) as u64);
    let delta_den = BigInt::from(1u64 << 53);

    let guard = 2 * dim + 64; // precision margin, in bits
    let max_bits = |b: &[Vec<BigInt>]| {
        b.iter()
            .flatten()
            .map(|x| x.bits() as usize)
            .max()
            .unwrap_or(0)
    };
    let max_passes = 200 + max_bits(basis) / dim.max(1);
    // Working-copy width: starts small, doubles whenever a pass makes no progress.
    let mut t_cur = 2 * guard;
    let mut full_next = false;

    for _pass in 0..max_passes {
        let gs = int_gs(basis).ok_or("basis vectors are linearly dependent")?;
        if int_gs_is_reduced(&gs, &delta_num, &delta_den) {
            return Ok(());
        }
        let mb = max_bits(basis);
        // (a) profile: ℓ_i = log2 ||b*_i||; spread = (largest entry) − min ℓ_i.
        let l_min = (0..n)
            .map(|i| 0.5 * (log2_big(&gs.d[i + 1]) - log2_big(&gs.d[i])))
            .fold(f64::INFINITY, f64::min)
            .max(0.0);
        let spread = (mb as f64 - l_min).max(0.0).ceil() as usize;
        // (b) the copy keeps spread + 2·dim + 64 bits at most (that is, the
        // common low bits below the smallest Gram–Schmidt norm, less the
        // margin, are dropped), and no more than the current width t_cur.
        let t_spread = spread + guard;
        let t = if full_next { mb } else { t_cur.min(t_spread) };
        if t >= mb {
            full_next = false;
            // Lossless copy: reduce the full-precision basis in place, at a
            // precision that doubles on every attempt that does not lower
            // the exact potential (the result is reverted in that case).
            let before = basis.to_vec();
            let pot_before = int_gs_potential(&gs);
            let mut improved = false;
            for attempt in 0..8 {
                basis.clone_from_slice(&before);
                let prec = (compress_prec(mb, dim) << attempt).min(1 << 16);
                if lll_reduce_hp_impl(basis, delta, prec, None).is_err() {
                    continue;
                }
                // Size reduction alone leaves the potential unchanged, so an
                // equal potential counts when the basis did change.
                let ok = int_gs(basis).is_some_and(|g| {
                    let pot = int_gs_potential(&g);
                    pot < pot_before || (pot == pot_before && *basis != before[..])
                });
                if ok {
                    improved = true;
                    break;
                }
            }
            if !improved {
                basis.clone_from_slice(&before);
                return Err("no progress at full precision");
            }
            continue;
        }
        let s = mb - t;
        let mut copy: Vec<Vec<BigInt>> = basis
            .iter()
            .map(|r| r.iter().map(|x| truncate_round(x, s)).collect())
            .collect();
        // (c) reduce the copy, recording the unimodular transform.
        let mut u: Vec<Vec<BigInt>> = (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        if i == j {
                            BigInt::one()
                        } else {
                            BigInt::zero()
                        }
                    })
                    .collect()
            })
            .collect();
        let reduced = lll_reduce_hp_impl(&mut copy, delta, compress_prec(t, dim), Some(&mut u));
        // (d) lift: apply U to the full-precision basis; keep it only if the
        // exact potential drops (otherwise widen the copy).
        let mut kept = false;
        if reduced.is_ok() {
            let cand = apply_transform(&u, basis);
            if let Some(gs_new) = int_gs(&cand) {
                if int_gs_potential(&gs_new) < int_gs_potential(&gs) {
                    basis.clone_from_slice(&cand);
                    kept = true;
                }
            }
        }
        if !kept {
            if t >= t_spread {
                // The copy already covers the whole profile: only the exact
                // full-width basis can make further progress.
                full_next = true;
            }
            t_cur = t.saturating_mul(2);
        }
    }
    Err("iterated compression exceeded its pass cap")
}

/// LLL-reduce `basis` in place using Lovász parameter `delta`.
///
/// The standard choice is `delta = 0.75`.  Higher (closer to 1)
/// gives a stronger reduction at higher cost; lower gives weaker
/// reduction.  Theory requires `delta ∈ (1/4, 1)`.
///
/// `basis` is a list of basis vectors, each of equal length.  The
/// rows are *the* basis vectors (not columns).
///
/// Returns `Err` if the input is malformed or the algorithm fails
/// to terminate within a generous iteration cap.
///
/// # Postcondition
///
/// On exit the result is certified with [`is_lll_reduced`] (one exact
/// integer Gram–Schmidt).  `Ok(())` means the rows are linearly
/// independent, size-reduced and Lovász-reduced for `delta` (all-zero rows,
/// which only a dependent input can produce, are ignored: [`bkz_reduce`]
/// feeds a dependent generating set and drops the zero row).  The `f64`
/// loop was observed to stop on a stale test well inside its documented
/// envelope (unreduced output on 128-bit-N Coppersmith lattices, one P-384
/// HNP instance with a size-reduction violation); in that case the routine
/// returns `Err("basis not LLL-reduced at this precision")`
/// and leaves `basis` exactly as computed (not reduced, not rolled back).
/// [`bkz_reduce`] calls this routine, so it inherits the check.
pub fn lll_reduce(basis: &mut [Vec<BigInt>], delta: f64) -> Result<(), &'static str> {
    lll_reduce_unchecked(basis, delta)?;
    certify_reduced(basis, delta)
}

/// The `f64` LLL loop behind [`lll_reduce`], without the exit check (the
/// behaviour of `lll_reduce` before the postcondition was added).
fn lll_reduce_unchecked(basis: &mut [Vec<BigInt>], delta: f64) -> Result<(), &'static str> {
    if !(0.25 < delta && delta < 1.0) {
        return Err("delta must be in (1/4, 1)");
    }
    let n = basis.len();
    if n == 0 {
        return Ok(());
    }
    let dim = basis[0].len();
    if dim == 0 {
        return Err("basis vectors must be non-empty");
    }
    if basis.iter().any(|v| v.len() != dim) {
        return Err("basis vectors must all have the same length");
    }

    // Iteration cap: classical LLL is O(n^4 log B) on n-dim basis
    // with entries ≤ B in magnitude.  Cap is generous to handle
    // cryptographic-size inputs (256-bit entries on dim ~ 30) while
    // still preventing pathological non-termination.  Originally
    // `50 · n²`; bumped to `500 · n² · 8` after a secp256k1 HNP
    // basis hit the cap with dim = 14 — `cap = 500·196·8 + 10⁴ ≈
    // 800K iterations` is well above the worst-case at our sizes.
    let max_iter = 500 * n * n * 8 + 10_000;
    let mut iter = 0;

    let (mut bstar, mut mu) = gram_schmidt(basis);
    let mut k = 1usize;

    while k < n {
        iter += 1;
        if iter > max_iter {
            return Err("LLL exceeded iteration cap (degenerate input?)");
        }

        // ── Size reduction (work top-down from j = k-1 to 0) ────────
        for j in (0..k).rev() {
            if mu[k][j].abs() > 0.5 {
                let q = mu[k][j].round();
                if q == 0.0 {
                    continue;
                }
                // Use the f64 round directly — for our sizes it fits in i64.
                // For safety we'd ideally round in BigInt arithmetic, but
                // for HNP-attack-scale lattices f64 round is exact.
                let q_int = q as i64;
                let q_bi = q_int.to_bigint().unwrap();
                for i in 0..dim {
                    let bji = basis[j][i].clone();
                    basis[k][i] -= &q_bi * &bji;
                }
                let qf = q_int as f64;
                // μ[k][j] update: μ[j][j] = 1 (b_j has coefficient 1
                // on bstar_j), but we don't store the diagonal.
                mu[k][j] -= qf;
                for i in 0..j {
                    mu[k][i] -= qf * mu[j][i];
                }
            }
        }

        // ── Lovász condition ────────────────────────────────────────
        let bsk_sq: f64 = bstar[k].iter().map(|x| x * x).sum();
        let bs_km1_sq: f64 = bstar[k - 1].iter().map(|x| x * x).sum();
        let mu_sq = mu[k][k - 1] * mu[k][k - 1];

        if bsk_sq >= (delta - mu_sq) * bs_km1_sq {
            k += 1;
        } else {
            basis.swap(k, k - 1);
            // Swap invalidates the GS data; cheapest correct fix is
            // to recompute from scratch.  At our dimensions (≤ 30)
            // this is microseconds.
            let (new_bstar, new_mu) = gram_schmidt(basis);
            bstar = new_bstar;
            mu = new_mu;
            k = if k > 1 { k - 1 } else { 1 };
        }
    }
    Ok(())
}

/// Gram–Schmidt orthogonalisation in `f64` precision with auto-scaling.
///
/// Returns `(bstar, mu)` where `bstar[i]` is the i-th orthogonal
/// vector and `mu[i][j]` is the GS coefficient
/// `<b_i, bstar_j> / <bstar_j, bstar_j>` for `j < i`.
///
/// Auto-scaling: if any basis entry exceeds ~2^500, all entries are
/// logically divided by a power of 2 before the f64 conversion so
/// that inner products (dim ≤ 30, entry ≤ 2^500) stay below f64::MAX
/// (≈ 2^1023).  The μ_{ij} coefficients are invariant to global
/// scaling, so the result is identical to unscaled GS.
///
/// This handles the P-521 HNP basis whose n² diagonal entries are
/// ~2^1042, which overflow unscaled f64 to Inf and produce NaN.
fn gram_schmidt(basis: &[Vec<BigInt>]) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let n = basis.len();
    let dim = if n > 0 { basis[0].len() } else { 0 };

    // Find the max bit-length of all non-zero basis entries.
    let max_bits = basis
        .iter()
        .flatten()
        .filter(|x| !x.is_zero())
        .map(|x| x.bits())
        .max()
        .unwrap_or(0);

    // We need dim * (max_scaled_entry)^2 < 2^1023 to prevent dot-product
    // overflow.  With dim ≤ 30: 2*target + 5 < 1023 → target < 509.
    // Use 500 for a comfortable margin.
    let scale_shift: u32 = if max_bits > 500 {
        (max_bits - 500) as u32
    } else {
        0
    };

    let to_f = |x: &BigInt| big_to_f64_scaled(x, scale_shift);

    let mut bstar: Vec<Vec<f64>> = vec![vec![0.0; dim]; n];
    let mut mu: Vec<Vec<f64>> = vec![vec![0.0; n]; n];

    for i in 0..n {
        let bi: Vec<f64> = basis[i].iter().map(to_f).collect();
        bstar[i].copy_from_slice(&bi);
        for j in 0..i {
            let dot: f64 = bi.iter().zip(&bstar[j]).map(|(a, b)| a * b).sum();
            let norm: f64 = bstar[j].iter().map(|x| x * x).sum();
            mu[i][j] = if norm > 0.0 { dot / norm } else { 0.0 };
            for k in 0..dim {
                bstar[i][k] -= mu[i][j] * bstar[j][k];
            }
        }
    }
    (bstar, mu)
}

/// Convert `BigInt` to `f64`, dividing by `2^scale_shift` without
/// passing through Inf for large values.
///
/// For entries that fit in f64 normally (`bits + scale_shift ≤ 1020`),
/// this is equivalent to `x.to_f64() / 2^scale_shift`.  For larger
/// entries (e.g. n² for P-521 at ~2^1042), we first right-shift the
/// integer to bring it into f64 exponent range, then re-apply the
/// remaining exponent difference as a float multiply.  This preserves
/// small entries (e.g. 2^384 scaled by 2^542 → 2^{-158} ≈ 2.7×10^{-48},
/// well above f64's minimum positive normal ≈ 2^{-1022}).
fn big_to_f64_scaled(x: &BigInt, scale_shift: u32) -> f64 {
    if x.is_zero() || scale_shift == 0 {
        return x.to_f64().unwrap_or(0.0);
    }
    let sign: f64 = if x.is_negative() { -1.0 } else { 1.0 };
    // Work with the absolute value as a BigInt for bit operations.
    let abs: BigInt = if x.is_negative() {
        -x.clone()
    } else {
        x.clone()
    };
    let nbits = abs.bits() as u32;

    if nbits + scale_shift <= 1020 {
        // Safe direct path: convert to f64 then apply the scale.
        let v = abs.to_f64().unwrap_or(0.0);
        // 2^scale_shift is exactly representable in f64 for scale_shift < 1024.
        sign * v / f64::powi(2.0, scale_shift as i32)
    } else {
        // abs >= 2^(1020 - scale_shift), so direct to_f64() would overflow.
        // Shift abs right to bring it to ~2^1020 bits, then adjust exponent.
        let extra_shift = nbits.saturating_sub(1020);
        let shifted = &abs >> extra_shift as usize;
        let v = shifted.to_f64().unwrap_or(0.0);
        // v ≈ abs / 2^extra_shift, and we want abs / 2^scale_shift.
        // Result = v * 2^(extra_shift - scale_shift).
        let exp: i32 = (extra_shift as i32) - (scale_shift as i32);
        sign * v * f64::powi(2.0, exp)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_bigint::ToBigInt;

    fn vec_bigint(xs: &[i64]) -> Vec<BigInt> {
        xs.iter().map(|x| x.to_bigint().unwrap()).collect()
    }

    /// Smallest non-trivial LLL test from the original paper.
    #[test]
    fn lll_two_dim_obvious_reduction() {
        // Basis (1, 1, 1) and (-1, 0, 2).  After LLL we expect
        // shorter vectors.
        let mut basis = vec![vec_bigint(&[1, 1, 1]), vec_bigint(&[-1, 0, 2])];
        lll_reduce(&mut basis, 0.75).unwrap();
        // Reduced first vector should have norm² ≤ 3.
        let norm_sq: i64 = basis[0]
            .iter()
            .map(|x| {
                let xv = x.to_i64().unwrap();
                xv * xv
            })
            .sum();
        assert!(norm_sq <= 3, "got norm² = {}", norm_sq);
    }

    /// Reduced basis should satisfy size-reduction: |μ_ij| ≤ 1/2.
    #[test]
    fn reduced_basis_satisfies_size_reduction() {
        // Random-ish 4-dim integer basis.
        let mut basis = vec![
            vec_bigint(&[10, 23, 1, 5]),
            vec_bigint(&[7, -3, 12, 19]),
            vec_bigint(&[-4, 8, 15, -2]),
            vec_bigint(&[3, 11, -6, 9]),
        ];
        lll_reduce(&mut basis, 0.75).unwrap();
        let (_bstar, mu) = gram_schmidt(&basis);
        for i in 1..basis.len() {
            for j in 0..i {
                assert!(
                    mu[i][j].abs() <= 0.5 + 1e-9,
                    "size-reduction violated: μ[{}][{}] = {}",
                    i,
                    j,
                    mu[i][j]
                );
            }
        }
    }

    /// Identity basis is already reduced — LLL should be a no-op.
    #[test]
    fn identity_basis_is_already_reduced() {
        let mut basis = vec![
            vec_bigint(&[1, 0, 0]),
            vec_bigint(&[0, 1, 0]),
            vec_bigint(&[0, 0, 1]),
        ];
        let original = basis.clone();
        lll_reduce(&mut basis, 0.75).unwrap();
        assert_eq!(basis, original);
    }

    /// Swap should produce shorter first vector when input has a
    /// long-followed-by-short ordering.
    #[test]
    fn long_short_basis_swaps() {
        let mut basis = vec![vec_bigint(&[100, 0]), vec_bigint(&[1, 1])];
        lll_reduce(&mut basis, 0.75).unwrap();
        // Norm² of first vector should be ≤ 2 (the short one).
        let norm_sq: i64 = basis[0]
            .iter()
            .map(|x| {
                let xv = x.to_i64().unwrap();
                xv * xv
            })
            .sum();
        assert!(norm_sq <= 2);
    }

    #[test]
    fn rejects_invalid_delta() {
        let mut basis: Vec<Vec<BigInt>> = vec![vec_bigint(&[1, 0]), vec_bigint(&[0, 1])];
        assert!(lll_reduce(&mut basis, 1.5).is_err());
        assert!(lll_reduce(&mut basis, 0.1).is_err());
    }

    /// lll_reduce_hp with incremental GS swap should agree with lll_reduce on
    /// a medium basis that exercises multiple swap steps.
    #[test]
    fn lll_hp_incremental_swap_matches_lll_on_4dim() {
        // A 4-dim basis that requires several swaps.
        let mut a = vec![
            vec_bigint(&[10, 23, 1, 5]),
            vec_bigint(&[7, -3, 12, 19]),
            vec_bigint(&[-4, 8, 15, -2]),
            vec_bigint(&[3, 11, -6, 9]),
        ];
        let mut b = a.clone();
        lll_reduce(&mut a, 0.75).unwrap();
        lll_reduce_hp(&mut b, 0.75).unwrap();
        // Both should produce a first vector of the same squared norm.
        let norm_sq =
            |v: &Vec<BigInt>| -> i64 { v.iter().map(|x| x.to_i64().unwrap().pow(2)).sum() };
        assert_eq!(
            norm_sq(&a[0]),
            norm_sq(&b[0]),
            "HP (incremental) and f64 LLL diverge on 4-dim basis"
        );
    }

    /// lll_reduce_hp should agree with lll_reduce on small inputs.
    #[test]
    fn lll_hp_matches_lll_on_small_basis() {
        // Use the same known-reduced basis from lll_two_dim_obvious_reduction.
        let mut a = vec![vec_bigint(&[1, 1, 1]), vec_bigint(&[-1, 0, 2])];
        let mut b = a.clone();
        lll_reduce(&mut a, 0.75).unwrap();
        lll_reduce_hp(&mut b, 0.75).unwrap();

        // Both should produce vectors of the same length (not necessarily identical
        // order, but the first vector should be the same short vector).
        let norm_a0: i64 = a[0].iter().map(|x| x.to_i64().unwrap().pow(2)).sum();
        let norm_b0: i64 = b[0].iter().map(|x| x.to_i64().unwrap().pow(2)).sum();
        assert_eq!(
            norm_a0, norm_b0,
            "HP and f64 LLL should find same-length first vector"
        );
    }

    /// lll_reduce_hp should recover key on P-384 (a larger-entry case that
    /// exercises the HP path more than P-256 would).
    #[test]
    fn lll_hp_recovers_p384_key() {
        use crate::cryptanalysis::hnp_ecdsa::{
            hnp_recover_key_with_reduction, BiasedSignature, HnpReduction,
        };
        use crate::ecc::curve::CurveParams;
        use crate::ecc::keys::EccKeyPair;
        use crate::ecc::point::Point;
        use crate::utils::mod_inverse;
        use num_bigint::{BigUint, RandBigInt};
        use num_traits::Zero;
        use rand::rngs::StdRng;
        use rand::{RngCore, SeedableRng};

        let curve = CurveParams::p384();
        let n = &curve.n;
        let mut rng = StdRng::seed_from_u64(0xC0FFEE);
        let d = rng.gen_biguint_below(n);
        let kp = EccKeyPair::from_private(d.clone(), &curve);
        let k_bits = 288u32;

        let mut k_rng = StdRng::seed_from_u64(0xDEADBEEF);
        let mut z_seed: u64 = 0xDEAD_BEEF;
        let mut sigs: Vec<BiasedSignature> = Vec::new();
        while sigs.len() < 8 {
            let bytes = k_bits.div_ceil(8) as usize;
            let mut buf = vec![0u8; bytes];
            k_rng.fill_bytes(&mut buf);
            let extra = bytes as u32 * 8 - k_bits;
            if extra > 0 {
                buf[0] &= 0xff >> extra;
            }
            let k = BigUint::from_bytes_be(&buf);
            if k.is_zero() {
                continue;
            }
            let z = BigUint::from(z_seed) % n;
            z_seed = z_seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let g = curve.generator();
            let a_fe = curve.a_fe();
            let kg = g.scalar_mul(&k, &a_fe);
            let x1 = match &kg {
                Point::Affine { x, .. } => x.value.clone(),
                Point::Infinity => continue,
            };
            let r = &x1 % n;
            if r.is_zero() {
                continue;
            }
            let rd = (&r * &d) % n;
            let z_plus_rd = (&z + &rd) % n;
            let k_inv = match mod_inverse(&k, n) {
                Some(v) => v,
                None => continue,
            };
            let s = (&k_inv * &z_plus_rd) % n;
            if s.is_zero() {
                continue;
            }
            sigs.push(BiasedSignature { r, s, z, k_bits });
        }

        let recovered =
            hnp_recover_key_with_reduction(&curve, &kp.public, &sigs, HnpReduction::LllHp).unwrap();
        assert_eq!(recovered, d, "HP LLL should recover P-384 private key");
    }
}

// ── BKZ (Block Korkine-Zolotarev) lattice reduction ──────────────────────────
//
// Schnorr 1987, refined by Schnorr-Euchner 1991.  Stronger than LLL —
// for each consecutive block of size β, find the shortest vector in
// the projected sublattice via enumeration and use it to refine the
// basis.  BKZ-2 reduces to LLL; β = 20 is "comfortable" with f64 GS;
// β > 30 needs extended-precision GS (`L²` of Nguyen-Stehlé) which we
// don't implement.
//
// Reference: Chen-Nguyen "BKZ 2.0: Better Lattice Security Estimates"
// (Asiacrypt 2011).  We implement the basic Schnorr-Euchner BKZ
// without the 2.0 enhancements (no extreme pruning, no progressive
// sieving) — sufficient for HNP attacks at sub-bit bias.

/// BKZ-β reduction.  Extends [`lll_reduce`] with block enumeration:
/// for each `k`, finds the shortest vector in the projected lattice
/// `π_k(L_{[k..k+β-1]})` and inserts it at position `k`.  Repeats
/// until a full pass produces no improvement.
///
/// `delta` = LLL Lovász parameter (use 0.99 inside BKZ for
/// stronger LLL-cleanup between block insertions).
/// `beta` = block size.  Cost is roughly `2^β` enumeration ops per
/// block per round; β = 20 is practical, β = 25 is slow but
/// feasible, β = 30 needs better GS precision than `f64` provides.
pub fn bkz_reduce(
    basis: &mut Vec<Vec<BigInt>>,
    beta: usize,
    delta: f64,
) -> Result<(), &'static str> {
    if beta < 2 {
        return Err("BKZ block size must be ≥ 2");
    }
    let n = basis.len();
    if n == 0 {
        return Ok(());
    }

    // Initial LLL pass — BKZ assumes the basis is already LLL-reduced.
    lll_reduce(basis, delta)?;

    // Iterative BKZ rounds: pass over all start positions; if any
    // insertion happens, do another full pass.  Bounded total
    // rounds for safety.
    let max_rounds = 8 * n;
    for _round in 0..max_rounds {
        let mut changed = false;
        for k in 0..n.saturating_sub(1) {
            let end = (k + beta - 1).min(n - 1);
            // Compute GS data restricted to rows [k..=end].
            let (bstar, mu) = gram_schmidt(&basis[..]);
            let block_norms_sq: Vec<f64> = (k..=end)
                .map(|i| bstar[i].iter().map(|x| x * x).sum())
                .collect();
            // Build mu_block[i][j] for i, j in 0..(end-k+1), j < i,
            // mapping mu_block[i][j] = mu[k+i][k+j].
            let block_dim = end - k + 1;
            let mut mu_block: Vec<Vec<f64>> = vec![vec![0.0; block_dim]; block_dim];
            for i in 0..block_dim {
                for j in 0..i {
                    mu_block[i][j] = mu[k + i][k + j];
                }
            }
            // Bound: ||b*_k||² (the current best at position k).  Any
            // shorter vector in the projected lattice is an improvement.
            let r_sq = block_norms_sq[0] * 0.999; // strict improvement
            let candidate = enumerate_block(&block_norms_sq, &mu_block, r_sq);
            if let Some(coeffs) = candidate {
                // Build the candidate vector v = Σ coeffs[i] · basis[k+i] (in original Z basis).
                let dim = basis[0].len();
                let mut v: Vec<BigInt> = vec![BigInt::zero(); dim];
                for i in 0..block_dim {
                    if coeffs[i] == 0 {
                        continue;
                    }
                    let c_bi = BigInt::from(coeffs[i]);
                    for d in 0..dim {
                        v[d] += &c_bi * &basis[k + i][d];
                    }
                }
                // Insert v at position k, shift the rest down,
                // then LLL-reduce — LLL drops the now-redundant vector.
                basis.insert(k, v);
                lll_reduce(basis, delta)?;
                // After LLL the basis has rank ≤ original rank n.
                // Drop any zero rows that LLL produced.
                basis.retain(|row| row.iter().any(|x| !x.is_zero()));
                if basis.len() < n {
                    // LLL collapsed — abort safely.
                    return Err("BKZ insertion produced rank-deficient basis");
                }
                changed = true;
                break; // restart the outer round
            }
        }
        if !changed {
            return Ok(());
        }
    }
    Err("BKZ exceeded round cap (degenerate input?)")
}

/// Schnorr-Euchner enumeration: find the shortest non-zero
/// vector in the projected lattice with coefficients in `Z^d`,
/// constrained to squared-norm `< radius_sq`.  Returns the integer
/// coefficient vector or `None` if no shorter vector exists.
///
/// `bstar_norms_sq[i]` = `||b*_{k+i}||²` for the `d` block vectors.
/// `mu[i][j]` for `j < i` = the GS coefficient `μ_{k+i, k+j}`
/// (only block-internal coefficients).
///
/// Algorithm: depth-first enumeration with center-rounding and
/// bound-pruning.  At each level `i`, the optimal continuous `x_i`
/// is `−Σ_{j>i} μ_{j,i} · x_j`; we try integer values in a window
/// around it whose width is bounded by the remaining squared-norm
/// budget.
fn enumerate_block(bstar_norms_sq: &[f64], mu: &[Vec<f64>], radius_sq: f64) -> Option<Vec<i64>> {
    let d = bstar_norms_sq.len();
    if d == 0 {
        return None;
    }
    let mut x = vec![0i64; d];
    let mut best: Option<(Vec<i64>, f64)> = None;
    enumerate_recurse(d - 1, &mut x, bstar_norms_sq, mu, 0.0, radius_sq, &mut best);
    best.map(|(coeffs, _)| coeffs)
}

fn enumerate_recurse(
    i: usize,
    x: &mut Vec<i64>,
    c: &[f64],
    mu: &[Vec<f64>],
    partial_sq: f64,
    radius_sq: f64,
    best: &mut Option<(Vec<i64>, f64)>,
) {
    let d = c.len();
    // Center for x[i]:  c_i = -Σ_{j>i} μ[j][i] · x[j]
    let mut center = 0.0_f64;
    for j in (i + 1)..d {
        center -= mu[j][i] * (x[j] as f64);
    }
    // Bound: (x[i] - center)² · c[i] ≤ R² - partial_sq.
    // Also use the current best as a tighter bound if available.
    let bound = best.as_ref().map(|b| b.1).unwrap_or(radius_sq);
    let remaining = bound - partial_sq;
    if remaining <= 0.0 {
        return;
    }
    if c[i] <= 0.0 {
        // Degenerate (zero-length GS vector); skip this level by
        // forcing x[i] = round(center).
        let xi = center.round() as i64;
        x[i] = xi;
        let dev = (xi as f64) - center;
        let new_partial = partial_sq + dev * dev * c[i];
        if i == 0 {
            if !x.iter().all(|&v| v == 0) && new_partial < bound {
                *best = Some((x.clone(), new_partial));
            }
        } else {
            enumerate_recurse(i - 1, x, c, mu, new_partial, radius_sq, best);
        }
        x[i] = 0;
        return;
    }
    let max_dev = (remaining / c[i]).sqrt();
    let lo = (center - max_dev).ceil() as i64;
    let hi = (center + max_dev).floor() as i64;
    if lo > hi {
        return;
    }
    // Schnorr-Euchner zigzag from round(center) outward (more
    // pruning-friendly than a left-to-right sweep).
    let center_r = center.round() as i64;
    let center_r_clamped = center_r.max(lo).min(hi);
    let mut tried: Vec<i64> = Vec::new();
    let mut step = 0i64;
    loop {
        let v_a = center_r_clamped + step;
        if v_a >= lo && v_a <= hi {
            tried.push(v_a);
        }
        if step != 0 {
            let v_b = center_r_clamped - step;
            if v_b >= lo && v_b <= hi {
                tried.push(v_b);
            }
        }
        if tried.len() as i64 >= (hi - lo + 1) {
            break;
        }
        step += 1;
        if step > (hi - lo + 1) {
            break; // safety
        }
    }
    for xi in tried {
        x[i] = xi;
        let dev = (xi as f64) - center;
        let new_partial = partial_sq + dev * dev * c[i];
        let bound = best.as_ref().map(|b| b.1).unwrap_or(radius_sq);
        if new_partial >= bound {
            continue;
        }
        if i == 0 {
            // Reached bottom; record if non-zero and shorter.
            if !x.iter().all(|&v| v == 0) {
                *best = Some((x.clone(), new_partial));
            }
        } else {
            enumerate_recurse(i - 1, x, c, mu, new_partial, radius_sq, best);
        }
    }
    x[i] = 0;
}

#[cfg(test)]
mod bkz_tests {
    use super::*;
    use num_bigint::ToBigInt;

    fn vec_bigint(xs: &[i64]) -> Vec<BigInt> {
        xs.iter().map(|x| x.to_bigint().unwrap()).collect()
    }

    /// BKZ-β=2 should be a no-op beyond LLL (β=2 BKZ ≡ LLL).
    #[test]
    fn bkz_beta_2_equals_lll() {
        let mut a = vec![
            vec_bigint(&[10, 23, 1, 5]),
            vec_bigint(&[7, -3, 12, 19]),
            vec_bigint(&[-4, 8, 15, -2]),
            vec_bigint(&[3, 11, -6, 9]),
        ];
        let mut b = a.clone();
        lll_reduce(&mut a, 0.99).unwrap();
        bkz_reduce(&mut b, 2, 0.99).unwrap();
        // a's first vector norm² should equal b's first vector norm²
        // (or be strictly close; β=2 BKZ is identical to LLL).
        let na: i64 = a[0]
            .iter()
            .map(|x| {
                let v = x.to_i64().unwrap_or(0);
                v * v
            })
            .sum();
        let nb: i64 = b[0]
            .iter()
            .map(|x| {
                let v = x.to_i64().unwrap_or(0);
                v * v
            })
            .sum();
        assert_eq!(na, nb, "BKZ-2 should match LLL");
    }

    /// BKZ-β=8 should produce a basis whose first vector is at least
    /// as short as LLL's first vector (often strictly shorter for
    /// challenging bases).
    #[test]
    fn bkz_at_least_as_good_as_lll() {
        // Standard "challenge" type basis: random-ish 6-dim integers.
        let basis_template = vec![
            vec_bigint(&[40, 13, 27, 9, 2, 17]),
            vec_bigint(&[5, 29, -8, 14, 22, 3]),
            vec_bigint(&[-12, 7, 31, -4, 18, 25]),
            vec_bigint(&[19, -6, 11, 24, -3, 8]),
            vec_bigint(&[2, 16, -9, 5, 30, -11]),
            vec_bigint(&[33, -14, 4, -7, 12, 21]),
        ];

        let mut a = basis_template.clone();
        let mut b = basis_template.clone();
        lll_reduce(&mut a, 0.99).unwrap();
        bkz_reduce(&mut b, 8, 0.99).unwrap();

        let norm_sq = |row: &Vec<BigInt>| -> f64 {
            row.iter().map(|x| big_to_f64_scaled(x, 0).powi(2)).sum()
        };
        let na = norm_sq(&a[0]);
        let nb = norm_sq(&b[0]);
        assert!(
            nb <= na + 1e-9,
            "BKZ first-vector norm {} should be ≤ LLL norm {}",
            nb,
            na
        );
    }

    /// BKZ should preserve the lattice (basis vectors stay integer
    /// linear combinations of the original — verified by determinant
    /// magnitude up to sign).
    #[test]
    fn bkz_preserves_lattice_volume() {
        let original = vec![
            vec_bigint(&[5, 0, 0]),
            vec_bigint(&[0, 5, 0]),
            vec_bigint(&[0, 0, 5]),
        ];
        let mut b = original.clone();
        bkz_reduce(&mut b, 3, 0.99).unwrap();
        // For axis-aligned cube lattice, BKZ should leave it
        // essentially unchanged (or permuted).  All rows should
        // still have norm² = 25.
        for row in &b {
            let n_sq: i64 = row
                .iter()
                .map(|x| {
                    let v = x.to_i64().unwrap_or(0);
                    v * v
                })
                .sum();
            assert_eq!(n_sq, 25);
        }
    }

    /// BKZ rejects β < 2.
    #[test]
    fn bkz_rejects_tiny_beta() {
        let mut basis = vec![vec_bigint(&[1, 0]), vec_bigint(&[0, 1])];
        assert!(bkz_reduce(&mut basis, 1, 0.75).is_err());
    }
}

#[cfg(test)]
mod compress_tests {
    use super::*;
    use num_bigint::RandBigInt;
    use num_rational::BigRational;
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};

    fn norm_sq(v: &[BigInt]) -> BigInt {
        v.iter().map(|x| x * x).sum()
    }

    fn exact_reduced(basis: &[Vec<BigInt>], delta: f64) -> bool {
        let num = BigInt::from((delta * (1u64 << 53) as f64) as u64);
        let den = BigInt::from(1u64 << 53);
        int_gs(basis).is_some_and(|gs| int_gs_is_reduced(&gs, &num, &den))
    }

    fn gram_det(basis: &[Vec<BigInt>]) -> BigInt {
        int_gs(basis).expect("independent rows").d[basis.len()].clone()
    }

    fn rand_basis(rng: &mut StdRng, n: usize, bits: u64) -> Vec<Vec<BigInt>> {
        loop {
            let b: Vec<Vec<BigInt>> = (0..n)
                .map(|_| (0..n).map(|_| rng.gen_bigint(bits)).collect())
                .collect();
            if int_gs(&b).is_some() {
                return b;
            }
        }
    }

    /// `U · B0` for a random unimodular `U` built from row additions until
    /// the entries reach `target_bits`: a very bad basis of a nice lattice.
    fn bad_basis(
        rng: &mut StdRng,
        n: usize,
        small_bits: u64,
        target_bits: usize,
    ) -> (Vec<Vec<BigInt>>, Vec<Vec<BigInt>>) {
        let b0 = rand_basis(rng, n, small_bits);
        let mut b = b0.clone();
        let mut guard = 0;
        while b.iter().flatten().map(|x| x.bits() as usize).max().unwrap() < target_bits {
            let i = rng.gen_range(0..n);
            let mut j = rng.gen_range(0..n);
            if j == i {
                j = (j + 1) % n;
            }
            let q = rng.gen_bigint(120);
            let rj = b[j].clone();
            for (x, y) in b[i].iter_mut().zip(rj.iter()) {
                *x += &q * y;
            }
            guard += 1;
            assert!(guard < 100_000);
        }
        (b0, b)
    }

    /// Is every row of `new` an integer combination of the rows of `old`
    /// (square, invertible)?  Exact rational Gauss–Jordan.
    fn same_lattice(new: &[Vec<BigInt>], old: &[Vec<BigInt>]) -> bool {
        let n = old.len();
        let mut a: Vec<Vec<BigRational>> = (0..n)
            .map(|i| {
                let mut row: Vec<BigRational> = old[i]
                    .iter()
                    .map(|x| BigRational::from(x.clone()))
                    .collect();
                row.extend((0..n).map(|j| BigRational::from(BigInt::from((i == j) as u8))));
                row
            })
            .collect();
        for c in 0..n {
            let piv = (c..n).find(|&r| !a[r][c].is_zero()).expect("invertible");
            a.swap(c, piv);
            let inv = a[c][c].recip();
            for x in a[c].iter_mut() {
                *x = &*x * &inv;
            }
            for r in 0..n {
                if r != c && !a[r][c].is_zero() {
                    let f = a[r][c].clone();
                    let rowc = a[c].clone();
                    for (x, y) in a[r].iter_mut().zip(rowc.iter()) {
                        *x = &*x - &f * y;
                    }
                }
            }
        }
        // old^{-1} is the right half; U = new · old^{-1} must be integral.
        for row in new {
            for c in 0..n {
                let mut acc = BigRational::from(BigInt::zero());
                for k in 0..n {
                    acc += BigRational::from(row[k].clone()) * &a[k][n + c];
                }
                if !acc.is_integer() {
                    return false;
                }
            }
        }
        true
    }

    #[test]
    fn compress_agrees_with_lll_reduce_on_small_bases() {
        let mut rng = StdRng::seed_from_u64(0xC0DE_0001);
        let delta = 0.99;
        let alpha: f64 = 1.0 / (delta - 0.25);
        for n in 2..=6usize {
            for _ in 0..3 {
                let b = rand_basis(&mut rng, n, 20);
                let mut a = b.clone();
                let mut c = b.clone();
                lll_reduce(&mut a, delta).unwrap();
                lll_compress(&mut c, delta).unwrap();
                assert!(
                    exact_reduced(&c, delta),
                    "compress output must be exactly reduced"
                );
                assert_eq!(gram_det(&a), gram_det(&c), "same lattice volume");
                assert_eq!(gram_det(&b), gram_det(&c), "volume preserved");
                assert!(same_lattice(&c, &b));
                let (na, nc) = (
                    norm_sq(&a[0]).to_f64().unwrap(),
                    norm_sq(&c[0]).to_f64().unwrap(),
                );
                let bound = alpha.powi(n as i32 - 1);
                assert!(
                    nc <= bound * na && na <= bound * nc,
                    "first vectors comparable: {na} vs {nc}"
                );
            }
        }
    }

    #[test]
    fn compress_noop_on_reduced_and_rejects_dependent() {
        let mut b = vec![
            vec![BigInt::from(1), BigInt::from(0)],
            vec![BigInt::from(0), BigInt::from(1)],
        ];
        let before = b.clone();
        lll_compress(&mut b, 0.75).unwrap();
        assert_eq!(b, before);
        let mut dep = vec![
            vec![BigInt::from(1), BigInt::from(2)],
            vec![BigInt::from(2), BigInt::from(4)],
        ];
        assert!(lll_compress(&mut dep, 0.75).is_err());
        let mut bad_delta = before.clone();
        assert!(lll_compress(&mut bad_delta, 1.0).is_err());
    }

    #[test]
    fn compress_preserves_volume_and_lattice() {
        let mut rng = StdRng::seed_from_u64(0xC0DE_0002);
        let (_b0, b) = bad_basis(&mut rng, 8, 16, 600);
        let mut c = b.clone();
        lll_compress(&mut c, 0.99).unwrap();
        assert!(exact_reduced(&c, 0.99));
        assert_eq!(gram_det(&b), gram_det(&c), "|det| is invariant");
        assert!(
            same_lattice(&c, &b),
            "output rows are an integer (unimodular) image of the input"
        );
        let mut hp = b.clone();
        lll_reduce_hp(&mut hp, 0.99).unwrap();
        assert_eq!(gram_det(&b), gram_det(&hp));
    }

    /// A basis with 4000-bit entries in dimension 12 (a unimodular scramble
    /// of a lattice with ~16-bit entries).
    #[test]
    #[ignore = "13 s in release, minutes in debug: cargo test --release --lib -- --ignored compress_handles"]
    fn compress_handles_4000_bit_entries_dim_12() {
        let mut rng = StdRng::seed_from_u64(0xC0DE_0003);
        let (b0, b) = bad_basis(&mut rng, 12, 16, 4000);
        assert!(b.iter().flatten().map(|x| x.bits()).max().unwrap() >= 4000);
        let det = gram_det(&b);
        let mut c = b.clone();
        let t0 = std::time::Instant::now();
        lll_compress(&mut c, 0.99).unwrap();
        let wall = t0.elapsed();
        assert!(
            exact_reduced(&c, 0.99),
            "exact LLL conditions hold at full precision"
        );
        assert_eq!(det, gram_det(&c), "volume preserved");
        // First vector within the LLL factor of the shortest known vector.
        let shortest = b0
            .iter()
            .map(|r| norm_sq(r).to_f64().unwrap())
            .fold(f64::INFINITY, f64::min);
        let alpha: f64 = 1.0 / (0.99 - 0.25);
        let n0 = norm_sq(&c[0]).to_f64().unwrap();
        assert!(
            n0 <= alpha.powi(11) * shortest,
            "‖b0‖² = {n0:e} vs λ₁² ≤ {shortest:e}"
        );
        assert!(c.iter().flatten().map(|x| x.bits()).max().unwrap() < 100);
        eprintln!("lll_compress dim 12, 4000-bit entries: {wall:?}");
    }
}

// ── Exit-postcondition regression tests (lll_reduce / lll_reduce_hp) ─────────
//
// `lll_reduce` and `lll_reduce_hp` certify their output with the exact
// `is_lll_reduced` and return `Err` otherwise.  The instances below are
// deterministic: synthetic moduli from a frozen 32-byte seed (the generator
// of `bin/coprsa_panel.rs`: two `bits/2`-bit primes in draw order, fixed
// Miller–Rabin bases, `StdRng::from_seed`), seeded ECDSA keys and nonces.
// Seeds are listed in
// `research/rsa_classical_leads_20261129/coprsa/item4/seeds.json`.
#[cfg(test)]
mod postcondition_tests {
    use super::*;
    use crate::cryptanalysis::factoring::rsa_attacks::coppersmith_partial_p_lattice;
    use crate::ecc::curve::CurveParams;
    use crate::ecc::point::Point;
    use crate::utils::mod_inverse;
    use num_bigint::{BigUint, RandBigInt};
    use rand::rngs::StdRng;
    use rand::{RngCore, SeedableRng};

    const DELTA_CM: f64 = 0.99;

    fn is_prime(n: &BigUint) -> bool {
        let small: [u32; 24] = [
            2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83,
            89,
        ];
        for &s in &small {
            let sb = BigUint::from(s);
            if n == &sb {
                return true;
            }
            if (n % &sb).is_zero() {
                return false;
            }
        }
        let one = BigUint::one();
        let nm1 = n - &one;
        let s = nm1.trailing_zeros().unwrap_or(0);
        let d = &nm1 >> s;
        'w: for &a in &small {
            let mut x = BigUint::from(a).modpow(&d, n);
            if x == one || x == nm1 {
                continue;
            }
            for _ in 1..s {
                x = (&x * &x) % n;
                if x == nm1 {
                    continue 'w;
                }
            }
            return false;
        }
        true
    }

    fn gen_prime(rng: &mut StdRng, bits: u64) -> BigUint {
        loop {
            let mut c = rng.gen_biguint(bits);
            c |= BigUint::one() << (bits - 1);
            c |= BigUint::one();
            if is_prime(&c) {
                return c;
            }
        }
    }

    /// `(n, p)` with `p < q`, from a frozen 32-byte hex seed.
    fn synthetic(seed_hex: &str, bits: u64) -> (BigUint, BigUint) {
        let v = hex::decode(seed_hex).unwrap();
        let seed: [u8; 32] = v.try_into().unwrap();
        let mut rng = StdRng::from_seed(seed);
        loop {
            let a = gen_prime(&mut rng, bits / 2);
            let b = gen_prime(&mut rng, bits / 2);
            if a != b {
                let (p, q) = if a < b { (a, b) } else { (b, a) };
                return (&p * &q, p);
            }
        }
    }

    /// Howgrave-Graham partial-p lattice (`t = m`, dim `2m+1`) for the top
    /// `k` bits of `p` known.
    pub(super) fn cm_lattice(seed_hex: &str, bits: u64, m: u32, k: u32) -> Vec<Vec<BigInt>> {
        let (n, p) = synthetic(seed_hex, bits);
        let u = p.bits() as u32 - k;
        let p_high = &p >> u as usize;
        coppersmith_partial_p_lattice(&n, &p_high, u, m)
    }

    /// Boneh–Venkatesan HNP lattice exactly as built in
    /// `hnp_recover_key_with_reduction`, from real ECDSA signatures with
    /// `k_bits`-bit nonces (seeded private key and nonces).
    pub(super) fn hnp_lattice(
        curve: &CurveParams,
        k_bits: u32,
        m: usize,
        d_seed: u64,
        k_seed: u64,
    ) -> Vec<Vec<BigInt>> {
        let n = &curve.n;
        let d = StdRng::seed_from_u64(d_seed).gen_biguint_below(n);
        let mut k_rng = StdRng::seed_from_u64(k_seed);
        let mut z_seed: u64 = 0xDEAD_BEEF;
        let (mut a, mut t) = (Vec::new(), Vec::new());
        while a.len() < m {
            let bytes = k_bits.div_ceil(8) as usize;
            let mut buf = vec![0u8; bytes];
            k_rng.fill_bytes(&mut buf);
            let extra = bytes as u32 * 8 - k_bits;
            if extra > 0 {
                buf[0] &= 0xff >> extra;
            }
            let k = BigUint::from_bytes_be(&buf);
            if k.is_zero() {
                continue;
            }
            let z = BigUint::from(z_seed) % n;
            z_seed = z_seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let kg = curve.generator().scalar_mul(&k, &curve.a_fe());
            let r = match &kg {
                Point::Affine { x, .. } => &x.value % n,
                Point::Infinity => continue,
            };
            if r.is_zero() {
                continue;
            }
            let k_inv = match mod_inverse(&k, n) {
                Some(v) => v,
                None => continue,
            };
            let s = (&k_inv * ((&z + &r * &d) % n)) % n;
            if s.is_zero() {
                continue;
            }
            let s_inv = mod_inverse(&s, n).unwrap();
            a.push((&s_inv * &r) % n);
            t.push((&s_inv * &z) % n);
        }
        let n_int = n.to_bigint().unwrap();
        let n_sq = &n_int * &n_int;
        let two_l = BigInt::one() << k_bits;
        let dim = m + 2;
        let mut basis = vec![vec![BigInt::zero(); dim]; dim];
        for i in 0..m {
            basis[i][i] = n_sq.clone();
            basis[m][i] = &n_int * a[i].to_bigint().unwrap();
            basis[m + 1][i] = &n_int * t[i].to_bigint().unwrap();
        }
        basis[m][m] = two_l.clone();
        basis[m + 1][m + 1] = &n_int * &two_l;
        basis
    }

    // Instance seeds of coprsa/seeds_addendum.json (base 7a22e12366c44ae4),
    // streams coprsa/384/inst/{0,1,2}: on these, `lll_reduce_hp` returned
    // `Ok(())` with a basis that is not LLL-reduced (m = 4, k = 116, dim 9).
    const ADDENDUM_384: [&str; 3] = [
        "0d582514e1940c1b0f394edf79129a6ef6dd73c41e3193a9803a7c85e16e176e",
        "ecd0a3568fc473c10048869a2012e8c067f7c5d721b8d70e9c563f9a2c606834",
        "960d4426332ef4d0e1daa34770595a2c3db65dda7406e47e654ede8ae2dbeb76",
    ];

    /// Regression: 384-bit N, m = 4, k = 116.  The 2048-bit fixed-point
    /// Gram–Schmidt cannot reduce this lattice; before the postcondition it
    /// returned `Ok(())` on an unreduced basis.  It must now return `Err`,
    /// leave the basis as computed (unimodular image, not reduced), and
    /// `lll_compress` must still reduce the same lattice exactly.
    #[test]
    fn hp_rejects_unreduced_384bit_m4_coppersmith_lattice() {
        for seed in ADDENDUM_384 {
            let input = cm_lattice(seed, 384, 4, 116);
            assert_eq!(input.len(), 9);
            assert!(!is_lll_reduced(&input, DELTA_CM));
            let vol = gram_determinant(&input).unwrap();

            let mut hp = input.clone();
            assert_eq!(
                lll_reduce_hp(&mut hp, DELTA_CM),
                Err("basis not LLL-reduced at this precision"),
                "instance seed {seed}"
            );
            // Left as computed: same lattice (volume), changed, not reduced.
            assert_eq!(gram_determinant(&hp).unwrap(), vol);
            assert_ne!(hp, input);
            assert!(!is_lll_reduced(&hp, DELTA_CM));

            // The f64 routine fails the same way on this family.
            let mut f = input.clone();
            assert_eq!(
                lll_reduce(&mut f, DELTA_CM),
                Err("basis not LLL-reduced at this precision")
            );

            let mut c = input.clone();
            lll_compress(&mut c, DELTA_CM).unwrap();
            assert!(is_lll_reduced(&c, DELTA_CM));
            assert_eq!(gram_determinant(&c).unwrap(), vol);
        }
    }

    /// Controls inside the routine's envelope still return `Ok` and the
    /// output is exactly reduced (384-bit N at m = 3; 256-bit N at m = 4).
    #[test]
    fn hp_still_ok_inside_the_coppersmith_envelope() {
        for seed in ADDENDUM_384 {
            let mut b = cm_lattice(seed, 384, 3, 119);
            lll_reduce_hp(&mut b, DELTA_CM).unwrap();
            assert!(is_lll_reduced(&b, DELTA_CM));
        }
        let mut b = cm_lattice(ADDENDUM_384[0], 256, 4, 80);
        lll_reduce_hp(&mut b, DELTA_CM).unwrap();
        assert!(is_lll_reduced(&b, DELTA_CM));
    }

    /// A dependent generating set (what `bkz_reduce` feeds after inserting a
    /// vector) reduces to a zero row plus a reduced basis, and is `Ok`.
    #[test]
    fn dependent_generating_set_gives_zero_row_and_ok() {
        let rows = |v: &[[i64; 2]]| -> Vec<Vec<BigInt>> {
            v.iter()
                .map(|r| r.iter().map(|&x| BigInt::from(x)).collect())
                .collect()
        };
        for hp in [false, true] {
            let mut b = rows(&[[3, 0], [0, 5], [3, 5]]);
            let r = if hp {
                lll_reduce_hp(&mut b, 0.99)
            } else {
                lll_reduce(&mut b, 0.99)
            };
            assert_eq!(r, Ok(()), "hp={hp}");
            let nonzero: Vec<_> = b
                .iter()
                .filter(|r| r.iter().any(|x| !x.is_zero()))
                .cloned()
                .collect();
            assert_eq!(nonzero.len(), 2);
            assert!(is_lll_reduced(&nonzero, 0.99));
        }
    }

    /// P-384 HNP lattice (the envelope `lll_reduce_hp` was built for): still
    /// `Ok`, and exactly reduced at the δ = 0.75 that `hnp_ecdsa` uses.
    #[test]
    fn hp_still_ok_on_p384_hnp_lattice() {
        // stream coprsa/item4/hnp/p384/288/8/0 of item4/seeds.json
        let mut b = hnp_lattice(
            &CurveParams::p384(),
            288,
            8,
            5278795806720241528,
            10575377201721071069,
        );
        assert!(!is_lll_reduced(&b, 0.75));
        lll_reduce_hp(&mut b, 0.75).unwrap();
        assert!(is_lll_reduced(&b, 0.75));
    }
}

// ── Postcondition cost probe (ignored; local development check) ──────────────
//
// Reads the frozen seed panel from $ITEM4_SEEDS, writes one JSON line per
// timed trial to $ITEM4_OUT.  Arms: A = unchecked reducer (the behaviour
// before the postcondition), B = public checked routine, C = `is_lll_reduced`
// on A's output.  Each trial records wall and thread-CPU time and
// /proc/loadavg at its start and end.
//
// Run: ITEM4_SEEDS=.../seeds.json ITEM4_OUT=.../probe.jsonl \
//   cargo test --release --lib item4_postcondition_probe -- --ignored --nocapture
#[cfg(test)]
mod postcondition_probe {
    use super::postcondition_tests::{cm_lattice, hnp_lattice};
    use super::*;
    use crate::ecc::curve::CurveParams;
    use num_bigint::RandBigInt;
    use num_integer::Integer;
    use rand::SeedableRng;
    use serde_json::{json, Value};
    use std::io::Write;
    use std::time::Instant;

    fn cpu_ms() -> f64 {
        let mut ts = libc::timespec {
            tv_sec: 0,
            tv_nsec: 0,
        };
        unsafe { libc::clock_gettime(libc::CLOCK_THREAD_CPUTIME_ID, &mut ts) };
        ts.tv_sec as f64 * 1e3 + ts.tv_nsec as f64 / 1e6
    }

    fn loadavg() -> String {
        std::fs::read_to_string("/proc/loadavg")
            .map(|s| s.trim().to_string())
            .unwrap_or_default()
    }

    fn max_bits(b: &[Vec<BigInt>]) -> u64 {
        b.iter().flatten().map(|x| x.bits()).max().unwrap_or(0)
    }

    type Reducer = fn(&mut [Vec<BigInt>], f64) -> Result<(), &'static str>;

    fn hp_unchecked(b: &mut [Vec<BigInt>], d: f64) -> Result<(), &'static str> {
        lll_reduce_hp_impl(b, d, HP_PREC, None)
    }

    /// One timed call: (result, wall ms, cpu ms, loadavg start, loadavg end).
    fn timed(
        f: impl FnOnce() -> Result<(), &'static str>,
    ) -> (Result<(), &'static str>, f64, f64, String, String) {
        let l0 = loadavg();
        let (c0, t0) = (cpu_ms(), Instant::now());
        let r = f();
        let (wall, cpu) = (t0.elapsed().as_secs_f64() * 1e3, cpu_ms() - c0);
        (r, wall, cpu, l0, loadavg())
    }

    #[test]
    #[ignore = "measurement probe; needs ITEM4_SEEDS and ITEM4_OUT"]
    fn item4_postcondition_probe() {
        let seeds: Value = serde_json::from_str(
            &std::fs::read_to_string(std::env::var("ITEM4_SEEDS").unwrap()).unwrap(),
        )
        .unwrap();
        let mut out = std::fs::File::create(std::env::var("ITEM4_OUT").unwrap()).unwrap();
        for cell in seeds["cells"].as_array().unwrap() {
            let kind = cell["kind"].as_str().unwrap();
            let (basis, delta_list): (Vec<Vec<BigInt>>, Vec<(&str, f64)>) = if kind == "coppersmith"
            {
                let b = cm_lattice(
                    cell["instance_seed_hex"].as_str().unwrap(),
                    cell["bits"].as_u64().unwrap(),
                    cell["m"].as_u64().unwrap() as u32,
                    cell["k"].as_u64().unwrap() as u32,
                );
                (b, vec![("LllHp", 0.99), ("Lll", 0.99)])
            } else {
                let curve = match cell["curve"].as_str().unwrap() {
                    "p256" => CurveParams::p256(),
                    "p384" => CurveParams::p384(),
                    "p521" => CurveParams::p521(),
                    c => panic!("curve {c}"),
                };
                let b = hnp_lattice(
                    &curve,
                    cell["k_bits"].as_u64().unwrap() as u32,
                    cell["m"].as_u64().unwrap() as usize,
                    cell["d_seed_u64"].as_u64().unwrap(),
                    cell["k_seed_u64"].as_u64().unwrap(),
                );
                let arms = cell["reductions"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|v| (v.as_str().unwrap(), cell["delta_lll"].as_f64().unwrap()))
                    .collect();
                (b, arms)
            };
            for (red, delta) in delta_list {
                let (unchecked, checked): (Reducer, Reducer) = if red == "LllHp" {
                    (hp_unchecked, lll_reduce_hp)
                } else {
                    (lll_reduce_unchecked, lll_reduce)
                };
                for (trial, arm) in cell["arm_order"].as_array().unwrap().iter().enumerate() {
                    let arm = arm.as_str().unwrap();
                    let mut b = basis.clone();
                    let f = if arm == "A" { unchecked } else { checked };
                    let (r, wall, cpu, l0, l1) = timed(|| f(&mut b, delta));
                    let mut rec = json!({
                        "cell_id": cell["cell_id"], "kind": kind, "reduction": red, "delta": delta,
                        "trial": trial, "arm": arm, "result": match r { Ok(()) => "Ok".into(), Err(e) => format!("Err: {e}") },
                        "wall_ms": wall, "cpu_ms": cpu, "loadavg_start": l0, "loadavg_end": l1,
                        "dim": basis.len(), "max_bits_in": max_bits(&basis), "max_bits_out": max_bits(&b),
                        "expected": cell["expected"],
                    });
                    if arm == "A" {
                        // C: the postcondition on its own, on A's output.
                        let (cr, cw, cc, cl0, cl1) = {
                            let l0 = loadavg();
                            let (c0, t0) = (cpu_ms(), Instant::now());
                            let ok = is_lll_reduced(&b, delta);
                            (
                                ok,
                                t0.elapsed().as_secs_f64() * 1e3,
                                cpu_ms() - c0,
                                l0,
                                loadavg(),
                            )
                        };
                        rec["check_C"] = json!({"reduced_exact": cr, "wall_ms": cw, "cpu_ms": cc,
                                               "loadavg_start": cl0, "loadavg_end": cl1});
                    } else {
                        // B must agree with the exact test on its own output.
                        rec["B_output_reduced_exact"] = json!(is_lll_reduced(&b, delta));
                    }
                    writeln!(out, "{rec}").unwrap();
                    out.flush().unwrap();
                }
            }
        }
    }

    /// Exact violations of the two LLL conditions on `b`:
    /// `(size-reduction violations, worst |mu| among them, Lovász violations
    /// as (k, lhs/rhs))`.  Uses the same exact integers as `is_lll_reduced`.
    fn exact_violations(b: &[Vec<BigInt>], delta: f64) -> (usize, f64, Vec<(usize, f64)>) {
        let gs = int_gs(b).unwrap();
        let n = b.len();
        let (mut size_viol, mut worst_mu) = (0usize, 0f64);
        for i in 1..n {
            for j in 0..i {
                let twice: BigInt = &gs.lambda[i][j] * 2;
                if twice.abs() > gs.d[j + 1] {
                    size_viol += 1;
                    let mu = (log2_big(&gs.lambda[i][j].abs()) - log2_big(&gs.d[j + 1])).exp2();
                    worst_mu = worst_mu.max(mu);
                }
            }
        }
        let num = BigInt::from((delta * (1u64 << 53) as f64) as u64);
        let den = BigInt::from(1u64 << 53);
        let mut lov = Vec::new();
        for k in 1..n {
            let lhs =
                &den * (&gs.d[k + 1] * &gs.d[k - 1] + &gs.lambda[k][k - 1] * &gs.lambda[k][k - 1]);
            let rhs = &num * &gs.d[k] * &gs.d[k];
            if lhs < rhs {
                lov.push((k, (log2_big(&lhs) - log2_big(&rhs)).exp2()));
            }
        }
        (size_viol, worst_mu, lov)
    }

    /// Why does the f64 `lll_reduce` fail the exact test?  For every f64
    /// (`Lll`) cell of the frozen panel, print the exact violations of the
    /// unchecked reducer's output.
    #[test]
    #[ignore = "diagnostic; needs ITEM4_SEEDS, prints to stderr"]
    fn item4_f64_failure_diagnostic() {
        let seeds: Value = serde_json::from_str(
            &std::fs::read_to_string(std::env::var("ITEM4_SEEDS").unwrap()).unwrap(),
        )
        .unwrap();
        for cell in seeds["cells"].as_array().unwrap() {
            let (b, delta) = if cell["kind"] == "coppersmith" {
                let b = cm_lattice(
                    cell["instance_seed_hex"].as_str().unwrap(),
                    cell["bits"].as_u64().unwrap(),
                    cell["m"].as_u64().unwrap() as u32,
                    cell["k"].as_u64().unwrap() as u32,
                );
                (b, 0.99)
            } else if cell["curve"] != "p521"
                && cell["reductions"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .any(|v| v == "Lll")
            {
                let curve = if cell["curve"] == "p384" {
                    CurveParams::p384()
                } else {
                    CurveParams::p256()
                };
                let b = hnp_lattice(
                    &curve,
                    cell["k_bits"].as_u64().unwrap() as u32,
                    cell["m"].as_u64().unwrap() as usize,
                    cell["d_seed_u64"].as_u64().unwrap(),
                    cell["k_seed_u64"].as_u64().unwrap(),
                );
                (b, 0.75)
            } else {
                continue;
            };
            let mut r = b.clone();
            let res = lll_reduce_unchecked(&mut r, delta);
            let (sv, wm, lov) = exact_violations(&r, delta);
            // HNP cells: would the recovery step of `hnp_ecdsa` still find d
            // in the unchecked output?  (row[m] = +-c*d*2^l mod n, c = 1.)
            let recovers = if cell["kind"] == "hnp" {
                let curve = if cell["curve"] == "p384" {
                    CurveParams::p384()
                } else {
                    CurveParams::p256()
                };
                let n = curve.n.to_bigint().unwrap();
                let d = rand::rngs::StdRng::seed_from_u64(cell["d_seed_u64"].as_u64().unwrap())
                    .gen_biguint_below(&curve.n)
                    .to_bigint()
                    .unwrap();
                let m = cell["m"].as_u64().unwrap() as usize;
                let two_l = BigInt::one() << cell["k_bits"].as_u64().unwrap();
                let target = (&d * &two_l).mod_floor(&n);
                let hit = r.iter().any(|row| {
                    row[m].mod_floor(&n) == target || (-&row[m]).mod_floor(&n) == target
                });
                format!(", key recoverable from unchecked output: {hit}")
            } else {
                String::new()
            };
            eprintln!(
                "{}: f64 result {res:?}, exact reduced {}, size violations {sv} (worst |mu| {wm:.6e}), Lovasz violations (k, lhs/rhs) {lov:?}{recovers}",
                cell["cell_id"],
                is_lll_reduced(&r, delta)
            );
        }
    }
}

// Reference the import so unused-import lints don't trip on
// `Signed` / `Zero` if compiler folds them out in release.
#[allow(dead_code)]
fn _link() -> bool {
    let x = BigInt::zero();
    x.is_negative() || x.is_positive()
}
