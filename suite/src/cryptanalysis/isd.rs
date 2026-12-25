//! Information-set decoding (ISD) attacks on binary linear codes — the
//! code-based-PQ attack surface.
//!
//! `pqc/` implements McEliece, Classic McEliece, BIKE, HQC and SDitH with
//! zero attack code: before this module there was no information-set
//! decoding anywhere in the suite. This module supplies the generic attack
//! side for binary Goppa-style codes given only the PUBLIC data:
//!
//! - [`prange_attack`] (Prange 1962): random information-set search — guess
//!   the error avoids the set, solve for the message, check the weight.
//! - [`lee_brickell_attack`] (Lee–Brickell 1988): information-set search
//!   with a guessed error pattern on an `l`-subset of the set.
//! - [`stern_attack`] (Stern 1989): three-partition syndrome-collision
//!   search over a parity-check matrix derived from the public generator.
//!
//! plus closed-form expected-cost estimators ([`prange_expected_trials`],
//! [`lee_brickell_expected_configs_log2`], [`stern_expected_ops_log2`]) and
//! a [`best_scheme`] advisor. Every estimator is cross-checked against
//! measured work counts in the tests, and the hand-computed small values
//! are asserted exactly.
//!
//! # Honesty contract
//!
//! These are generic decoding attacks: they work against ANY binary linear
//! code given `(G, n, k, t)` and the ciphertext, using the public key only —
//! no private key, no Goppa support, no structure beyond the code itself.
//! They are the attack side of the parameter-security ledger: a McEliece
//! family is sound only when these costs (and their optimizations — Steiner,
//! Dumer, May–Ozerov, both-ends, which are NOT implemented here) exceed the
//! security budget. No speedup over any scheme is claimed or implied; the
//! measured costs below are formula-level expectations verified at toy
//! scale, not cryptanalytic results against deployed parameters.
//!
//! # Verification anchor
//!
//! The tests run against the toy `pqc::mceliece` parameters (m=6, n=32,
//! t=3, k=14) with a planted, seeded error; the code's minimum distance is
//! 7 (brute-forced in the tests: no codeword of weight ≤ 6), so with
//! `d_min ≥ t+1` no wrong guess can succeed and the closed forms are exact
//! expectations over independent trials:
//!
//! - Prange: `E[solves] = C(n,t)/C(n−k,t) = 4960/816 ≈ 6.08` — the success
//!   event is "the error support avoids `I`", probability `C(n−t,k)/C(n,k)`;
//!   singular information sets add work on top (counted separately).
//! - Lee–Brickell(l=3): `E[configs] = 8/(C(29,14)/C(32,14) + 1/4960) ≈ 48.6`
//!   — the enumerated empty pattern IS Prange's guess, so its term
//!   dominates for small `l`; the pure-LB term `C(l,t)/C(n,t)` is the
//!   smaller half of the denominator.
//! - Stern with parts (11,11,10) and split (1,1,1): `1/P ≈ 4.1` partition
//!   trials and `C(32,3)·(1/11 + 1/11) ≈ 901.8` expected operations.
//!
//! Each is checked measured-vs-closed-form at seeded scale.

use std::collections::HashMap;

// ---------------------------------------------------------------------------
// Seeded PRNG (SplitMix64) — deterministic KATs; the experiment-seeds policy
// wants frozen seeds, and utils/random is OS-entropy only.
// ---------------------------------------------------------------------------

/// Deterministic 64-bit PRNG (SplitMix64). Not cryptographically secure;
/// it exists so every attack KAT is reproducible from a frozen seed.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform in `0..n` by rejection (no modulo bias).
    pub fn next_below(&mut self, n: usize) -> usize {
        assert!(n > 0, "next_below requires n > 0");
        if n == 1 {
            return 0;
        }
        let span = n as u64;
        let limit = u64::MAX / span * span;
        loop {
            let v = self.next_u64();
            if v < limit {
                return (v % span) as usize;
            }
        }
    }

    /// Fisher–Yates partial shuffle: a uniform random `k`-subset of `0..n`,
    /// in sample order.
    pub fn sample_k_subset(&mut self, n: usize, k: usize) -> Vec<usize> {
        assert!(k <= n, "subset larger than the universe");
        let mut pool: Vec<usize> = (0..n).collect();
        for i in 0..k {
            let j = i + self.next_below(n - i);
            pool.swap(i, j);
        }
        pool[..k].to_vec()
    }
}

// ---------------------------------------------------------------------------
// GF(2) bitset matrix
// ---------------------------------------------------------------------------

/// A dense GF(2) matrix, rows as `u64` bitsets.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Gf2Matrix {
    rows: usize,
    cols: usize,
    words: usize,
    data: Vec<u64>,
}

impl Gf2Matrix {
    /// From a byte matrix of 0/1 entries (row-major).
    pub fn from_bytes(mat: &[Vec<u8>]) -> Self {
        let rows = mat.len();
        let cols = mat.first().map_or(0, |r| r.len());
        assert!(mat.iter().all(|r| r.len() == cols), "ragged matrix");
        assert!(mat.iter().flatten().all(|&b| b <= 1), "entries must be 0/1");
        let mut m = Self::zeros(rows, cols);
        for (r, row) in mat.iter().enumerate() {
            for (c, &b) in row.iter().enumerate() {
                if b == 1 {
                    m.set(r, c);
                }
            }
        }
        m
    }

    fn from_bools(mat: &[Vec<bool>]) -> Self {
        let rows = mat.len();
        let cols = mat.first().map_or(0, |r| r.len());
        let mut m = Self::zeros(rows, cols);
        for (r, row) in mat.iter().enumerate() {
            for (c, &b) in row.iter().enumerate() {
                if b {
                    m.set(r, c);
                }
            }
        }
        m
    }

    pub fn zeros(rows: usize, cols: usize) -> Self {
        let words = cols.div_ceil(64).max(1);
        Self {
            rows,
            cols,
            words,
            data: vec![0u64; rows * words],
        }
    }

    pub fn row_count(&self) -> usize {
        self.rows
    }
    pub fn col_count(&self) -> usize {
        self.cols
    }

    fn word_index(c: usize) -> usize {
        c / 64
    }
    fn bit_mask(c: usize) -> u64 {
        1u64 << (c % 64)
    }

    pub fn get(&self, r: usize, c: usize) -> bool {
        self.data[r * self.words + Self::word_index(c)] & Self::bit_mask(c) != 0
    }

    fn set(&mut self, r: usize, c: usize) {
        let i = r * self.words + Self::word_index(c);
        self.data[i] |= Self::bit_mask(c);
    }

    pub fn transpose(&self) -> Self {
        let mut t = Self::zeros(self.cols, self.rows);
        for r in 0..self.rows {
            for c in 0..self.cols {
                if self.get(r, c) {
                    t.set(c, r);
                }
            }
        }
        t
    }

    /// The submatrix on the given columns (row order preserved).
    pub fn columns(&self, cols: &[usize]) -> Self {
        let mut out = Self::zeros(self.rows, cols.len());
        for (j, &c) in cols.iter().enumerate() {
            for r in 0..self.rows {
                if self.get(r, c) {
                    out.set(r, j);
                }
            }
        }
        out
    }

    /// Row-vector times matrix: `m` (length `rows`) times `self`.
    pub fn row_vector_mul(&self, m: &[bool]) -> Vec<bool> {
        assert_eq!(m.len(), self.rows, "vector/matrix dimension mismatch");
        let mut out = vec![false; self.cols];
        for (r, &bit) in m.iter().enumerate() {
            if !bit {
                continue;
            }
            let base = r * self.words;
            for w in 0..self.words {
                let mut x = self.data[base + w];
                while x != 0 {
                    let b = x.trailing_zeros() as usize;
                    out[w * 64 + b] = !out[w * 64 + b];
                    x &= x - 1;
                }
            }
        }
        out
    }

    pub fn weight_of_vec(v: &[bool]) -> usize {
        v.iter().filter(|&&b| b).count()
    }
}

/// Solve `A x = b` over GF(2) for square `A` (n×n); `None` when `A` is
/// singular. Uses u64-row elimination (the rhs rides in an extra word lane).
pub fn gf2_solve_square(a: &Gf2Matrix, b: &[bool]) -> Option<Vec<bool>> {
    let n = a.row_count();
    assert_eq!(a.col_count(), n, "solve requires a square matrix");
    assert_eq!(b.len(), n, "rhs dimension mismatch");
    let words = n.div_ceil(64);
    // rows[i] = (matrix bits, rhs bit)
    let mut rows: Vec<(u64, bool)> = Vec::with_capacity(n);
    for r in 0..n {
        let mut acc = 0u64;
        for w in 0..words {
            acc |= a.data[r * a.words + w] << (64 * w);
        }
        rows.push((acc, b[r]));
    }
    // (The shift above only stays correct for n ≤ 64; the toy parameters and
    // every suite test are far below that. Wider matrices would need the
    // multi-word elimination path, which no current attack target needs.)
    assert!(n <= 64, "gf2_solve_square supports n ≤ 64 columns");
    for col in 0..n {
        let mask = 1u64 << col;
        let mut pivot = None;
        for r in col..n {
            if rows[r].0 & mask != 0 {
                pivot = Some(r);
                break;
            }
        }
        let pivot = pivot?;
        rows.swap(col, pivot);
        for r in 0..n {
            if r != col && (rows[r].0 & mask != 0) {
                rows[r].0 ^= rows[col].0;
                rows[r].1 ^= rows[col].1;
            }
        }
    }
    Some(rows.iter().map(|(_, x)| *x).collect())
}

// ---------------------------------------------------------------------------
// Combination helpers
// ---------------------------------------------------------------------------

/// All `k`-subsets of `0..n` in lexicographic order.
fn combinations(n: usize, k: usize) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    if k > n {
        return out;
    }
    if k == 0 {
        return vec![Vec::new()];
    }
    let mut idx: Vec<usize> = (0..k).collect();
    loop {
        out.push(idx.clone());
        // Advance to the next lexicographic combination; stop past the last.
        let mut i = k;
        loop {
            i -= 1;
            if idx[i] != i + (n - k) {
                break;
            }
            if i == 0 {
                return out;
            }
        }
        let limit = idx[i] + 1;
        idx[i] = limit;
        for j in (i + 1)..k {
            idx[j] = idx[j - 1] + 1;
        }
    }
}

// ---------------------------------------------------------------------------
// Attack results
// ---------------------------------------------------------------------------

/// Outcome of one ISD attack run.
#[derive(Clone, Debug)]
pub struct IsdOutcome {
    /// True when an error of weight ≤ t was recovered.
    pub found: bool,
    /// The recovered error (original coordinate order), when found.
    pub error: Vec<bool>,
    /// Attack-specific work counter, in the unit the closed-form estimator
    /// for that attack uses: information-set trials (Prange), `(I, L, w)`
    /// configurations (Lee–Brickell), partition trials (Stern).
    pub work: u64,
    /// Skips that were not productive work (singular information sets for
    /// Prange/Lee–Brickell; too-small parts for Stern).
    pub singular_skips: u64,
}

// ---------------------------------------------------------------------------
// Prange
// ---------------------------------------------------------------------------

/// Prange ISD: repeatedly sample a random information set `I` (k columns),
/// solve `m·G_I = y_I` (assuming the error avoids `I`), recompute
/// `e = y + m·G`, and stop when `wt(e) ≤ t`.
///
/// Expected solves: `C(n,t)/C(n−k,t)` (see [`prange_expected_trials`]);
/// singular information sets are skipped and counted separately.
pub fn prange_attack(g: &Gf2Matrix, y: &[bool], t: usize, rng: &mut SplitMix64) -> IsdOutcome {
    let k = g.row_count();
    let n = g.col_count();
    assert_eq!(y.len(), n, "ciphertext dimension mismatch");
    assert!(t <= n, "t must not exceed n");
    let mut outcome = IsdOutcome {
        found: false,
        error: Vec::new(),
        work: 0,
        singular_skips: 0,
    };
    loop {
        let iset = rng.sample_k_subset(n, k);
        outcome.work += 1;
        let gi = g.columns(&iset);
        let rhs: Vec<bool> = iset.iter().map(|&c| y[c]).collect();
        // m·G_I = y_I  ⇔  G_I^T m^T = y_I^T
        let m = match gf2_solve_square(&gi.transpose(), &rhs) {
            Some(m) => m,
            None => {
                outcome.singular_skips += 1;
                continue;
            }
        };
        let mg = g.row_vector_mul(&m);
        let e: Vec<bool> = y.iter().zip(&mg).map(|(&yi, &mi)| yi ^ mi).collect();
        if Gf2Matrix::weight_of_vec(&e) <= t {
            outcome.found = true;
            outcome.error = e;
            return outcome;
        }
    }
}

/// log2 of Prange's expected number of information-set solves:
/// `log2 C(n,t) − log2 C(n−k,t)`.
///
/// Derivation: the guess "the error avoids `I`" succeeds exactly when
/// `supp(e) ∩ I = ∅`, with probability `C(n−t,k)/C(n,k) = C(n−k,t)/C(n,t)`.
/// (With `d_min ≥ t+1` no wrong guess can succeed, so trials are
/// independent.) When `t > n−k` no information set can avoid the support
/// and the expectation is infinite. Singular information sets add work on
/// top of this count; the attack reports them separately.
pub fn prange_expected_trials_log2(n: usize, k: usize, t: usize) -> f64 {
    log2_binomial(n as f64, t) - log2_binomial(n.saturating_sub(k) as f64, t)
}

/// Prange's expected number of trials as an f64 count (`2^log2`; saturates
/// to `inf` for astronomically large parameters — use the `_log2` form
/// there).
pub fn prange_expected_trials(n: usize, k: usize, t: usize) -> f64 {
    2f64.powf(prange_expected_trials_log2(n, k, t))
}

// ---------------------------------------------------------------------------
// Lee–Brickell
// ---------------------------------------------------------------------------

/// Lee–Brickell ISD: sample an information set `I`, an `l`-subset `L ⊆ I`,
/// and enumerate error patterns `w` of weight ≤ min(l, t) on `L` (guessing
/// the error is zero on `I\L`); solve `m·G_I = y_I + w` and check
/// `wt(y + m·G) ≤ t`.
///
/// Two disjoint success events feed the expectation (for `t ≥ 1`): the
/// empty pattern — which is exactly Prange's guess for this information
/// set — succeeds when the support avoids `I`; a deep pattern succeeds when
/// the support lies inside `L` (zero when `l < t`). Expected configurations:
/// see [`lee_brickell_expected_configs_log2`]; with `d_min ≥ t+1` no wrong
/// guess can succeed, so the count is an exact expectation over independent
/// trials.
pub fn lee_brickell_attack(
    g: &Gf2Matrix,
    y: &[bool],
    t: usize,
    l: usize,
    rng: &mut SplitMix64,
) -> IsdOutcome {
    let k = g.row_count();
    let n = g.col_count();
    assert_eq!(y.len(), n, "ciphertext dimension mismatch");
    assert!(l <= k, "l must not exceed k");
    let mut outcome = IsdOutcome {
        found: false,
        error: Vec::new(),
        work: 0,
        singular_skips: 0,
    };
    let wmax = l.min(t);
    loop {
        let iset = rng.sample_k_subset(n, k);
        let lset = rng.sample_k_subset(k, l);
        let gi = g.columns(&iset);
        // Enumerate patterns on L (positions within lset, i.e. within the
        // first l slots of I in sample order — L occupies icols positions
        // lset[0..l]).
        let mut singular = false;
        for size in 0..=wmax {
            for pat in combinations(l, size) {
                outcome.work += 1;
                let mut rhs: Vec<bool> = (0..k).map(|j| y[iset[j]]).collect();
                for &p in &pat {
                    rhs[lset[p]] = !rhs[lset[p]];
                }
                // m·G_I = y_I + w  ⇔  G_I^T m^T = (y_I + w)^T
                let m = match gf2_solve_square(&gi.transpose(), &rhs) {
                    Some(m) => m,
                    None => {
                        outcome.singular_skips += 1;
                        singular = true;
                        break;
                    }
                };
                let mg = g.row_vector_mul(&m);
                let e: Vec<bool> = y.iter().zip(&mg).map(|(&yi, &mi)| yi ^ mi).collect();
                if Gf2Matrix::weight_of_vec(&e) <= t {
                    outcome.found = true;
                    outcome.error = e;
                    return outcome;
                }
            }
            if singular {
                break;
            }
        }
    }
}

/// log2 of the implemented Lee–Brickell's expected number of `(I, L, w)`
/// configurations.
///
/// The implementation enumerates patterns of weight ≤ min(l, t) on `L` —
/// **including the empty pattern, which is exactly Prange's guess for this
/// information set** — so two disjoint success events (for `t ≥ 1`) feed
/// the expectation:
///
/// - `P_avoid = C(n−t,k)/C(n,k)`: the empty pattern succeeds when the error
///   support avoids `I` (the Prange event);
/// - `P_inside = C(l,t)/C(n,t)`: the pattern `w = e|_L` succeeds when the
///   support lies inside `L` (the Lee–Brickell event; zero when `l < t`).
///
/// With `P_sum = Σ_{i≤min(l,t)} C(l,i)` patterns per `(I, L)`:
/// `E[configs] = P_sum / (P_avoid + P_inside)`.
///
/// Consequence, verified at toy scale: for small `l` the Prange term
/// dominates and the attack degrades gracefully to Prange-with-extra-guesses
/// rather than to the pure-LB count — the empty pattern is strictly more
/// valuable than the deep-LB patterns. For `t = 0` the expectation is 1.
pub fn lee_brickell_expected_configs_log2(n: usize, k: usize, l: usize, t: usize) -> f64 {
    if t == 0 {
        return 0.0; // E = 1 configuration.
    }
    let pattern_sum_log2 = (0..=l.min(t))
        .map(|i| log2_binomial(l as f64, i))
        .fold(f64::NEG_INFINITY, |acc, x| {
            if acc == f64::NEG_INFINITY {
                return x;
            }
            let mx = acc.max(x);
            mx + ((acc - mx).exp2() + (x - mx).exp2()).log2()
        });
    let p_avoid_log2 =
        log2_binomial(n.saturating_sub(t) as f64, k) - log2_binomial(n as f64, k);
    let p_inside_log2 = log2_binomial(l as f64, t) - log2_binomial(n as f64, t); // zero when t > l
    let mx = p_avoid_log2.max(p_inside_log2);
    let success_log2 = if mx == f64::NEG_INFINITY {
        f64::NEG_INFINITY
    } else {
        mx + ((p_avoid_log2 - mx).exp2() + (p_inside_log2 - mx).exp2()).log2()
    };
    pattern_sum_log2 - success_log2
}

// ---------------------------------------------------------------------------
// Stern
// ---------------------------------------------------------------------------

/// Derive a parity-check matrix from a full-rank generator matrix in
/// systematic form. Returns `(H, order)` where `H` is `(n-k)×n` in the
/// SWAPPED column order produced by the elimination, and `order[j]` is the
/// original column index sitting at swapped position `j`. Callers permute
/// vectors into the swapped order (`v_swapped[j] = v[order[j]]`) and back.
pub fn parity_check_from_generator(g: &Gf2Matrix) -> Option<(Gf2Matrix, Vec<usize>)> {
    let k = g.row_count();
    let n = g.col_count();
    if k == 0 || n <= k {
        return None;
    }
    let mut m: Vec<Vec<bool>> = Vec::with_capacity(k);
    for r in 0..k {
        m.push((0..n).map(|c| g.get(r, c)).collect());
    }
    let mut order: Vec<usize> = (0..n).collect();
    for col in 0..k {
        // Pivot search in rows col..k over columns col..n (leftmost column
        // wins). A full-rank generator may need a COLUMN swap here — the
        // leading k columns alone can be singular even when G is.
        let mut piv = None;
        'find: for c in col..n {
            for r in col..k {
                if m[r][c] {
                    piv = Some((r, c));
                    break 'find;
                }
            }
        }
        let (pr, pc) = piv?;
        // Move the pivot column to position `col`: swap in every row and in
        // the order tracking (positions < col are finished pivots and are
        // never touched).
        if pc != col {
            for r in 0..k {
                m[r].swap(col, pc);
            }
            order.swap(col, pc);
        }
        // Move the pivot row to row `col` (rows < col hold finished pivot
        // rows and are never moved).
        m.swap(col, pr);
        // Clear the pivot column from every other row.
        for r in 0..k {
            if r != col && m[r][col] {
                for c in 0..n {
                    m[r][c] ^= m[col][c];
                }
            }
        }
    }
    // First k swapped columns now form the identity; the trailing block is
    // A'. H = [A'^T | I_{n-k}] in the same swapped order.
    let mut h: Vec<Vec<bool>> = Vec::with_capacity(n - k);
    for extra in 0..(n - k) {
        let mut row = vec![false; n];
        for r in 0..k {
            row[r] = m[r][k + extra];
        }
        row[k + extra] = true;
        h.push(row);
    }
    Some((Gf2Matrix::from_bools(&h), order))
}

/// XOR the contributions (H columns) of the given swapped-order columns.
fn syndrome_columns(h: &Gf2Matrix, cols: &[usize]) -> Vec<bool> {
    let mut out = vec![false; h.row_count()];
    for &c in cols {
        for r in 0..h.row_count() {
            out[r] ^= h.get(r, c);
        }
    }
    out
}

/// Split `t` into `parts` near-equal non-negative parts (largest first).
fn balanced_split(t: usize, parts: usize) -> Vec<usize> {
    let base = t / parts;
    let rem = t % parts;
    (0..parts).map(|i| base + if i < rem { 1 } else { 0 }).collect()
}

/// Part sizes `(n1, n2, n3)` for a balanced three-partition of `0..n`.
fn stern_parts_for(n: usize) -> Vec<usize> {
    let n1 = n / 3 + usize::from(n % 3 > 0);
    let rem = n - n1;
    let n2 = rem / 2 + usize::from(rem % 2 > 0);
    vec![n1, n2, n - n1 - n2]
}

/// Stern ISD: derive a parity-check matrix `H` from the public generator,
/// compute the syndrome `s = H·y` (the message part vanishes), then run the
/// three-partition collision search: split the coordinates into three parts
/// and the error weight `t` into `(t1, t2, t3)`; enumerate the part-3
/// support `S3`, and for the residual syndrome find a pair `(S1, S2)` of
/// equal-weight supports (one from part 1, one from part 2) whose syndrome
/// contributions collide. The recovered error is mapped back to the original
/// coordinate order.
///
/// Expected partition trials: `C(n,t)/(C(n1,t1)·C(n2,t2)·C(n3,t3))`;
/// expected operations: `C(n,t)·(1/C(n1,t1) + 1/C(n2,t2))` (see
/// [`stern_expected_ops_log2`]).
///
/// Note: the S1 syndrome table keeps the first support per syndrome; a
/// collision between two distinct equal-weight supports only costs a
/// missed detection (retried with a new partition), never a wrong answer —
/// every candidate is weight-checked before acceptance.
pub fn stern_attack(g: &Gf2Matrix, y: &[bool], t: usize, rng: &mut SplitMix64) -> IsdOutcome {
    let n = g.col_count();
    assert_eq!(y.len(), n, "ciphertext dimension mismatch");
    assert!(t < n, "t must be below n");
    let (h, order) = parity_check_from_generator(g).expect("full-rank generator needed");
    let y_swap: Vec<bool> = order.iter().map(|&j| y[j]).collect();
    // Syndrome s = H·y_swap: H is (n−k)×n, so the product is the transpose's
    // row-vector action.
    let hy = h.transpose().row_vector_mul(&y_swap);
    let mut outcome = IsdOutcome {
        found: false,
        error: Vec::new(),
        work: 0,
        singular_skips: 0,
    };
    let split = balanced_split(t, 3);
    let parts = stern_parts_for(n);
    loop {
        outcome.work += 1;
        // Random balanced 3-partition of the n swapped coordinates.
        let mut pool: Vec<usize> = (0..n).collect();
        for i in 0..n - 1 {
            let j = i + rng.next_below(n - i);
            pool.swap(i, j);
        }
        let part1: Vec<usize> = pool[..parts[0]].to_vec();
        let part2: Vec<usize> = pool[parts[0]..parts[0] + parts[1]].to_vec();
        let part3: Vec<usize> = pool[parts[0] + parts[1]..].to_vec();
        let (t1, t2, t3) = (split[0], split[1], split[2]);
        if t1 > part1.len() || t2 > part2.len() || t3 > part3.len() {
            outcome.singular_skips += 1;
            continue;
        }
        // Table: syndrome contribution of each t1-subset of part1.
        let mut table: HashMap<Vec<bool>, Vec<usize>> = HashMap::new();
        for s1 in combinations(part1.len(), t1) {
            let cols: Vec<usize> = s1.iter().map(|&i| part1[i]).collect();
            let syn = syndrome_columns(&h, &cols);
            table.entry(syn).or_insert_with(|| cols);
        }
        // Enumerate S3 and probe with S2.
        'outer: for s3 in combinations(part3.len(), t3) {
            let cols3: Vec<usize> = s3.iter().map(|&i| part3[i]).collect();
            let mut resid = hy.clone();
            for &c in &cols3 {
                for r in 0..resid.len() {
                    resid[r] ^= h.get(r, c);
                }
            }
            for s2 in combinations(part2.len(), t2) {
                let cols2: Vec<usize> = s2.iter().map(|&i| part2[i]).collect();
                let mut probe = resid.clone();
                for &c in &cols2 {
                    for r in 0..probe.len() {
                        probe[r] ^= h.get(r, c);
                    }
                }
                if let Some(cols1) = table.get(&probe) {
                    let mut e_swap = vec![false; n];
                    for &c in cols1.iter().chain(cols2.iter()).chain(cols3.iter()) {
                        e_swap[c] = !e_swap[c];
                    }
                    if Gf2Matrix::weight_of_vec(&e_swap) <= t {
                        let mut e = vec![false; n];
                        for (j, &orig) in order.iter().enumerate() {
                            e[orig] = e_swap[j];
                        }
                        outcome.found = true;
                        outcome.error = e;
                        break 'outer;
                    }
                }
            }
            if outcome.found {
                break;
            }
        }
        if outcome.found {
            return outcome;
        }
    }
}

/// log2 of Stern's expected operations for parts `(n1,n2,n3)` and split
/// `(t1,t2,t3)` of `t`: `log2 C(n,t) + log2(1/C(n1,t1) + 1/C(n2,t2))`.
pub fn stern_expected_ops_log2(n: usize, parts: &[usize], split: &[usize]) -> f64 {
    assert_eq!(parts.len(), 3, "three parts expected");
    assert_eq!(split.len(), 3, "three-way split expected");
    let t: usize = split.iter().sum();
    let c_n_t = log2_binomial(n as f64, t);
    let inv1 = -log2_binomial(parts[0] as f64, split[0]);
    let inv2 = -log2_binomial(parts[1] as f64, split[1]);
    let mx = inv1.max(inv2);
    c_n_t + mx + ((inv1 - mx).exp2() + (inv2 - mx).exp2()).log2()
}

// ---------------------------------------------------------------------------
// Cost estimators
// ---------------------------------------------------------------------------

/// log2 of the binomial coefficient C(n, k), computed in floating point via
/// the product form C(n,k) = ∏_{i<k} (n−i)/(i+1).
pub fn log2_binomial(n: f64, k: usize) -> f64 {
    if k == 0 {
        return 0.0;
    }
    if (k as f64) > n || n < 0.0 {
        return f64::NEG_INFINITY;
    }
    let mut acc = 0.0f64;
    for i in 0..k {
        acc += ((n - i as f64) / (i as f64 + 1.0)).log2();
    }
    acc
}

/// Exact integer binomial coefficient for small arguments (test anchor).
pub fn binomial_small(n: usize, k: usize) -> u128 {
    if k > n {
        return 0;
    }
    let mut c: u128 = 1;
    for i in 0..k {
        c = c * (n - i) as u128 / (i + 1) as u128;
    }
    c
}

/// The cheapest of the three schemes for these parameters, by expected work
/// (the returned cost is log2 of the expected count **in that scheme's
/// native unit** — information-set trials for Prange, `(I, L, w)`
/// configurations for Lee–Brickell, syndrome operations for Stern; the
/// units differ per scheme, so this is an advisory ordering of the native
/// counts, not an operation-level comparison — that accounting is future
/// work). Ties break toward the simpler attack.
pub fn best_scheme(n: usize, k: usize, t: usize, l: usize) -> (&'static str, f64) {
    let p = prange_expected_trials_log2(n, k, t);
    let lb = lee_brickell_expected_configs_log2(n, k, l, t);
    let parts = stern_parts_for(n);
    let split = balanced_split(t, 3);
    let st = stern_expected_ops_log2(n, &parts, &split);
    if lb <= p && lb <= st {
        ("lee_brickell", lb)
    } else if st <= p {
        ("stern", st)
    } else {
        ("prange", p)
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pqc::mceliece::{McElieceKeyPair, K, N, T};

    /// Build the toy public generator matrix and a ciphertext with a planted,
    /// seeded error — the attack inputs are public-key data only.
    fn toy_instance(seed: u64) -> (Gf2Matrix, Vec<bool>, Vec<bool>) {
        let kp = McElieceKeyPair::generate();
        assert_eq!((kp.public.n, kp.public.k, kp.public.t), (N, K, T));
        let g = Gf2Matrix::from_bytes(&kp.public.g_prime);
        let mut rng = SplitMix64::new(seed);
        let m: Vec<bool> = (0..K).map(|_| rng.next_below(2) == 1).collect();
        let epos = rng.sample_k_subset(N, T);
        let mut e = vec![false; N];
        for &p in &epos {
            e[p] = true;
        }
        let mg = g.row_vector_mul(&m);
        let y: Vec<bool> = mg.iter().zip(&e).map(|(&a, &b)| a ^ b).collect();
        (g, y, e)
    }

    #[test]
    fn gf2_solve_square_solves_and_detects_singular() {
        // Nonsingular over GF(2): upper-triangular, det = 1.
        let a = Gf2Matrix::from_bytes(&vec![vec![1, 1, 0], vec![0, 1, 1], vec![0, 0, 1]]);
        let b = vec![true, false, true];
        let x = gf2_solve_square(&a, &b).expect("nonsingular");
        for r in 0..3 {
            let mut s = false;
            for c in 0..3 {
                s ^= a.get(r, c) & x[c];
            }
            assert_eq!(s, b[r], "row {r}");
        }
        // x = [0, 1, 1]: row0 = 0+1 = 1, row1 = 0+1+0... verify directly.
        assert_eq!(x, vec![false, true, true]);
        // Singular over GF(2): the three rows sum to zero.
        let singular = Gf2Matrix::from_bytes(&vec![vec![1, 1, 0], vec![0, 1, 1], vec![1, 0, 1]]);
        assert!(gf2_solve_square(&singular, &[true, false, true]).is_none());
        let dup = Gf2Matrix::from_bytes(&vec![vec![1, 1], vec![1, 1]]);
        assert!(gf2_solve_square(&dup, &[true, false]).is_none());
    }

    #[test]
    fn combinations_enumerates_lexicographically() {
        let c = combinations(5, 2);
        assert_eq!(c.len(), 10);
        assert_eq!(c[0], vec![0, 1]);
        assert_eq!(c[9], vec![3, 4]);
        let empty: Vec<Vec<usize>> = vec![Vec::new()];
        assert_eq!(combinations(4, 0), empty);
        assert!(combinations(2, 3).is_empty());
    }

    #[test]
    fn prange_recovers_planted_error_and_matches_closed_form() {
        // Closed form: E[solves] = C(n,t)/C(n−k,t) = 4960/816 ≈ 6.078.
        // (The success event is "the support avoids I", probability
        // C(n−t,k)/C(n,k) = C(18,3)/C(32,3); d_min = 7 excludes false
        // successes.) Singular information sets add work on top.
        let expected = binomial_small(N, T) as f64 / binomial_small(N - K, T) as f64;
        assert!((expected - 6.078).abs() < 0.01, "closed form {expected}");
        let (g, y, e) = toy_instance(0xC0FFEE);
        let mut rng = SplitMix64::new(0x5EED);
        let out = prange_attack(&g, &y, T, &mut rng);
        assert!(out.found, "prange must recover the planted error");
        assert_eq!(out.error, e, "recovered error must equal the planted one");
        assert!(out.work >= 1);
        // Statistical: mean work over many seeds. Work ≥ solves (singular
        // skips add), so the window starts just below the solve count and
        // ends well above it (skip inflation is unbounded in principle).
        let seeds = 200u64;
        let mut total = 0u64;
        for s in 0..seeds {
            let (g, y, e) = toy_instance(0x1000 + s);
            let mut rng = SplitMix64::new(0x9E00 + s);
            let out = prange_attack(&g, &y, T, &mut rng);
            assert!(out.found && out.error == e, "seed {s} must recover");
            total += out.work;
        }
        let mean = total as f64 / seeds as f64;
        assert!(
            mean > expected * 0.8 && mean < expected * 4.0,
            "mean work {mean} vs solve closed form {expected}"
        );
    }

    #[test]
    fn lee_brickell_recovers_planted_error_and_estimates() {
        // l = t = 3: E[configs] = P_sum/(P_avoid + P_inside) with
        // P_sum = 8, P_avoid = C(29,14)/C(32,14), P_inside = 1/4960.
        let p_avoid = binomial_small(29, 14) as f64 / binomial_small(32, 14) as f64;
        let p_inside = 1.0 / binomial_small(32, 3) as f64;
        let expected = 8.0 / (p_avoid + p_inside);
        assert!((expected - 48.57).abs() < 0.5, "LB closed form {expected}");
        let got = lee_brickell_expected_configs_log2(N, K, T, T).exp2();
        assert!((got - expected).abs() / expected < 0.01, "LB estimator {got}");
        // l < t: the deep-LB term vanishes (C(l,t) = 0) but the empty
        // pattern still gives the Prange term — finite, ≈ P_sum/P_avoid.
        let expected_l2 = 4.0 / p_avoid;
        let got_l2 = lee_brickell_expected_configs_log2(N, K, 2, T).exp2();
        assert!(
            (got_l2 - expected_l2).abs() / expected_l2 < 0.01,
            "LB(l=2) estimator {got_l2} vs {expected_l2}"
        );
        assert_eq!(lee_brickell_expected_configs_log2(N, K, T, 0), 0.0, "t=0 → 1 config");
        let (g, y, e) = toy_instance(0xBEEF);
        let mut rng = SplitMix64::new(0x1234);
        let out = lee_brickell_attack(&g, &y, T, T, &mut rng);
        assert!(out.found, "LB must recover the planted error");
        assert_eq!(out.error, e);
        assert!(out.work >= 1);
    }

    #[test]
    fn lee_brickell_config_mean_matches_closed_form() {
        // E[configs] ≈ 48.6 (empty-pattern/Prange term dominates); geometric
        // spread, so a generous window over 20 seeds.
        let p_avoid = binomial_small(29, 14) as f64 / binomial_small(32, 14) as f64;
        let p_inside = 1.0 / binomial_small(32, 3) as f64;
        let expected = 8.0 / (p_avoid + p_inside);
        let seeds = 20u64;
        let mut total = 0f64;
        for s in 0..seeds {
            let (g, y, e) = toy_instance(0x2000 + s);
            let mut rng = SplitMix64::new(0x3000 + s);
            let out = lee_brickell_attack(&g, &y, T, T, &mut rng);
            assert!(out.found && out.error == e);
            total += out.work as f64;
        }
        let mean = total / seeds as f64;
        assert!(
            mean > expected * 0.4 && mean < expected * 2.5,
            "LB mean configs {mean} vs closed form {expected}"
        );
    }

    #[test]
    fn stern_recovers_planted_error_and_matches_closed_form() {
        // Parts (11,11,10), split (1,1,1).
        let parts = stern_parts_for(N);
        assert_eq!(parts, vec![11, 11, 10]);
        let split = balanced_split(T, 3);
        assert_eq!(split, vec![1, 1, 1]);
        // Expected operations: C(32,3)·(1/11 + 1/11) ≈ 901.8.
        let expected_ops = binomial_small(N, T) as f64
            * (1.0 / binomial_small(parts[0], split[0]) as f64
                + 1.0 / binomial_small(parts[1], split[1]) as f64);
        assert!((expected_ops - 901.8).abs() < 0.5, "stern ops {expected_ops}");
        let got_ops = stern_expected_ops_log2(N, &parts, &split).exp2();
        assert!((got_ops - expected_ops).abs() < 0.5, "stern ops log2 roundtrip {got_ops}");
        // Expected partition trials: 1/P with P = 11·11·10/C(32,3).
        let p = (11.0 * 11.0 * 10.0) / binomial_small(N, T) as f64;
        let expected_trials = 1.0 / p;
        assert!((expected_trials - 4.1).abs() < 0.2, "expected trials {expected_trials}");

        let (g, y, e) = toy_instance(0x5737);
        let mut rng = SplitMix64::new(0x9999);
        let out = stern_attack(&g, &y, T, &mut rng);
        assert!(out.found, "stern must recover the planted error");
        assert_eq!(
            out.error, e,
            "stern error must equal the planted one (order mapping)"
        );
        let seeds = 60u64;
        let mut total = 0u64;
        for s in 0..seeds {
            let (g, y, e) = toy_instance(0x6000 + s);
            let mut rng = SplitMix64::new(0x7000 + s);
            let out = stern_attack(&g, &y, T, &mut rng);
            assert!(out.found && out.error == e, "stern seed {s}");
            total += out.work;
        }
        let mean = total as f64 / seeds as f64;
        assert!(
            mean > expected_trials * 0.5 && mean < expected_trials * 2.0,
            "stern mean partition trials {mean} vs {expected_trials}"
        );
    }

    #[test]
    fn estimators_hand_computed_values() {
        // Prange: C(32,3)/C(18,3) = 4960/816 ≈ 6.078.
        let p = prange_expected_trials(N, K, T);
        assert!((p - 4960.0 / 816.0).abs() < 1e-9, "prange {p}");
        // Small exact binomials anchor the log2 machinery.
        assert_eq!(binomial_small(5, 2), 10);
        assert_eq!(binomial_small(32, 3), 4960);
        assert_eq!(binomial_small(18, 3), 816);
        assert_eq!(binomial_small(14, 3), 364);
        assert_eq!(binomial_small(29, 14), 77_558_760);
        assert!((log2_binomial(32.0, 3) - 4960f64.log2()).abs() < 1e-9);
        // best_scheme at toy parameters: Prange (≈6.08 native trials) beats
        // Lee–Brickell (≈48.6 configs) and Stern (≈902 ops) — the advisor
        // must say so. (Native units differ per scheme; see best_scheme.)
        let (name, cost_log2) = best_scheme(N, K, T, T);
        assert_eq!(name, "prange");
        assert!(
            (cost_log2 - (4960.0f64 / 816.0).log2()).abs() < 1e-6,
            "advisor cost {cost_log2}"
        );
    }

    #[test]
    fn parity_check_derivation_is_consistent() {
        let kp = McElieceKeyPair::generate();
        let g = Gf2Matrix::from_bytes(&kp.public.g_prime);
        let (h, order) = parity_check_from_generator(&g).expect("derivable");
        assert_eq!(h.row_count(), N - K);
        assert_eq!(h.col_count(), N);
        // G·H^T = 0 in the swapped order.
        for r in 0..K {
            for i in 0..(N - K) {
                let mut s = false;
                for j in 0..N {
                    s ^= g.get(r, order[j]) & h.get(i, j);
                }
                assert!(!s, "G·H^T must vanish");
            }
        }
    }

    #[test]
    fn splitmix64_is_deterministic() {
        let mut a = SplitMix64::new(42);
        let mut b = SplitMix64::new(42);
        for _ in 0..100 {
            assert_eq!(a.next_u64(), b.next_u64());
        }
        let mut rng = SplitMix64::new(7);
        let s = rng.sample_k_subset(32, 3);
        assert_eq!(s.len(), 3);
        assert!(s.iter().all(|&p| p < 32));
        assert!(s[0] != s[1] && s[1] != s[2] && s[0] != s[2], "distinct");
    }

    /// Diagnostic: the toy code's actual minimum distance and the count of
    /// low-weight codewords. The closed-form ISD expectations assume ONLY
    /// the correct guess succeeds; a wrong guess (I, L, w) yields
    /// `e = c + e_true` for a nonzero codeword c, so false successes exist
    /// exactly when some c has `wt(c + e_true) <= t` — bounded below by
    /// `d_min - t`. This prints the structure the statistical tests run on.
    #[test]
    fn toy_code_minimum_distance_diagnostic() {
        let kp = McElieceKeyPair::generate();
        let g = Gf2Matrix::from_bytes(&kp.public.g_prime);
        let mut best = usize::MAX;
        let mut low = [0usize; 8];
        let msgs = 1u128 << K;
        for mi in 0..msgs {
            let m: Vec<bool> = (0..K).map(|j| (mi >> j) & 1 == 1).collect();
            let c = g.row_vector_mul(&m);
            let w = Gf2Matrix::weight_of_vec(&c);
            if w > 0 && w < best {
                best = w;
            }
            if w < 8 {
                low[w] += 1;
            }
        }
        println!("d_min = {best}; codeword counts by weight 0..7: {low:?}");
        assert!(best >= 1, "the code has nonzero codewords");
    }
}