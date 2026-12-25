//! **ZS-1a: minimal common-weight table length `H_min(B, h)` for the
//! sphere-sum evaluator of K. Zhang, "Elliptic Curve Discrete Logarithms in
//! L[1/2] Time" (preprint 2026-12-16), Lemma 6.1.**
//!
//! Lemma 6.1 asserts, for `A >= 2` even, `B = A^2 + 1` and `h >= 1`
//! coordinates, rational weights `c_0, ..., c_H` with
//!
//! ```text
//!   sum_j c_j a_j(z) = 1   for every z in (Z/B)^h,
//!   a_j(z) = #{ (v, w) in Z^{2h} : v + A w = z (mod B), |v|^2 + |w|^2 = j },
//! ```
//!
//! and proves that `H = H_h = floor(h (4B)^2 / 12)` suffices (a Sturm-type
//! bound for weight-`h` forms of level `4B`). Proposition 8.1 then charges a
//! finite-Fourier period `8h(H + 1)` per digit level, and the product over
//! the `2g` levels is the `Y^4` frequency-tuple count that binds the paper's
//! constant. This module computes the **least** `H` for which the identity is
//! solvable, exactly, so the trunk model `docs/decompositions/zhang-sphere-sum`
//! can decide whether the table length is `Theta(B^2)` (lever dead at the
//! exponent level) or smaller.
//!
//! Method. The counts depend on `z` only through its orbit under the
//! coordinatewise action of `i` (multiplication by `i` on `Z[i]` sends the
//! coset `z` of the ideal `(A + i)` to `A z`, and `A^2 = -1 mod B`), and
//! under permutations of the coordinates, so rows are indexed by orbits. The
//! identity is solvable over `Q` iff the all-ones vector lies in the column
//! space of `[a_j(z)]_{z, j <= H}`; this is tested by incremental Gaussian
//! elimination modulo two 61-bit primes (the rational answer agrees with the
//! modular one except for finitely many primes; both primes must agree).
//! Nothing here is randomised.

use std::collections::HashMap;

/// Two Mersenne-size primes for the modular rank.
pub const PRIMES: [u64; 2] = [(1u64 << 61) - 1, 4611686018427387847];

#[inline]
fn mulm(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn powm(mut x: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    x %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulm(r, x, p);
        }
        x = mulm(x, x, p);
        e >>= 1;
    }
    r
}
#[inline]
fn invm(a: u64, p: u64) -> u64 {
    powm(a, p - 2, p)
}

/// Per-coordinate counts `g_z(r) = #{(v, w) : v + A w = z mod B, v^2 + w^2 = r}`
/// for `0 <= r <= rmax`, indexed `[z][r]`.
pub fn coordinate_counts(a: u64, rmax: usize) -> Vec<Vec<u32>> {
    let b = a * a + 1;
    let mut g = vec![vec![0u32; rmax + 1]; b as usize];
    let lim = (rmax as f64).sqrt() as i64 + 1;
    for v in -lim..=lim {
        let v2 = (v * v) as usize;
        if v2 > rmax {
            continue;
        }
        for w in -lim..=lim {
            let r = v2 + (w * w) as usize;
            if r > rmax {
                continue;
            }
            let z = (v + a as i64 * w).rem_euclid(b as i64) as usize;
            g[z][r] += 1;
        }
    }
    g
}

/// Orbit representatives of `Z/B` under `z -> A z` (order four), as the
/// least element of each orbit, and the orbit index of every `z`.
pub fn coset_orbits(a: u64) -> (Vec<u64>, Vec<usize>) {
    let b = a * a + 1;
    let mut idx = vec![usize::MAX; b as usize];
    let mut reps = Vec::new();
    for z in 0..b {
        if idx[z as usize] != usize::MAX {
            continue;
        }
        let k = reps.len();
        reps.push(z);
        let mut y = z;
        for _ in 0..4 {
            idx[y as usize] = k;
            y = (y * a) % b;
        }
    }
    (reps, idx)
}

/// Multisets of `h` orbit indices (rows of the system up to symmetry).
fn multisets(n: usize, h: usize) -> Vec<Vec<usize>> {
    fn rec(n: usize, h: usize, start: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if cur.len() == h {
            out.push(cur.clone());
            return;
        }
        for i in start..n {
            cur.push(i);
            rec(n, h, i, cur, out);
            cur.pop();
        }
    }
    let mut out = Vec::new();
    rec(n, h, 0, &mut Vec::new(), &mut out);
    out
}

/// The rows `a_j(z)` for `0 <= j <= hmax`, one per orbit of `(Z/B)^h`, as
/// residues modulo `p` (counts can exceed `u32` after convolution for large
/// `h`, so they are reduced on the fly).
pub fn rows_mod(a: u64, h: usize, hmax: usize, p: u64) -> Vec<Vec<u64>> {
    let g = coordinate_counts(a, hmax);
    let (reps, _) = coset_orbits(a);
    let gr: Vec<Vec<u64>> = reps.iter().map(|&z| g[z as usize].iter().map(|&c| c as u64 % p).collect()).collect();
    let mut out = Vec::new();
    for ms in multisets(reps.len(), h) {
        let mut acc = gr[ms[0]].clone();
        for &k in &ms[1..] {
            let f = &gr[k];
            let mut next = vec![0u64; hmax + 1];
            for (r1, &x) in acc.iter().enumerate() {
                if x == 0 {
                    continue;
                }
                for (r2, &y) in f.iter().enumerate().take(hmax + 1 - r1) {
                    if y == 0 {
                        continue;
                    }
                    let t = &mut next[r1 + r2];
                    *t = (*t + mulm(x, y, p)) % p;
                }
            }
            acc = next;
        }
        out.push(acc);
    }
    out
}

/// Incremental test: the least `H <= hmax` such that the all-ones vector is
/// in the column space of `[rows[z][j]]_{z, j <= H}` modulo `p`, with the
/// rank at that `H`; `None` if no `H <= hmax` works.
pub fn min_h_mod(rows: &[Vec<u64>], hmax: usize, p: u64) -> Option<(usize, usize)> {
    let n = rows.len();
    // echelon basis: (pivot row, vector)
    let mut basis: Vec<(usize, Vec<u64>)> = Vec::new();
    let mut ones = vec![1u64; n];
    let reduce = |v: &mut Vec<u64>, basis: &Vec<(usize, Vec<u64>)>| {
        for (piv, bv) in basis {
            let c = v[*piv];
            if c != 0 {
                for i in 0..n {
                    if bv[i] != 0 {
                        v[i] = (v[i] + p - mulm(c, bv[i], p)) % p;
                    }
                }
            }
        }
    };
    reduce(&mut ones, &basis);
    if ones.iter().all(|&x| x == 0) {
        return Some((0, 0)); // degenerate: no rows
    }
    for j in 0..=hmax {
        let mut col: Vec<u64> = rows.iter().map(|r| r[j]).collect();
        reduce(&mut col, &basis);
        if let Some(piv) = col.iter().position(|&x| x != 0) {
            let inv = invm(col[piv], p);
            for x in col.iter_mut() {
                *x = mulm(*x, inv, p);
            }
            // keep the basis fully reduced on the new pivot
            for (_, bv) in basis.iter_mut() {
                let c = bv[piv];
                if c != 0 {
                    for i in 0..n {
                        if col[i] != 0 {
                            bv[i] = (bv[i] + p - mulm(c, col[i], p)) % p;
                        }
                    }
                }
            }
            let c = ones[piv];
            if c != 0 {
                for i in 0..n {
                    if col[i] != 0 {
                        ones[i] = (ones[i] + p - mulm(c, col[i], p)) % p;
                    }
                }
            }
            basis.push((piv, col));
            if ones.iter().all(|&x| x == 0) {
                return Some((j, basis.len()));
            }
        }
    }
    None
}

/// Result of one `(A, h)` cell.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Cell {
    pub a: u64,
    pub b: u64,
    pub h: usize,
    /// Number of orbit rows `(Z/B)^h / (C_4^h x S_h)`.
    pub rows: usize,
    /// Least `H` with a solution (agreeing modulo both primes), if found below `hmax`.
    pub h_min: Option<usize>,
    /// Rank of the column space at `H_min`.
    pub rank_at_min: Option<usize>,
    /// The paper's sufficient `H_h = floor(h (4B)^2 / 12)`.
    pub h_paper: usize,
    /// The `hmax` searched.
    pub hmax: usize,
}

/// `H_min(B, h)` for `B = A^2 + 1`, searching `H <= hmax`.
pub fn min_table_length(a: u64, h: usize, hmax: usize) -> Cell {
    let b = a * a + 1;
    let h_paper = (h * (4 * b as usize) * (4 * b as usize)) / 12;
    let mut results = Vec::new();
    let mut rows_n = 0;
    for &p in &PRIMES {
        let rows = rows_mod(a, h, hmax, p);
        rows_n = rows.len();
        results.push(min_h_mod(&rows, hmax, p));
    }
    let (h_min, rank_at_min) = if results[0] == results[1] {
        match results[0] {
            Some((hm, r)) => (Some(hm), Some(r)),
            None => (None, None),
        }
    } else {
        // the two primes disagree: report the larger (the rational answer is
        // at least the larger modular one)
        let hm = results.iter().filter_map(|x| x.map(|(h, _)| h)).max();
        (hm, None)
    };
    Cell { a, b, h, rows: rows_n, h_min, rank_at_min, h_paper, hmax }
}

/// Check an explicit weight vector `(j, numerator, denominator)` against the
/// identity over the integers (exact rational arithmetic via a common
/// denominator), for fixtures such as Example 6.2.
pub fn check_weights(a: u64, h: usize, weights: &[(usize, i64, i64)]) -> bool {
    let hmax = weights.iter().map(|w| w.0).max().unwrap_or(0);
    let den: i128 = weights.iter().map(|w| w.2 as i128).fold(1i128, lcm);
    // exact counts (no modulus): recompute with a huge modulus as proxy
    let p = PRIMES[0];
    let rows = rows_mod(a, h, hmax, p);
    rows.iter().all(|r| {
        let mut acc: i128 = 0;
        for &(j, num, d) in weights {
            acc += (r[j] as i128) * (num as i128) * (den / d as i128);
        }
        acc == den
    })
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn lcm(a: i128, b: i128) -> i128 {
    a / gcd(a, b) * b
}

/// Orbit sizes by rows, for the record.
pub fn orbit_summary(a: u64) -> HashMap<usize, usize> {
    let (reps, idx) = coset_orbits(a);
    let mut sizes = HashMap::new();
    for k in 0..reps.len() {
        let s = idx.iter().filter(|&&i| i == k).count();
        *sizes.entry(s).or_insert(0) += 1;
    }
    sizes
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn example_6_2_weights_satisfy_the_identity() {
        // A = 2, h = 2, B = 5: c_0 = 1, c_2 = -15, c_66 = 1/3
        assert!(check_weights(2, 2, &[(0, 1, 1), (2, -15, 1), (66, 1, 3)]));
        assert!(!check_weights(2, 2, &[(0, 1, 1), (2, -15, 1)]));
    }

    #[test]
    fn coset_orbits_have_size_four_except_zero() {
        for a in [2u64, 4, 6, 8] {
            let s = orbit_summary(a);
            assert_eq!(s.get(&1), Some(&1), "only z = 0 is fixed");
            let b = a * a + 1;
            assert_eq!(s.get(&4).copied().unwrap_or(0), ((b - 1) / 4) as usize, "A = {}", a);
        }
    }

    #[test]
    fn minimal_length_is_at_most_the_paper_bound_and_solvable_there() {
        for (a, h) in [(2u64, 1usize), (2, 2), (4, 1), (4, 2), (6, 1)] {
            let b = a * a + 1;
            let hp = (h * (4 * b as usize) * (4 * b as usize)) / 12;
            let cell = min_table_length(a, h, hp);
            let hm = cell.h_min.expect("solvable at the paper bound");
            assert!(hm <= hp, "A = {}, h = {}", a, h);
            // the paper's own example is solvable with H = 66 >= H_min
            if (a, h) == (2, 2) {
                assert!(hm <= 66);
            }
            // rank at H_min is at most the number of rows
            assert!(cell.rank_at_min.unwrap() <= cell.rows);
        }
    }
}
