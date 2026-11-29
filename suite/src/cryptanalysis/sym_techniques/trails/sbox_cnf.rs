//! Weight-carrying CNF encoding of the differential and linear transitions of
//! an S-box of width up to 8 bits.
//!
//! For an `n`-bit bijective S-box and a [`Direction`] the *transition set* is
//! the set of points `(a, b)`, `a` the input difference (mask) and `b` the
//! output difference (mask), that have non-zero probability (non-zero
//! correlation), each with a *weight*
//!
//! * differential: `w(a, b) = n - log2 DDT[a][b]`, i.e. `-log2` of the
//!   transition probability `DDT[a][b] / 2^n`;
//! * linear: `w(a, b) = -log2 (|LAT[a][b]| / 2^(n-1))`, i.e. `-log2` of the
//!   absolute correlation (the `LAT` of [`Sbox::lat`] stores `#agree - 2^(n-1)`).
//!
//! The pair `(0, 0)` is feasible with weight `0`; `(0, b)` and `(a, 0)` with
//! `a, b != 0` are infeasible for a bijective S-box.
//!
//! # Integer weights
//!
//! A trail weight is the sum of the weights of its S-box transitions, bounded
//! by a cardinality constraint, so the CNF needs integers. Weights are scaled
//! and rounded: `w_q(a, b) = round(scale * w(a, b))`. If every weight is a
//! multiple of `1/scale` (up to `1e-9`), the encoding is *exact*
//! ([`SboxCnf::exact`]), as for every differential weight of an S-box whose
//! DDT entries are powers of two (the AES S-box: entries 2 and 4, weights 7
//! and 6, at `scale = 1`). Otherwise the encoding optimises the rounded
//! weights; [`SboxCnf::max_rounding_error`] is the largest `|w_q/scale - w|`,
//! and callers re-evaluate returned trails with the exact weights. A linear
//! S-box weight is irrational as soon as `|LAT|` is not a power of two (for
//! example `|LAT| = 6` out of 16, giving `log2(8/6)`), so linear encodings are
//! rounded unless every entry is a power of two. (The 4-bit AES-SR S-box is
//! not such a case: its `|LAT|` values are all 2 or 4, so it is exact at
//! `scale = 1`.)
//!
//! # Clauses
//!
//! Let `P` be the set of feasible points. Two kinds of clause groups are
//! produced, both from a small set of *cubes* `(mask, val)` over the `2n`
//! variables `(a_0..a_{n-1}, b_0..b_{n-1})` (a cube is the set of points that
//! agree with `val` on the bits of `mask`):
//!
//! 1. **Support** ([`SboxCnf::support`]): cubes that cover every infeasible
//!    point and no feasible point. Each cube is one clause forbidding it
//!    (product-of-sums of the complement of the support).
//! 2. **Weight classes** ([`SboxCnf::class_cubes`]): let `c_1 < ... < c_m` be
//!    the distinct positive scaled weights ([`SboxCnf::classes`]). For class
//!    `k`, cubes cover every feasible point of scaled weight `>= c_k` and no
//!    feasible point of smaller weight (nor `(0, 0)`); infeasible points are
//!    don't-cares because the support clauses exclude them. Each cube gives
//!    the clause `not cube or u_k`, so the indicator `u_k` is forced true by a
//!    transition of weight at least `c_k`. The S-box then contributes
//!    `sum_k (c_k - c_{k-1}) * u_k` (with `c_0 = 0`) to the weight counter, which
//!    equals the scaled weight of its transition whenever the indicators are
//!    minimal, and never less than it. A satisfying assignment of the whole
//!    formula with counter value at most `K` therefore exists iff a trail of
//!    scaled weight at most `K` exists.
//!
//! # Minimisation
//!
//! Covering a Boolean function's on-set by large cubes that avoid its off-set
//! is two-level logic minimisation. This module implements its own greedy
//! *expand* and *irredundant* passes in the manner of the Espresso heuristic
//! (R. K. Brayton, G. D. Hachtel, C. McMullen, A. Sangiovanni-Vincentelli,
//! *Logic Minimization Algorithms for VLSI Synthesis*, Kluwer 1984): every
//! uncovered on-set point is expanded into a cube by dropping variables, at
//! each step the droppable variable that covers the most still-uncovered
//! on-set points, and a final pass deletes cubes whose points are all covered
//! by other cubes. The result is a cover, not a minimum cover, and not
//! necessarily made of prime implicants of the full function (the don't-care
//! set is used). The usual references for this kind of S-box modelling are
//! the logical-condition and convex-hull reductions of S. Sun et al.,
//! "Automatic Security Evaluation and (Related-key) Differential Characteristic
//! Search: Application to SIMON, PRESENT, LBlock, DES(L) and Other Bit-Oriented
//! Block Ciphers", ASIACRYPT 2014 (extended version ePrint 2014/747), and
//! A. Abdelkhalek, Y. Sasaki, Y. Todo, M. Tolba, A. M. Youssef, "MILP Modeling
//! for (Large) S-boxes to Optimize Probability of Differential
//! Characteristics", IACR ToSC 2017(4). Their inequality counts are not
//! reproduced or compared here; [`SboxCnf::clause_count`] reports this
//! implementation's own sizes.

use super::{Direction, TrailError};
use crate::cryptanalysis::sbox::Sbox;
use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

/// A set of points of the `2n`-bit transition space: `mask` marks the fixed
/// variables and `val` their values (`val & !mask == 0`). Variable `i < n` is
/// bit `i` of the S-box input difference, `n + i` bit `i` of the output.
pub type Cube = (u32, u32);

/// Largest supported S-box width in bits (`2n` variables, `4^n` points).
pub const MAX_WIDTH: usize = 8;

/// Marker for an infeasible point in [`SboxCnf::weight`].
pub const INFEASIBLE: u32 = u32::MAX;

/// Weighted CNF description of one S-box in one direction; see the
/// [module documentation](self).
#[derive(Clone, Debug)]
pub struct SboxCnf {
    /// S-box width `n` in bits.
    pub width: usize,
    /// Differential or linear.
    pub direction: Direction,
    /// Scaling factor of the integer weights.
    pub scale: u32,
    /// Distinct positive scaled weights, ascending.
    pub classes: Vec<u32>,
    /// Cubes covering exactly the infeasible points (clause: not cube).
    pub support: Vec<Cube>,
    /// For class `k`, cubes (clause: not cube or `u_k`).
    pub class_cubes: Vec<Vec<Cube>>,
    /// Scaled weight per point `a | b << n`; [`INFEASIBLE`] if infeasible.
    pub weight: Vec<u32>,
    /// Exact real weight per point (`inf` if infeasible).
    pub real: Vec<f64>,
    /// Whether every weight is a multiple of `1/scale` (up to `1e-9`).
    pub exact: bool,
    /// Largest `|scaled/scale - real|` over feasible points.
    pub max_rounding_error: f64,
}

/// The real weight table of `sbox` for `dir`: `table[a | b << n]`, infinity
/// for infeasible points.
pub fn real_weights(sbox: &Sbox, dir: Direction) -> Vec<f64> {
    let n = sbox.n_in() as usize;
    let size = 1usize << n;
    let mut t = vec![f64::INFINITY; size * size];
    t[0] = 0.0;
    match dir {
        Direction::Differential => {
            for (a, row) in sbox.ddt().iter().enumerate().skip(1) {
                for (b, &c) in row.iter().enumerate() {
                    if c > 0 {
                        t[a | (b << n)] = n as f64 - f64::from(c).log2();
                    }
                }
            }
        }
        Direction::Linear => {
            let half = (size / 2) as f64;
            for (a, row) in sbox.lat().iter().enumerate().skip(1) {
                for (b, &c) in row.iter().enumerate() {
                    if c != 0 {
                        t[a | (b << n)] = -(f64::from(c.abs()) / half).log2();
                    }
                }
            }
        }
    }
    t
}

/// The scale used when none is requested: `1` when every weight is an
/// integer (up to `1e-9`), otherwise `8`.
pub fn default_scale(real: &[f64]) -> u32 {
    let integral = real
        .iter()
        .filter(|w| w.is_finite())
        .all(|w| (w - w.round()).abs() < 1e-9);
    if integral {
        1
    } else {
        8
    }
}

/// Iterate over the points of the cube `(mask, val)` inside the `nbits`-bit
/// space.
fn for_each_point(nbits: usize, mask: u32, val: u32, mut f: impl FnMut(u32) -> bool) {
    let free = !mask & ((1u32 << nbits) - 1);
    let mut sub = free;
    loop {
        if !f(val | sub) {
            return;
        }
        if sub == 0 {
            return;
        }
        sub = (sub - 1) & free;
    }
}

/// Greedy expand-and-irredundant cover of `on` by cubes that contain no
/// point with `off[p]`; points that are neither on nor off are don't-cares.
/// `on` must be disjoint from `off`.
fn minimize_cover(nbits: usize, on: &[u32], off: &[bool]) -> Vec<Cube> {
    let full = (1u32 << nbits) - 1;
    let mut is_on = vec![false; 1 << nbits];
    for &p in on {
        is_on[p as usize] = true;
    }
    let mut covered = vec![0u32; 1 << nbits];
    let mut cubes: Vec<Cube> = Vec::new();
    for &p in on {
        if covered[p as usize] > 0 {
            continue;
        }
        let (mut mask, mut val) = (full, p);
        loop {
            let mut best: Option<(usize, u32)> = None;
            for i in 0..nbits {
                if mask >> i & 1 == 0 {
                    continue;
                }
                // Points added by dropping bit `i`: the cube with bit `i`
                // flipped (same free bits as the current cube).
                let base = val ^ (1 << i);
                let mut valid = true;
                let mut gain = 0u32;
                for_each_point(nbits, mask, base & mask, |q| {
                    let q = q as usize;
                    if off[q] {
                        valid = false;
                        return false;
                    }
                    if is_on[q] && covered[q] == 0 {
                        gain += 1;
                    }
                    true
                });
                if valid && best.is_none_or(|(_, g)| gain > g) {
                    best = Some((i, gain));
                }
            }
            match best {
                Some((i, _)) => {
                    mask &= !(1 << i);
                    val &= !(1 << i);
                }
                None => break,
            }
        }
        for_each_point(nbits, mask, val, |q| {
            covered[q as usize] += 1;
            true
        });
        cubes.push((mask, val));
    }
    // Irredundant pass, smallest cubes first.
    let mut order: Vec<usize> = (0..cubes.len()).collect();
    order.sort_by_key(|&i| (!cubes[i].0).count_ones() & ((1 << nbits) - 1));
    let mut keep = vec![true; cubes.len()];
    for i in order {
        let (mask, val) = cubes[i];
        let mut redundant = true;
        for_each_point(nbits, mask, val, |q| {
            if is_on[q as usize] && covered[q as usize] < 2 {
                redundant = false;
                return false;
            }
            true
        });
        if redundant {
            keep[i] = false;
            for_each_point(nbits, mask, val, |q| {
                covered[q as usize] -= 1;
                true
            });
        }
    }
    cubes
        .into_iter()
        .zip(keep)
        .filter(|(_, k)| *k)
        .map(|(c, _)| c)
        .collect()
}

impl SboxCnf {
    /// Build the encoding of `sbox` (bijective, at most [`MAX_WIDTH`] bits)
    /// for `dir`; `scale = None` selects [`default_scale`].
    pub fn build(sbox: &Sbox, dir: Direction, scale: Option<u32>) -> Result<Self, TrailError> {
        let n = sbox.n_in() as usize;
        if n == 0 || n > MAX_WIDTH || sbox.n_out() as usize != n || !sbox.is_bijective() {
            return Err(TrailError::TooLarge(format!(
                "weighted S-box CNF needs a bijective S-box of width 1..={MAX_WIDTH}"
            )));
        }
        let nbits = 2 * n;
        let real = real_weights(sbox, dir);
        let scale = scale.unwrap_or_else(|| default_scale(&real)).max(1);
        let mut weight = vec![INFEASIBLE; 1 << nbits];
        let mut exact = true;
        let mut max_err = 0.0f64;
        for (p, &w) in real.iter().enumerate() {
            if w.is_finite() {
                let q = (w * f64::from(scale)).round();
                weight[p] = q as u32;
                let err = (q / f64::from(scale) - w).abs();
                max_err = max_err.max(err);
                if err > 1e-9 {
                    exact = false;
                }
            }
        }
        let mut classes: Vec<u32> = weight
            .iter()
            .copied()
            .filter(|&w| w != INFEASIBLE && w > 0)
            .collect();
        classes.sort_unstable();
        classes.dedup();

        // Support: on = infeasible, off = feasible.
        let infeasible: Vec<u32> = (0..1u32 << nbits)
            .filter(|&p| weight[p as usize] == INFEASIBLE)
            .collect();
        let feasible_off: Vec<bool> = weight.iter().map(|&w| w != INFEASIBLE).collect();
        let support = minimize_cover(nbits, &infeasible, &feasible_off);

        // Classes: on = feasible of weight >= c, off = feasible of weight
        // < c (including (0, 0)); infeasible points are don't-cares.
        let mut class_cubes = Vec::with_capacity(classes.len());
        for &c in &classes {
            let on: Vec<u32> = (0..1u32 << nbits)
                .filter(|&p| {
                    let w = weight[p as usize];
                    w != INFEASIBLE && w >= c
                })
                .collect();
            let off: Vec<bool> = weight.iter().map(|&w| w != INFEASIBLE && w < c).collect();
            class_cubes.push(minimize_cover(nbits, &on, &off));
        }
        Ok(SboxCnf {
            width: n,
            direction: dir,
            scale,
            classes,
            support,
            class_cubes,
            weight,
            real,
            exact,
            max_rounding_error: max_err,
        })
    }

    /// Cached [`SboxCnf::build`]: S-boxes with equal tables share one
    /// encoding for the life of the process.
    pub fn cached(
        sbox: &Sbox,
        dir: Direction,
        scale: Option<u32>,
    ) -> Result<Arc<Self>, TrailError> {
        type Key = (Vec<u32>, bool, Option<u32>);
        static CACHE: OnceLock<Mutex<HashMap<Key, Arc<SboxCnf>>>> = OnceLock::new();
        let table: Vec<u32> = (0..1u32 << sbox.n_in()).map(|x| sbox.lookup(x)).collect();
        let key = (table, dir == Direction::Linear, scale);
        let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
        if let Some(h) = cache.lock().unwrap().get(&key) {
            return Ok(h.clone());
        }
        let built = Arc::new(Self::build(sbox, dir, scale)?);
        cache.lock().unwrap().insert(key, built.clone());
        Ok(built)
    }

    /// Scaled weight of the transition `(a, b)`, or `None` if infeasible.
    pub fn scaled_weight(&self, a: u32, b: u32) -> Option<u32> {
        match self.weight[(a | (b << self.width)) as usize] {
            INFEASIBLE => None,
            w => Some(w),
        }
    }

    /// Exact weight of the transition `(a, b)` (`inf` if infeasible).
    pub fn real_weight(&self, a: u32, b: u32) -> f64 {
        self.real[(a | (b << self.width)) as usize]
    }

    /// Smallest positive scaled weight of any transition (`None` if there is
    /// none).
    pub fn min_class(&self) -> Option<u32> {
        self.classes.first().copied()
    }

    /// Smallest scaled weight (possibly 0, if a weight rounds to 0) of any
    /// feasible transition with a nonzero input (`None` if there is none).
    pub fn min_active_weight(&self) -> Option<u32> {
        let mask = (1usize << self.width) - 1;
        self.weight
            .iter()
            .enumerate()
            .filter(|&(p, &w)| p & mask != 0 && w != INFEASIBLE)
            .map(|(_, &w)| w)
            .min()
    }

    /// Number of clauses of one S-box instance: support, class cubes and the
    /// `u_{k+1} -> u_k` chain.
    pub fn clause_count(&self) -> usize {
        self.support.len()
            + self.class_cubes.iter().map(Vec::len).sum::<usize>()
            + self.classes.len().saturating_sub(1)
    }

    /// Number of clauses of the support part alone.
    pub fn support_clause_count(&self) -> usize {
        self.support.len()
    }

    /// Check the cover property of every cube group against the weight
    /// table by enumerating the points of every cube (cost: the total size
    /// of the cubes): support cubes contain exactly infeasible points and
    /// together all of them; class-`k` cubes contain no feasible point of
    /// weight below `c_k` and together all feasible points of weight at
    /// least `c_k`.
    pub fn cover_is_consistent(&self) -> bool {
        let nbits = 2 * self.width;
        let size = 1usize << nbits;
        let mut seen = vec![false; size];
        let mut ok = true;
        for &(mask, val) in &self.support {
            for_each_point(nbits, mask, val, |q| {
                if self.weight[q as usize] != INFEASIBLE {
                    ok = false;
                    return false;
                }
                seen[q as usize] = true;
                true
            });
        }
        if !ok {
            return false;
        }
        if (0..size).any(|p| self.weight[p] == INFEASIBLE && !seen[p]) {
            return false;
        }
        for (k, cubes) in self.class_cubes.iter().enumerate() {
            let c = self.classes[k];
            let mut seen = vec![false; size];
            for &(mask, val) in cubes {
                for_each_point(nbits, mask, val, |q| {
                    let w = self.weight[q as usize];
                    if w != INFEASIBLE && w < c {
                        ok = false;
                        return false;
                    }
                    seen[q as usize] = true;
                    true
                });
            }
            if !ok {
                return false;
            }
            if (0..size).any(|p| {
                let w = self.weight[p];
                w != INFEASIBLE && w >= c && !seen[p]
            }) {
                return false;
            }
        }
        true
    }
}
