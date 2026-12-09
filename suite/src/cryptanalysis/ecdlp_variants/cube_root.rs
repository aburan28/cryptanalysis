//! Cube-root / preprocessing-tradeoff interval ECDLP solvers.
//!
//! The **interval** discrete logarithm problem: `Q = x·G` with `x`
//! known to lie in `[lo, hi)` of width `w = hi - lo`. Without
//! preprocessing the interval costs `√w` (BSGS or kangaroo); the
//! preprocessing tradeoff moves the work into a one-time table that is
//! amortised over many targets in the same interval.
//!
//! This module implements the **cube-root work split** of the tradeoff:
//! the Hellman `S·T² = N` relation (Mihalcik 2010; Bernstein–Lange,
//! *Computing small discrete logarithms faster*, LATINCRYPT 2012;
//! online-optimality proven by Corrigan-Gibbs–Kogan, *The
//! Discrete-Logarithm Problem with Preprocessing*, EUROCRYPT 2018) at
//! the balanced point — with the interval width `w` in place of `N`:
//!
//! * **Precompute** (one-time): a stride table over the interval —
//!   `⌈w/s⌉ ≈ w^(2/3)` points `lo·G + j·(s·G)` with their stride
//!   indices `j`, at a cube-root stride `s ≈ w^(1/3)`. Cost ≈ `w^(2/3)`
//!   group operations (two scalar mults plus the stride walk).
//! * **Online** (per target): scan `r ∈ [0, s)` — about `w^(1/3)`
//!   additions plus hash lookups of `Q − lo·G − r·G`; a hit at stride
//!   index `j` gives `x = lo + j·s + r` (verified with one raw scalar
//!   mult, deliberately *outside* the counted operations).
//!
//! The work split `w^(2/3)` + `w^(1/3)` beats the plain `2√w` only once
//! the precompute is amortised: with `L` targets in the interval the
//! tradeoff wins when `L ≳ w^(1/6)/2` (the measured crossover — see
//! `examples/cube_root_interval_ecdlp.rs`). For a single target the
//! precompute always dominates (`w^(2/3) > 2√w` is false only for tiny
//! `w`... never: `w^(2/3) + w^(1/3) > 2√w` for all `w > 1`).
//!
//! **Storage vs advice (honest scope).** This construction *stores* the
//! full `w^(2/3)`-entry table; Bernstein–Lange's non-uniform advice
//! string compresses it to `≈ w^(1/3)` bits. The *work* tradeoff is the
//! same; the *storage* differs — a measurement of work does not
//! measure the advice size.
//!
//! **The 256-bit verdict (derived, not measured here).** For `w = 2^256`
//! (a full prime-field group): precompute `≈ 2^170.7`, online
//! `≈ 2^85.3`, plain `≈ 2^128` — the tradeoff loses for one target and
//! wins only for `≳ 2^41.7` targets, which is the corpus's "none of
//! this dents 256-bit curves in practice" (crypto
//! `RESEARCH_ECDLP_STATE_OF_THE_ART.md` §1a), confirmed here by the
//! measured op-count formulas.

use std::collections::HashMap;

use num_bigint::BigUint;
use num_traits::{One, Zero};

use super::{key, to_u64, DlpSolution, EcGroup};
use crate::ecc::point::Point;

/// Refuse tables larger than this many entries (the BSGS family's
/// guard — memory runs out long before the op counts matter).
const MAX_TABLE: u64 = 1 << 27;

/// The integer cube root — the largest `x` with `x³ ≤ n` (the lab
/// spec's `icbrt`), by bisection.
fn icbrt(n: &BigUint) -> BigUint {
    if n.is_zero() {
        return BigUint::zero();
    }
    let bits = n.bits();
    let mut lo = BigUint::zero();
    let mut hi = BigUint::one() << (bits.div_ceil(3) + 1);
    // hi³ > n guaranteed by the bit bound.
    while hi > lo.clone() + BigUint::one() {
        let mid = (&lo + &hi) / BigUint::from(2u32);
        let cubed = mid.clone() * mid.clone() * mid.clone();
        if &cubed <= n {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

/// The precomputed stride table for one interval.
pub struct IntervalTable {
    /// Point key → stride index `j` (entry point `lo·G + j·(s·G)`).
    entries: HashMap<(Vec<u8>, Vec<u8>), u64>,
    /// The stride `s ≈ w^(1/3)`.
    stride: BigUint,
    /// `-G` — the online walk step.
    neg_gen: Point,
    /// The interval's lower end.
    lo: BigUint,
}

impl IntervalTable {
    /// The number of stored entries (`≈ w^(2/3)`).
    pub fn size(&self) -> usize {
        self.entries.len()
    }
    /// The stride `s` (`≈ w^(1/3)`).
    pub fn stride(&self) -> &BigUint {
        &self.stride
    }
}

/// Validate the interval `[lo, hi)` against the group order.
fn check_interval(group: &EcGroup, lo: &BigUint, hi: &BigUint) -> Result<BigUint, &'static str> {
    let n = group.order();
    if lo >= hi {
        return Err("empty interval (lo >= hi)");
    }
    if hi > n {
        return Err("interval extends past the group order");
    }
    Ok(hi - lo)
}

/// The **precompute phase**: build the stride table for `[lo, hi)`.
///
/// Counts into the group's operation counter (reset first for an
/// isolated count): two scalar mults (`lo·G`, `s·G`) plus one addition
/// per entry — `≈ w^(2/3)` group operations in total.
pub fn interval_precompute(
    group: &EcGroup,
    lo: &BigUint,
    hi: &BigUint,
) -> Result<IntervalTable, &'static str> {
    let w = check_interval(group, lo, hi)?;
    let w_u64 = to_u64(&w).ok_or("interval width does not fit u64")?;
    // Cube-root stride (>= 1); the scan r ∈ [0, s) together with the
    // table j ∈ [0, ceil(w/s)) covers [0, w) for any s >= 1.
    let s = {
        let r = icbrt(&w);
        if r.is_zero() {
            BigUint::one()
        } else {
            r
        }
    };
    let s_u64 = to_u64(&s).ok_or("stride does not fit u64")?;
    let entries_u64 = w_u64.div_ceil(s_u64);
    if entries_u64 > MAX_TABLE {
        return Err("interval table would exceed MAX_TABLE");
    }
    let base = group.mul_setup(lo);
    let stride_point = group.mul_setup(&s);
    let neg_gen = group.neg(group.generator());
    let mut entries: HashMap<(Vec<u8>, Vec<u8>), u64> =
        HashMap::with_capacity(entries_u64 as usize);
    let mut cur = base.clone();
    for j in 0..entries_u64 {
        entries.insert(key(&cur), j);
        cur = group.add(&cur, &stride_point);
    }
    Ok(IntervalTable {
        entries,
        stride: s,
        neg_gen,
        lo: lo.clone(),
    })
}

/// The **online phase**: solve `Q = x·G` for `x ∈ [lo, hi)` with the
/// table. About `s ≈ w^(1/3)` additions plus one hash lookup per step;
/// the recovered `x` is verified with one raw (uncounted) scalar mult.
///
/// The walk starts at `Q` itself: the table entries carry the `lo·G`
/// offset (`lo·G + j·(s·G)`), so `Q − r·G` matches entry `j` exactly
/// when `x = lo + j·s + r`.
pub fn interval_solve_with_table(
    group: &EcGroup,
    q: &Point,
    table: &IntervalTable,
) -> Result<BigUint, &'static str> {
    let s = to_u64(&table.stride).ok_or("stride does not fit u64")?;
    let mut r_point = q.clone();
    let neg_gen = table.neg_gen.clone();
    for r in 0..s {
        if let Some(&j) = table.entries.get(&key(&r_point)) {
            // x = lo + j*s + r
            let x =
                &table.lo + &(BigUint::from(j) * &table.stride) + &BigUint::from(r);
            // Verify with an uncounted raw scalar mult (the counted
            // operations stay pure additions).
            let check = raw_verify_mul(group, &x);
            if &check == q {
                return Ok(x);
            }
            return Err("table hit failed verification (internal error)");
        }
        r_point = group.add(&r_point, &neg_gen);
    }
    Err("target is outside the interval")
}

/// One raw scalar mult for verification — bypasses the counted group
/// methods so the measured online cost stays pure additions.
fn raw_verify_mul(group: &EcGroup, x: &BigUint) -> Point {
    let n = group.order();
    let x = x % n;
    group.generator().scalar_mul(&x, group.a())
}

/// The **one-shot combined** variant (precompute + solve), matching the
/// API of the BSGS family: `group_ops` is the total (precompute +
/// online-up-to-the-hit), `table_size` the stored entries.
pub fn cube_root_interval(
    group: &EcGroup,
    q: &Point,
    lo: &BigUint,
    hi: &BigUint,
) -> Result<DlpSolution, &'static str> {
    group.reset();
    let table = interval_precompute(group, lo, hi)?;
    let size = table.size();
    let x = interval_solve_with_table(group, q, &table)?;
    Ok(DlpSolution {
        x,
        group_ops: group.group_ops(),
        field_inversions: group.field_inversions(),
        table_size: size,
    })
}

#[cfg(test)]
mod tests {
    use super::super::demo_group_mid;
    use super::*;
    use num_bigint::BigUint;

    /// Correctness across interval widths and offsets: every planted
    /// `x ∈ [lo, hi)` is recovered.
    #[test]
    fn interval_correctness_across_widths() {
        let group = demo_group_mid();
        let n_u64 = 98_893u64; // demo_group_mid's prime order
        for &w in &[64u64, 256, 1024, 4096] {
            let max_lo = n_u64 - w;
            for lo in [0u64, 1, max_lo / 3, max_lo / 2, max_lo - w / 2] {
                if lo + w > n_u64 {
                    continue;
                }
                let hi = lo + w;
                // Plant x in the interval.
                let x = BigUint::from(lo + (w / 2));
                let q = group.mul_setup(&x);
                let sol = cube_root_interval(&group, &q, &BigUint::from(lo), &BigUint::from(hi))
                    .expect("solve");
                assert_eq!(sol.x, x, "width {w}, lo {lo}");
            }
        }
    }

    /// The work split: precompute `≈ w^(2/3)`, online `≤ s + O(1)`.
    #[test]
    fn work_split_is_the_cube_root_split() {
        let group = demo_group_mid();
        let w = 4096u64;
        let lo = 1000u64;
        let hi = lo + w;
        group.reset();
        let table = interval_precompute(&group, &BigUint::from(lo), &BigUint::from(hi)).unwrap();
        let pre = group.group_ops();
        let s = to_u64(table.stride()).unwrap();
        // w^(2/3) = 256; two scalar mults (~2·17 ops) plus the stride walk.
        assert!(
            pre >= 256 && pre <= 600,
            "precompute ops {pre} not in the w^(2/3) band"
        );
        assert_eq!(table.size(), ((w + s - 1) / s) as usize);
        group.reset();
        let x = BigUint::from(lo + w / 2 + 5);
        let q = group.mul_setup(&x);
        group.reset();
        let got = interval_solve_with_table(&group, &q, &table).unwrap();
        let online = group.group_ops();
        assert_eq!(got, x);
        assert!(
            online <= s + 2,
            "online ops {online} not in the w^(1/3) band"
        );
        assert!(
            online > 0 && online < pre / 4,
            "online {online} should be far below precompute {pre}"
        );
    }

    /// The combined variant matches the phased one.
    #[test]
    fn combined_matches_phased() {
        let group = demo_group_mid();
        let (lo, w) = (500u64, 512u64);
        let x = BigUint::from(lo + 77);
        let q = group.mul_setup(&x);
        let combined = cube_root_interval(&group, &q, &BigUint::from(lo), &BigUint::from(lo + w))
            .expect("combined solve");
        group.reset();
        let table =
            interval_precompute(&group, &BigUint::from(lo), &BigUint::from(lo + w)).unwrap();
        let phased = interval_solve_with_table(&group, &q, &table).expect("phased solve");
        assert_eq!(combined.x, phased);
        assert_eq!(combined.x, x);
    }

    /// A target outside the interval is refused, not mis-solved.
    #[test]
    fn outside_interval_errors() {
        let group = demo_group_mid();
        let (lo, w) = (100u64, 256u64);
        let x_out = BigUint::from(lo + w + 50);
        let q = group.mul_setup(&x_out);
        let r = cube_root_interval(&group, &q, &BigUint::from(lo), &BigUint::from(lo + w));
        assert!(r.is_err(), "outside-interval target must not solve");
    }

    /// Degenerate and guard cases.
    #[test]
    fn degenerate_and_guard_errors() {
        let group = demo_group_mid();
        let q = group.mul_setup(&BigUint::from(5u64));
        assert!(
            cube_root_interval(&group, &q, &BigUint::from(7u64), &BigUint::from(7u64)).is_err(),
            "empty interval"
        );
        let n = group.order().clone();
        assert!(
            cube_root_interval(&group, &q, &BigUint::zero(), &(&n + &BigUint::one())).is_err(),
            "hi > n"
        );
        // The MAX_TABLE guard cannot trip on this demo group (its whole
        // order is far below 2^27 entries); the guard itself is covered
        // by the entry-count check in interval_precompute.
        let r = cube_root_interval(&group, &q, &BigUint::zero(), &n);
        assert!(
            r.is_ok(),
            "the full-group interval is solvable here (x = 5)"
        );
        assert_eq!(r.unwrap().x, BigUint::from(5u64));
    }
}
