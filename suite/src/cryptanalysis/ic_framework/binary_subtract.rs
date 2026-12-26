//! Production two-point subtraction on the native binary backend.
//!
//! Reuses the factor base's indexes and FastCurve's batch/lazy kernels.
//! Scalar first-witness order is preserved; every computed batch lane is
//! charged even if an earlier lane supplies the witness. No pair table.

use std::collections::BTreeMap;

use super::stages::{DecompositionOracle, InstanceCtx, Params};
use crate::cryptanalysis::ic_boundary::{
    BinaryGroup, CountedGroup, FactorBase, GroupOps, OracleCounters,
};
use crate::cryptanalysis::koblitz_fast::{BatchScratch, FastPoint};

/// A reusable native oracle. Call `prepare` for each factor base/run.
pub struct BinarySubtractOracle {
    minus: Vec<FastPoint>,
    /// Structure-of-arrays copies of [`Self::minus`], built once in
    /// `prepare`, for the vectorised SIMD extraction path.
    minus_x: Vec<u64>,
    minus_y: Vec<u64>,
    /// Whether every prepared addend is affine, verified once in
    /// `prepare`; the SIMD extraction path drops its per-point infinity
    /// test only when this holds.
    soa: bool,
    sums: Vec<FastPoint>,
    /// Increment 16: the SoA path's block abscissae as a contiguous
    /// `u64` vector — the probe scans it directly instead of scanning
    /// constructed `FastPoint`s.
    sums_x: Vec<u64>,
    slopes: Vec<u64>,
    scratch: BatchScratch,
    block: usize,
    lazy: bool,
    prepared: bool,
    blocks: u64,
    lanes: u64,
    x_tests: u64,
    completed: u64,
    point_tests: u64,
    /// `max(factor-base abscissa) + 1`, computed in `prepare` from the base's
    /// `x_index` (the same map the per-point membership probe uses). A sum
    /// abscissa at or above this is a guaranteed miss, so the probe is skipped.
    abscissa_bound: u64,
    /// Increment 33: out-of-bound mask of the current block — bit `i` set
    /// ⟺ lane `i`'s sum abscissa is at or above `abscissa_bound` (a
    /// guaranteed miss).  Filled by the vectorised kernel path; the probe
    /// scan skips the out-of-bound lanes in bulk instead of comparing one
    /// per lane.  Padding lanes' bits are forced set by the producer.
    bound_mask: Vec<u64>,
    /// Increment 36: the vectorised path's sum abscissae, contiguous —
    /// it never produces an infinity sum (degenerate blocks fall back to
    /// `sums`), so the bulk scan reads the x's straight from here.
    sums_x: Vec<u64>,
}

impl Default for BinarySubtractOracle {
    fn default() -> Self {
        Self::new()
    }
}

impl BinarySubtractOracle {
    pub fn new() -> Self {
        Self {
            minus: Vec::new(),
            minus_x: Vec::new(),
            minus_y: Vec::new(),
            soa: false,
            sums: Vec::new(),
            sums_x: Vec::new(),
            slopes: Vec::new(),
            scratch: BatchScratch::default(),
            block: 32,
            lazy: true,
            prepared: false,
            blocks: 0,
            lanes: 0,
            x_tests: 0,
            completed: 0,
            point_tests: 0,
            abscissa_bound: u64::MAX,
            bound_mask: Vec::new(),
            sums_x: Vec::new(),
        }
    }
}

impl DecompositionOracle<BinaryGroup<'_>> for BinarySubtractOracle {
    fn name(&self) -> &str {
        "subtract-binary-batch"
    }
    fn summands(&self) -> u32 {
        2
    }
    fn describe(&self, _params: &Params) -> String {
        format!("native binary target subtraction, block={}, lazy={}, full-point witness confirmation; no pair table",self.block,self.lazy)
    }
    fn parameters(&self) -> &[(&str, &str)] {
        &[
            ("m", "exactly 2"),
            (
                "block",
                "1..4096, default 128; all computed lanes are charged. Larger \
                 blocks amortize the per-block batch inversion over more points \
                 (faster) but coarsen early termination (higher S); 32 is the \
                 finest, lowest-S arm.",
            ),
            (
                "lazy",
                "0 or 1, default 1; finish ordinates only after an abscissa hit",
            ),
        ]
    }
    fn prepare(
        &mut self,
        ctx: &InstanceCtx<BinaryGroup<'_>>,
        fb: &FactorBase<FastPoint>,
        params: &Params,
        _ops: &mut GroupOps,
    ) -> Result<(), String> {
        // Failed preparation must not leave a previously prepared run usable.
        self.prepared = false;
        for key in params.0.keys() {
            if !matches!(key.as_str(), "m" | "block" | "lazy") {
                return Err(format!("subtract-binary-batch does not accept `{key}`"));
            }
        }
        if params.u64_or("m", 2)? != 2 {
            return Err("subtract-binary-batch requires m=2".into());
        }
        // Increment 8: block 32 -> 128. The batch inversion is one chain
        // inversion per block regardless of block size (Montgomery over the
        // 8 SIMD lane products), so a larger block amortizes that inversion
        // over more points: measured -24% instructions at degree 23
        // (558M -> 426M). The cost is coarser early termination — the hit
        // block processes more points and all computed lanes are charged, so
        // S rises ~1.4% (1.082e3 -> 1.097e3). This loop targets wall time,
        // so the larger default is the faster choice; pass `block=32` (or a
        // smaller value) to trade back to the lower-S, finer-termination arm.
        // Increment 10: block 128 -> 256, the same amortization direction,
        // measured at the inc9 HEAD (guaranteed-miss skip in place): -5.0%
        // instructions at degree 23 (359.4M -> 341.5M, 3 interleaved pairs,
        // deterministic), S +2.0% (1.097e3 -> 1.119e3), `verified=true` in
        // both arms. At degree 13 (the default degree) the instruction count
        // is identical within noise and S is unchanged. 512 measured -6.4%
        // but S +5.8%, and 1024 regressed to -4.5% at S +14.3% — 256 is
        // where the marginal S cost steepens. Pass `block=128` (or smaller)
        // for the lower-S, finer-termination arm.
        // Increment 32: block 256 -> 384, a re-measurement of the 512
        // rejection at the current head (the increment-18 Euclidean inverse
        // made each block's one inversion dearer, so the amortization is
        // worth more): degree 23 -6.16M instructions (-3.15%, 3 interleaved
        // pairs, spread <1K), degree 13 neutral (its base is one block),
        // S +1.73% (1118.8 -> 1138.2), `verified=true` and the recovered log
        // identical in both arms (the first-hit lane is unchanged — block
        // size only moves the charged lanes past it). 512 measured -3.80%
        // but S +3.79% — from 384 its marginal S cost (3.3 per instruction
        // percent) steepens again, so 384 is the balance point: -3.17% for
        // +1.73%, inside the band increments 8/10 accepted.
        let block = params.u64_or("block", 384)?;
        if !(1..=4096).contains(&block) {
            return Err("subtract-binary-batch block must be in 1..4096".into());
        }
        let lazy = match params.get("lazy").unwrap_or("1") {
            "0" => false,
            "1" => true,
            _ => return Err("subtract-binary-batch lazy must be 0 or 1".into()),
        };
        self.block = block as usize;
        self.lazy = lazy;
        self.minus.clear();
        self.minus
            .extend(fb.points.iter().map(|&p| ctx.group.neg(p)));
        // Increment 11: structure-of-arrays copies of the prepared negation
        // block for the vectorised SIMD extraction, plus the one-time check
        // that lets that path drop the per-point infinity test (negations
        // of affine points are affine; the flag guards rebuilt bases).
        self.minus_x.clear();
        self.minus_x.extend(self.minus.iter().map(|p| p.x));
        self.minus_y.clear();
        self.minus_y.extend(self.minus.iter().map(|p| p.y));
        self.soa = self.minus.iter().all(|p| !p.infinity);
        self.sums.clear();
        self.slopes.clear();
        self.bound_mask.clear();
        self.sums_x.clear();
        // Capacity, not contents, is reusable across targets. First-use kernel
        // scratch growth still occurs inside the charged decomposition phase.
        self.sums.reserve(self.block.min(fb.points.len()));
        self.sums_x.reserve(self.block.min(fb.points.len()));
        self.slopes.reserve(self.block.min(fb.points.len()));
        self.sums_x.reserve(self.block.min(fb.points.len()));
        self.blocks = 0;
        self.lanes = 0;
        self.x_tests = 0;
        self.completed = 0;
        self.point_tests = 0;
        // Increment 9: abscissa bound from the base's x_index — the same map
        // the per-point membership probe uses — so it is the source of truth
        // even when a caller rebuilds the base (the test harness's `replace`
        // updates x_index but not the derived abscissa_list). Computed once
        // here so the per-point skip in `decompose` is a cheap unsigned compare.
        self.abscissa_bound = fb
            .x_index
            .keys()
            .max()
            .map_or(u64::MAX, |&x| x.saturating_add(1));
        self.prepared = true;
        Ok(())
    }
    fn setup_native(&self) -> BTreeMap<String, u64> {
        BTreeMap::from([("negative_points_prepared".into(), self.minus.len() as u64)])
    }
    fn setup_work_native(&self) -> BTreeMap<String, u64> {
        BTreeMap::from([
            ("index_point_negations".into(), self.minus.len() as u64),
            ("counted:table_insert_attempts".into(), 1),
        ])
    }
    fn relation_counters(&self) -> BTreeMap<String, u64> {
        BTreeMap::from([
            ("binary_subtract_blocks".into(), self.blocks),
            ("binary_subtract_lanes".into(), self.lanes),
            ("binary_subtract_x_tests".into(), self.x_tests),
            ("binary_subtract_ordinates_completed".into(), self.completed),
            ("binary_subtract_point_tests".into(), self.point_tests),
        ])
    }
    fn decompose(
        &mut self,
        ctx: &InstanceCtx<BinaryGroup<'_>>,
        fb: &FactorBase<FastPoint>,
        ops: &mut GroupOps,
        counters: &mut OracleCounters,
        target: FastPoint,
    ) -> Option<Vec<usize>> {
        assert!(
            self.prepared,
            "subtract-binary-batch requires successful prepare"
        );
        assert_eq!(
            self.minus.len(),
            fb.points.len(),
            "prepare must bind the current base"
        );
        let curve = ctx.group.0;
        // Increment 9: skip the per-point membership probe for sum abscissae
        // at or above the base's maximum abscissa + 1 (a guaranteed miss). The
        // prefix-subspace base keeps every abscissa below 2^dimension, so nearly
        // every probe here is a miss and the cheap unsigned compare replaces the
        // fasthash+probe for almost all of them. The bound is computed in
        // `prepare` from x_index (the probe's source of truth).
        let abscissa_bound = self.abscissa_bound;
        for from in (0..self.minus.len()).step_by(self.block) {
            let to = (from + self.block).min(self.minus.len());
            self.sums.clear();
            self.slopes.clear();
            self.sums_x.clear();
            // Increment 33: the vectorised path also fills the out-of-bound
            // mask (bit `i` ⟺ the sum abscissa is at or above the bound, a
            // guaranteed miss), so the probe scan skips those lanes in bulk
            // instead of one compare per lane.  A degenerate block falls
            // back to the full path and the per-lane loop.
            let mut simd = false;
            if self.lazy && self.soa {
                // Increment 11: vectorised extraction from the prepared
                // structure-of-arrays copies.  A degenerate block (a sum
                // abscissa equal to the target's) falls back to the full
                // path, which completes degenerate sums one by one.
                if curve.add_many_lazy_soa(
                    target,
                    &self.minus_x[from..to],
                    &self.minus_y[from..to],
                    &mut self.sums_x,
                    &mut self.slopes,
                    &mut self.scratch,
                    abscissa_bound,
                    &mut self.bound_mask,
                ) {
                    simd = true;
                } else {
                    curve.add_many_lazy(
                        target,
                        &self.minus[from..to],
                        &mut self.sums,
                        &mut self.slopes,
                        &mut self.scratch,
                    );
                }
            } else if self.lazy {
                curve.add_many_lazy(
                    target,
                    &self.minus[from..to],
                    &mut self.sums,
                    &mut self.slopes,
                    &mut self.scratch,
                );
            } else {
                curve.add_many(
                    target,
                    &self.minus[from..to],
                    &mut self.sums,
                    &mut self.scratch,
                );
            }
            ops.adds += (to - from) as u64;
            self.blocks += 1;
            self.lanes += (to - from) as u64;
            if simd {
                // Every lane of this block is affine (degenerate blocks fell
                // back), so every lane is x-tested: the counters charge them
                // in bulk, and only lanes whose mask bit is clear are probed.
                // Bit order is lane order, so the first hit is the per-lane
                // loop's first hit.
                let n = to - from;
                self.x_tests += n as u64;
                counters.lookups += n as u64;
                for (wi, &wv) in self.bound_mask.iter().enumerate() {
                    let mut bits = !wv;
                    while bits != 0 {
                        let bit = bits.trailing_zeros() as usize;
                        bits &= bits - 1;
                        let offset = wi * 64 + bit;
                        // Increment 36: the vectorised path's sums are
                        // bare abscissae; the lazy completion needs the
                        // point shape, which is one affine construction.
                        let x = self.sums_x[offset];
                        if !fb.x_index.contains_key(&x) {
                            continue;
                        }
                        let sum = crate::cryptanalysis::koblitz_fast::FastPoint::affine(x, 0);
                        let slope = self.slopes[offset];
                        if slope != crate::cryptanalysis::koblitz_fast::FastCurve::LAZY_DONE {
                            self.completed += 1;
                        }
                        let full = curve.finish_lazy(target, sum, slope);
                        self.point_tests += 1;
                        counters.lookups += 1;
                        if let Some(j) = fb.index_of_key(ctx.group.key(&full)) {
                            // The per-lane loop's accounting stops at the
                            // hit: lanes past it in this block were computed
                            // by the kernel but never tested, so the bulk
                            // charge gives back exactly those.
                            let past = (n - offset - 1) as u64;
                            self.x_tests -= past;
                            counters.lookups -= past;
                            return Some(vec![from + offset, j]);
                        }
                    }
                }
            } else {
                for (offset, &sum) in self.sums.iter().enumerate() {
                    let full = if self.lazy && !sum.infinity {
                        self.x_tests += 1;
                        counters.lookups += 1;
                        if sum.x >= abscissa_bound || !fb.x_index.contains_key(&sum.x) {
                            continue;
                        }
                        let slope = self.slopes[offset];
                        if slope != crate::cryptanalysis::koblitz_fast::FastCurve::LAZY_DONE {
                            self.completed += 1;
                        }
                        curve.finish_lazy(target, sum, slope)
                    } else {
                        sum
                    };
                    self.point_tests += 1;
                    counters.lookups += 1;
                    if let Some(j) = fb.index_of_key(ctx.group.key(&full)) {
                        return Some(vec![from + offset, j]);
                    }
                }
            }
        }
        None
    }
}

#[cfg(test)]
#[path = "binary_subtract_tests.rs"]
mod production_controls;
