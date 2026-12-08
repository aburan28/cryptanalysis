//! Variable-time word-sized μ4 decomposition for public binary-curve work.

use std::collections::BTreeMap;

use super::stages::{DecompositionOracle, InstanceCtx, Params};
use crate::cryptanalysis::fast_mu4::{FastMu4, FastMu4Point};
use crate::cryptanalysis::ic_boundary::{
    BinaryGroup, BinaryInstance, CountedGroup, FactorBase, GroupOps, OracleCounters,
};
use crate::cryptanalysis::koblitz_fast::FastPoint;

/// Word-sized projective arithmetic; inputs are checked at conversion.
pub struct FastMu4SubtractOracle {
    curve: (u32, u64, u64, u64),
    summands: u32,
    base: Vec<FastPoint>,
    minus: Vec<FastMu4Point>,
    prepared: bool,
    targets: u64,
    additions: u64,
    conversions: u64,
    inversions: u64,
}

impl FastMu4SubtractOracle {
    pub fn new(inst: &BinaryInstance, summands: u32) -> Self {
        Self {
            curve: (inst.fast.n, inst.fast.field.irr, inst.fast.a, inst.fast.b),
            summands,
            base: Vec::new(),
            minus: Vec::new(),
            prepared: false,
            targets: 0,
            additions: 0,
            conversions: 0,
            inversions: 0,
        }
    }

    fn matches(&self, group: &BinaryGroup<'_>) -> bool {
        let c = group.0;
        self.curve == (c.n, c.field.irr, c.a, c.b)
    }
}

impl DecompositionOracle<BinaryGroup<'_>> for FastMu4SubtractOracle {
    fn name(&self) -> &str {
        "subtract-mu4-fast"
    }
    fn summands(&self) -> u32 {
        self.summands
    }
    fn describe(&self, _: &Params) -> String {
        "variable-time word-sized μ4 subtraction; conversion and field arithmetic are unpriced"
            .into()
    }
    fn parameters(&self) -> &[(&str, &str)] {
        &[("m", "2 through 4")]
    }
    fn prepare(
        &mut self,
        ctx: &InstanceCtx<BinaryGroup<'_>>,
        fb: &FactorBase<FastPoint>,
        params: &Params,
        _: &mut GroupOps,
    ) -> Result<(), String> {
        self.prepared = false;
        self.base.clear();
        self.minus.clear();
        for key in params.0.keys() {
            if key != "m" {
                return Err(format!("subtract-mu4-fast does not accept `{key}`"));
            }
        }
        if !(2..=4).contains(&self.summands)
            || params.u64_or("m", self.summands as u64)? != self.summands as u64
        {
            return Err("subtract-mu4-fast requires its configured m in 2..=4".into());
        }
        if !self.matches(ctx.group) {
            return Err("subtract-mu4-fast curve does not match context".into());
        }
        let model = FastMu4::new(ctx.group.0).ok_or("invalid or unsupported binary curve")?;
        for &p in &fb.points {
            self.minus
                .push(model.negate(model.from_affine(p).ok_or("invalid factor-base point")?));
        }
        self.base.clone_from(&fb.points);
        self.targets = 0;
        self.additions = 0;
        self.conversions = 0;
        self.inversions = 0;
        self.prepared = true;
        Ok(())
    }
    fn setup_native(&self) -> BTreeMap<String, u64> {
        BTreeMap::from([("mu4_base_conversions".into(), self.minus.len() as u64)])
    }
    fn relation_counters(&self) -> BTreeMap<String, u64> {
        BTreeMap::from([
            ("mu4_target_conversions".into(), self.targets),
            ("mu4_projective_additions".into(), self.additions),
            ("mu4_affine_conversions".into(), self.conversions),
            ("mu4_affine_inversions".into(), self.inversions),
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
            self.prepared && self.matches(ctx.group) && self.base == fb.points,
            "subtract-mu4-fast must be prepared for this curve and factor base"
        );
        let model = FastMu4::new(ctx.group.0).expect("prepared curve");
        let target = model
            .from_affine(target)
            .expect("target must be on the prepared curve");
        self.targets += 1;
        fn walk(
            model: &FastMu4<'_>,
            minus: &[FastMu4Point],
            group: &BinaryGroup<'_>,
            fb: &FactorBase<FastPoint>,
            point: FastMu4Point,
            left: u32,
            ops: &mut GroupOps,
            counters: &mut OracleCounters,
            stats: &mut [u64; 3],
        ) -> Option<Vec<usize>> {
            if left == 1 {
                let affine = model.to_affine(point);
                stats[1] += 1;
                if !affine.infinity {
                    stats[2] += 1;
                }
                counters.lookups += 1;
                return fb.index_of_key(group.key(&affine)).map(|j| vec![j]);
            }
            for (i, &neg) in minus.iter().enumerate() {
                let residual = model.add(point, neg);
                stats[0] += 1;
                ops.adds += 1;
                if let Some(mut tail) = walk(
                    model,
                    minus,
                    group,
                    fb,
                    residual,
                    left - 1,
                    ops,
                    counters,
                    stats,
                ) {
                    tail.insert(0, i);
                    return Some(tail);
                }
            }
            None
        }
        let mut stats = [0; 3];
        let result = walk(
            &model,
            &self.minus,
            ctx.group,
            fb,
            target,
            self.summands,
            ops,
            counters,
            &mut stats,
        );
        self.additions += stats[0];
        self.conversions += stats[1];
        self.inversions += stats[2];
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ic_boundary::{koblitz_instance, random_binary_instance};
    use crate::cryptanalysis::ic_framework::mu4_subtract::Mu4SubtractOracle;
    use crate::cryptanalysis::ic_framework::plugins::BinarySubspaceBase;
    use crate::cryptanalysis::ic_framework::stages::FactorBaseBuilder;

    #[test]
    fn fast_mu4_oracle_matches_checked_reference() {
        for inst in [
            koblitz_instance(0, 7).unwrap(),
            koblitz_instance(1, 7).unwrap(),
            random_binary_instance(7, 42, 64).unwrap(),
        ] {
            let group = BinaryGroup(&inst.fast);
            let ctx = InstanceCtx {
                group: &group,
                generator: inst.generator,
                target: inst.generator,
                r: inst.r,
                cofactor: inst.cofactor,
                group_order: inst.group_order,
                name: inst.name.clone(),
                field_degree: Some(inst.n),
            };
            let mut params = Params::default();
            params.set("dimension", "1");
            let base = BinarySubspaceBase { instance: &inst }
                .build(&ctx, &params, &mut GroupOps::default())
                .unwrap();
            let mut points = vec![FastPoint::INFINITY];
            for x in 0..128 {
                for y in 0..128 {
                    let p = FastPoint::affine(x, y);
                    if inst.fast.is_on_curve(p) {
                        points.push(p);
                    }
                }
            }
            for m in 2..=4 {
                let mut reference = Mu4SubtractOracle::with_summands(&inst, m);
                let mut fast = FastMu4SubtractOracle::new(&inst, m);
                reference
                    .prepare(&ctx, &base, &Params::default(), &mut GroupOps::default())
                    .unwrap();
                fast.prepare(&ctx, &base, &Params::default(), &mut GroupOps::default())
                    .unwrap();
                for &p in &points {
                    let want = reference.decompose(
                        &ctx,
                        &base,
                        &mut GroupOps::default(),
                        &mut OracleCounters::default(),
                        p,
                    );
                    let got = fast.decompose(
                        &ctx,
                        &base,
                        &mut GroupOps::default(),
                        &mut OracleCounters::default(),
                        p,
                    );
                    assert_eq!(got, want, "curve={} m={m} p={p:?}", inst.name);
                }
            }
        }
    }
}
