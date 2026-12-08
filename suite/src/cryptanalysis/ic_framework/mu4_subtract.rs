//! Checked, variable-time μ4 two- to four-summand decomposition for binary curves.
//!
//! This reference adapter performs affine conversion for each lookup. Its
//! operation counts are incomplete and must not be used as a speed estimate.

use std::collections::BTreeMap;

use num_bigint::BigUint;

use super::stages::{DecompositionOracle, InstanceCtx, Params};
use crate::binary_ecc::{
    curve::{BinaryCurve, BinaryPoint},
    f2m::F2mElement,
    mu4::{Mu4Point, TwistedMu4},
};
use crate::cryptanalysis::ic_boundary::{
    BinaryGroup, BinaryInstance, CountedGroup, FactorBase, GroupOps, OracleCounters,
};
use crate::cryptanalysis::koblitz_fast::FastPoint;

/// Factor-base negatives are held in projective coordinates between queries.
pub struct Mu4SubtractOracle {
    curve: BinaryCurve,
    field: u64,
    summands: u32,
    base: Vec<FastPoint>,
    minus: Vec<Mu4Point>,
    prepared: bool,
    targets: u64,
    additions: u64,
    conversions: u64,
    inversions: u64,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ic_boundary::{koblitz_instance, random_binary_instance};
    use crate::cryptanalysis::ic_framework::plugins::{BinarySubspaceBase, SubtractOracle};
    use crate::cryptanalysis::ic_framework::stages::FactorBaseBuilder;

    #[test]
    fn mu4_matches_scalar_subtraction_and_rejects_stale_preparation() {
        let instances = [
            koblitz_instance(0, 7).unwrap(),
            koblitz_instance(1, 7).unwrap(),
            random_binary_instance(7, 42, 64).unwrap(),
        ];
        for inst in instances {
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
            let mut base_params = Params::default();
            base_params.set("dimension", "3");
            let base = BinarySubspaceBase { instance: &inst }
                .build(&ctx, &base_params, &mut GroupOps::default())
                .unwrap();
            let mut oracle = Mu4SubtractOracle::new(&inst);
            oracle
                .prepare(&ctx, &base, &Params::default(), &mut GroupOps::default())
                .unwrap();
            let mut targets = vec![FastPoint::INFINITY];
            for x in 0..128 {
                for y in 0..128 {
                    let point = FastPoint::affine(x, y);
                    if inst.fast.is_on_curve(point) {
                        targets.push(point);
                    }
                }
            }
            assert!(targets.iter().any(|p| !p.infinity && p.x == 0));
            for target in targets {
                let got = oracle.decompose(
                    &ctx,
                    &base,
                    &mut GroupOps::default(),
                    &mut OracleCounters::default(),
                    target,
                );
                let want = SubtractOracle.decompose(
                    &ctx,
                    &base,
                    &mut GroupOps::default(),
                    &mut OracleCounters::default(),
                    target,
                );
                assert_eq!(got, want, "curve={}, target={target:?}", inst.name);
            }
            let mut invalid = Params::default();
            invalid.set("m", "3");
            assert!(oracle
                .prepare(&ctx, &base, &invalid, &mut GroupOps::default())
                .is_err());
            assert!(!oracle.prepared);
            let other = koblitz_instance(if inst.a == 0 { 1 } else { 0 }, 7).unwrap();
            let mut wrong = Mu4SubtractOracle::new(&other);
            assert!(wrong
                .prepare(&ctx, &base, &Params::default(), &mut GroupOps::default())
                .is_err());
        }
    }

    #[test]
    fn mu4_higher_arity_matches_exhaustive_small_curve_sums() {
        use std::collections::HashSet;
        let inst = koblitz_instance(1, 7).unwrap();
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
        let mut targets = vec![FastPoint::INFINITY];
        for x in 0..128 {
            for y in 0..128 {
                let p = FastPoint::affine(x, y);
                if inst.fast.is_on_curve(p) {
                    targets.push(p);
                }
            }
        }
        let mut sums = vec![FastPoint::INFINITY];
        for m in 1..=4 {
            let mut next = Vec::new();
            for &sum in &sums {
                for &p in &base.points {
                    next.push(group.add(&mut GroupOps::default(), sum, p));
                }
            }
            sums = next;
            if m < 3 {
                continue;
            }
            let expected: HashSet<_> = sums.iter().copied().map(FastPoint::pack).collect();
            let mut oracle = Mu4SubtractOracle::with_summands(&inst, m);
            oracle
                .prepare(&ctx, &base, &Params::default(), &mut GroupOps::default())
                .unwrap();
            for &target in &targets {
                let result = oracle.decompose(
                    &ctx,
                    &base,
                    &mut GroupOps::default(),
                    &mut OracleCounters::default(),
                    target,
                );
                assert_eq!(
                    result.is_some(),
                    expected.contains(&target.pack()),
                    "m={m}, target={target:?}"
                );
                if let Some(indices) = result {
                    assert_eq!(indices.len(), m as usize);
                    let sum = indices.iter().fold(FastPoint::INFINITY, |sum, &i| {
                        group.add(&mut GroupOps::default(), sum, base.points[i])
                    });
                    assert_eq!(sum, target);
                }
            }
        }
    }

    #[test]
    fn mu4_pipeline_recovers_and_marks_cost_incomplete() {
        use crate::cryptanalysis::ic_boundary::Calibration;
        use crate::cryptanalysis::ic_framework::stages::Targets;
        use crate::cryptanalysis::ic_framework::{run_pipeline, PipelineSpec};
        let inst = koblitz_instance(1, 11).unwrap();
        let group = BinaryGroup(&inst.fast);
        let planted = 17;
        let ctx = InstanceCtx {
            group: &group,
            generator: inst.generator,
            target: inst.fast.mul_u64(inst.generator, planted),
            r: inst.r,
            cofactor: inst.cofactor,
            group_order: inst.group_order,
            name: inst.name.clone(),
            field_degree: Some(inst.n),
        };
        let mut spec = PipelineSpec {
            factor_base: "binary-subspace".into(),
            oracle: "subtract-mu4".into(),
            targets: Targets::Walk,
            max_trials: 200_000,
            seed: 7,
            ..Default::default()
        };
        spec.factor_base_params.set("dimension", "5");
        let report = run_pipeline(
            &ctx,
            &spec,
            &BinarySubspaceBase { instance: &inst },
            &mut Mu4SubtractOracle::new(&inst),
            planted,
            &Calibration::default(),
            Some(1.0),
        )
        .unwrap();
        assert!(report.verified);
        assert_eq!(report.recovered, Some(planted));
        assert!(report
            .cost_qualification
            .as_deref()
            .unwrap()
            .contains("partial_counted_cost"));
        assert!(report.s_over_rho.is_none());
    }
}

impl Mu4SubtractOracle {
    pub fn new(inst: &BinaryInstance) -> Self {
        Self::with_summands(inst, 2)
    }

    pub fn with_summands(inst: &BinaryInstance, summands: u32) -> Self {
        Self {
            curve: BinaryCurve {
                m: inst.n,
                irreducible: inst.irreducible.clone(),
                a: F2mElement::from_biguint(&BigUint::from(inst.a), inst.n),
                b: F2mElement::from_biguint(&BigUint::from(inst.b), inst.n),
                generator: BinaryPoint::Infinity,
                order: BigUint::from(inst.r),
                cofactor: BigUint::from(inst.cofactor),
            },
            field: inst.fast.field.irr,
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
        let poly = self
            .curve
            .irreducible
            .low_terms
            .iter()
            .fold(1u64.checked_shl(self.curve.m).unwrap_or(0), |p, &i| {
                p | 1u64.checked_shl(i).unwrap_or(0)
            });
        c.n == self.curve.m
            && c.field.irr == self.field
            && poly == self.field
            && c.a == c.field.from_element(&self.curve.a)
            && c.b == c.field.from_element(&self.curve.b)
    }
}

impl DecompositionOracle<BinaryGroup<'_>> for Mu4SubtractOracle {
    fn name(&self) -> &str {
        "subtract-mu4"
    }
    fn summands(&self) -> u32 {
        self.summands
    }
    fn describe(&self, _: &Params) -> String {
        "checked variable-time μ4 subtraction; affine lookup conversions and validation are unpriced".into()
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
                return Err(format!("subtract-mu4 does not accept `{key}`"));
            }
        }
        if !(2..=4).contains(&self.summands)
            || params.u64_or("m", self.summands as u64)? != self.summands as u64
        {
            return Err("subtract-mu4 requires its configured m in 2..=4".into());
        }
        if !self.matches(ctx.group) {
            return Err("subtract-mu4 curve does not match context".into());
        }
        let model = TwistedMu4::new(&self.curve).map_err(|e| e.to_string())?;
        for &point in &fb.points {
            let p = model
                .from_weierstrass(&ctx.group.0.lower(point))
                .map_err(|e| e.to_string())?;
            self.minus
                .push(model.negate(&p).map_err(|e| e.to_string())?);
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
            "subtract-mu4 must be prepared for this curve and factor base"
        );
        let model = TwistedMu4::new(&self.curve).expect("prepared curve");
        let target = model
            .from_weierstrass(&ctx.group.0.lower(target))
            .expect("target must be on the prepared curve");
        self.targets += 1;
        // Enumerate ordered prefixes; the last summand is an affine lookup.
        // m=2 keeps the original subtraction oracle's first-witness order.
        fn walk(
            model: &TwistedMu4<'_>,
            minus: &[Mu4Point],
            group: &BinaryGroup<'_>,
            fb: &FactorBase<FastPoint>,
            point: &Mu4Point,
            left: u32,
            ops: &mut GroupOps,
            counters: &mut OracleCounters,
            stats: &mut [u64; 3],
        ) -> Option<Vec<usize>> {
            if left == 1 {
                let affine = model.to_weierstrass(point).expect("valid μ4 conversion");
                stats[1] += 1;
                if !matches!(affine, BinaryPoint::Infinity) {
                    stats[2] += 1;
                }
                let point = group.0.lift(&affine);
                counters.lookups += 1;
                return fb.index_of_key(group.key(&point)).map(|j| vec![j]);
            }
            for (i, neg) in minus.iter().enumerate() {
                let residual = model.add(point, neg).expect("valid μ4 addition");
                stats[0] += 1;
                ops.adds += 1;
                if let Some(mut tail) = walk(
                    model,
                    minus,
                    group,
                    fb,
                    &residual,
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
            &target,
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
