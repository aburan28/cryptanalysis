use std::collections::HashMap;
use std::fs;

use cryptanalysis_suite::cryptanalysis::dense_2lp_relations::{
    active_graph, erdos_renyi, rewire, splitmix64, verify_partial_relation, BaseCollector,
    Dense2lpCollector, GraphSummary, PartialRelation, SignedGraphStats,
};
use cryptanalysis_suite::cryptanalysis::quasilinear_relations::{
    batch_invert, build_disjoint_pool, generate_instance, s3_coefficients, verify_relation,
    CountedCurve, FactorBase, OperationCounts, PublicInstance, Relation, Work,
};
use cryptanalysis_suite::cryptanalysis::residual_walk;
use cryptanalysis_suite::cryptanalysis::structured_2lp_bsgs::{
    BsgsReporter, ExplicitReporter, ReporterPreflight, StructuredPool,
};
use serde::{Deserialize, Serialize};

const CAP: u64 = 100_000_000;
const NULL_REPLICATES: usize = 32;

#[derive(Clone, Copy, Debug, Serialize)]
#[serde(rename_all = "snake_case")]
enum DenseArm {
    Pair,
    OneLp,
    Dense2lp,
    D0,
    M2,
    M4,
    B4,
    B8,
    P4,
    P8,
    D0c,
    P8c,
    D0j,
    P8j,
    D0w,
    P8w,
    D0x,
    P8x,
    D0b,
    P8b,
    D0bx,
    P8bx,
    D0bs,
    P8bs,
    D0be,
    P8be,
    D0bn,
    P8bn,
    D0bc,
    P8bc,
    D0br,
    P8br,
    D0bt,
    P8bt,
    D0bl,
    P8bl,
}

#[derive(Clone, Debug, Default, Serialize)]
struct NullSummary {
    replicates: usize,
    rewire_mean_cycle_rank: Option<f64>,
    erdos_renyi_mean_cycle_rank: Option<f64>,
    rewire_mean_delta: Option<f64>,
    erdos_renyi_mean_delta: Option<f64>,
    rewire_log_ratio: Option<f64>,
    erdos_renyi_log_ratio: Option<f64>,
    rewire_cycle_ranks: Vec<usize>,
    erdos_renyi_cycle_ranks: Vec<usize>,
}

#[derive(Clone, Debug, Serialize)]
struct Report {
    schema: &'static str,
    arm: DenseArm,
    bits: u32,
    seed: u64,
    p: u64,
    r: u64,
    b: usize,
    pool_size: usize,
    pair_table_entries: usize,
    accepted_edges: usize,
    unique_edges: usize,
    pool_accepted: usize,
    pool_occupancy: usize,
    rank: usize,
    independent: usize,
    duplicates: usize,
    trivial: usize,
    failed_replay: usize,
    failed_partial_replay: usize,
    recovered: Option<u64>,
    correct: Option<bool>,
    complete: bool,
    complete_work: u64,
    work_sensitivity_0: u64,
    work_sensitivity_32: u64,
    null_analysis_work: u64,
    work: OperationCounts,
    producer_work: OperationCounts,
    independent_replay_work: OperationCounts,
    null_work: OperationCounts,
    graph: Option<GraphSummary>,
    signed_graph: Option<SignedGraphStats>,
    nulls: Option<NullSummary>,
    replay: ReplayOutcome,
    base_period: usize,
    base_budget: usize,
    total_steps: usize,
    natural_steps: usize,
    base_steps: usize,
    natural_partials: usize,
    total_extra_terms: usize,
    max_extra_terms: usize,
    candidate_batches: usize,
}

#[derive(Clone)]
struct Walk {
    a: u64,
    b: u64,
    point: residual_walk::Pt,
    increments: Vec<(u64, u64, residual_walk::Pt)>,
    state: u64,
}

impl Walk {
    fn new(public: &PublicInstance, stream: u64) -> Self {
        let mut state = stream;
        let a = splitmix64(&public.curve.work, &mut state) % public.curve.r;
        let b = splitmix64(&public.curve.work, &mut state) % public.curve.r;
        let point = public.curve.combine(&public.q, a, b);
        let mut increments = Vec::new();
        for (da, db) in [(1, 0), (0, 1), (1, 1), (2, 1)] {
            let point = public.curve.combine(&public.q, da, db);
            increments.push((da, db, point));
        }
        Self {
            a,
            b,
            point,
            increments,
            state,
        }
    }

    fn step(&mut self, public: &PublicInstance) {
        let choice =
            splitmix64(&public.curve.work, &mut self.state) as usize % self.increments.len();
        let (da, db, point) = self.increments[choice];
        self.a = (self.a + da) % public.curve.r;
        self.b = (self.b + db) % public.curve.r;
        public.curve.work.scalar();
        public.curve.work.scalar();
        self.point = public.curve.add_point(&self.point, &point);
    }
}

struct TrackedWalk {
    walk: Walk,
    coefficients: Vec<i64>,
    base_period: usize,
    base_budget: usize,
    steps: usize,
    base_steps: usize,
    base_stream: u64,
}

impl TrackedWalk {
    #[cfg(test)]
    fn new(public: &PublicInstance, b: usize, bits: u32, seed: u64, base_period: usize) -> Self {
        Self::with_budget(public, b, bits, seed, base_period, usize::MAX)
    }

    fn with_budget(
        public: &PublicInstance,
        b: usize,
        bits: u32,
        seed: u64,
        base_period: usize,
        base_budget: usize,
    ) -> Self {
        Self {
            walk: Walk::new(public, stream(0x64656e7365, bits, seed)),
            coefficients: vec![0; b],
            base_period,
            base_budget,
            steps: 0,
            base_steps: 0,
            base_stream: stream(0x6261736573746570, bits, seed),
        }
    }

    fn with_priming(
        public: &PublicInstance,
        base: &FactorBase,
        b: usize,
        bits: u32,
        seed: u64,
        priming: usize,
    ) -> Self {
        let mut walk = Self::with_budget(public, b, bits, seed, 0, priming);
        for _ in 0..priming {
            let z = splitmix64(&public.curve.work, &mut walk.base_stream);
            let index = z as usize % base.len();
            let sign = if z >> 63 == 0 { 1 } else { -1 };
            walk.base_step(public, base, index, sign);
            walk.steps += 1;
        }
        walk
    }

    fn step(&mut self, public: &PublicInstance, base: &FactorBase) {
        self.steps += 1;
        if self.base_period > 0
            && self.steps % self.base_period == 0
            && self.base_steps < self.base_budget
        {
            let z = splitmix64(&public.curve.work, &mut self.base_stream);
            let index = z as usize % base.len();
            let sign = if z >> 63 == 0 { 1 } else { -1 };
            self.base_step(public, base, index, sign);
        } else {
            self.walk.step(public);
        }
    }

    fn base_step(&mut self, public: &PublicInstance, base: &FactorBase, index: usize, sign: i64) {
        if sign < 0 {
            public.curve.work.count_add();
        }
        let point = public.curve.mul_signed(&base.points[index], sign);
        self.walk.point = public.curve.add_point(&self.walk.point, &point);
        public.curve.work.scalar();
        self.coefficients[index] += sign;
        self.base_steps += 1;
    }

    fn extra_coefficients(&self, public: &PublicInstance) -> Vec<(usize, i64)> {
        let mut extra = Vec::new();
        for (index, &coefficient) in self.coefficients.iter().enumerate() {
            public.curve.work.filter();
            if coefficient != 0 {
                public.curve.work.scalar();
                extra.push((index, -coefficient));
            }
        }
        extra
    }
}

fn stream(tag: u64, bits: u32, seed: u64) -> u64 {
    0x7374727563742d32 ^ tag ^ seed ^ ((bits as u64) << 32)
}

fn pair_arm(public: PublicInstance, b: usize, bits: u32, seed: u64) -> BaseCollector {
    let base = FactorBase::build(&public.curve, b).expect("frozen factor base");
    let mut collector = BaseCollector::new(public, base);
    let mut table: HashMap<residual_walk::Pt, Relation> = HashMap::new();
    'outer: for i in 0..b {
        for j in i..b {
            for sign in [1, -1] {
                if i == j && sign == -1 {
                    continue;
                }
                let mut current = Relation::new(
                    &collector.public.curve.work,
                    collector.public.curve.r,
                    0,
                    0,
                    vec![(i, 1), (j, sign)],
                );
                let right = collector
                    .public
                    .curve
                    .mul_signed(&collector.base.points[j], sign);
                let mut point = collector
                    .public
                    .curve
                    .add_point(&collector.base.points[i], &right);
                collector.public.curve.work.filter();
                if point.y > collector.public.curve.p - point.y {
                    point = collector.public.curve.neg(&point);
                    current = Relation::new(
                        &collector.public.curve.work,
                        collector.public.curve.r,
                        0,
                        0,
                        vec![(i, -1), (j, -sign)],
                    );
                }
                if let Some((index, base_sign)) =
                    collector.base.lookup(&collector.public.curve, &point)
                {
                    let base_relation = Relation::new(
                        &collector.public.curve.work,
                        collector.public.curve.r,
                        0,
                        0,
                        vec![(index, base_sign)],
                    );
                    collector.push(Relation::subtract(
                        &collector.public.curve.work,
                        collector.public.curve.r,
                        &current,
                        &base_relation,
                    ));
                }
                collector.public.curve.work.hash();
                collector.public.curve.work.probe();
                if let Some(previous) = table.insert(point, current.clone()) {
                    collector.push(Relation::subtract(
                        &collector.public.curve.work,
                        collector.public.curve.r,
                        &current,
                        &previous,
                    ));
                }
                if collector.rank.rank() == b || collector.public.curve.work.complete_work() > CAP {
                    break 'outer;
                }
            }
        }
    }
    let mut walk = Walk::new(&collector.public, stream(0x70616972, bits, seed));
    while !collector.complete() && collector.public.curve.work.complete_work() <= CAP {
        walk.step(&collector.public);
        semaev_full_step(&mut collector, &walk);
    }
    collector
}

fn semaev_full_step(collector: &mut BaseCollector, walk: &Walk) {
    if walk.point.inf {
        return;
    }
    let mut equations = Vec::new();
    let mut denominators = Vec::new();
    for i in 0..collector.base.len() {
        let point = collector.base.points[i];
        collector.public.curve.work.filter();
        if point.x == walk.point.x {
            continue;
        }
        let (a, b, c) = s3_coefficients(&collector.public.curve, walk.point.x, point.x);
        let discriminant = collector.public.curve.sub_f(
            collector.public.curve.sqr_f(b),
            collector
                .public
                .curve
                .mul_f(4, collector.public.curve.mul_f(a, c)),
        );
        equations.push((i, b, discriminant));
        denominators.push(collector.public.curve.mul_f(2, a));
    }
    let Some(inverses) = batch_invert(&collector.public.curve, &denominators) else {
        return;
    };
    for ((i, b, discriminant), inverse) in equations.into_iter().zip(inverses) {
        let Some(root) = collector.public.curve.sqrt_f(discriminant) else {
            continue;
        };
        let minus_b = collector.public.curve.neg_f(b);
        let mut roots = vec![collector
            .public
            .curve
            .mul_f(collector.public.curve.sub_f(minus_b, root), inverse)];
        if root != 0 {
            roots.push(
                collector
                    .public
                    .curve
                    .mul_f(collector.public.curve.add_f(minus_b, root), inverse),
            );
        }
        for x in roots {
            let Some(j) = collector.base.lookup_x(&collector.public.curve, x) else {
                continue;
            };
            if j < i {
                continue;
            }
            for si in [1, -1] {
                let point = collector.base.points[i];
                let rest = if si == 1 {
                    collector.public.curve.sub_point(&walk.point, &point)
                } else {
                    collector.public.curve.add_point(&walk.point, &point)
                };
                collector.public.curve.work.filter();
                let sj = if rest == collector.base.points[j] {
                    1
                } else if rest == collector.public.curve.neg(&collector.base.points[j]) {
                    -1
                } else {
                    continue;
                };
                collector.push(Relation::new(
                    &collector.public.curve.work,
                    collector.public.curve.r,
                    walk.a,
                    walk.b,
                    vec![(i, si), (j, sj)],
                ));
                if collector.complete() {
                    return;
                }
            }
        }
    }
}

fn one_lp_arm(
    public: PublicInstance,
    b: usize,
    pool_size: usize,
    bits: u32,
    seed: u64,
) -> (BaseCollector, FactorBase, usize, usize) {
    let base = FactorBase::build(&public.curve, b).expect("frozen factor base");
    let pool = build_disjoint_pool(&public.curve, &base, pool_size).expect("frozen pool");
    let mut collector = BaseCollector::new(public, base);
    let mut walk = Walk::new(&collector.public, stream(0x706f6f6c, bits, seed));
    let mut table = HashMap::new();
    let mut accepted = 0;
    while !collector.complete() && collector.public.curve.work.complete_work() <= CAP {
        walk.step(&collector.public);
        let index = splitmix64(&collector.public.curve.work, &mut walk.state) as usize % b;
        let residual = collector
            .public
            .curve
            .sub_point(&walk.point, &collector.base.points[index]);
        if pool.lookup(&collector.public.curve, &residual).is_none() {
            continue;
        }
        accepted += 1;
        collector.public.curve.work.hash();
        collector.public.curve.work.probe();
        if let Some(previous) = table.insert(
            residual,
            Relation::new(
                &collector.public.curve.work,
                collector.public.curve.r,
                walk.a,
                walk.b,
                vec![(index, 1)],
            ),
        ) {
            let current = Relation::new(
                &collector.public.curve.work,
                collector.public.curve.r,
                walk.a,
                walk.b,
                vec![(index, 1)],
            );
            collector.push(Relation::subtract(
                &collector.public.curve.work,
                collector.public.curve.r,
                &current,
                &previous,
            ));
        }
    }
    (collector, pool, accepted, table.len())
}

#[derive(Clone, Copy)]
struct PairTerm {
    u: usize,
    v: usize,
    su: i64,
    sv: i64,
}

fn canonical(
    curve: &cryptanalysis_suite::cryptanalysis::quasilinear_relations::CountedCurve,
    mut point: residual_walk::Pt,
) -> (residual_walk::Pt, i64) {
    if point.inf {
        return (point, 1);
    }
    curve.work.filter();
    if point.y > curve.p - point.y {
        point = curve.neg(&point);
        (point, -1)
    } else {
        (point, 1)
    }
}

#[derive(Default)]
struct MultiBaseStats {
    total_steps: usize,
    natural_steps: usize,
    base_steps: usize,
    natural_partials: usize,
    total_extra_terms: usize,
    max_extra_terms: usize,
    candidate_batches: usize,
}

fn dense_arm(
    public: PublicInstance,
    b: usize,
    pool_size: usize,
    bits: u32,
    seed: u64,
    base_period: usize,
    base_budget: usize,
    priming: usize,
    batch_candidates: bool,
    sparse_normalization: bool,
    reduced_arithmetic: bool,
    signed_arithmetic: bool,
    cancelling_arithmetic: bool,
    reciprocal_normalization: bool,
    batched_pair_table: bool,
    root_linked_base: bool,
) -> (Dense2lpCollector, usize, MultiBaseStats) {
    let base = if root_linked_base {
        FactorBase::build_root_linked(&public.curve, b, 2 * b).expect("root-linked factor base")
    } else {
        FactorBase::build(&public.curve, b).expect("frozen factor base")
    };
    let pool = build_disjoint_pool(&public.curve, &base, pool_size).expect("frozen pool");
    let mut table: HashMap<residual_walk::Pt, Vec<PairTerm>> = HashMap::new();
    if batched_pair_table {
        let mut positive_pairs = Vec::with_capacity(pool.len() * (pool.len() - 1) / 2);
        let mut negative_pairs = Vec::with_capacity(pool.len() * (pool.len() - 1) / 2);
        for u in 0..pool.len() {
            for v in u + 1..pool.len() {
                positive_pairs.push((pool.points[u], pool.points[v]));
                negative_pairs.push((pool.points[u], public.curve.neg(&pool.points[v])));
            }
        }
        let positive_sums = public.curve.add_points_batch(&positive_pairs);
        let negative_sums = public.curve.add_points_batch(&negative_pairs);
        let mut index = 0;
        for u in 0..pool.len() {
            for v in u + 1..pool.len() {
                for (sv, sum) in [(1, positive_sums[index]), (-1, negative_sums[index])] {
                    if sum.inf {
                        continue;
                    }
                    let (key, sign) = canonical(&public.curve, sum);
                    public.curve.work.hash();
                    public.curve.work.probe();
                    table.entry(key).or_default().push(PairTerm {
                        u,
                        v,
                        su: sign,
                        sv: sign * sv,
                    });
                }
                index += 1;
            }
        }
    } else {
        for u in 0..pool.len() {
            for v in u + 1..pool.len() {
                for sv in [1, -1] {
                    let right = public.curve.mul_signed(&pool.points[v], sv);
                    let sum = public.curve.add_point(&pool.points[u], &right);
                    if sum.inf {
                        continue;
                    }
                    let (key, sign) = canonical(&public.curve, sum);
                    public.curve.work.hash();
                    public.curve.work.probe();
                    table.entry(key).or_default().push(PairTerm {
                        u,
                        v,
                        su: sign,
                        sv: sign * sv,
                    });
                }
            }
        }
    }
    let table_entries = table.values().map(Vec::len).sum();
    let mut collector = if reciprocal_normalization {
        Dense2lpCollector::new_reciprocal(public, base, pool)
    } else if cancelling_arithmetic {
        Dense2lpCollector::new_cancelling(public, base, pool)
    } else if signed_arithmetic {
        Dense2lpCollector::new_signed(public, base, pool)
    } else if reduced_arithmetic {
        Dense2lpCollector::new_reduced(public, base, pool)
    } else if sparse_normalization {
        Dense2lpCollector::new_sparse_normalized(public, base, pool)
    } else {
        Dense2lpCollector::new(public, base, pool)
    };
    let mut walk = if priming > 0 {
        TrackedWalk::with_priming(
            &collector.base.public,
            &collector.base.base,
            b,
            bits,
            seed,
            priming,
        )
    } else {
        TrackedWalk::with_budget(
            &collector.base.public,
            b,
            bits,
            seed,
            base_period,
            base_budget,
        )
    };
    let mut stats = MultiBaseStats::default();
    while !collector.base.complete() && collector.base.public.curve.work.complete_work() <= CAP {
        walk.step(&collector.base.public, &collector.base.base);
        if walk.walk.point.inf {
            continue;
        }
        let residuals = batch_candidates.then(|| {
            stats.candidate_batches += 1;
            collector
                .base
                .public
                .curve
                .sub_points_batch(&walk.walk.point, &collector.base.base.points)
        });
        for i in 0..b {
            let residual = match &residuals {
                Some(points) => points[i],
                None => collector
                    .base
                    .public
                    .curve
                    .sub_point(&walk.walk.point, &collector.base.base.points[i]),
            };
            if residual.inf {
                continue;
            }
            let (key, sign) = canonical(&collector.base.public.curve, residual);
            collector.base.public.curve.work.hash();
            collector.base.public.curve.work.probe();
            let Some(terms) = table.get(&key) else {
                continue;
            };
            for term in terms {
                let extra_base_coefficients = if base_period > 0 || priming > 0 {
                    walk.extra_coefficients(&collector.base.public)
                } else {
                    Vec::new()
                };
                let width = extra_base_coefficients.len();
                let partial = PartialRelation {
                    da: walk.walk.a,
                    db: walk.walk.b,
                    base_index: i,
                    base_coefficient: 1,
                    u: term.u,
                    su: sign * term.su,
                    v: term.v,
                    sv: sign * term.sv,
                    extra_base_coefficients,
                };
                let before = collector.partials.len();
                let accepted = collector.accept_capped(partial, CAP);
                if collector.partials.len() > before {
                    stats.natural_partials += 1;
                    stats.total_extra_terms += width;
                    stats.max_extra_terms = stats.max_extra_terms.max(width);
                }
                if accepted.is_err() {
                    break;
                }
                if collector.base.complete()
                    || collector.base.public.curve.work.complete_work() > CAP
                {
                    break;
                }
            }
            if collector.base.complete() || collector.base.public.curve.work.complete_work() > CAP {
                break;
            }
        }
    }
    stats.total_steps = walk.steps;
    stats.natural_steps = walk.steps - walk.base_steps;
    stats.base_steps = walk.base_steps;
    (collector, table_entries, stats)
}

#[derive(Clone, Copy)]
enum StructuredMode {
    D1,
    C,
}

enum StructuredReporter {
    Explicit(ExplicitReporter),
    Bsgs(BsgsReporter),
}

impl StructuredReporter {
    fn report(
        &self,
        curve: &cryptanalysis_suite::cryptanalysis::quasilinear_relations::CountedCurve,
        pool: &StructuredPool,
        residual: &residual_walk::Pt,
    ) -> Vec<cryptanalysis_suite::cryptanalysis::structured_2lp_bsgs::StructuredWitness> {
        match self {
            Self::Explicit(reporter) => reporter.report(curve, residual),
            Self::Bsgs(reporter) => reporter.report(curve, pool, residual),
        }
    }
}

fn structured_arm(
    public: PublicInstance,
    b: usize,
    pool_size: usize,
    bits: u32,
    seed: u64,
    mode: StructuredMode,
) -> (Dense2lpCollector, ReporterPreflight, u64, usize, usize) {
    let base = FactorBase::build(&public.curve, b).expect("frozen factor base");
    let (structured, pool) =
        StructuredPool::natural(&public.curve, &base, pool_size).expect("frozen structured pool");
    let retries = structured.retries;
    let preflight = ReporterPreflight::new(pool_size);
    let mut collector = Dense2lpCollector::new(public, base, pool);
    let reporter_started = collector.base.public.curve.work.snapshot();
    let reporter = match mode {
        StructuredMode::D1 => {
            ExplicitReporter::build_capped(&collector.base.public.curve, &structured, CAP)
                .map(StructuredReporter::Explicit)
        }
        StructuredMode::C => {
            BsgsReporter::build_capped(&collector.base.public.curve, &structured, CAP)
                .map(StructuredReporter::Bsgs)
        }
    };
    let mut reporter_work = collector
        .base
        .public
        .curve
        .work
        .snapshot()
        .saturating_sub(reporter_started)
        .complete_work();
    let Ok(reporter) = reporter else {
        return (collector, preflight, reporter_work, retries, 0);
    };
    let mut walk = Walk::new(&collector.base.public, stream(0x7374727563, bits, seed));
    while !collector.base.complete() && collector.base.public.curve.work.complete_work() <= CAP {
        walk.step(&collector.base.public);
        if walk.point.inf {
            continue;
        }
        for i in 0..b {
            let residual = collector
                .base
                .public
                .curve
                .sub_point(&walk.point, &collector.base.base.points[i]);
            if residual.inf {
                continue;
            }
            let (key, sign) = canonical(&collector.base.public.curve, residual);
            let before = collector.base.public.curve.work.snapshot();
            let witnesses = reporter.report(&collector.base.public.curve, &structured, &key);
            reporter_work += collector
                .base
                .public
                .curve
                .work
                .snapshot()
                .saturating_sub(before)
                .complete_work();
            for witness in witnesses {
                let accepted = collector.accept_capped(
                    PartialRelation {
                        da: walk.a,
                        db: walk.b,
                        base_index: i,
                        base_coefficient: 1,
                        u: witness.u,
                        su: sign * witness.su,
                        v: witness.v,
                        sv: sign * witness.sv,
                    },
                    CAP,
                );
                if accepted.is_err() {
                    break;
                }
                if collector.base.complete()
                    || collector.base.public.curve.work.complete_work() > CAP
                {
                    break;
                }
            }
            if collector.base.complete() || collector.base.public.curve.work.complete_work() > CAP {
                break;
            }
        }
    }
    let table_entries = match mode {
        StructuredMode::D1 => preflight.s,
        StructuredMode::C => preflight.m,
    };
    (collector, preflight, reporter_work, retries, table_entries)
}

fn mean(values: &[usize]) -> Option<f64> {
    (!values.is_empty()).then(|| values.iter().sum::<usize>() as f64 / values.len() as f64)
}

fn null_analysis(
    collector: &Dense2lpCollector,
    bits: u32,
    seed: u64,
) -> (GraphSummary, NullSummary, OperationCounts) {
    let work = Work::default();
    let graph = active_graph(&collector.partials, collector.pool.len(), &work);
    let summary = graph.summary(&work);
    let mut rewire_state = stream(0x726577697265, bits, seed);
    let mut erdos_state = stream(0x6572646f73, bits, seed);
    let mut nulls = NullSummary {
        replicates: NULL_REPLICATES,
        ..NullSummary::default()
    };
    let mut rewire_delta = Vec::new();
    let mut erdos_delta = Vec::new();
    for _ in 0..NULL_REPLICATES {
        let rewired = rewire(&graph, &work, &mut rewire_state);
        let summary = rewired.summary(&work);
        nulls.rewire_cycle_ranks.push(summary.cycle_rank);
        if let Some(delta) = summary.delta {
            rewire_delta.push(delta);
        }
        let random = erdos_renyi(summary.vertices, summary.edges, &work, &mut erdos_state);
        let summary = random.summary(&work);
        nulls.erdos_renyi_cycle_ranks.push(summary.cycle_rank);
        if let Some(delta) = summary.delta {
            erdos_delta.push(delta);
        }
    }
    nulls.rewire_mean_cycle_rank = mean(&nulls.rewire_cycle_ranks);
    nulls.erdos_renyi_mean_cycle_rank = mean(&nulls.erdos_renyi_cycle_ranks);
    nulls.rewire_mean_delta = (!rewire_delta.is_empty())
        .then(|| rewire_delta.iter().sum::<f64>() / rewire_delta.len() as f64);
    nulls.erdos_renyi_mean_delta = (!erdos_delta.is_empty())
        .then(|| erdos_delta.iter().sum::<f64>() / erdos_delta.len() as f64);
    let log_ratio = |mean_cycles: Option<f64>| {
        if summary.cycle_rank == 0 || summary.vertices < 2 {
            return None;
        }
        mean_cycles
            .filter(|&mean| mean > 0.0)
            .map(|mean| (summary.cycle_rank as f64 / mean).ln() / (summary.vertices as f64).ln())
    };
    nulls.rewire_log_ratio = log_ratio(nulls.rewire_mean_cycle_rank);
    nulls.erdos_renyi_log_ratio = log_ratio(nulls.erdos_renyi_mean_cycle_rank);
    (summary, nulls, work.snapshot())
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct ReplayPoint {
    x: u64,
    y: u64,
    inf: bool,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct ReplayRelation {
    da: u64,
    db: u64,
    coeffs: Vec<(usize, i64)>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct ReplayDocument {
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    g: ReplayPoint,
    q: ReplayPoint,
    factor_base: Vec<ReplayPoint>,
    pool: Vec<ReplayPoint>,
    partials: Vec<PartialRelation>,
    relations: Vec<ReplayRelation>,
    recovered: Option<u64>,
}

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
enum ReplayMode {
    #[default]
    Full,
    ClosedRelations,
    JacobianClosedRelations,
    WindowedClosedRelations,
    WideWindowedClosedRelations,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
struct ReplayOutcome {
    mode: ReplayMode,
    relations: usize,
    replayed: usize,
    failed: usize,
    partials: usize,
    partials_replayed: usize,
    partials_failed: usize,
    partial_candidates_not_replayed: usize,
    extra_terms: usize,
    extra_terms_replayed: usize,
    target_replayed: bool,
    window_table_additions: usize,
    independent_work: OperationCounts,
}

fn point(point: ReplayPoint) -> residual_walk::Pt {
    residual_walk::Pt {
        x: point.x,
        y: point.y,
        inf: point.inf,
    }
}

fn replay_point(point: residual_walk::Pt) -> ReplayPoint {
    ReplayPoint {
        x: point.x,
        y: point.y,
        inf: point.inf,
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct JacobianPoint {
    x: u64,
    y: u64,
    z: u64,
}

fn jacobian_from_affine(point: residual_walk::Pt) -> JacobianPoint {
    JacobianPoint {
        x: point.x,
        y: point.y,
        z: if point.inf { 0 } else { 1 },
    }
}

fn jacobian_neg(curve: &CountedCurve, point: JacobianPoint) -> JacobianPoint {
    JacobianPoint {
        x: point.x,
        y: if point.z == 0 || point.y == 0 {
            point.y
        } else {
            curve.neg_f(point.y)
        },
        z: point.z,
    }
}

fn jacobian_double(curve: &CountedCurve, point: JacobianPoint) -> JacobianPoint {
    curve.work.filter();
    if point.z == 0 || point.y == 0 {
        return jacobian_from_affine(residual_walk::Pt::INFINITY);
    }
    let a = curve.sqr_f(point.x);
    let b = curve.sqr_f(point.y);
    let c = curve.sqr_f(b);
    let x_plus_b = curve.add_f(point.x, b);
    let d = curve.mul_f(2, curve.sub_f(curve.sub_f(curve.sqr_f(x_plus_b), a), c));
    let z_squared = curve.sqr_f(point.z);
    let e = curve.add_f(
        curve.mul_f(3, a),
        curve.mul_f(curve.a, curve.sqr_f(z_squared)),
    );
    let f = curve.sqr_f(e);
    let x = curve.sub_f(f, curve.mul_f(2, d));
    let y = curve.sub_f(curve.mul_f(e, curve.sub_f(d, x)), curve.mul_f(8, c));
    let z = curve.mul_f(2, curve.mul_f(point.y, point.z));
    JacobianPoint { x, y, z }
}

fn jacobian_add(curve: &CountedCurve, left: JacobianPoint, right: JacobianPoint) -> JacobianPoint {
    curve.work.filter();
    if left.z == 0 {
        return right;
    }
    if right.z == 0 {
        return left;
    }
    let z1z1 = curve.sqr_f(left.z);
    let z2z2 = curve.sqr_f(right.z);
    let u1 = curve.mul_f(left.x, z2z2);
    let u2 = curve.mul_f(right.x, z1z1);
    let s1 = curve.mul_f(left.y, curve.mul_f(right.z, z2z2));
    let s2 = curve.mul_f(right.y, curve.mul_f(left.z, z1z1));
    curve.work.filter();
    if u1 == u2 {
        return if s1 == s2 {
            jacobian_double(curve, left)
        } else {
            jacobian_from_affine(residual_walk::Pt::INFINITY)
        };
    }
    let h = curve.sub_f(u2, u1);
    let i = curve.sqr_f(curve.add_f(h, h));
    let j = curve.mul_f(h, i);
    let r = curve.mul_f(2, curve.sub_f(s2, s1));
    let v = curve.mul_f(u1, i);
    let x = curve.sub_f(curve.sub_f(curve.sqr_f(r), j), curve.mul_f(2, v));
    let y = curve.sub_f(
        curve.mul_f(r, curve.sub_f(v, x)),
        curve.mul_f(2, curve.mul_f(s1, j)),
    );
    let z = curve.mul_f(
        curve.sub_f(
            curve.sub_f(curve.sqr_f(curve.add_f(left.z, right.z)), z1z1),
            z2z2,
        ),
        h,
    );
    JacobianPoint { x, y, z }
}

fn jacobian_mul(curve: &CountedCurve, point: residual_walk::Pt, scalar: u64) -> JacobianPoint {
    let mut acc = jacobian_from_affine(residual_walk::Pt::INFINITY);
    if scalar == 0 || point.inf {
        return acc;
    }
    let point = jacobian_from_affine(point);
    let top = 63 - scalar.leading_zeros();
    for i in (0..=top).rev() {
        acc = jacobian_double(curve, acc);
        if (scalar >> i) & 1 == 1 {
            acc = jacobian_add(curve, acc, point);
        }
    }
    acc
}

fn verify_relation_jacobian(
    instance: &PublicInstance,
    base: &FactorBase,
    relation: &Relation,
) -> bool {
    instance.curve.work.replay();
    if !instance.curve.is_on_curve(&instance.q) {
        return false;
    }
    let a = jacobian_mul(&instance.curve, instance.curve.g, relation.da);
    let b = jacobian_mul(&instance.curve, instance.q, relation.db);
    let mut acc = jacobian_add(&instance.curve, a, b);
    for &(index, coefficient) in &relation.coeffs {
        let Some(point) = base.points.get(index) else {
            return false;
        };
        let signed = if coefficient >= 0 {
            jacobian_mul(&instance.curve, *point, coefficient as u64)
        } else {
            let negated = if point.inf || point.y == 0 {
                *point
            } else {
                residual_walk::Pt::affine(point.x, instance.curve.neg_f(point.y))
            };
            jacobian_mul(&instance.curve, negated, coefficient.unsigned_abs())
        };
        acc = jacobian_add(&instance.curve, acc, jacobian_neg(&instance.curve, signed));
    }
    acc.z == 0
}

struct WindowedReplay {
    g: [JacobianPoint; 16],
    q: [JacobianPoint; 16],
    table_additions: usize,
}

impl WindowedReplay {
    fn new(instance: &PublicInstance) -> Self {
        fn table(curve: &CountedCurve, point: residual_walk::Pt) -> [JacobianPoint; 16] {
            let mut table = [jacobian_from_affine(residual_walk::Pt::INFINITY); 16];
            table[1] = jacobian_from_affine(point);
            for index in 2..16 {
                table[index] = jacobian_add(curve, table[index - 1], table[1]);
            }
            table
        }
        Self {
            g: table(&instance.curve, instance.curve.g),
            q: table(&instance.curve, instance.q),
            table_additions: 28,
        }
    }

    fn mul(&self, curve: &CountedCurve, table: &[JacobianPoint; 16], scalar: u64) -> JacobianPoint {
        let mut acc = jacobian_from_affine(residual_walk::Pt::INFINITY);
        if scalar == 0 {
            return acc;
        }
        let top = (63 - scalar.leading_zeros()) / 4;
        for i in (0..=top).rev() {
            for _ in 0..4 {
                acc = jacobian_double(curve, acc);
            }
            acc = jacobian_add(curve, acc, table[((scalar >> (4 * i)) & 0xf) as usize]);
        }
        acc
    }
}

trait WindowMultiply {
    fn mul_g(&self, curve: &CountedCurve, scalar: u64) -> JacobianPoint;
    fn mul_q(&self, curve: &CountedCurve, scalar: u64) -> JacobianPoint;
}

impl WindowMultiply for WindowedReplay {
    fn mul_g(&self, curve: &CountedCurve, scalar: u64) -> JacobianPoint {
        self.mul(curve, &self.g, scalar)
    }

    fn mul_q(&self, curve: &CountedCurve, scalar: u64) -> JacobianPoint {
        self.mul(curve, &self.q, scalar)
    }
}

struct WideWindowedReplay {
    g: [JacobianPoint; 256],
    q: [JacobianPoint; 256],
    table_additions: usize,
}

impl WideWindowedReplay {
    fn new(instance: &PublicInstance) -> Self {
        fn table(curve: &CountedCurve, point: residual_walk::Pt) -> ([JacobianPoint; 256], usize) {
            let mut table = [jacobian_from_affine(residual_walk::Pt::INFINITY); 256];
            table[1] = jacobian_from_affine(point);
            let mut additions = 0;
            for index in 2..256 {
                table[index] = jacobian_add(curve, table[index - 1], table[1]);
                additions += 1;
            }
            (table, additions)
        }
        let (g, g_additions) = table(&instance.curve, instance.curve.g);
        let (q, q_additions) = table(&instance.curve, instance.q);
        Self {
            g,
            q,
            table_additions: g_additions + q_additions,
        }
    }
}

impl WideWindowedReplay {
    fn mul(
        &self,
        curve: &CountedCurve,
        table: &[JacobianPoint; 256],
        scalar: u64,
    ) -> JacobianPoint {
        let mut acc = jacobian_from_affine(residual_walk::Pt::INFINITY);
        if scalar == 0 {
            return acc;
        }
        let top = (63 - scalar.leading_zeros()) / 8;
        for i in (0..=top).rev() {
            for _ in 0..8 {
                acc = jacobian_double(curve, acc);
            }
            acc = jacobian_add(curve, acc, table[((scalar >> (8 * i)) & 0xff) as usize]);
        }
        acc
    }
}

impl WindowMultiply for WideWindowedReplay {
    fn mul_g(&self, curve: &CountedCurve, scalar: u64) -> JacobianPoint {
        self.mul(curve, &self.g, scalar)
    }

    fn mul_q(&self, curve: &CountedCurve, scalar: u64) -> JacobianPoint {
        self.mul(curve, &self.q, scalar)
    }
}

fn verify_relation_windowed<W: WindowMultiply>(
    instance: &PublicInstance,
    base: &FactorBase,
    relation: &Relation,
    tables: &W,
) -> bool {
    instance.curve.work.replay();
    if !instance.curve.is_on_curve(&instance.q) {
        return false;
    }
    let a = tables.mul_g(&instance.curve, relation.da);
    let b = tables.mul_q(&instance.curve, relation.db);
    let mut acc = jacobian_add(&instance.curve, a, b);
    for &(index, coefficient) in &relation.coeffs {
        let Some(point) = base.points.get(index) else {
            return false;
        };
        let signed = if coefficient >= 0 {
            jacobian_mul(&instance.curve, *point, coefficient as u64)
        } else {
            let negated = if point.inf || point.y == 0 {
                *point
            } else {
                residual_walk::Pt::affine(point.x, instance.curve.neg_f(point.y))
            };
            jacobian_mul(&instance.curve, negated, coefficient.unsigned_abs())
        };
        acc = jacobian_add(&instance.curve, acc, jacobian_neg(&instance.curve, signed));
    }
    acc.z == 0
}

fn supplied_factor_base(curve: &CountedCurve, encoded: Vec<ReplayPoint>) -> FactorBase {
    FactorBase::from_points(curve, encoded.into_iter().map(point).collect())
        .expect("valid supplied factor base")
}

impl ReplayDocument {
    fn verify(&self) -> ReplayOutcome {
        self.verify_with_mode(ReplayMode::Full)
    }

    fn verify_with_mode(&self, mode: ReplayMode) -> ReplayOutcome {
        let raw = residual_walk::Instance {
            curve: residual_walk::Curve::new(self.p, self.a, self.b, self.r, point(self.g.clone())),
            q: point(self.q.clone()),
            d: 0,
            aut: None,
        };
        let public = PublicInstance::from_raw(&raw);
        let canonical_base = FactorBase::build(&public.curve, self.factor_base.len()).unwrap();
        let expected: Vec<_> = self.factor_base.iter().cloned().map(point).collect();
        let base = if canonical_base.points == expected {
            canonical_base
        } else {
            supplied_factor_base(&public.curve, self.factor_base.clone())
        };
        let canonical_pool = build_disjoint_pool(&public.curve, &base, self.pool.len()).unwrap();
        let expected: Vec<_> = self.pool.iter().cloned().map(point).collect();
        let pool = if canonical_pool.points == expected {
            canonical_pool
        } else {
            supplied_factor_base(&public.curve, self.pool.clone())
        };
        let windowed =
            (mode == ReplayMode::WindowedClosedRelations).then(|| WindowedReplay::new(&public));
        let wide = (mode == ReplayMode::WideWindowedClosedRelations)
            .then(|| WideWindowedReplay::new(&public));
        let mut outcome = ReplayOutcome {
            mode,
            relations: self.relations.len(),
            partials: self.partials.len(),
            extra_terms: self
                .partials
                .iter()
                .map(|partial| partial.extra_base_coefficients.len())
                .sum(),
            ..ReplayOutcome::default()
        };
        for relation in &self.relations {
            let relation = Relation {
                da: relation.da,
                db: relation.db,
                coeffs: relation.coeffs.clone(),
            };
            let valid = if mode == ReplayMode::JacobianClosedRelations {
                verify_relation_jacobian(&public, &base, &relation)
            } else if mode == ReplayMode::WindowedClosedRelations {
                verify_relation_windowed(&public, &base, &relation, windowed.as_ref().unwrap())
            } else if mode == ReplayMode::WideWindowedClosedRelations {
                verify_relation_windowed(&public, &base, &relation, wide.as_ref().unwrap())
            } else {
                verify_relation(&public, &base, &relation)
            };
            if valid {
                outcome.replayed += 1;
            } else {
                outcome.failed += 1;
            }
        }
        if mode == ReplayMode::Full {
            for partial in &self.partials {
                if verify_partial_relation(&public, &base, &pool, partial) {
                    outcome.partials_replayed += 1;
                    outcome.extra_terms_replayed += partial.extra_base_coefficients.len();
                } else {
                    outcome.partials_failed += 1;
                }
            }
        } else {
            outcome.partial_candidates_not_replayed = self.partials.len();
        }
        outcome.target_replayed = self
            .recovered
            .map(|d| {
                if mode == ReplayMode::WideWindowedClosedRelations {
                    let tables = wide.as_ref().unwrap();
                    let left = tables.mul_g(&public.curve, d);
                    let right = jacobian_neg(&public.curve, jacobian_from_affine(public.q));
                    jacobian_add(&public.curve, left, right).z == 0
                } else if mode == ReplayMode::WindowedClosedRelations {
                    let tables = windowed.as_ref().unwrap();
                    let left = tables.mul(&public.curve, &tables.g, d);
                    let right = jacobian_neg(&public.curve, jacobian_from_affine(public.q));
                    jacobian_add(&public.curve, left, right).z == 0
                } else if mode == ReplayMode::JacobianClosedRelations {
                    let left = jacobian_mul(&public.curve, public.curve.g, d);
                    let right = jacobian_neg(&public.curve, jacobian_from_affine(public.q));
                    jacobian_add(&public.curve, left, right).z == 0
                } else {
                    public.curve.mul_point(&public.curve.g, d) == public.q
                }
            })
            .unwrap_or(false);
        outcome.window_table_additions = windowed
            .as_ref()
            .map(|windowed| windowed.table_additions)
            .or_else(|| wide.as_ref().map(|wide| wide.table_additions))
            .unwrap_or(0);
        outcome.independent_work = public.curve.work.snapshot();
        outcome
    }
}

fn replay_document(
    collector: &BaseCollector,
    pool: Option<&FactorBase>,
    partials: &[PartialRelation],
) -> ReplayDocument {
    ReplayDocument {
        p: collector.public.curve.p,
        a: collector.public.curve.a,
        b: collector.public.curve.b,
        r: collector.public.curve.r,
        g: replay_point(collector.public.curve.g),
        q: replay_point(collector.public.q),
        factor_base: collector
            .base
            .points
            .iter()
            .copied()
            .map(replay_point)
            .collect(),
        pool: pool
            .map(|pool| pool.points.iter().copied().map(replay_point).collect())
            .unwrap_or_default(),
        partials: partials.to_vec(),
        relations: collector
            .relations
            .iter()
            .map(|relation| ReplayRelation {
                da: relation.da,
                db: relation.db,
                coeffs: relation.coeffs.clone(),
            })
            .collect(),
        recovered: collector.recovered,
    }
}

fn run_cell(bits: u32, seed: u64, arm: DenseArm) -> (Report, ReplayDocument) {
    let instance = generate_instance(bits, seed);
    let r = instance.curve.n;
    let b = ((r as f64).powf(1.0 / 3.0).ceil() as usize).max(1);
    let pool_size = ((b as f64).powf(1.10).ceil() as usize).max(2);
    let mut multi_stats = MultiBaseStats::default();
    let mut base_period = 0;
    let mut base_budget = 0;
    let (
        collector,
        pool,
        partials,
        accepted,
        occupancy,
        table_entries,
        failed_partial_replay,
        graph,
        signed,
        nulls,
        null_work,
        structured,
    ) = match arm {
        DenseArm::Pair => {
            let collector = pair_arm(PublicInstance::from_raw(&instance), b, bits, seed);
            (
                collector,
                None,
                Vec::new(),
                0,
                0,
                0,
                0,
                None,
                None,
                None,
                OperationCounts::default(),
                None,
            )
        }
        DenseArm::OneLp => {
            let (collector, pool, accepted, occupancy) = one_lp_arm(
                PublicInstance::from_raw(&instance),
                b,
                pool_size,
                bits,
                seed,
            );
            (
                collector,
                Some(pool),
                Vec::new(),
                accepted,
                occupancy,
                0,
                0,
                None,
                None,
                None,
                OperationCounts::default(),
                None,
            )
        }
        DenseArm::Dense2lp
        | DenseArm::D0
        | DenseArm::M2
        | DenseArm::M4
        | DenseArm::B4
        | DenseArm::B8
        | DenseArm::P4
        | DenseArm::P8
        | DenseArm::D0c
        | DenseArm::P8c
        | DenseArm::D0j
        | DenseArm::P8j
        | DenseArm::D0w
        | DenseArm::P8w
        | DenseArm::D0x
        | DenseArm::P8x
        | DenseArm::D0b
        | DenseArm::P8b
        | DenseArm::D0bx
        | DenseArm::P8bx
        | DenseArm::D0bs
        | DenseArm::P8bs
        | DenseArm::D0be
        | DenseArm::P8be
        | DenseArm::D0bn
        | DenseArm::P8bn
        | DenseArm::D0bc
        | DenseArm::P8bc
        | DenseArm::D0br
        | DenseArm::P8br
        | DenseArm::D0bt
        | DenseArm::P8bt
        | DenseArm::D0bl
        | DenseArm::P8bl => {
            base_period = match arm {
                DenseArm::M2 | DenseArm::B4 | DenseArm::B8 => 2,
                DenseArm::M4 => 4,
                _ => 0,
            };
            base_budget = match arm {
                DenseArm::B4 | DenseArm::P4 => 4,
                DenseArm::B8
                | DenseArm::P8
                | DenseArm::P8c
                | DenseArm::P8j
                | DenseArm::P8w
                | DenseArm::P8x
                | DenseArm::P8b
                | DenseArm::P8bx
                | DenseArm::P8bs
                | DenseArm::P8be
                | DenseArm::P8bn
                | DenseArm::P8bc
                | DenseArm::P8br
                | DenseArm::P8bt
                | DenseArm::P8bl => 8,
                DenseArm::M2 | DenseArm::M4 | DenseArm::Dense2lp => usize::MAX,
                _ => 0,
            };
            let (dense, table_entries, stats) = dense_arm(
                PublicInstance::from_raw(&instance),
                b,
                pool_size,
                bits,
                seed,
                base_period,
                base_budget,
                match arm {
                    DenseArm::P4 => 4,
                    DenseArm::P8
                    | DenseArm::P8c
                    | DenseArm::P8j
                    | DenseArm::P8w
                    | DenseArm::P8x
                    | DenseArm::P8b
                    | DenseArm::P8bx
                    | DenseArm::P8bs
                    | DenseArm::P8be
                    | DenseArm::P8bn
                    | DenseArm::P8bc
                    | DenseArm::P8br
                    | DenseArm::P8bt
                    | DenseArm::P8bl => 8,
                    _ => 0,
                },
                matches!(
                    arm,
                    DenseArm::D0b
                        | DenseArm::P8b
                        | DenseArm::D0bx
                        | DenseArm::P8bx
                        | DenseArm::D0bs
                        | DenseArm::P8bs
                        | DenseArm::D0be
                        | DenseArm::P8be
                        | DenseArm::D0bn
                        | DenseArm::P8bn
                        | DenseArm::D0bc
                        | DenseArm::P8bc
                        | DenseArm::D0br
                        | DenseArm::P8br
                        | DenseArm::D0bt
                        | DenseArm::P8bt
                        | DenseArm::D0bl
                        | DenseArm::P8bl
                ),
                matches!(arm, DenseArm::D0bs | DenseArm::P8bs),
                matches!(arm, DenseArm::D0be | DenseArm::P8be),
                matches!(arm, DenseArm::D0bn | DenseArm::P8bn),
                matches!(arm, DenseArm::D0bc | DenseArm::P8bc),
                matches!(
                    arm,
                    DenseArm::D0br
                        | DenseArm::P8br
                        | DenseArm::D0bt
                        | DenseArm::P8bt
                        | DenseArm::D0bl
                        | DenseArm::P8bl
                ),
                matches!(
                    arm,
                    DenseArm::D0bt | DenseArm::P8bt | DenseArm::D0bl | DenseArm::P8bl
                ),
                matches!(arm, DenseArm::D0bl | DenseArm::P8bl),
            );
            multi_stats = stats;
            let (graph_summary, nulls, null_work) = null_analysis(&dense, bits, seed);
            let Dense2lpCollector {
                base,
                pool,
                graph: signed_graph,
                partials,
                failed_partial_replay,
            } = dense;
            let signed = signed_graph.stats().clone();
            (
                base,
                Some(pool),
                partials,
                signed.accepted_edges,
                0,
                table_entries,
                failed_partial_replay,
                Some(graph_summary),
                Some(signed),
                Some(nulls),
                null_work,
                None,
            )
        }
        DenseArm::D1 | DenseArm::C => {
            let mode = if matches!(arm, DenseArm::D1) {
                StructuredMode::D1
            } else {
                StructuredMode::C
            };
            let (dense, preflight, reporter_work, retries, table_entries) = structured_arm(
                PublicInstance::from_raw(&instance),
                b,
                pool_size,
                bits,
                seed,
                mode,
            );
            let (graph_summary, nulls, null_work) = null_analysis(&dense, bits, seed);
            let Dense2lpCollector {
                base,
                pool,
                graph: signed_graph,
                partials,
                failed_partial_replay,
            } = dense;
            let signed = signed_graph.stats().clone();
            (
                base,
                Some(pool),
                partials,
                signed.accepted_edges,
                0,
                table_entries,
                failed_partial_replay,
                Some(graph_summary),
                Some(signed),
                Some(nulls),
                null_work,
                Some((preflight, reporter_work, retries)),
            )
        }
    };
    let replay = replay_document(&collector, pool.as_ref(), &partials);
    let closure_only = matches!(
        arm,
        DenseArm::D0c
            | DenseArm::P8c
            | DenseArm::D0j
            | DenseArm::P8j
            | DenseArm::D0w
            | DenseArm::P8w
            | DenseArm::D0x
            | DenseArm::P8x
            | DenseArm::D0bx
            | DenseArm::P8bx
            | DenseArm::D0bs
            | DenseArm::P8bs
            | DenseArm::D0be
            | DenseArm::P8be
            | DenseArm::D0bn
            | DenseArm::P8bn
            | DenseArm::D0bc
            | DenseArm::P8bc
            | DenseArm::D0br
            | DenseArm::P8br
            | DenseArm::D0bt
            | DenseArm::P8bt
            | DenseArm::D0bl
            | DenseArm::P8bl
    );
    let replay_outcome = replay.verify_with_mode(match arm {
        DenseArm::D0x
        | DenseArm::P8x
        | DenseArm::D0bx
        | DenseArm::P8bx
        | DenseArm::D0bs
        | DenseArm::P8bs
        | DenseArm::D0be
        | DenseArm::P8be
        | DenseArm::D0bn
        | DenseArm::P8bn
        | DenseArm::D0bc
        | DenseArm::P8bc
        | DenseArm::D0br
        | DenseArm::P8br
        | DenseArm::D0bt
        | DenseArm::P8bt
        | DenseArm::D0bl
        | DenseArm::P8bl => ReplayMode::WideWindowedClosedRelations,
        DenseArm::D0w | DenseArm::P8w => ReplayMode::WindowedClosedRelations,
        DenseArm::D0j | DenseArm::P8j => ReplayMode::JacobianClosedRelations,
        DenseArm::D0c | DenseArm::P8c => ReplayMode::ClosedRelations,
        _ => ReplayMode::Full,
    });
    let correct = collector.recovered.map(|d| d == instance.d);
    let producer_work = collector.public.curve.work.snapshot();
    let work = producer_work
        .checked_add(replay_outcome.independent_work)
        .expect("charged work counter overflow");
    let candidate_policy = if closure_only {
        replay_outcome.partials_replayed == 0
            && replay_outcome.partial_candidates_not_replayed == partials.len()
            && replay_outcome.extra_terms_replayed == 0
    } else {
        replay_outcome.partials_replayed == partials.len()
            && replay_outcome.extra_terms_replayed == multi_stats.total_extra_terms
    };
    let complete = collector.complete()
        && work.complete_work() <= CAP
        && correct == Some(true)
        && replay_outcome.failed == 0
        && replay_outcome.partials_failed == 0
        && replay_outcome.replayed == collector.relations.len()
        && replay_outcome.extra_terms == multi_stats.total_extra_terms
        && candidate_policy
        && replay_outcome.target_replayed;
    let unique_edges = graph.as_ref().map(|summary| summary.edges).unwrap_or(0);
    let (reporter_preflight, reporter_work, pool_retries) = structured
        .map(|(preflight, work, retries)| (Some(preflight), Some(work), Some(retries)))
        .unwrap_or((None, None, None));
    let report = Report {
        schema: if matches!(arm, DenseArm::D0bl | DenseArm::P8bl) {
            "semaev-root-linked-base-row/v1"
        } else if matches!(arm, DenseArm::D0bt | DenseArm::P8bt) {
            "batched-pair-table-row/v1"
        } else if matches!(arm, DenseArm::D0br | DenseArm::P8br) {
            "reciprocal-rref-arithmetic-row/v1"
        } else if matches!(arm, DenseArm::D0bc | DenseArm::P8bc) {
            "cancelling-rref-arithmetic-row/v1"
        } else if matches!(arm, DenseArm::D0bn | DenseArm::P8bn) {
            "signed-rref-arithmetic-row/v1"
        } else if matches!(arm, DenseArm::D0be | DenseArm::P8be) {
            "reduced-rref-arithmetic-row/v1"
        } else if matches!(arm, DenseArm::D0bs | DenseArm::P8bs) {
            "sparse-rank-normalization-row/v1"
        } else if matches!(arm, DenseArm::D0bx | DenseArm::P8bx) {
            "combined-batched-wide-row/v1"
        } else if matches!(arm, DenseArm::D0b | DenseArm::P8b) {
            "batched-residuals-row/v1"
        } else if matches!(arm, DenseArm::D0x | DenseArm::P8x) {
            "wide-window-replay-row/v1"
        } else if matches!(arm, DenseArm::D0w | DenseArm::P8w) {
            "windowed-replay-row/v1"
        } else if matches!(arm, DenseArm::D0j | DenseArm::P8j) {
            "projective-replay-row/v1"
        } else if matches!(arm, DenseArm::D0c | DenseArm::P8c) {
            "closure-only-replay-row/v1"
        } else if matches!(arm, DenseArm::D0 | DenseArm::P4 | DenseArm::P8) {
            "replay-accounting-row/v1"
        } else if matches!(arm, DenseArm::B4 | DenseArm::B8) {
            "budgeted-multibase-walk-row/v1"
        } else if matches!(arm, DenseArm::M2 | DenseArm::M4) {
            "multibase-2lp-walk-row/v1"
        } else {
            "dense-2lp-relations-row/v1"
        },
        arm,
        bits,
        seed,
        p: collector.public.curve.p,
        r,
        b,
        pool_size,
        pair_table_entries: table_entries,
        accepted_edges: accepted,
        unique_edges,
        pool_accepted: accepted,
        pool_occupancy: occupancy,
        rank: collector.rank.rank(),
        independent: collector.independent,
        duplicates: collector.duplicates,
        trivial: collector.trivial,
        failed_replay: collector.failed_replay,
        failed_partial_replay,
        recovered: collector.recovered,
        correct,
        complete,
        complete_work: work.complete_work(),
        work_sensitivity_0: work.complete_work_with_inversion_weight(0),
        work_sensitivity_32: work.complete_work_with_inversion_weight(32),
        null_analysis_work: null_work.complete_work(),
        work,
        producer_work,
        independent_replay_work: replay_outcome.independent_work,
        null_work,
        graph,
        signed_graph: signed,
        nulls,
        replay: replay_outcome.clone(),
        base_period,
        base_budget,
        total_steps: multi_stats.total_steps,
        natural_steps: multi_stats.natural_steps,
        base_steps: multi_stats.base_steps,
        natural_partials: multi_stats.natural_partials,
        total_extra_terms: multi_stats.total_extra_terms,
        max_extra_terms: multi_stats.max_extra_terms,
        candidate_batches: multi_stats.candidate_batches,
    };
    (report, replay)
}

fn parse_arm(value: &str) -> DenseArm {
    match value {
        "pair" => DenseArm::Pair,
        "1lp" => DenseArm::OneLp,
        "dense2lp" => DenseArm::Dense2lp,
        "d0" => DenseArm::D0,
        "m2" => DenseArm::M2,
        "m4" => DenseArm::M4,
        "b4" => DenseArm::B4,
        "b8" => DenseArm::B8,
        "p4" => DenseArm::P4,
        "p8" => DenseArm::P8,
        "d0c" => DenseArm::D0c,
        "p8c" => DenseArm::P8c,
        "d0j" => DenseArm::D0j,
        "p8j" => DenseArm::P8j,
        "d0w" => DenseArm::D0w,
        "p8w" => DenseArm::P8w,
        "d0x" => DenseArm::D0x,
        "p8x" => DenseArm::P8x,
        "d0b" => DenseArm::D0b,
        "p8b" => DenseArm::P8b,
        "d0bx" => DenseArm::D0bx,
        "p8bx" => DenseArm::P8bx,
        "d0bs" => DenseArm::D0bs,
        "p8bs" => DenseArm::P8bs,
        "d0be" => DenseArm::D0be,
        "p8be" => DenseArm::P8be,
        "d0bn" => DenseArm::D0bn,
        "p8bn" => DenseArm::P8bn,
        "d0bc" => DenseArm::D0bc,
        "p8bc" => DenseArm::P8bc,
        "d0br" => DenseArm::D0br,
        "p8br" => DenseArm::P8br,
        "d0bt" => DenseArm::D0bt,
        "p8bt" => DenseArm::P8bt,
        "d0bl" => DenseArm::D0bl,
        "p8bl" => DenseArm::P8bl,
        _ => panic!("unknown arm"),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("cell") => {
            let bits = args[2].parse().unwrap();
            let seed = args[3].parse().unwrap();
            let arm = parse_arm(&args[4]);
            let (report, replay) = run_cell(bits, seed, arm);
            println!("{}", serde_json::to_string(&report).unwrap());
            if let Some(path) = args.get(5) {
                fs::write(path, serde_json::to_vec_pretty(&replay).unwrap()).unwrap();
            }
        }
        Some("replay") => {
            let bytes = fs::read(&args[2]).unwrap();
            let replay: ReplayDocument = serde_json::from_slice(&bytes).unwrap();
            let outcome = match args.get(3).map(String::as_str) {
                None => replay.verify(),
                Some("full") => replay.verify_with_mode(ReplayMode::Full),
                Some("closure") => replay.verify_with_mode(ReplayMode::ClosedRelations),
                Some("jacobian") => replay.verify_with_mode(ReplayMode::JacobianClosedRelations),
                Some("windowed") => replay.verify_with_mode(ReplayMode::WindowedClosedRelations),
                Some("wide") => replay.verify_with_mode(ReplayMode::WideWindowedClosedRelations),
                _ => panic!("replay mode must be full, closure, jacobian, windowed, or wide when present"),
            };
            println!("{}", serde_json::to_string(&outcome).unwrap());
        }
        Some("controls") => {
            println!("{{\"controls\":\"use focused Rust library tests\"}}");
        }
        _ => panic!(
            "usage: cell BITS SEED ARM [REPLAY_JSON] | replay FILE [closure|jacobian|windowed|wide] | controls"
        ),
    }
}

#[cfg(test)]
mod multibase_tests {
    use super::*;

    fn assert_tracked_point(public: &PublicInstance, base: &FactorBase, walk: &TrackedWalk) {
        let mut expected = public.curve.combine(&public.q, walk.walk.a, walk.walk.b);
        for (index, &coefficient) in walk.coefficients.iter().enumerate() {
            if coefficient != 0 {
                expected = public.curve.add_point(
                    &expected,
                    &public.curve.mul_signed(&base.points[index], coefficient),
                );
            }
        }
        assert_eq!(walk.walk.point, expected);
    }

    #[test]
    fn tracked_walk_periods_are_deterministic_and_replayable() {
        let raw = generate_instance(12, 11);
        let public = PublicInstance::from_raw(&raw);
        let base = FactorBase::build(&public.curve, 4).unwrap();
        for (period, expected_base_steps) in [(2, 10), (4, 5)] {
            let mut first = TrackedWalk::new(&public, 4, 12, 11, period);
            let mut second = TrackedWalk::new(&public, 4, 12, 11, period);
            for _ in 0..20 {
                first.step(&public, &base);
                second.step(&public, &base);
                assert_tracked_point(&public, &base, &first);
            }
            assert_eq!(first.steps, 20);
            assert_eq!(first.base_steps, expected_base_steps);
            assert_eq!(first.walk.a, second.walk.a);
            assert_eq!(first.walk.b, second.walk.b);
            assert_eq!(first.walk.point, second.walk.point);
            assert_eq!(first.coefficients, second.coefficients);
            assert_eq!(first.base_stream, second.base_stream);
            let extra = first.extra_coefficients(&public);
            assert!(extra.windows(2).all(|pair| pair[0].0 < pair[1].0));
            assert!(extra.iter().all(|term| term.1 != 0));
        }
    }

    #[test]
    fn zero_period_matches_original_walk() {
        let raw = generate_instance(12, 11);
        let public = PublicInstance::from_raw(&raw);
        let base = FactorBase::build(&public.curve, 4).unwrap();
        let mut tracked = TrackedWalk::new(&public, 4, 12, 11, 0);
        let mut original = Walk::new(&public, stream(0x64656e7365, 12, 11));
        for _ in 0..20 {
            tracked.step(&public, &base);
            original.step(&public);
            assert_eq!(tracked.walk.point, original.point);
            assert_eq!(tracked.walk.a, original.a);
            assert_eq!(tracked.walk.b, original.b);
        }
        assert_eq!(tracked.base_steps, 0);
        assert!(tracked
            .coefficients
            .iter()
            .all(|&coefficient| coefficient == 0));
    }

    #[test]
    fn planted_repeated_and_cancelling_steps_are_charged() {
        let raw = generate_instance(12, 11);
        let public = PublicInstance::from_raw(&raw);
        let base = FactorBase::build(&public.curve, 4).unwrap();
        let mut walk = TrackedWalk::new(&public, 4, 12, 11, 2);
        walk.base_step(&public, &base, 0, 1);
        walk.base_step(&public, &base, 0, -1);
        walk.base_step(&public, &base, 1, 1);
        walk.base_step(&public, &base, 1, 1);
        assert_eq!(walk.coefficients, vec![0, 2, 0, 0]);
        assert_eq!(walk.base_steps, 4);
        assert_eq!(walk.extra_coefficients(&public), vec![(1, -2)]);
        assert_tracked_point(&public, &base, &walk);
        walk.walk.point = residual_walk::Pt::INFINITY;
        let before = public.curve.work.snapshot();
        walk.base_step(&public, &base, 2, -1);
        let after = public.curve.work.snapshot();
        assert_eq!(after.fp_add, before.fp_add + 1);
        assert!(after.scalar_ops > before.scalar_ops);
    }

    #[test]
    fn independent_replay_rejects_every_extra_mutation() {
        let raw = generate_instance(12, 11);
        let public = PublicInstance::from_raw(&raw);
        let base = FactorBase::build(&public.curve, 4).unwrap();
        let pool = cryptanalysis_suite::cryptanalysis::quasilinear_relations::build_disjoint_pool(
            &public.curve,
            &base,
            6,
        )
        .unwrap();
        let mut target = base.points[0];
        target = public
            .curve
            .add_point(&target, &public.curve.mul_signed(&base.points[0], -2));
        target = public
            .curve
            .add_point(&target, &public.curve.mul_signed(&base.points[1], 2));
        target = public
            .curve
            .add_point(&target, &public.curve.mul_signed(&base.points[2], -1));
        target = public.curve.add_point(&target, &pool.points[0]);
        target = public.curve.add_point(&target, &pool.points[1]);
        let da = (0..public.curve.r)
            .find(|&scalar| public.curve.mul_point(&public.curve.g, scalar) == target)
            .unwrap();
        let partial = PartialRelation {
            da,
            db: 0,
            base_index: 0,
            base_coefficient: 1,
            u: 0,
            su: 1,
            v: 1,
            sv: 1,
            extra_base_coefficients: vec![(0, -2), (1, 2), (2, -1)],
        };
        let collector = BaseCollector::new(public, base);
        let document = replay_document(&collector, Some(&pool), &[partial]);
        let outcome = document.verify();
        assert_eq!(outcome.partials_replayed, 1);
        assert_eq!(outcome.extra_terms_replayed, 3);
        for index in 0..3 {
            let mut mutated = document.clone();
            mutated.partials[0].extra_base_coefficients[index].1 += 1;
            assert_eq!(mutated.verify().partials_failed, 1);
        }
        let mut out_of_range = document.clone();
        let base_len = out_of_range.factor_base.len();
        out_of_range.partials[0].extra_base_coefficients[0].0 = base_len;
        assert_eq!(out_of_range.verify().partials_failed, 1);
        let mut unsorted = document.clone();
        unsorted.partials[0].extra_base_coefficients.swap(0, 1);
        assert_eq!(unsorted.verify().partials_failed, 1);
        let mut zero = document;
        zero.partials[0].extra_base_coefficients[2].1 = 0;
        assert_eq!(zero.verify().partials_failed, 1);
    }

    #[test]
    fn setup_primed_cell_replays_extras_and_step_counters() {
        let (report, replay) = run_cell(12, 11, DenseArm::P4);
        assert!(report.complete);
        assert_eq!(report.base_steps, 4);
        assert_eq!(report.base_budget, 4);
        assert_eq!(report.total_steps, report.natural_steps + report.base_steps);
        assert!(report.total_extra_terms > 0);
        assert!(report.max_extra_terms <= 4);
        let outcome = replay.verify();
        assert!(outcome.target_replayed);
        assert_eq!(outcome.partials_failed, 0);
        assert_eq!(outcome.extra_terms_replayed, report.total_extra_terms);
        assert!(report.independent_replay_work.fp_mul > 0);
        assert!(report.independent_replay_work.fp_sqr > 0);
        assert!(report.independent_replay_work.fp_inv > 0);
        assert_eq!(
            report.replay.independent_work,
            report.independent_replay_work
        );
        assert_eq!(
            report.work,
            report
                .producer_work
                .checked_add(report.independent_replay_work)
                .unwrap()
        );
        assert_eq!(report.work.complete_work(), report.complete_work);
        assert_eq!(
            OperationCounts {
                fp_mul: u64::MAX,
                ..OperationCounts::default()
            }
            .checked_add(OperationCounts {
                fp_mul: 1,
                ..OperationCounts::default()
            }),
            None
        );
    }

    #[test]
    fn setup_priming_preserves_exact_d0_stream() {
        let raw = generate_instance(12, 11);
        let public = PublicInstance::from_raw(&raw);
        let base = FactorBase::build(&public.curve, 4).unwrap();
        for priming in [4, 8] {
            let mut primed = TrackedWalk::with_priming(&public, &base, 4, 12, 11, priming);
            let mut original = Walk::new(&public, stream(0x64656e7365, 12, 11));
            assert_eq!(primed.base_steps, priming);
            assert!(primed.extra_coefficients(&public).len() <= priming);
            assert_tracked_point(&public, &base, &primed);
            assert_eq!(primed.walk.a, original.a);
            assert_eq!(primed.walk.b, original.b);
            assert_eq!(primed.walk.state, original.state);
            for _ in 0..20 {
                primed.step(&public, &base);
                original.step(&public);
                assert_eq!(primed.walk.a, original.a);
                assert_eq!(primed.walk.b, original.b);
                assert_eq!(primed.walk.state, original.state);
                assert_tracked_point(&public, &base, &primed);
            }
        }
    }

    fn affine_from_jacobian(curve: &CountedCurve, point: JacobianPoint) -> residual_walk::Pt {
        if point.z == 0 {
            return residual_walk::Pt::INFINITY;
        }
        let inverse = curve.inv_f(point.z).unwrap();
        let z_squared = curve.mul_f(inverse, inverse);
        let z_cubed = curve.mul_f(z_squared, inverse);
        residual_walk::Pt::affine(
            curve.mul_f(point.x, z_squared),
            curve.mul_f(point.y, z_cubed),
        )
    }

    #[test]
    fn jacobian_matches_affine_for_subgroup_and_exceptions() {
        let raw = generate_instance(12, 11);
        let public = PublicInstance::from_raw(&raw);
        for scalar in 0..public.curve.r {
            let expected = public.curve.mul_point(&public.curve.g, scalar);
            let actual = jacobian_mul(&public.curve, public.curve.g, scalar);
            assert_eq!(affine_from_jacobian(&public.curve, actual), expected);
        }
        let point = jacobian_from_affine(public.curve.g);
        let before = public.curve.work.snapshot();
        let inverse = jacobian_neg(&public.curve, point);
        let after = public.curve.work.snapshot();
        assert_eq!(after.fp_add, before.fp_add + 1);
        assert_eq!(jacobian_add(&public.curve, point, inverse).z, 0);
        let doubled = jacobian_double(&public.curve, point);
        assert_eq!(
            affine_from_jacobian(&public.curve, doubled),
            public.curve.mul_point(&public.curve.g, 2)
        );
    }

    #[test]
    fn jacobian_replay_matches_affine_verdicts_without_inversions() {
        let (affine, affine_document) = run_cell(12, 11, DenseArm::P8c);
        let (projective, projective_document) = run_cell(12, 11, DenseArm::P8j);
        assert!(affine.complete && projective.complete);
        assert_eq!(affine.producer_work, projective.producer_work);
        assert_eq!(
            serde_json::to_vec(&affine_document).unwrap(),
            serde_json::to_vec(&projective_document).unwrap()
        );
        let outcome = projective_document.verify_with_mode(ReplayMode::JacobianClosedRelations);
        assert_eq!(outcome.replayed, outcome.relations);
        assert_eq!(outcome.failed, 0);
        assert!(outcome.target_replayed);
        assert_eq!(outcome.independent_work.fp_inv, 0);
        assert!(projective.complete_work < affine.complete_work);
        let mut mutated = projective_document;
        mutated.relations[0].da += 1;
        assert!(
            mutated
                .verify_with_mode(ReplayMode::JacobianClosedRelations)
                .failed
                > 0
        );
    }

    #[test]
    fn windowed_replay_matches_binary_for_subgroup_and_boundaries() {
        let raw = generate_instance(12, 11);
        let public = PublicInstance::from_raw(&raw);
        let tables = WindowedReplay::new(&public);
        assert_eq!(tables.table_additions, 28);
        for scalar in 0..public.curve.r {
            let expected_g = public.curve.mul_point(&public.curve.g, scalar);
            let actual_g = tables.mul(&public.curve, &tables.g, scalar);
            assert_eq!(affine_from_jacobian(&public.curve, actual_g), expected_g);
            let expected_q = public.curve.mul_point(&public.q, scalar);
            let actual_q = tables.mul(&public.curve, &tables.q, scalar);
            assert_eq!(affine_from_jacobian(&public.curve, actual_q), expected_q);
        }
    }

    #[test]
    fn windowed_replay_matches_binary_verdicts_and_charges_setup_once() {
        let (binary, binary_document) = run_cell(12, 11, DenseArm::P8j);
        let (windowed, windowed_document) = run_cell(12, 11, DenseArm::P8w);
        assert!(binary.complete && windowed.complete);
        assert_eq!(binary.producer_work, windowed.producer_work);
        assert_eq!(
            serde_json::to_vec(&binary_document).unwrap(),
            serde_json::to_vec(&windowed_document).unwrap()
        );
        let outcome = windowed_document.verify_with_mode(ReplayMode::WindowedClosedRelations);
        assert_eq!(outcome.replayed, outcome.relations);
        assert_eq!(outcome.failed, 0);
        assert!(outcome.target_replayed);
        assert_eq!(outcome.window_table_additions, 28);
        assert_eq!(outcome.independent_work.fp_inv, 0);
        assert!(windowed.complete_work < binary.complete_work);
        let mut mutated = windowed_document;
        mutated.relations[0].da += 1;
        assert!(
            mutated
                .verify_with_mode(ReplayMode::WindowedClosedRelations)
                .failed
                > 0
        );
    }

    #[test]
    fn batched_candidate_cell_preserves_documents_and_replay() {
        let (baseline, baseline_document) = run_cell(12, 11, DenseArm::D0);
        let (batched, batched_document) = run_cell(12, 11, DenseArm::D0b);
        assert!(baseline.complete, "baseline not admitted: {baseline:?}");
        assert!(batched.complete, "batched not admitted: {batched:?}");
        assert_eq!(baseline.candidate_batches, 0);
        assert!(batched.candidate_batches > 0);
        assert!(batched.candidate_batches <= batched.total_steps);
        assert_eq!(
            serde_json::to_vec(&baseline_document).unwrap(),
            serde_json::to_vec(&batched_document).unwrap()
        );
        assert_eq!(
            baseline.independent_replay_work,
            batched.independent_replay_work
        );
        assert!(batched.producer_work.fp_inv < baseline.producer_work.fp_inv);
        assert!(batched.complete_work < baseline.complete_work);
        let outcome = batched_document.verify();
        assert_eq!(outcome.replayed, outcome.relations);
        assert_eq!(outcome.partials_replayed, outcome.partials);
        assert!(outcome.target_replayed);
    }

    #[test]
    fn combined_batched_wide_cell_preserves_documents_and_replay() {
        let (baseline, baseline_document) = run_cell(12, 11, DenseArm::D0x);
        let (combined, combined_document) = run_cell(12, 11, DenseArm::D0bx);
        assert!(baseline.complete, "baseline not admitted: {baseline:?}");
        assert!(combined.complete, "combined not admitted: {combined:?}");
        assert_eq!(baseline.candidate_batches, 0);
        assert!(combined.candidate_batches > 0);
        assert!(combined.candidate_batches <= combined.total_steps);
        assert_eq!(
            serde_json::to_vec(&baseline_document).unwrap(),
            serde_json::to_vec(&combined_document).unwrap()
        );
        assert_eq!(
            baseline.independent_replay_work,
            combined.independent_replay_work
        );
        assert!(combined.producer_work.fp_inv < baseline.producer_work.fp_inv);
        assert!(combined.complete_work < baseline.complete_work);
        let outcome = combined_document.verify_with_mode(ReplayMode::WideWindowedClosedRelations);
        assert_eq!(outcome.replayed, outcome.relations);
        assert_eq!(outcome.partials_replayed, 0);
        assert_eq!(outcome.partial_candidates_not_replayed, outcome.partials);
        assert!(outcome.target_replayed);
        assert_eq!(outcome.window_table_additions, 508);
        assert_eq!(outcome.independent_work.fp_inv, 0);
    }

    #[test]
    fn cancelling_rref_cell_preserves_documents_and_replay() {
        let (baseline, baseline_document) = run_cell(12, 11, DenseArm::D0bn);
        let (cancelling, cancelling_document) = run_cell(12, 11, DenseArm::D0bc);
        assert!(baseline.complete, "baseline not admitted: {baseline:?}");
        assert!(
            cancelling.complete,
            "cancelling not admitted: {cancelling:?}"
        );
        assert_eq!(
            serde_json::to_vec(&baseline_document).unwrap(),
            serde_json::to_vec(&cancelling_document).unwrap()
        );
        assert_eq!(
            baseline.independent_replay_work,
            cancelling.independent_replay_work
        );
        assert_eq!(baseline.rank, cancelling.rank);
        assert_eq!(baseline.recovered, cancelling.recovered);
        assert!(cancelling.producer_work.scalar_ops < baseline.producer_work.scalar_ops);
        assert!(cancelling.complete_work < baseline.complete_work);
        let outcome = cancelling_document.verify_with_mode(ReplayMode::WideWindowedClosedRelations);
        assert_eq!(outcome.replayed, outcome.relations);
        assert_eq!(outcome.partials_replayed, 0);
        assert_eq!(outcome.partial_candidates_not_replayed, outcome.partials);
        assert!(outcome.target_replayed);
        assert_eq!(outcome.window_table_additions, 508);
        assert_eq!(outcome.independent_work.fp_inv, 0);
    }

    #[test]
    fn reciprocal_rref_cell_preserves_documents_and_saves_one_per_pivot() {
        let (baseline, baseline_document) = run_cell(12, 11, DenseArm::D0bc);
        let (reciprocal, reciprocal_document) = run_cell(12, 11, DenseArm::D0br);
        assert!(baseline.complete, "baseline not admitted: {baseline:?}");
        assert!(
            reciprocal.complete,
            "reciprocal not admitted: {reciprocal:?}"
        );
        assert_eq!(
            serde_json::to_vec(&baseline_document).unwrap(),
            serde_json::to_vec(&reciprocal_document).unwrap()
        );
        assert_eq!(
            baseline.independent_replay_work,
            reciprocal.independent_replay_work
        );
        assert_eq!(baseline.rank, reciprocal.rank);
        assert_eq!(baseline.recovered, reciprocal.recovered);
        let scalar_saving = baseline.producer_work.scalar_ops - reciprocal.producer_work.scalar_ops;
        assert!(scalar_saving > 0 && scalar_saving <= baseline.rank as u64);
        assert_eq!(
            baseline.complete_work - reciprocal.complete_work,
            scalar_saving
        );
        let outcome = reciprocal_document.verify_with_mode(ReplayMode::WideWindowedClosedRelations);
        assert_eq!(outcome.replayed, outcome.relations);
        assert_eq!(outcome.partials_replayed, 0);
        assert_eq!(outcome.partial_candidates_not_replayed, outcome.partials);
        assert!(outcome.target_replayed);
        assert_eq!(outcome.window_table_additions, 508);
        assert_eq!(outcome.independent_work.fp_inv, 0);
    }

    #[test]
    fn root_linked_base_cell_recovers_and_replays() {
        let (baseline, baseline_document) = run_cell(12, 11, DenseArm::D0bt);
        let (linked, linked_document) = run_cell(12, 11, DenseArm::D0bl);
        assert!(baseline.complete, "baseline not admitted: {baseline:?}");
        assert!(linked.complete, "linked not admitted: {linked:?}");
        assert_eq!(baseline.rank, linked.rank);
        assert_eq!(baseline.recovered, linked.recovered);
        let baseline_coordinates: Vec<_> = baseline_document
            .factor_base
            .iter()
            .map(|point| (point.x, point.y))
            .collect();
        let linked_coordinates: Vec<_> = linked_document
            .factor_base
            .iter()
            .map(|point| (point.x, point.y))
            .collect();
        assert_ne!(baseline_coordinates, linked_coordinates);
        let outcome = linked_document.verify_with_mode(ReplayMode::WideWindowedClosedRelations);
        assert_eq!(outcome.replayed, outcome.relations);
        assert_eq!(outcome.partials_replayed, 0);
        assert_eq!(outcome.partial_candidates_not_replayed, outcome.partials);
        assert!(outcome.target_replayed);
        assert_eq!(outcome.window_table_additions, 508);
        assert_eq!(outcome.independent_work.fp_inv, 0);
    }

    #[test]
    fn batched_pair_table_cell_preserves_documents_and_replay() {
        let (baseline, baseline_document) = run_cell(12, 11, DenseArm::D0br);
        let (batched, batched_document) = run_cell(12, 11, DenseArm::D0bt);
        assert!(baseline.complete, "baseline not admitted: {baseline:?}");
        assert!(batched.complete, "batched not admitted: {batched:?}");
        assert_eq!(
            serde_json::to_vec(&baseline_document).unwrap(),
            serde_json::to_vec(&batched_document).unwrap()
        );
        assert_eq!(
            baseline.independent_replay_work,
            batched.independent_replay_work
        );
        assert_eq!(baseline.rank, batched.rank);
        assert_eq!(baseline.recovered, batched.recovered);
        assert_eq!(baseline.pair_table_entries, batched.pair_table_entries);
        assert!(batched.producer_work.fp_inv < baseline.producer_work.fp_inv);
        assert!(batched.producer_work.fp_mul > baseline.producer_work.fp_mul);
        assert!(batched.complete_work < baseline.complete_work);
        let outcome = batched_document.verify_with_mode(ReplayMode::WideWindowedClosedRelations);
        assert_eq!(outcome.replayed, outcome.relations);
        assert_eq!(outcome.partials_replayed, 0);
        assert_eq!(outcome.partial_candidates_not_replayed, outcome.partials);
        assert!(outcome.target_replayed);
        assert_eq!(outcome.window_table_additions, 508);
        assert_eq!(outcome.independent_work.fp_inv, 0);
    }

    #[test]
    fn signed_rref_cell_preserves_documents_and_replay() {
        let (baseline, baseline_document) = run_cell(12, 11, DenseArm::D0be);
        let (signed, signed_document) = run_cell(12, 11, DenseArm::D0bn);
        assert!(baseline.complete, "baseline not admitted: {baseline:?}");
        assert!(signed.complete, "signed not admitted: {signed:?}");
        assert_eq!(
            serde_json::to_vec(&baseline_document).unwrap(),
            serde_json::to_vec(&signed_document).unwrap()
        );
        assert_eq!(
            baseline.independent_replay_work,
            signed.independent_replay_work
        );
        assert_eq!(baseline.rank, signed.rank);
        assert_eq!(baseline.recovered, signed.recovered);
        assert!(signed.producer_work.scalar_ops < baseline.producer_work.scalar_ops);
        assert!(signed.complete_work < baseline.complete_work);
        let outcome = signed_document.verify_with_mode(ReplayMode::WideWindowedClosedRelations);
        assert_eq!(outcome.replayed, outcome.relations);
        assert_eq!(outcome.partials_replayed, 0);
        assert_eq!(outcome.partial_candidates_not_replayed, outcome.partials);
        assert!(outcome.target_replayed);
        assert_eq!(outcome.window_table_additions, 508);
        assert_eq!(outcome.independent_work.fp_inv, 0);
    }

    #[test]
    fn reduced_rref_cell_preserves_documents_and_replay() {
        let (baseline, baseline_document) = run_cell(12, 11, DenseArm::D0bs);
        let (reduced, reduced_document) = run_cell(12, 11, DenseArm::D0be);
        assert!(baseline.complete, "baseline not admitted: {baseline:?}");
        assert!(reduced.complete, "reduced not admitted: {reduced:?}");
        assert_eq!(
            serde_json::to_vec(&baseline_document).unwrap(),
            serde_json::to_vec(&reduced_document).unwrap()
        );
        assert_eq!(
            baseline.independent_replay_work,
            reduced.independent_replay_work
        );
        assert_eq!(baseline.rank, reduced.rank);
        assert_eq!(baseline.recovered, reduced.recovered);
        assert!(reduced.producer_work.scalar_ops < baseline.producer_work.scalar_ops);
        assert!(reduced.complete_work < baseline.complete_work);
        let outcome = reduced_document.verify_with_mode(ReplayMode::WideWindowedClosedRelations);
        assert_eq!(outcome.replayed, outcome.relations);
        assert_eq!(outcome.partials_replayed, 0);
        assert_eq!(outcome.partial_candidates_not_replayed, outcome.partials);
        assert!(outcome.target_replayed);
        assert_eq!(outcome.window_table_additions, 508);
        assert_eq!(outcome.independent_work.fp_inv, 0);
    }

    #[test]
    fn sparse_normalized_cell_preserves_documents_and_replay() {
        let (baseline, baseline_document) = run_cell(12, 11, DenseArm::D0bx);
        let (sparse, sparse_document) = run_cell(12, 11, DenseArm::D0bs);
        assert!(baseline.complete, "baseline not admitted: {baseline:?}");
        assert!(sparse.complete, "sparse not admitted: {sparse:?}");
        assert_eq!(
            serde_json::to_vec(&baseline_document).unwrap(),
            serde_json::to_vec(&sparse_document).unwrap()
        );
        assert_eq!(
            baseline.independent_replay_work,
            sparse.independent_replay_work
        );
        assert_eq!(baseline.rank, sparse.rank);
        assert_eq!(baseline.recovered, sparse.recovered);
        assert!(sparse.producer_work.scalar_ops < baseline.producer_work.scalar_ops);
        assert!(sparse.complete_work < baseline.complete_work);
        let outcome = sparse_document.verify_with_mode(ReplayMode::WideWindowedClosedRelations);
        assert_eq!(outcome.replayed, outcome.relations);
        assert_eq!(outcome.partials_replayed, 0);
        assert_eq!(outcome.partial_candidates_not_replayed, outcome.partials);
        assert!(outcome.target_replayed);
        assert_eq!(outcome.window_table_additions, 508);
        assert_eq!(outcome.independent_work.fp_inv, 0);
    }

    #[test]
    fn wide_windowed_replay_matches_width4_for_subgroup() {
        let raw = generate_instance(12, 11);
        let public = PublicInstance::from_raw(&raw);
        let tables = WideWindowedReplay::new(&public);
        assert_eq!(tables.table_additions, 508);
        for scalar in 0..public.curve.r {
            let expected_g = public.curve.mul_point(&public.curve.g, scalar);
            let actual_g = tables.mul(&public.curve, &tables.g, scalar);
            assert_eq!(affine_from_jacobian(&public.curve, actual_g), expected_g);
            let expected_q = public.curve.mul_point(&public.q, scalar);
            let actual_q = tables.mul(&public.curve, &tables.q, scalar);
            assert_eq!(affine_from_jacobian(&public.curve, actual_q), expected_q);
        }
    }

    #[test]
    fn wide_windowed_replay_matches_width4_verdicts_and_charges_setup() {
        let (windowed, windowed_document) = run_cell(12, 11, DenseArm::P8w);
        let (wide, wide_document) = run_cell(12, 11, DenseArm::P8x);
        assert!(windowed.complete && wide.complete);
        assert_eq!(windowed.producer_work, wide.producer_work);
        assert_eq!(
            serde_json::to_vec(&windowed_document).unwrap(),
            serde_json::to_vec(&wide_document).unwrap()
        );
        let outcome = wide_document.verify_with_mode(ReplayMode::WideWindowedClosedRelations);
        assert_eq!(outcome.replayed, outcome.relations);
        assert_eq!(outcome.failed, 0);
        assert!(outcome.target_replayed);
        assert_eq!(outcome.window_table_additions, 508);
        assert_eq!(outcome.independent_work.fp_inv, 0);
        assert!(wide.complete_work > 0);
        let mut mutated = wide_document;
        mutated.relations[0].da += 1;
        assert!(
            mutated
                .verify_with_mode(ReplayMode::WideWindowedClosedRelations)
                .failed
                > 0
        );
    }

    #[test]
    fn closure_replay_preserves_rank_relations_and_charges_only_closed() {
        let (full, full_document) = run_cell(12, 11, DenseArm::P8);
        let (closed, closed_document) = run_cell(12, 11, DenseArm::P8c);
        assert!(full.complete && closed.complete);
        assert_eq!(full.producer_work, closed.producer_work);
        assert_eq!(
            serde_json::to_vec(&full_document).unwrap(),
            serde_json::to_vec(&closed_document).unwrap()
        );
        let full_outcome = full_document.verify();
        let closed_outcome = closed_document.verify_with_mode(ReplayMode::ClosedRelations);
        assert_eq!(closed_outcome.replayed, closed_outcome.relations);
        assert_eq!(closed_outcome.failed, 0);
        assert!(closed_outcome.target_replayed);
        assert_eq!(closed_outcome.partials_replayed, 0);
        assert_eq!(
            closed_outcome.partial_candidates_not_replayed,
            full_outcome.partials
        );
        assert!(
            closed_outcome.independent_work.complete_work()
                < full_outcome.independent_work.complete_work()
        );
        assert!(closed.complete_work < full.complete_work);
        let mut mutated = closed_document;
        mutated.relations[0].da += 1;
        assert!(mutated.verify_with_mode(ReplayMode::ClosedRelations).failed > 0);
    }

    #[test]
    fn budget_exhaustion_freezes_coefficients_and_base_stream() {
        let raw = generate_instance(12, 11);
        let public = PublicInstance::from_raw(&raw);
        let base = FactorBase::build(&public.curve, 4).unwrap();
        for budget in [4, 8] {
            let mut walk = TrackedWalk::with_budget(&public, 4, 12, 11, 2, budget);
            let mut frozen = None;
            for step in 1..=30 {
                walk.step(&public, &base);
                assert_tracked_point(&public, &base, &walk);
                assert_eq!(walk.base_steps, (step / 2).min(budget));
                if step == 2 * budget {
                    frozen = Some((walk.coefficients.clone(), walk.base_stream));
                }
                if step > 2 * budget {
                    let (coefficients, stream) = frozen.as_ref().unwrap();
                    assert_eq!(&walk.coefficients, coefficients);
                    assert_eq!(walk.base_stream, *stream);
                }
                assert!(walk.extra_coefficients(&public).len() <= budget);
            }
            assert_eq!(walk.base_steps, budget);
            assert_eq!(walk.steps - walk.base_steps, 30 - budget);
        }
    }
}
