use std::collections::HashMap;
use std::fs;

use cryptanalysis_suite::cryptanalysis::dense_2lp_relations::{
    active_graph, erdos_renyi, rewire, splitmix64, BaseCollector, Dense2lpCollector, GraphSummary,
    PartialRelation, SignedGraphStats,
};
use cryptanalysis_suite::cryptanalysis::quasilinear_relations::{
    batch_invert, build_disjoint_pool, generate_instance, s3_coefficients, FactorBase,
    OperationCounts, PublicInstance, Relation, Work,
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
    null_work: OperationCounts,
    graph: Option<GraphSummary>,
    signed_graph: Option<SignedGraphStats>,
    nulls: Option<NullSummary>,
    replay: ReplayOutcome,
    independent_replay_group_ops: u64,
    base_period: usize,
    total_steps: usize,
    natural_steps: usize,
    base_steps: usize,
    natural_partials: usize,
    total_extra_terms: usize,
    max_extra_terms: usize,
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
    steps: usize,
    base_steps: usize,
    base_stream: u64,
}

impl TrackedWalk {
    fn new(public: &PublicInstance, b: usize, bits: u32, seed: u64, base_period: usize) -> Self {
        Self {
            walk: Walk::new(public, stream(0x64656e7365, bits, seed)),
            coefficients: vec![0; b],
            base_period,
            steps: 0,
            base_steps: 0,
            base_stream: stream(0x6261736573746570, bits, seed),
        }
    }

    fn step(&mut self, public: &PublicInstance, base: &FactorBase) {
        self.steps += 1;
        if self.base_period > 0 && self.steps % self.base_period == 0 {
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
}

fn dense_arm(
    public: PublicInstance,
    b: usize,
    pool_size: usize,
    bits: u32,
    seed: u64,
    base_period: usize,
) -> (Dense2lpCollector, usize, MultiBaseStats) {
    let base = FactorBase::build(&public.curve, b).expect("frozen factor base");
    let pool = build_disjoint_pool(&public.curve, &base, pool_size).expect("frozen pool");
    let mut table: HashMap<residual_walk::Pt, Vec<PairTerm>> = HashMap::new();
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
    let table_entries = table.values().map(Vec::len).sum();
    let mut collector = Dense2lpCollector::new(public, base, pool);
    let mut walk = TrackedWalk::new(&collector.base.public, b, bits, seed, base_period);
    let mut stats = MultiBaseStats::default();
    while !collector.base.complete() && collector.base.public.curve.work.complete_work() <= CAP {
        walk.step(&collector.base.public, &collector.base.base);
        if walk.walk.point.inf {
            continue;
        }
        for i in 0..b {
            let residual = collector
                .base
                .public
                .curve
                .sub_point(&walk.walk.point, &collector.base.base.points[i]);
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
                let extra_base_coefficients = if base_period > 0 {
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

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
struct ReplayOutcome {
    relations: usize,
    replayed: usize,
    failed: usize,
    partials: usize,
    partials_replayed: usize,
    partials_failed: usize,
    extra_terms: usize,
    extra_terms_replayed: usize,
    target_replayed: bool,
    independent_group_ops: u64,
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

impl ReplayDocument {
    fn verify(&self) -> ReplayOutcome {
        let curve =
            residual_walk::Curve::new(self.p, self.a, self.b, self.r, point(self.g.clone()));
        let instance = residual_walk::Instance {
            curve,
            q: point(self.q.clone()),
            d: 0,
            aut: None,
        };
        let base = residual_walk::FactorBase::build(&instance.curve, self.factor_base.len());
        let expected: Vec<_> = self.factor_base.iter().cloned().map(point).collect();
        assert_eq!(base.points, expected);
        let pool: Vec<_> = self.pool.iter().cloned().map(point).collect();
        assert!(pool.iter().all(|point| instance.curve.is_on_curve(point)));
        let mut outcome = ReplayOutcome {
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
            let relation = residual_walk::Relation {
                da: relation.da,
                db: relation.db,
                coeffs: relation.coeffs.clone(),
                factored: None,
            };
            if relation.verify(&instance, &base) {
                outcome.replayed += 1;
            } else {
                outcome.failed += 1;
            }
        }
        for partial in &self.partials {
            let valid = partial.u < pool.len()
                && partial.v < pool.len()
                && partial.base_index < base.points.len()
                && {
                    let mut acc = instance.curve.combine(&instance.q, partial.da, partial.db);
                    acc = instance.curve.sub(
                        &acc,
                        &instance
                            .curve
                            .mul_signed(&base.points[partial.base_index], partial.base_coefficient),
                    );
                    let mut extras_valid = true;
                    let mut previous_index = None;
                    for &(index, coefficient) in &partial.extra_base_coefficients {
                        if coefficient == 0
                            || index >= base.points.len()
                            || previous_index.is_some_and(|previous| previous >= index)
                        {
                            extras_valid = false;
                            break;
                        }
                        acc = instance.curve.sub(
                            &acc,
                            &instance.curve.mul_signed(&base.points[index], coefficient),
                        );
                        previous_index = Some(index);
                    }
                    acc = instance.curve.sub(
                        &acc,
                        &instance.curve.mul_signed(&pool[partial.u], partial.su),
                    );
                    acc = instance.curve.sub(
                        &acc,
                        &instance.curve.mul_signed(&pool[partial.v], partial.sv),
                    );
                    extras_valid && acc.inf
                };
            if valid {
                outcome.partials_replayed += 1;
                outcome.extra_terms_replayed += partial.extra_base_coefficients.len();
            } else {
                outcome.partials_failed += 1;
            }
        }
        outcome.target_replayed = self
            .recovered
            .map(|d| instance.curve.mul(&instance.curve.g, d) == instance.q)
            .unwrap_or(false);
        outcome.independent_group_ops = instance.curve.ops();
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
        DenseArm::Dense2lp | DenseArm::D0 | DenseArm::M2 | DenseArm::M4 => {
            base_period = match arm {
                DenseArm::M2 => 2,
                DenseArm::M4 => 4,
                _ => 0,
            };
            let (dense, table_entries, stats) = dense_arm(
                PublicInstance::from_raw(&instance),
                b,
                pool_size,
                bits,
                seed,
                base_period,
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
    let replay_outcome = replay.verify();
    let correct = collector.recovered.map(|d| d == instance.d);
    let work = collector.public.curve.work.snapshot();
    let complete = collector.complete()
        && correct == Some(true)
        && replay_outcome.failed == 0
        && replay_outcome.partials_failed == 0
        && replay_outcome.replayed == collector.relations.len()
        && replay_outcome.partials_replayed == partials.len()
        && replay_outcome.extra_terms == multi_stats.total_extra_terms
        && replay_outcome.extra_terms_replayed == multi_stats.total_extra_terms
        && replay_outcome.target_replayed;
    let unique_edges = graph.as_ref().map(|summary| summary.edges).unwrap_or(0);
    let (reporter_preflight, reporter_work, pool_retries) = structured
        .map(|(preflight, work, retries)| (Some(preflight), Some(work), Some(retries)))
        .unwrap_or((None, None, None));
    let report = Report {
        schema: if matches!(arm, DenseArm::D0 | DenseArm::M2 | DenseArm::M4) {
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
        null_work,
        graph,
        signed_graph: signed,
        nulls,
        replay: replay_outcome.clone(),
        independent_replay_group_ops: replay_outcome.independent_group_ops,
        base_period,
        total_steps: multi_stats.total_steps,
        natural_steps: multi_stats.natural_steps,
        base_steps: multi_stats.base_steps,
        natural_partials: multi_stats.natural_partials,
        total_extra_terms: multi_stats.total_extra_terms,
        max_extra_terms: multi_stats.max_extra_terms,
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
            println!("{}", serde_json::to_string(&replay.verify()).unwrap());
        }
        Some("controls") => {
            println!("{{\"controls\":\"use focused Rust library tests\"}}");
        }
        _ => panic!("usage: cell BITS SEED ARM [REPLAY_JSON] | replay FILE | controls"),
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
}
