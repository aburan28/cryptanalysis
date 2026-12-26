use std::collections::HashMap;
use std::fs;

use cryptanalysis_suite::cryptanalysis::quasilinear_relations::{
    batch_invert, build_disjoint_pool, generate_instance, record_s3_trace, s3_coefficients,
    s3_on_curve_trace, scalar_inverse, solve_sge_wiedemann, verify_relation_capped, Arm,
    FactorBase, LinearAlgebraError, LinearAlgebraStats, PublicInstance, Relation, Work,
    DEFAULT_WORK_CAP,
};
use cryptanalysis_suite::cryptanalysis::residual_walk;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize)]
struct Report {
    schema: &'static str,
    arm: Arm,
    trace_variant: &'static str,
    bits: u32,
    seed: u64,
    beta: f64,
    p: u64,
    r: u64,
    b: usize,
    d_solv: u32,
    trace_muls_per_trial: Option<f64>,
    eligible_sub_rho: bool,
    complete: bool,
    status: String,
    cap: u64,
    cap_exceeded: bool,
    candidate_generation_defect: bool,
    la_status: String,
    rank: usize,
    indep_rank: usize,
    independent: usize,
    duplicates: usize,
    failed_replay: usize,
    recovered: Option<u64>,
    correct: Option<bool>,
    raw_hits: u64,
    quadratics: u64,
    split_discriminants: u64,
    root_tests: u64,
    root_base_memberships: u64,
    pool_root_memberships: u64,
    full_relations: u64,
    full_independent: u64,
    pool_cycle_relations: u64,
    pool_cycle_independent: u64,
    multipoint_comparisons: u64,
    multipoint_mismatches: u64,
    identity_control_pass: bool,
    pool_accepted: u64,
    pool_occupancy: usize,
    pool_components: usize,
    pool_cycle_rank: u64,
    pool_trivial_collisions: u64,
    pool_nontrivial_collisions: u64,
    collection_work: u64,
    la_work: u64,
    linear_algebra: Option<LinearAlgebraStats>,
    total_work: u64,
    independent_replay_work: u64,
    factor_base_reconstruction_work: u64,
    final_target_replay_work: u64,
    rho_work: u64,
    rho_correct: bool,
    ratio_vs_rho: Option<f64>,
    work: cryptanalysis_suite::cryptanalysis::quasilinear_relations::OperationCounts,
    relations: Vec<Relation>,
    replay: ReplayOutcome,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RelationOrigin {
    Pair,
    Full,
    Pool,
}

#[derive(Clone, Debug, Default, Serialize)]
struct PoolStats {
    accepted: u64,
    occupancy: usize,
    components: usize,
    cycle_rank: u64,
    trivial_collisions: u64,
    nontrivial_collisions: u64,
}

#[derive(Clone, Debug, Hash, PartialEq, Eq)]
enum PoolNode {
    Base(usize),
    Residual(residual_walk::Pt),
}

#[derive(Debug)]
struct PoolTracker {
    partials: HashMap<residual_walk::Pt, Relation>,
    nodes: HashMap<PoolNode, usize>,
    parent: Vec<usize>,
    stats: PoolStats,
}

impl PoolTracker {
    fn new() -> Self {
        Self {
            partials: HashMap::new(),
            nodes: HashMap::new(),
            parent: Vec::new(),
            stats: PoolStats::default(),
        }
    }

    fn node(&mut self, work: &Work, node: PoolNode) -> usize {
        work.probe();
        if let Some(&index) = self.nodes.get(&node) {
            return index;
        }
        let index = self.parent.len();
        self.parent.push(index);
        self.nodes.insert(node, index);
        self.stats.components += 1;
        index
    }

    fn root(&mut self, mut index: usize) -> usize {
        while self.parent[index] != index {
            index = self.parent[index];
        }
        index
    }

    fn insert(
        &mut self,
        work: &Work,
        r: u64,
        base_index: usize,
        residual: residual_walk::Pt,
        relation: Relation,
    ) -> Option<Relation> {
        let base = self.node(work, PoolNode::Base(base_index));
        let residual_node = self.node(work, PoolNode::Residual(residual));
        let base_root = self.root(base);
        let residual_root = self.root(residual_node);
        work.filter();
        if base_root != residual_root {
            self.parent[base_root] = residual_root;
            self.stats.components -= 1;
        }
        self.stats.accepted += 1;
        work.probe();
        let previous = self.partials.insert(residual, relation.clone());
        self.stats.occupancy = self.partials.len();
        self.stats.cycle_rank =
            self.stats.accepted - (self.nodes.len() - self.stats.components) as u64;
        let previous = previous?;
        work.filter();
        if previous == relation {
            self.stats.trivial_collisions += 1;
            return None;
        }
        self.stats.nontrivial_collisions += 1;
        Some(Relation::subtract(work, r, &relation, &previous))
    }
}

struct Collector {
    public: PublicInstance,
    base: FactorBase,
    rank: cryptanalysis_suite::cryptanalysis::quasilinear_relations::RankSystem,
    relations: Vec<Relation>,
    recovered: Option<u64>,
    independent: usize,
    duplicates: usize,
    failed_replay: usize,
    candidate_generation_defect: bool,
    status: String,
    la_status: String,
    cap: u64,
    full_relations: u64,
    full_independent: u64,
    pool_cycle_relations: u64,
    pool_cycle_independent: u64,
    multipoint_comparisons: u64,
    multipoint_mismatches: u64,
    la_work: u64,
    la_stats: Option<LinearAlgebraStats>,
    trace_fp_muls: u64,
    trace_trials: u64,
    pool_accepted: u64,
    pool_occupancy: usize,
    root_tests: u64,
    root_base_memberships: u64,
    pool_root_memberships: u64,
    pool_stats: PoolStats,
}

impl Collector {
    fn new(public: PublicInstance, base: FactorBase, cap: u64) -> Self {
        Self {
            rank: cryptanalysis_suite::cryptanalysis::quasilinear_relations::RankSystem::new(
                public.curve.r,
                base.len() + 1,
            ),
            public,
            base,
            relations: Vec::new(),
            recovered: None,
            independent: 0,
            duplicates: 0,
            failed_replay: 0,
            candidate_generation_defect: false,
            status: "running".to_string(),
            la_status: "not_run".to_string(),
            cap,
            full_relations: 0,
            full_independent: 0,
            pool_cycle_relations: 0,
            pool_cycle_independent: 0,
            multipoint_comparisons: 0,
            multipoint_mismatches: 0,
            la_work: 0,
            la_stats: None,
            trace_fp_muls: 0,
            trace_trials: 0,
            pool_accepted: 0,
            pool_occupancy: 0,
            root_tests: 0,
            root_base_memberships: 0,
            pool_root_memberships: 0,
            pool_stats: PoolStats::default(),
        }
    }

    fn over_cap(&self) -> bool {
        self.public.curve.work.f_mul_eq() > self.cap
    }

    fn mark_cap(&mut self) {
        self.status = "cap_exceeded".to_string();
        self.la_status = "cap_exceeded".to_string();
    }

    fn push(&mut self, relation: Relation, origin: RelationOrigin) -> bool {
        if self.over_cap() {
            self.mark_cap();
            return false;
        }
        if relation.coeffs.is_empty() && relation.da == 0 && relation.db == 0 {
            self.duplicates += 1;
            return false;
        }
        match verify_relation_capped(&self.public, &self.base, &relation, self.cap) {
            Err(_) => {
                self.mark_cap();
                return false;
            }
            Ok(false) => {
                self.failed_replay += 1;
                if origin == RelationOrigin::Pool {
                    self.candidate_generation_defect = true;
                    self.status = "candidate_generation_defect".to_string();
                }
                return false;
            }
            Ok(true) => {}
        }
        match origin {
            RelationOrigin::Full => self.full_relations += 1,
            RelationOrigin::Pool => self.pool_cycle_relations += 1,
            RelationOrigin::Pair => {}
        }
        let (row, rhs) = relation.row(
            &self.public.curve.work,
            self.public.curve.r,
            self.base.len() + 1,
        );
        self.relations.push(relation);
        if self.rank.insert(&self.public.curve.work, row, rhs) {
            self.independent += 1;
            match origin {
                RelationOrigin::Full => self.full_independent += 1,
                RelationOrigin::Pool => self.pool_cycle_independent += 1,
                RelationOrigin::Pair => {}
            }
        } else {
            self.duplicates += 1;
        }
        if self.over_cap() {
            self.mark_cap();
            return false;
        }
        if self.rank.rank() == self.base.len() + 1 && self.recovered.is_none() {
            let before = self.public.curve.work.snapshot();
            let hub = ((self.base.len() as f64).powf(0.60).ceil() as usize).max(1);
            match solve_sge_wiedemann(
                &self.public.curve.work,
                self.public.curve.r,
                &self.relations,
                self.base.len(),
                hub,
                0x534745,
                self.cap,
            ) {
                Ok((solution, stats)) => {
                    self.la_stats = Some(stats);
                    self.la_status = "ok".to_string();
                    let d = solution[self.base.len()];
                    match self
                        .public
                        .curve
                        .mul_point_capped(&self.public.curve.g, d, self.cap)
                    {
                        Ok(point) if point == self.public.q => self.recovered = Some(d),
                        Ok(_) => {
                            self.status = "recovery_failed".to_string();
                            self.la_status = "recovery_failed".to_string();
                        }
                        Err(_) => self.mark_cap(),
                    }
                }
                Err(error) => {
                    self.la_status = match error {
                        LinearAlgebraError::CapExceeded => "cap_exceeded",
                        LinearAlgebraError::Singular => "singular",
                        LinearAlgebraError::ExhaustedAttempts => "exhausted_attempts",
                        LinearAlgebraError::Inconsistent => "inconsistent",
                    }
                    .to_string();
                    self.status = self.la_status.clone();
                }
            }
            self.la_work = self
                .public
                .curve
                .work
                .snapshot()
                .saturating_sub(before)
                .f_mul_eq();
        }
        true
    }
}

#[derive(Clone)]
struct Walk {
    a: u64,
    b: u64,
    point: cryptanalysis_suite::cryptanalysis::residual_walk::Pt,
    increments: Vec<(
        u64,
        u64,
        cryptanalysis_suite::cryptanalysis::residual_walk::Pt,
    )>,
    state: u64,
}

impl Walk {
    fn new(public: &PublicInstance, stream: u64) -> Self {
        let mut state = stream;
        let a = splitmix(&public.curve.work, &mut state) % public.curve.r;
        let b = splitmix(&public.curve.work, &mut state) % public.curve.r;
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
        let choice = splitmix(&public.curve.work, &mut self.state) as usize % self.increments.len();
        let (da, db, point) = self.increments[choice];
        self.a = (self.a + da) % public.curve.r;
        self.b = (self.b + db) % public.curve.r;
        public.curve.work.scalar();
        public.curve.work.scalar();
        self.point = public.curve.add_point(&self.point, &point);
    }
}

fn splitmix(
    work: &cryptanalysis_suite::cryptanalysis::quasilinear_relations::Work,
    state: &mut u64,
) -> u64 {
    work.hash();
    *state = state.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

fn pair_arm(public: PublicInstance, b: usize, cap: u64) -> Collector {
    let base = FactorBase::build(&public.curve, b).expect("frozen factor base");
    let mut collector = Collector::new(public, base, cap);
    let mut table: HashMap<cryptanalysis_suite::cryptanalysis::residual_walk::Pt, Relation> =
        HashMap::new();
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
                    let closed = Relation::subtract(
                        &collector.public.curve.work,
                        collector.public.curve.r,
                        &current,
                        &base_relation,
                    );
                    collector.push(closed, RelationOrigin::Pair);
                }
                collector.public.curve.work.probe();
                if let Some(previous) = table.insert(point, current.clone()) {
                    let closed = Relation::subtract(
                        &collector.public.curve.work,
                        collector.public.curve.r,
                        &current,
                        &previous,
                    );
                    collector.push(closed, RelationOrigin::Pair);
                }
                if collector.rank.rank() == b || collector.public.curve.work.f_mul_eq() > cap {
                    break 'outer;
                }
            }
        }
    }
    collector
}

fn semaev_step(
    collector: &mut Collector,
    walk: &Walk,
    hub_size: usize,
    pool: Option<&FactorBase>,
    pool_tracker: &mut PoolTracker,
    factored_discriminant: bool,
) -> (u64, u64, u64) {
    let mut hits = 0;
    let mut quadratics = 0;
    let mut splits = 0;
    if collector.over_cap() {
        collector.mark_cap();
        return (hits, quadratics, splits);
    }
    if walk.point.inf {
        return (hits, quadratics, splits);
    }
    let mut equations = Vec::new();
    let mut denominators = Vec::new();
    for i in 0..hub_size {
        if collector.over_cap() {
            collector.mark_cap();
            break;
        }
        let point = collector.base.points[i];
        collector.public.curve.work.filter();
        if point.x == walk.point.x {
            continue;
        }
        quadratics += 1;
        collector.trace_trials += 1;
        let before = collector.public.curve.work.snapshot();
        let (a, b, discriminant, root) = if factored_discriminant {
            let (a, b, root) = s3_on_curve_trace(&collector.public.curve, &walk.point, &point);
            (a, b, 0, Some(root))
        } else {
            let (a, b, c) = s3_coefficients(&collector.public.curve, walk.point.x, point.x);
            let discriminant = collector.public.curve.sub_f(
                collector.public.curve.sqr_f(b),
                collector
                    .public
                    .curve
                    .mul_f(4, collector.public.curve.mul_f(a, c)),
            );
            (a, b, discriminant, None)
        };
        equations.push((i, b, discriminant, root));
        denominators.push(collector.public.curve.mul_f(2, a));
        let after = collector.public.curve.work.snapshot();
        collector.trace_fp_muls += after.fp_mul + after.fp_sqr - before.fp_mul - before.fp_sqr;
    }
    let before = collector.public.curve.work.snapshot();
    let Some(inverses) = batch_invert(&collector.public.curve, &denominators) else {
        return (hits, quadratics, splits);
    };
    let after = collector.public.curve.work.snapshot();
    collector.trace_fp_muls += after.fp_mul + after.fp_sqr - before.fp_mul - before.fp_sqr;
    for ((i, b, discriminant, known_root), inverse) in equations.into_iter().zip(inverses) {
        let before = collector.public.curve.work.snapshot();
        let root = match known_root {
            Some(root) => Some(root),
            None => collector.public.curve.sqrt_f(discriminant),
        };
        let Some(root) = root else {
            let after = collector.public.curve.work.snapshot();
            collector.trace_fp_muls += after.fp_mul + after.fp_sqr - before.fp_mul - before.fp_sqr;
            continue;
        };
        splits += 1;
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
        let after = collector.public.curve.work.snapshot();
        collector.trace_fp_muls += after.fp_mul + after.fp_sqr - before.fp_mul - before.fp_sqr;
        for x in roots {
            if collector.over_cap() {
                collector.mark_cap();
                break;
            }
            collector.root_tests += 1;
            if let Some(j) = collector.base.lookup_x(&collector.public.curve, x) {
                collector.root_base_memberships += 1;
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
                    if collector.push(
                        Relation::new(
                            &collector.public.curve.work,
                            collector.public.curve.r,
                            walk.a,
                            walk.b,
                            vec![(i, si), (j, sj)],
                        ),
                        RelationOrigin::Full,
                    ) {
                        hits += 1;
                    }
                }
            } else if let Some(pool) = pool {
                let Some(pool_index) = pool.lookup_x(&collector.public.curve, x) else {
                    continue;
                };
                for si in [1, -1] {
                    let point = collector.base.points[i];
                    let rest = if si == 1 {
                        collector.public.curve.sub_point(&walk.point, &point)
                    } else {
                        collector.public.curve.add_point(&walk.point, &point)
                    };
                    collector.public.curve.work.filter();
                    if rest != pool.points[pool_index]
                        && rest != collector.public.curve.neg(&pool.points[pool_index])
                    {
                        continue;
                    }
                    collector.pool_root_memberships += 1;
                    let current = Relation::new(
                        &collector.public.curve.work,
                        collector.public.curve.r,
                        walk.a,
                        walk.b,
                        vec![(i, si)],
                    );
                    if let Some(closed) = pool_tracker.insert(
                        &collector.public.curve.work,
                        collector.public.curve.r,
                        i,
                        rest,
                        current,
                    ) {
                        collector.push(closed, RelationOrigin::Pool);
                    }
                    collector.pool_accepted = pool_tracker.stats.accepted;
                    collector.pool_occupancy = pool_tracker.stats.occupancy;
                    collector.pool_stats = pool_tracker.stats.clone();
                }
            }
        }
    }
    (hits, quadratics, splits)
}

fn semaev_arm(public: PublicInstance, b: usize, cap: u64) -> (Collector, u64, u64, u64) {
    let base = FactorBase::build(&public.curve, b).expect("frozen factor base");
    let pool_size = (b as f64).powf(1.10).ceil() as usize;
    let pool = build_disjoint_pool(&public.curve, &base, pool_size).expect("frozen pool");
    let hub_size = (b as f64).powf(0.60).ceil() as usize;
    let mut collector = Collector::new(public, base, cap);
    let mut walk = Walk::new(&collector.public, 0x73656d61);
    let mut totals = (0, 0, 0);
    let mut partials = PoolTracker::new();
    while collector.rank.rank() < b + 1 && !collector.over_cap() && collector.status == "running" {
        walk.step(&collector.public);
        let current = semaev_step(
            &mut collector,
            &walk,
            hub_size,
            Some(&pool),
            &mut partials,
            true,
        );
        totals.0 += current.0;
        totals.1 += current.1;
        totals.2 += current.2;
    }
    (collector, totals.0, totals.1, totals.2)
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Poly(Vec<u64>);

impl Poly {
    fn normalize(mut self) -> Self {
        while self.0.last() == Some(&0) {
            self.0.pop();
        }
        self
    }
    fn degree(&self) -> Option<usize> {
        self.0.len().checked_sub(1)
    }
}

fn poly_add(
    curve: &cryptanalysis_suite::cryptanalysis::quasilinear_relations::CountedCurve,
    a: &Poly,
    b: &Poly,
    subtract: bool,
) -> Poly {
    curve.work.poly();
    let mut out = Poly(vec![0; a.0.len().max(b.0.len())]);
    for i in 0..out.0.len() {
        let x = a.0.get(i).copied().unwrap_or(0);
        let y = b.0.get(i).copied().unwrap_or(0);
        out.0[i] = if subtract {
            curve.sub_f(x, y)
        } else {
            curve.add_f(x, y)
        };
    }
    out.normalize()
}

fn poly_mul(
    curve: &cryptanalysis_suite::cryptanalysis::quasilinear_relations::CountedCurve,
    a: &Poly,
    b: &Poly,
) -> Poly {
    curve.work.poly();
    if a.0.is_empty() || b.0.is_empty() {
        return Poly(Vec::new());
    }
    if a.0.len().min(b.0.len()) <= 16 {
        let mut out = Poly(vec![0; a.0.len() + b.0.len() - 1]);
        for (i, &x) in a.0.iter().enumerate() {
            for (j, &y) in b.0.iter().enumerate() {
                out.0[i + j] = curve.add_f(out.0[i + j], curve.mul_f(x, y));
            }
        }
        return out;
    }
    let split = a.0.len().max(b.0.len()) / 2;
    let a0 = Poly(a.0[..a.0.len().min(split)].to_vec());
    let a1 = Poly(a.0.get(split..).unwrap_or(&[]).to_vec());
    let b0 = Poly(b.0[..b.0.len().min(split)].to_vec());
    let b1 = Poly(b.0.get(split..).unwrap_or(&[]).to_vec());
    let z0 = poly_mul(curve, &a0, &b0);
    let z2 = poly_mul(curve, &a1, &b1);
    let aa = poly_add(curve, &a0, &a1, false);
    let bb = poly_add(curve, &b0, &b1, false);
    let z1 = poly_add(
        curve,
        &poly_add(curve, &poly_mul(curve, &aa, &bb), &z0, true),
        &z2,
        true,
    );
    let mut out = Poly(vec![0; a.0.len() + b.0.len() - 1]);
    for (shift, part) in [(0, z0), (split, z1), (2 * split, z2)] {
        for (i, value) in part.0.into_iter().enumerate() {
            out.0[i + shift] = curve.add_f(out.0[i + shift], value);
        }
    }
    out.normalize()
}

fn inverse_series(
    curve: &cryptanalysis_suite::cryptanalysis::quasilinear_relations::CountedCurve,
    input: &Poly,
    size: usize,
) -> Option<Poly> {
    let mut g = Poly(vec![curve.inv_f(*input.0.first().unwrap_or(&0))?]);
    while g.0.len() < size {
        let next = (2 * g.0.len()).min(size);
        let truncated = Poly(input.0.iter().copied().take(next).collect());
        let product = poly_mul(curve, &truncated, &g);
        let product = Poly(product.0.into_iter().take(next).collect());
        let correction = poly_add(curve, &Poly(vec![2 % curve.p]), &product, true);
        g = Poly(
            poly_mul(curve, &g, &correction)
                .0
                .into_iter()
                .take(next)
                .collect(),
        );
    }
    Some(g)
}

fn poly_mod(
    curve: &cryptanalysis_suite::cryptanalysis::quasilinear_relations::CountedCurve,
    numerator: &Poly,
    denominator: &Poly,
) -> Poly {
    curve.work.poly();
    if numerator.0.is_empty() {
        return Poly(Vec::new());
    }
    let n = numerator.degree().expect("nonzero numerator");
    let m = denominator.degree().expect("nonzero denominator");
    if n < m {
        return numerator.clone();
    }
    let k = n - m + 1;
    let reverse = |poly: &Poly| Poly(poly.0.iter().rev().copied().collect());
    let reciprocal = inverse_series(curve, &reverse(denominator), k).expect("monic divisor");
    let product = poly_mul(curve, &reverse(numerator), &reciprocal);
    let quotient = reverse(&Poly(product.0.into_iter().take(k).collect())).normalize();
    poly_add(
        curve,
        numerator,
        &poly_mul(curve, &quotient, denominator),
        true,
    )
}

struct ProductTree {
    levels: Vec<Vec<Poly>>,
}

impl ProductTree {
    fn from_points(
        curve: &cryptanalysis_suite::cryptanalysis::quasilinear_relations::CountedCurve,
        points: &[cryptanalysis_suite::cryptanalysis::residual_walk::Pt],
    ) -> Self {
        let mut leaves = Vec::new();
        for point in points {
            leaves.push(Poly(vec![curve.neg_f(point.x), 1]));
        }
        let mut levels = vec![leaves];
        while levels.last().unwrap().len() > 1 {
            let mut next = Vec::new();
            for pair in levels.last().unwrap().chunks(2) {
                next.push(if pair.len() == 2 {
                    poly_mul(curve, &pair[0], &pair[1])
                } else {
                    pair[0].clone()
                });
            }
            levels.push(next);
        }
        Self { levels }
    }

    fn root(&self) -> &Poly {
        &self.levels.last().unwrap()[0]
    }

    fn evaluate_many(
        curve: &cryptanalysis_suite::cryptanalysis::quasilinear_relations::CountedCurve,
        polynomial: &Poly,
        points: &[cryptanalysis_suite::cryptanalysis::residual_walk::Pt],
    ) -> Vec<u64> {
        curve.work.poly();
        let tree = Self::from_points(curve, points);
        let mut remainders = vec![poly_mod(curve, polynomial, tree.root())];
        for level in (0..tree.levels.len() - 1).rev() {
            let mut next = Vec::new();
            for (index, remainder) in remainders.iter().enumerate() {
                for child in [2 * index, 2 * index + 1] {
                    if let Some(divisor) = tree.levels[level].get(child) {
                        next.push(poly_mod(curve, remainder, divisor));
                    }
                }
            }
            remainders = next;
        }
        remainders
            .into_iter()
            .map(|remainder| remainder.0.first().copied().unwrap_or(0))
            .collect()
    }
}

fn direct_product_eval(
    curve: &cryptanalysis_suite::cryptanalysis::quasilinear_relations::CountedCurve,
    base: &FactorBase,
    x: u64,
) -> u64 {
    let mut value = 1;
    for point in &base.points {
        value = curve.mul_f(value, curve.sub_f(x, point.x));
    }
    value
}

fn multipoint_arm(public: PublicInstance, b: usize, cap: u64) -> (Collector, u64) {
    let base = FactorBase::build(&public.curve, b).expect("frozen factor base");
    let base_tree = ProductTree::from_points(&public.curve, &base.points);
    let polynomial = base_tree.root().clone();
    let mut collector = Collector::new(public, base, cap);
    let mut walk = Walk::new(&collector.public, 0x6d756c74);
    let mut hits = 0;
    while collector.rank.rank() < b + 1 && !collector.over_cap() && collector.status == "running" {
        let mut states = Vec::new();
        while states.len() < b && collector.public.curve.work.f_mul_eq() <= cap {
            walk.step(&collector.public);
            if !walk.point.inf {
                states.push(walk.clone());
            }
        }
        if states.is_empty() {
            break;
        }
        let points: Vec<_> = states.iter().map(|state| state.point).collect();
        let values = ProductTree::evaluate_many(&collector.public.curve, &polynomial, &points);
        let mut direct = Vec::new();
        for point in &points {
            if collector.over_cap() {
                collector.mark_cap();
                break;
            }
            direct.push(direct_product_eval(
                &collector.public.curve,
                &collector.base,
                point.x,
            ));
        }
        for (&tree, &naive) in values.iter().zip(&direct) {
            collector.multipoint_comparisons += 1;
            if tree != naive {
                collector.multipoint_mismatches += 1;
                collector.status = "control_failed".to_string();
            }
        }
        for (state, value) in states.into_iter().zip(values) {
            if value == 0 {
                if let Some((index, sign)) =
                    collector.base.lookup(&collector.public.curve, &state.point)
                {
                    if collector.push(
                        Relation::new(
                            &collector.public.curve.work,
                            collector.public.curve.r,
                            state.a,
                            state.b,
                            vec![(index, sign)],
                        ),
                        RelationOrigin::Full,
                    ) {
                        hits += 1;
                    }
                }
            }
        }
    }
    (collector, hits)
}

fn partial_arm(public: PublicInstance, b: usize, cap: u64) -> (Collector, u64, usize) {
    let base = FactorBase::build(&public.curve, b).expect("frozen factor base");
    let pool_size = ((b as f64).powf(1.10).ceil() as usize).max(1);
    let pool = build_disjoint_pool(&public.curve, &base, pool_size).expect("frozen pool");
    let mut collector = Collector::new(public, base, cap);
    let mut walk = Walk::new(&collector.public, 0x706f6f6c);
    let mut tracker = PoolTracker::new();
    while collector.rank.rank() < b + 1 && !collector.over_cap() && collector.status == "running" {
        walk.step(&collector.public);
        let index = splitmix(&collector.public.curve.work, &mut walk.state) as usize % b;
        let residual = collector
            .public
            .curve
            .sub_point(&walk.point, &collector.base.points[index]);
        if pool.lookup(&collector.public.curve, &residual).is_none() {
            continue;
        }
        let current = Relation::new(
            &collector.public.curve.work,
            collector.public.curve.r,
            walk.a,
            walk.b,
            vec![(index, 1)],
        );
        if let Some(closed) = tracker.insert(
            &collector.public.curve.work,
            collector.public.curve.r,
            index,
            residual,
            current,
        ) {
            collector.push(closed, RelationOrigin::Pool);
        }
        collector.pool_stats = tracker.stats.clone();
    }
    let accepted = tracker.stats.accepted;
    let occupancy = tracker.stats.occupancy;
    (collector, accepted, occupancy)
}

fn rho_reference(public: PublicInstance, cap: u64) -> Collector {
    let base = FactorBase::build(&public.curve, 1).expect("rho base");
    let mut collector = Collector::new(public, base, cap);
    let mut table = HashMap::new();
    let mut walk = Walk::new(&collector.public, 0x72686f);
    let mut current = Relation::new(
        &collector.public.curve.work,
        collector.public.curve.r,
        walk.a,
        walk.b,
        Vec::new(),
    );
    collector.public.curve.work.filter();
    if walk.point.y > collector.public.curve.p - walk.point.y {
        current = Relation::new(
            &collector.public.curve.work,
            collector.public.curve.r,
            collector.public.curve.r - walk.a,
            collector.public.curve.r - walk.b,
            Vec::new(),
        );
    }
    let initial_key = if walk.point.y > collector.public.curve.p - walk.point.y {
        collector.public.curve.neg(&walk.point)
    } else {
        walk.point
    };
    table.insert(initial_key, current.clone());
    while collector.public.curve.work.f_mul_eq() <= cap {
        walk.step(&collector.public);
        collector.public.curve.work.filter();
        let sign = if walk.point.y > collector.public.curve.p - walk.point.y {
            -1
        } else {
            1
        };
        let key = if sign == -1 {
            collector.public.curve.neg(&walk.point)
        } else {
            walk.point
        };
        current = Relation::new(
            &collector.public.curve.work,
            collector.public.curve.r,
            if sign == -1 {
                collector.public.curve.r - walk.a
            } else {
                walk.a
            },
            if sign == -1 {
                collector.public.curve.r - walk.b
            } else {
                walk.b
            },
            Vec::new(),
        );
        collector.public.curve.work.probe();
        if let Some(previous) = table.insert(key, current.clone()) {
            let relation = Relation::subtract(
                &collector.public.curve.work,
                collector.public.curve.r,
                &current,
                &previous,
            );
            if relation.db == 0 {
                continue;
            }
            let rhs = (collector.public.curve.r - relation.da) % collector.public.curve.r;
            let db = relation.db;
            let Some(inverse) =
                scalar_inverse(&collector.public.curve.work, db, collector.public.curve.r)
            else {
                continue;
            };
            collector.public.curve.work.scalar();
            let d = ((rhs as u128 * inverse as u128) % collector.public.curve.r as u128) as u64;
            match collector
                .public
                .curve
                .mul_point_capped(&collector.public.curve.g, d, cap)
            {
                Ok(point) if point == collector.public.q => {
                    collector.recovered = Some(d);
                    break;
                }
                Ok(_) => {}
                Err(_) => {
                    collector.mark_cap();
                    break;
                }
            }
        }
    }
    collector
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
    relations: Vec<ReplayRelation>,
    recovered: Option<u64>,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
struct ReplayOutcome {
    relations: usize,
    replayed: usize,
    failed: usize,
    factor_base_reconstructed: bool,
    target_replayed: bool,
    cap_exceeded: bool,
}

#[derive(Clone, Debug, Default, Serialize)]
struct ReplayWork {
    factor_base_reconstruction: u64,
    relation_replay: u64,
    final_target_replay: u64,
    total: u64,
}

struct ReplayCurve<'a> {
    p: u64,
    a: u64,
    b: u64,
    work: &'a Work,
    cap: u64,
}

impl ReplayCurve<'_> {
    fn add_f(&self, a: u64, b: u64) -> u64 {
        self.work.count_add();
        ((a as u128 + b as u128) % self.p as u128) as u64
    }

    fn sub_f(&self, a: u64, b: u64) -> u64 {
        self.work.count_add();
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    fn mul_f(&self, a: u64, b: u64) -> u64 {
        self.work.count_mul();
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    fn sqr_f(&self, a: u64) -> u64 {
        self.work.count_sqr();
        ((a as u128 * a as u128) % self.p as u128) as u64
    }

    fn inv_f(&self, a: u64) -> u64 {
        self.work.count_inv();
        residual_walk::inv_mod(a, self.p)
    }

    fn pow_f(&self, mut base: u64, mut exponent: u64) -> u64 {
        let mut acc = 1 % self.p;
        base %= self.p;
        while exponent > 0 {
            if exponent & 1 == 1 {
                acc = self.mul_f(acc, base);
            }
            base = self.sqr_f(base);
            exponent >>= 1;
        }
        acc
    }

    fn sqrt_f(&self, value: u64) -> Option<u64> {
        let n = value % self.p;
        if n == 0 {
            return Some(0);
        }
        if self.pow_f(n, (self.p - 1) / 2) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow_f(n, (self.p + 1) / 4));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q % 2 == 0 {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while self.pow_f(z, (self.p - 1) / 2) != self.p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow_f(z, q);
        let mut t = self.pow_f(n, q);
        let mut root = self.pow_f(n, q.div_ceil(2));
        loop {
            if t == 1 {
                return Some(root);
            }
            let mut i = 0u32;
            let mut tt = t;
            while tt != 1 {
                tt = self.sqr_f(tt);
                i += 1;
                if i == m {
                    return None;
                }
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr_f(b);
            }
            m = i;
            c = self.sqr_f(b);
            t = self.mul_f(t, c);
            root = self.mul_f(root, b);
        }
    }

    fn neg(&self, point: residual_walk::Pt) -> residual_walk::Pt {
        if point.inf || point.y == 0 {
            point
        } else {
            residual_walk::Pt::affine(point.x, self.p - point.y)
        }
    }

    fn add(&self, u: residual_walk::Pt, v: residual_walk::Pt) -> residual_walk::Pt {
        self.work.filter();
        if u.inf {
            return v;
        }
        if v.inf {
            return u;
        }
        if u.x == v.x {
            if self.add_f(u.y, v.y) == 0 {
                return residual_walk::Pt::INFINITY;
            }
            if u.y == 0 {
                return residual_walk::Pt::INFINITY;
            }
            let num = self.add_f(self.mul_f(3 % self.p, self.sqr_f(u.x)), self.a);
            let den = self.add_f(u.y, u.y);
            let lambda = self.mul_f(num, self.inv_f(den));
            let x = self.sub_f(self.sub_f(self.sqr_f(lambda), u.x), u.x);
            let y = self.sub_f(self.mul_f(lambda, self.sub_f(u.x, x)), u.y);
            return residual_walk::Pt::affine(x, y);
        }
        let lambda = self.mul_f(self.sub_f(v.y, u.y), self.inv_f(self.sub_f(v.x, u.x)));
        let x = self.sub_f(self.sub_f(self.sqr_f(lambda), u.x), v.x);
        let y = self.sub_f(self.mul_f(lambda, self.sub_f(u.x, x)), u.y);
        residual_walk::Pt::affine(x, y)
    }

    fn mul(&self, point: residual_walk::Pt, scalar: u64) -> Option<residual_walk::Pt> {
        let mut acc = residual_walk::Pt::INFINITY;
        if scalar == 0 || point.inf {
            return Some(acc);
        }
        let top = 63 - scalar.leading_zeros();
        for i in (0..=top).rev() {
            if self.work.f_mul_eq() > self.cap {
                return None;
            }
            acc = self.add(acc, acc);
            if (scalar >> i) & 1 == 1 {
                acc = self.add(acc, point);
            }
        }
        (self.work.f_mul_eq() <= self.cap).then_some(acc)
    }

    fn lift(&self, x: u64) -> Option<residual_walk::Pt> {
        let rhs = self.add_f(
            self.add_f(self.mul_f(self.sqr_f(x), x), self.mul_f(self.a, x)),
            self.b,
        );
        let y = self.sqrt_f(rhs)?;
        Some(residual_walk::Pt::affine(x, y.min(self.p - y)))
    }
}

impl ReplayDocument {
    fn verify(&self) -> ReplayOutcome {
        self.verify_counted(&Work::default(), u64::MAX).0
    }

    fn verify_counted(&self, work: &Work, cap: u64) -> (ReplayOutcome, ReplayWork) {
        let started = work.snapshot();
        let curve = ReplayCurve {
            p: self.p,
            a: self.a,
            b: self.b,
            work,
            cap,
        };
        let mut outcome = ReplayOutcome {
            relations: self.relations.len(),
            ..ReplayOutcome::default()
        };
        let mut reconstructed = Vec::new();
        let mut x = 1;
        while reconstructed.len() < self.factor_base.len() && x < self.p {
            if work.f_mul_eq() > cap {
                outcome.cap_exceeded = true;
                break;
            }
            if let Some(point) = curve.lift(x) {
                if point.y != 0 {
                    work.probe();
                    reconstructed.push(point);
                }
            }
            x += 1;
        }
        let expected: Vec<_> = self.factor_base.iter().cloned().map(point).collect();
        outcome.factor_base_reconstructed = reconstructed == expected;
        if !outcome.factor_base_reconstructed {
            outcome.failed = self.relations.len();
            let after_base = work.snapshot();
            let base_work = after_base.saturating_sub(started).f_mul_eq();
            return (
                outcome,
                ReplayWork {
                    factor_base_reconstruction: base_work,
                    relation_replay: 0,
                    final_target_replay: 0,
                    total: base_work,
                },
            );
        }
        let after_base = work.snapshot();
        for relation in &self.relations {
            if work.f_mul_eq() > cap {
                outcome.cap_exceeded = true;
                break;
            }
            let mut acc = residual_walk::Pt::INFINITY;
            let mut valid = true;
            for (point, scalar) in [
                (point(self.g.clone()), relation.da),
                (point(self.q.clone()), relation.db),
            ] {
                match curve.mul(point, scalar) {
                    Some(value) => acc = curve.add(acc, value),
                    None => {
                        outcome.cap_exceeded = true;
                        valid = false;
                        break;
                    }
                }
            }
            if !valid {
                break;
            }
            for &(index, coefficient) in &relation.coeffs {
                let Some(&base_point) = reconstructed.get(index) else {
                    valid = false;
                    break;
                };
                let signed = if coefficient >= 0 {
                    base_point
                } else {
                    curve.neg(base_point)
                };
                match curve.mul(signed, coefficient.unsigned_abs()) {
                    Some(value) => acc = curve.add(acc, curve.neg(value)),
                    None => {
                        outcome.cap_exceeded = true;
                        valid = false;
                        break;
                    }
                }
            }
            if outcome.cap_exceeded {
                break;
            }
            if valid && acc.inf {
                outcome.replayed += 1;
            } else {
                outcome.failed += 1;
            }
        }
        let after_relations = work.snapshot();
        if let Some(d) = self.recovered {
            if !outcome.cap_exceeded {
                match curve.mul(point(self.g.clone()), d) {
                    Some(value) => outcome.target_replayed = value == point(self.q.clone()),
                    None => outcome.cap_exceeded = true,
                }
            }
        }
        let finished = work.snapshot();
        let base_work = after_base.saturating_sub(started).f_mul_eq();
        let relation_work = after_relations.saturating_sub(after_base).f_mul_eq();
        let target_work = finished.saturating_sub(after_relations).f_mul_eq();
        let breakdown = ReplayWork {
            factor_base_reconstruction: base_work,
            relation_replay: relation_work,
            final_target_replay: target_work,
            total: finished.saturating_sub(started).f_mul_eq(),
        };
        (outcome, breakdown)
    }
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

#[derive(Clone, Debug, Serialize)]
struct TraceArmReport {
    trace_variant: &'static str,
    work: u64,
    trace_muls_per_trial: Option<f64>,
    hits: u64,
    quadratics: u64,
    splits: u64,
    full_relations: u64,
    full_independent: u64,
    rank: usize,
    walk_fingerprint: u64,
    status: String,
}

fn trace_arm(
    instance: &residual_walk::Instance,
    b: usize,
    factored: bool,
    queries: usize,
) -> TraceArmReport {
    let public = PublicInstance::from_raw(instance);
    let base = FactorBase::build(&public.curve, b).expect("frozen trace base");
    let mut collector = Collector::new(public, base, DEFAULT_WORK_CAP);
    let mut walk = Walk::new(&collector.public, 0x73656d61);
    let mut pool = PoolTracker::new();
    let mut totals = (0, 0, 0);
    let mut fingerprint = 0xcbf29ce484222325u64;
    for _ in 0..queries {
        if collector.over_cap() || collector.status != "running" || collector.rank.rank() == b + 1 {
            break;
        }
        walk.step(&collector.public);
        for value in [walk.point.x, walk.point.y, walk.a, walk.b] {
            fingerprint ^= value;
            fingerprint = fingerprint.wrapping_mul(0x100000001b3);
        }
        collector.public.curve.work.hash();
        let current = semaev_step(&mut collector, &walk, b, None, &mut pool, factored);
        totals.0 += current.0;
        totals.1 += current.1;
        totals.2 += current.2;
    }
    TraceArmReport {
        trace_variant: if factored {
            "s3_on_curve_factored_v2"
        } else {
            "s3_generic_sqrt_v1"
        },
        work: collector.public.curve.work.f_mul_eq(),
        trace_muls_per_trial: (collector.trace_trials > 0)
            .then_some(collector.trace_fp_muls as f64 / collector.trace_trials as f64),
        hits: totals.0,
        quadratics: totals.1,
        splits: totals.2,
        full_relations: collector.full_relations,
        full_independent: collector.full_independent,
        rank: collector.rank.rank(),
        walk_fingerprint: fingerprint,
        status: collector.status,
    }
}

fn trace_cell(bits: u32, seed: u64, beta: f64, queries: usize) -> serde_json::Value {
    let instance = generate_instance(bits, seed);
    let b = ((instance.curve.n as f64).powf(beta).ceil() as usize).max(1);
    let generic = trace_arm(&instance, b, false, queries);
    let factored = trace_arm(&instance, b, true, queries);
    let identical = generic.walk_fingerprint == factored.walk_fingerprint
        && generic.quadratics == factored.quadratics
        && generic.splits == factored.splits
        && generic.full_relations == factored.full_relations
        && generic.full_independent == factored.full_independent;
    serde_json::json!({
        "schema": "quasilinear-relations-trace-ablation/v3",
        "bits": bits,
        "seed": seed,
        "beta": beta,
        "b": b,
        "queries_requested": queries,
        "collector": "full_base_no_hub_no_pool",
        "identical_queries_and_results": identical,
        "generic": generic,
        "factored": factored,
        "factored_over_generic_total_work": (generic.work > 0).then_some(factored.work as f64 / generic.work as f64),
        "stage_diagnostic_only": true,
    })
}

fn run_cell(bits: u32, seed: u64, beta: f64, arm: Arm) -> (Report, ReplayDocument) {
    let instance = generate_instance(bits, seed);
    let public = PublicInstance::from_raw(&instance);
    let r = public.curve.r;
    let b = ((r as f64).powf(beta).ceil() as usize).max(1);
    let cap = DEFAULT_WORK_CAP;
    let (mut collector, hits, quadratics, splits, accepted, occupancy) = match arm {
        Arm::PairIncumbent => {
            let mut collector = pair_arm(public, b, cap);
            let before = collector.public.curve.work.snapshot();
            let mut walk = Walk::new(&collector.public, 0x70616972);
            let mut totals = (0, 0, 0);
            let mut partials = PoolTracker::new();
            while collector.rank.rank() < b + 1
                && !collector.over_cap()
                && collector.status == "running"
            {
                walk.step(&collector.public);
                let current = semaev_step(&mut collector, &walk, b, None, &mut partials, false);
                totals.0 += current.0;
                totals.1 += current.1;
                totals.2 += current.2;
            }
            let _ = before;
            (collector, totals.0, totals.1, totals.2, 0, 0)
        }
        Arm::Multipoint => {
            let (collector, hits) = multipoint_arm(public, b, cap);
            (collector, hits, 0, 0, 0, 0)
        }
        Arm::PartialPool => {
            let (collector, accepted, occupancy) = partial_arm(public, b, cap);
            (collector, 0, 0, 0, accepted, occupancy)
        }
        Arm::SemaevSlice => {
            let (collector, hits, quadratics, splits) = semaev_arm(public, b, cap);
            let accepted = collector.pool_accepted;
            let occupancy = collector.pool_occupancy;
            (collector, hits, quadratics, splits, accepted, occupancy)
        }
    };
    let replay = ReplayDocument {
        p: work_p(&collector),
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
    };
    let (replay_outcome, replay_work) = replay.verify_counted(&collector.public.curve.work, cap);
    let work = collector.public.curve.work.snapshot();
    let correct = collector.recovered.map(|d| d == instance.d);
    let identity_control_pass = quadratics == splits;
    let complete = collector.rank.rank() == b + 1
        && replay_outcome.factor_base_reconstructed
        && replay_outcome.target_replayed
        && replay_outcome.replayed == replay_outcome.relations
        && replay_outcome.failed == 0
        && !replay_outcome.cap_exceeded
        && collector.failed_replay == 0
        && !collector.candidate_generation_defect
        && collector.multipoint_mismatches == 0
        && identity_control_pass
        && collector.la_status == "ok"
        && correct == Some(true)
        && work.f_mul_eq() <= cap;
    collector.status = if complete {
        "complete".to_string()
    } else if work.f_mul_eq() > cap || replay_outcome.cap_exceeded {
        "cap_exceeded".to_string()
    } else if collector.candidate_generation_defect {
        "candidate_generation_defect".to_string()
    } else if replay_outcome.failed > 0 || !replay_outcome.factor_base_reconstructed {
        "replay_failed".to_string()
    } else if collector.multipoint_mismatches > 0 || !identity_control_pass {
        "control_failed".to_string()
    } else if collector.status == "running" {
        "incomplete".to_string()
    } else {
        collector.status.clone()
    };
    let rho = rho_reference(PublicInstance::from_raw(&instance), cap);
    let rho_work = rho.public.curve.work.snapshot().f_mul_eq();
    let rho_correct = rho.recovered == Some(instance.d);
    let report = Report {
        schema: "quasilinear-relations-row/v3",
        arm,
        trace_variant: match arm {
            Arm::SemaevSlice => "s3_on_curve_factored_v2",
            Arm::PairIncumbent => "s3_generic_sqrt_v1",
            _ => "none_v1",
        },
        bits,
        seed,
        beta,
        p: collector.public.curve.p,
        r: collector.public.curve.r,
        b,
        d_solv: 2,
        trace_muls_per_trial: (collector.trace_trials > 0)
            .then_some(collector.trace_fp_muls as f64 / collector.trace_trials as f64),
        eligible_sub_rho: (b as u128).pow(8) <= (r as u128).pow(3),
        complete,
        status: collector.status.clone(),
        cap,
        cap_exceeded: work.f_mul_eq() > cap || replay_outcome.cap_exceeded,
        candidate_generation_defect: collector.candidate_generation_defect,
        la_status: collector.la_status.clone(),
        rank: collector.rank.rank(),
        indep_rank: collector.rank.rank(),
        independent: collector.independent,
        duplicates: collector.duplicates,
        failed_replay: collector.failed_replay,
        recovered: collector.recovered,
        correct,
        raw_hits: hits,
        quadratics,
        split_discriminants: splits,
        root_tests: collector.root_tests,
        root_base_memberships: collector.root_base_memberships,
        pool_root_memberships: collector.pool_root_memberships,
        full_relations: collector.full_relations,
        full_independent: collector.full_independent,
        pool_cycle_relations: collector.pool_cycle_relations,
        pool_cycle_independent: collector.pool_cycle_independent,
        multipoint_comparisons: collector.multipoint_comparisons,
        multipoint_mismatches: collector.multipoint_mismatches,
        identity_control_pass,
        pool_accepted: accepted,
        pool_occupancy: occupancy,
        pool_components: collector.pool_stats.components,
        pool_cycle_rank: collector.pool_stats.cycle_rank,
        pool_trivial_collisions: collector.pool_stats.trivial_collisions,
        pool_nontrivial_collisions: collector.pool_stats.nontrivial_collisions,
        collection_work: work.f_mul_eq().saturating_sub(collector.la_work),
        la_work: collector.la_work,
        linear_algebra: collector.la_stats.clone(),
        total_work: work.f_mul_eq(),
        independent_replay_work: replay_work.total,
        factor_base_reconstruction_work: replay_work.factor_base_reconstruction,
        final_target_replay_work: replay_work.final_target_replay,
        rho_work,
        rho_correct,
        ratio_vs_rho: (rho_work > 0 && complete)
            .then_some(work.f_mul_eq() as f64 / rho_work as f64),
        work,
        relations: collector.relations.clone(),
        replay: replay_outcome,
    };
    (report, replay)
}

fn work_p(collector: &Collector) -> u64 {
    collector.public.curve.p
}

fn parse_arm(value: &str) -> Arm {
    match value {
        "pair" => Arm::PairIncumbent,
        "multipoint" => Arm::Multipoint,
        "partial" => Arm::PartialPool,
        "semaev" => Arm::SemaevSlice,
        _ => panic!("unknown arm"),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("cell") => {
            let bits = args[2].parse().unwrap();
            let seed = args[3].parse().unwrap();
            let beta = args[4].parse().unwrap();
            let arm = parse_arm(&args[5]);
            let (report, replay) = run_cell(bits, seed, beta, arm);
            let mut compact = serde_json::to_value(&report).unwrap();
            compact.as_object_mut().unwrap().remove("relations");
            println!("{}", serde_json::to_string(&compact).unwrap());
            if let Some(path) = args.get(6) {
                fs::write(path, serde_json::to_vec_pretty(&replay).unwrap()).unwrap();
            }
            if let Some(path) = args.get(7) {
                fs::write(path, serde_json::to_vec(&report).unwrap()).unwrap();
            }
        }
        Some("trace-cell") => {
            let bits = args[2].parse().unwrap();
            let seed = args[3].parse().unwrap();
            let beta = args[4].parse().unwrap();
            let queries = args[5].parse().unwrap();
            println!("{}", serde_json::to_string(&trace_cell(bits, seed, beta, queries)).unwrap());
        }
        Some("replay") => {
            let bytes = fs::read(&args[2]).unwrap();
            let replay: ReplayDocument = serde_json::from_slice(&bytes).unwrap();
            println!("{}", serde_json::to_string(&replay.verify()).unwrap());
        }
        Some("controls") => {
            let instance = generate_instance(12, 11);
            let public = PublicInstance::from_raw(&instance);
            let base = FactorBase::build(&public.curve, 4).unwrap();
            let base_tree = ProductTree::from_points(&public.curve, &base.points);
            let values = ProductTree::evaluate_many(&public.curve, base_tree.root(), &base.points);
            assert!(values.iter().all(|&value| value == 0));
            let x = public.curve.p - 1;
            let mut direct = 1;
            for point in &base.points {
                direct = public.curve.mul_f(direct, public.curve.sub_f(x, point.x));
            }
            let extra = residual_walk::Pt::affine(x, 0);
            let values = ProductTree::evaluate_many(&public.curve, base_tree.root(), &[extra]);
            assert_eq!(values[0], direct);
            let trace = record_s3_trace();
            assert_eq!(trace.d_solv, 2);
            let trace_control = trace_cell(12, 11, 1.0 / 3.0, 4);
            assert_eq!(trace_control["identical_queries_and_results"], true);
            println!("{{\"controls\":\"pass\",\"d_solv\":2,\"trace_ablation\":\"pass\"}}");
        }
        _ => panic!("usage: cell BITS SEED BETA ARM [REPLAY_JSON] | trace-cell BITS SEED BETA QUERIES | replay FILE | controls"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cryptanalysis_suite::cryptanalysis::quasilinear_relations::verify_relation;

    #[test]
    fn pool_collisions_replay_for_both_signs_and_distinct_states() {
        for si in [1i64, -1i64] {
            let sj = -si;
            let instance = generate_instance(12, 11);
            let public = PublicInstance::from_raw(&instance);
            let base = FactorBase::build(&public.curve, 4).unwrap();
            let first_point = public.curve.combine(&public.q, 3, 2);
            let signed_i = public.curve.mul_signed(&base.points[0], si);
            let signed_j = public.curve.mul_signed(&base.points[1], sj);
            let residual = public.curve.sub_point(&first_point, &signed_i);
            let second_point = public.curve.add_point(&residual, &signed_j);
            let second_rhs = public
                .curve
                .sub_point(&second_point, &public.curve.mul_point(&public.q, 2));
            let mut cursor = residual_walk::Pt::INFINITY;
            let mut second_a = None;
            for candidate in 0..public.curve.r {
                if cursor == second_rhs {
                    second_a = Some(candidate);
                    break;
                }
                cursor = public.curve.add_point(&cursor, &public.curve.g);
            }
            let second_a = second_a.expect("constructed state remains in the subgroup");
            let first = Relation::new(&public.curve.work, public.curve.r, 3, 2, vec![(0, si)]);
            let second = Relation::new(
                &public.curve.work,
                public.curve.r,
                second_a,
                2,
                vec![(1, sj)],
            );
            let mut tracker = PoolTracker::new();
            assert!(tracker
                .insert(
                    &public.curve.work,
                    public.curve.r,
                    0,
                    residual,
                    first.clone()
                )
                .is_none());
            assert!(tracker
                .insert(
                    &public.curve.work,
                    public.curve.r,
                    0,
                    residual,
                    first.clone()
                )
                .is_none());
            assert_eq!(tracker.stats.trivial_collisions, 1);
            let closed = tracker
                .insert(
                    &public.curve.work,
                    public.curve.r,
                    1,
                    residual,
                    second.clone(),
                )
                .unwrap();
            assert!(!closed.coeffs.is_empty());
            assert!(verify_relation(&public, &base, &closed));
            assert_eq!(tracker.stats.nontrivial_collisions, 1);
            assert_eq!(tracker.stats.components, 1);
            assert!(tracker.stats.cycle_rank >= 1);

            let wrong_first =
                Relation::new(&public.curve.work, public.curve.r, 3, 2, vec![(0, -si)]);
            let wrong_second = Relation::new(
                &public.curve.work,
                public.curve.r,
                second_a,
                2,
                vec![(1, -sj)],
            );
            let mut wrong_tracker = PoolTracker::new();
            wrong_tracker.insert(&public.curve.work, public.curve.r, 0, residual, wrong_first);
            let wrong = wrong_tracker
                .insert(
                    &public.curve.work,
                    public.curve.r,
                    1,
                    residual,
                    wrong_second,
                )
                .unwrap();
            assert!(!verify_relation(&public, &base, &wrong));
        }
    }

    #[test]
    fn bad_pool_candidate_marks_generation_defect() {
        let instance = generate_instance(12, 23);
        let public = PublicInstance::from_raw(&instance);
        let base = FactorBase::build(&public.curve, 4).unwrap();
        let mut collector = Collector::new(public, base, DEFAULT_WORK_CAP);
        let invalid = Relation::new(
            &collector.public.curve.work,
            collector.public.curve.r,
            0,
            0,
            vec![(0, 2)],
        );
        assert!(!collector.push(invalid, RelationOrigin::Pool));
        assert_eq!(collector.failed_replay, 1);
        assert!(collector.candidate_generation_defect);
        assert_eq!(collector.status, "candidate_generation_defect");
    }

    #[test]
    fn multipoint_matches_direct_on_many_walked_inputs() {
        let instance = generate_instance(12, 37);
        let public = PublicInstance::from_raw(&instance);
        let base = FactorBase::build(&public.curve, 5).unwrap();
        let tree = ProductTree::from_points(&public.curve, &base.points);
        let mut walk = Walk::new(&public, 0x6d756c74);
        let mut points = Vec::new();
        for _ in 0..12 {
            walk.step(&public);
            if !walk.point.inf {
                points.push(walk.point);
            }
        }
        let values = ProductTree::evaluate_many(&public.curve, tree.root(), &points);
        for (point, value) in points.iter().zip(values) {
            assert_eq!(value, direct_product_eval(&public.curve, &base, point.x));
        }
    }
}
