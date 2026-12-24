use std::collections::HashMap;
use std::fs;

use cryptanalysis_suite::cryptanalysis::quasilinear_relations::{
    batch_invert, build_disjoint_pool, generate_instance, record_s3_trace, s3_coefficients,
    s3_on_curve_trace, scalar_inverse, solve_sge_wiedemann, Arm, FactorBase, LinearAlgebraStats,
    PublicInstance, Relation,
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
    pool_accepted: u64,
    pool_occupancy: usize,
    collection_work: u64,
    la_work: u64,
    linear_algebra: Option<LinearAlgebraStats>,
    total_work: u64,
    rho_work: u64,
    rho_correct: bool,
    ratio_vs_rho: Option<f64>,
    work: cryptanalysis_suite::cryptanalysis::quasilinear_relations::OperationCounts,
    relations: Vec<Relation>,
    replay: ReplayOutcome,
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
    la_work: u64,
    la_stats: Option<LinearAlgebraStats>,
    trace_fp_muls: u64,
    trace_trials: u64,
    pool_accepted: u64,
    pool_occupancy: usize,
}

impl Collector {
    fn new(public: PublicInstance, base: FactorBase) -> Self {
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
            la_work: 0,
            la_stats: None,
            trace_fp_muls: 0,
            trace_trials: 0,
            pool_accepted: 0,
            pool_occupancy: 0,
        }
    }

    fn push(&mut self, relation: Relation) {
        if relation.coeffs.is_empty() && relation.da == 0 && relation.db == 0 {
            self.duplicates += 1;
            return;
        }
        if !cryptanalysis_suite::cryptanalysis::quasilinear_relations::verify_relation(
            &self.public,
            &self.base,
            &relation,
        ) {
            self.failed_replay += 1;
            return;
        }
        let (row, rhs) = relation.row(self.public.curve.r, self.base.len() + 1);
        self.relations.push(relation);
        if self.rank.insert(&self.public.curve.work, row, rhs) {
            self.independent += 1;
        } else {
            self.duplicates += 1;
        }
        if self.rank.rank() == self.base.len() + 1 && self.recovered.is_none() {
            let before = self.public.curve.work.snapshot();
            let hub = ((self.base.len() as f64).powf(0.60).ceil() as usize).max(1);
            if let Some((solution, stats)) = solve_sge_wiedemann(
                &self.public.curve.work,
                self.public.curve.r,
                &self.relations,
                self.base.len(),
                hub,
                0x534745,
            ) {
                self.la_stats = Some(stats);
                let d = solution[self.base.len()];
                if self.public.curve.mul_point(&self.public.curve.g, d) == self.public.q {
                    self.recovered = Some(d);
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
    let mut collector = Collector::new(public, base);
    let mut table: HashMap<cryptanalysis_suite::cryptanalysis::residual_walk::Pt, Relation> =
        HashMap::new();
    'outer: for i in 0..b {
        for j in i..b {
            for sign in [1, -1] {
                if i == j && sign == -1 {
                    continue;
                }
                let mut current =
                    Relation::new(collector.public.curve.r, 0, 0, vec![(i, 1), (j, sign)]);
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
                    current =
                        Relation::new(collector.public.curve.r, 0, 0, vec![(i, -1), (j, -sign)]);
                }
                if let Some((index, base_sign)) =
                    collector.base.lookup(&collector.public.curve, &point)
                {
                    let base_relation =
                        Relation::new(collector.public.curve.r, 0, 0, vec![(index, base_sign)]);
                    let closed =
                        Relation::subtract(collector.public.curve.r, &current, &base_relation);
                    collector.push(closed);
                }
                collector.public.curve.work.probe();
                if let Some(previous) = table.insert(point, current.clone()) {
                    let closed = Relation::subtract(collector.public.curve.r, &current, &previous);
                    collector.push(closed);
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
    partials: &mut HashMap<residual_walk::Pt, Relation>,
    factored_discriminant: bool,
) -> (u64, u64, u64) {
    let mut hits = 0;
    let mut quadratics = 0;
    let mut splits = 0;
    if walk.point.inf {
        return (hits, quadratics, splits);
    }
    let mut equations = Vec::new();
    let mut denominators = Vec::new();
    for i in 0..hub_size {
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
            if let Some(j) = collector.base.lookup_x(&collector.public.curve, x) {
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
                        collector.public.curve.r,
                        walk.a,
                        walk.b,
                        vec![(i, si), (j, sj)],
                    ));
                    hits += 1;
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
                    collector.pool_accepted += 1;
                    let current =
                        Relation::new(collector.public.curve.r, walk.a, walk.b, vec![(i, -si)]);
                    collector.public.curve.work.probe();
                    if let Some(previous) = partials.insert(rest, current.clone()) {
                        collector.push(Relation::subtract(
                            collector.public.curve.r,
                            &current,
                            &previous,
                        ));
                    }
                    collector.pool_occupancy = partials.len();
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
    let mut collector = Collector::new(public, base);
    let mut walk = Walk::new(&collector.public, 0x73656d61);
    let mut totals = (0, 0, 0);
    let mut partials = HashMap::new();
    while collector.rank.rank() < b + 1 && collector.public.curve.work.f_mul_eq() <= cap {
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

fn multipoint_arm(public: PublicInstance, b: usize, cap: u64) -> (Collector, u64) {
    let base = FactorBase::build(&public.curve, b).expect("frozen factor base");
    let base_tree = ProductTree::from_points(&public.curve, &base.points);
    let polynomial = base_tree.root().clone();
    let mut collector = Collector::new(public, base);
    let mut walk = Walk::new(&collector.public, 0x6d756c74);
    let mut hits = 0;
    while collector.rank.rank() < b + 1 && collector.public.curve.work.f_mul_eq() <= cap {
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
        for (state, value) in states.into_iter().zip(values) {
            if value == 0 {
                if let Some((index, sign)) =
                    collector.base.lookup(&collector.public.curve, &state.point)
                {
                    collector.push(Relation::new(
                        collector.public.curve.r,
                        state.a,
                        state.b,
                        vec![(index, sign)],
                    ));
                    hits += 1;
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
    let mut collector = Collector::new(public, base);
    let mut walk = Walk::new(&collector.public, 0x706f6f6c);
    let mut table = HashMap::new();
    let mut accepted = 0;
    while collector.rank.rank() < b + 1 && collector.public.curve.work.f_mul_eq() <= cap {
        walk.step(&collector.public);
        let index = splitmix(&collector.public.curve.work, &mut walk.state) as usize % b;
        let residual = collector
            .public
            .curve
            .sub_point(&walk.point, &collector.base.points[index]);
        if pool.lookup(&collector.public.curve, &residual).is_none() {
            continue;
        }
        accepted += 1;
        collector.public.curve.work.probe();
        if let Some(previous) = table.insert(
            residual,
            Relation::new(collector.public.curve.r, walk.a, walk.b, vec![(index, 1)]),
        ) {
            let closed = Relation::subtract(
                collector.public.curve.r,
                &Relation::new(collector.public.curve.r, walk.a, walk.b, vec![(index, 1)]),
                &previous,
            );
            collector.push(closed);
        }
    }
    (collector, accepted, table.len())
}

fn rho_reference(public: PublicInstance, cap: u64) -> Collector {
    let base = FactorBase::build(&public.curve, 1).expect("rho base");
    let mut collector = Collector::new(public, base);
    let mut table = HashMap::new();
    let mut walk = Walk::new(&collector.public, 0x72686f);
    let mut current = Relation::new(collector.public.curve.r, walk.a, walk.b, Vec::new());
    collector.public.curve.work.filter();
    if walk.point.y > collector.public.curve.p - walk.point.y {
        current = Relation::new(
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
            let relation = Relation::subtract(collector.public.curve.r, &current, &previous);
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
            if collector
                .public
                .curve
                .mul_point(&collector.public.curve.g, d)
                == collector.public.q
            {
                collector.recovered = Some(d);
                break;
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
    target_replayed: bool,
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
        let mut outcome = ReplayOutcome {
            relations: self.relations.len(),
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
        outcome.target_replayed = self
            .recovered
            .map(|d| instance.curve.mul(&instance.curve.g, d) == instance.q)
            .unwrap_or(false);
        outcome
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

fn run_cell(bits: u32, seed: u64, beta: f64, arm: Arm) -> (Report, ReplayDocument) {
    let instance = generate_instance(bits, seed);
    let public = PublicInstance::from_raw(&instance);
    let r = public.curve.r;
    let b = ((r as f64).powf(beta).ceil() as usize).max(1);
    let cap = 2_000_000_000;
    let (collector, hits, quadratics, splits, accepted, occupancy) = match arm {
        Arm::PairIncumbent => {
            let mut collector = pair_arm(public, b, cap);
            let before = collector.public.curve.work.snapshot();
            let mut walk = Walk::new(&collector.public, 0x70616972);
            let mut totals = (0, 0, 0);
            let mut partials = HashMap::new();
            while collector.rank.rank() < b + 1 && collector.public.curve.work.f_mul_eq() <= cap {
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
    let work = collector.public.curve.work.snapshot();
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
    let replay_outcome = replay.verify();
    let correct = collector.recovered.map(|d| d == instance.d);
    let rho = rho_reference(PublicInstance::from_raw(&instance), cap);
    let rho_work = rho.public.curve.work.snapshot().f_mul_eq();
    let rho_correct = rho.recovered == Some(instance.d);
    let report = Report {
        schema: "quasilinear-relations-row/v2",
        arm,
        trace_variant: match arm {
            Arm::SemaevSlice => "s3_on_curve_factored_v2",
            Arm::PairIncumbent => "s3_generic_sqrt",
            _ => "none",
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
        complete: collector.rank.rank() == b + 1
            && replay_outcome.target_replayed
            && correct == Some(true),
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
        pool_accepted: accepted,
        pool_occupancy: occupancy,
        collection_work: work.f_mul_eq().saturating_sub(collector.la_work),
        la_work: collector.la_work,
        linear_algebra: collector.la_stats.clone(),
        total_work: work.f_mul_eq(),
        rho_work,
        rho_correct,
        ratio_vs_rho: (rho_work > 0 && collector.rank.rank() == b + 1 && correct == Some(true))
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
            println!("{{\"controls\":\"pass\",\"d_solv\":2}}");
        }
        _ => panic!("usage: cell BITS SEED BETA ARM [REPLAY_JSON] | replay FILE | controls"),
    }
}
