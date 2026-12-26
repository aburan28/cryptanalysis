use std::collections::{HashMap, HashSet, VecDeque};

use serde::{Deserialize, Serialize};

use super::fast_signed_graph::FastSignedLpGraph;
use super::quasilinear_relations::{
    scalar_inverse, verify_relation, FactorBase, PublicInstance, RankSystem, Relation, Work,
    WorkCapExceeded,
};

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PartialRelation {
    pub da: u64,
    pub db: u64,
    pub base_index: usize,
    pub base_coefficient: i64,
    pub u: usize,
    pub su: i64,
    pub v: usize,
    pub sv: i64,
    #[serde(default)]
    pub extra_base_coefficients: Vec<(usize, i64)>,
}

impl PartialRelation {
    fn residual_mod(&self, work: &Work, r: u64) -> Relation {
        let mut coefficients = self.extra_base_coefficients.clone();
        coefficients.push((self.base_index, self.base_coefficient));
        Relation::new(work, r, self.da, self.db, coefficients)
    }
}

pub fn verify_partial_relation(
    instance: &PublicInstance,
    base: &FactorBase,
    pool: &FactorBase,
    partial: &PartialRelation,
) -> bool {
    instance.curve.work.replay();
    if partial.u == partial.v
        || !matches!(partial.su, -1 | 1)
        || !matches!(partial.sv, -1 | 1)
        || !matches!(partial.base_coefficient, -1 | 1)
    {
        return false;
    }
    let (Some(base_point), Some(left), Some(right)) = (
        base.points.get(partial.base_index),
        pool.points.get(partial.u),
        pool.points.get(partial.v),
    ) else {
        return false;
    };
    let mut acc = instance.curve.combine(&instance.q, partial.da, partial.db);
    acc = instance.curve.sub_point(
        &acc,
        &instance
            .curve
            .mul_signed(base_point, partial.base_coefficient),
    );
    let mut previous_index = None;
    for &(index, coefficient) in &partial.extra_base_coefficients {
        instance.curve.work.filter();
        let Some(extra_point) = base.points.get(index) else {
            return false;
        };
        if coefficient == 0 || previous_index.is_some_and(|previous| previous >= index) {
            return false;
        }
        if coefficient < 0 {
            instance.curve.work.count_add();
        }
        acc = instance
            .curve
            .sub_point(&acc, &instance.curve.mul_signed(extra_point, coefficient));
        previous_index = Some(index);
    }
    acc = instance
        .curve
        .sub_point(&acc, &instance.curve.mul_signed(left, partial.su));
    acc = instance
        .curve
        .sub_point(&acc, &instance.curve.mul_signed(right, partial.sv));
    acc.inf
}

fn factor_mod(r: u64, factor: i64) -> u64 {
    let magnitude = factor.unsigned_abs() % r;
    if factor < 0 {
        (r - magnitude) % r
    } else {
        magnitude
    }
}

pub(crate) fn scale_relation(work: &Work, r: u64, relation: &Relation, factor: i64) -> Relation {
    if factor == 0 {
        return Relation::new(work, r, 0, 0, Vec::new());
    }
    let factor = factor_mod(r, factor);
    work.scalar();
    let da = ((relation.da as u128 * factor as u128) % r as u128) as u64;
    work.scalar();
    let db = ((relation.db as u128 * factor as u128) % r as u128) as u64;
    let coeffs = relation
        .coeffs
        .iter()
        .map(|&(index, coefficient)| {
            work.scalar();
            let left = factor_mod(r, coefficient);
            let value = ((left as u128 * factor as u128) % r as u128) as i64;
            (index, value)
        })
        .collect();
    Relation::new(work, r, da, db, coeffs)
}

pub(crate) fn add_scaled(
    work: &Work,
    r: u64,
    left: &Relation,
    right: &Relation,
    right_factor: i64,
) -> Relation {
    let right = scale_relation(work, r, right, right_factor);
    work.scalar();
    let da = ((left.da as u128 + right.da as u128) % r as u128) as u64;
    work.scalar();
    let db = ((left.db as u128 + right.db as u128) % r as u128) as u64;
    let mut coeffs = left.coeffs.clone();
    coeffs.extend(right.coeffs);
    let combined = Relation::new(work, r, da, db, coeffs);
    let mut normalized = Vec::with_capacity(combined.coeffs.len());
    for &(index, coefficient) in &combined.coeffs {
        work.scalar();
        let value = factor_mod(r, coefficient);
        if value != 0 {
            normalized.push((index, value as i64));
        }
    }
    Relation::new(work, r, combined.da, combined.db, normalized)
}

#[derive(Clone, Debug)]
struct TreeEdge {
    partial: PartialRelation,
    component: usize,
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct SignedGraphStats {
    pub accepted_edges: usize,
    pub tree_edges: usize,
    pub even_cycles: usize,
    pub odd_cycles: usize,
    pub anchored_components: usize,
    pub gauge_changes: usize,
    pub expression_updates: usize,
}

#[derive(Debug)]
pub struct SignedLpGraph {
    r: u64,
    gamma: Vec<i64>,
    anchor: Vec<i64>,
    expressions: Vec<Relation>,
    component: Vec<usize>,
    components: Vec<Vec<usize>>,
    tree: Vec<TreeEdge>,
    stats: SignedGraphStats,
}

pub(crate) fn cap_guard(work: &Work, cap: u64) -> Result<(), WorkCapExceeded> {
    if work.complete_work() > cap {
        Err(WorkCapExceeded)
    } else {
        Ok(())
    }
}

impl SignedLpGraph {
    pub fn new(work: &Work, r: u64, vertices: usize) -> Self {
        Self {
            r,
            gamma: vec![1; vertices],
            anchor: vec![1; vertices],
            expressions: (0..vertices)
                .map(|_| Relation::new(work, r, 0, 0, Vec::new()))
                .collect(),
            component: (0..vertices).collect(),
            components: (0..vertices).map(|index| vec![index]).collect(),
            tree: Vec::new(),
            stats: SignedGraphStats::default(),
        }
    }

    pub fn stats(&self) -> &SignedGraphStats {
        &self.stats
    }

    fn projection(&self, work: &Work, partial: &PartialRelation) -> Option<Relation> {
        let u = partial.u;
        let v = partial.v;
        if self.anchor[u] != 0 || self.anchor[v] != 0 {
            return None;
        }
        work.cycle_path();
        let left = partial.su * self.gamma[u];
        let right = partial.sv * self.gamma[v];
        let residual = partial.residual_mod(work, self.r);
        let eliminated = add_scaled(work, self.r, &residual, &self.expressions[u], -left);
        Some(add_scaled(
            work,
            self.r,
            &eliminated,
            &self.expressions[v],
            -right,
        ))
    }

    fn regauge(
        &mut self,
        work: &Work,
        component: usize,
        factor: i64,
        cap: u64,
    ) -> Result<(), WorkCapExceeded> {
        if factor == 1 {
            return Ok(());
        }
        self.stats.gauge_changes += 1;
        let vertices = self.components[component].clone();
        for vertex in vertices {
            cap_guard(work, cap)?;
            work.graph();
            self.gamma[vertex] *= factor;
            self.anchor[vertex] *= factor;
            self.expressions[vertex] =
                scale_relation(work, self.r, &self.expressions[vertex], factor);
        }
        cap_guard(work, cap)
    }

    fn set_anchor(
        &mut self,
        work: &Work,
        component: usize,
        expression: &Relation,
        cap: u64,
    ) -> Result<(), WorkCapExceeded> {
        let vertices = self.components[component].clone();
        for vertex in vertices {
            cap_guard(work, cap)?;
            work.graph();
            self.stats.expression_updates += 1;
            let coefficient = self.anchor[vertex];
            self.expressions[vertex] = add_scaled(
                work,
                self.r,
                &self.expressions[vertex],
                expression,
                coefficient,
            );
            self.anchor[vertex] = 0;
        }
        cap_guard(work, cap)
    }

    fn merge_components(
        &mut self,
        work: &Work,
        keep: usize,
        remove: usize,
        cap: u64,
    ) -> Result<(), WorkCapExceeded> {
        let removed = self.components[remove].clone();
        for &vertex in &removed {
            cap_guard(work, cap)?;
            work.dsu();
            self.component[vertex] = keep;
            self.components[keep].push(vertex);
        }
        for edge in &mut self.tree {
            if edge.component == remove {
                cap_guard(work, cap)?;
                work.graph();
                edge.component = keep;
            }
        }
        self.components[remove].clear();
        cap_guard(work, cap)
    }

    fn component_tree_edges(&self, component: usize) -> Vec<PartialRelation> {
        self.tree
            .iter()
            .filter(|edge| edge.component == component)
            .map(|edge| edge.partial.clone())
            .collect()
    }

    pub fn insert(&mut self, work: &Work, partial: PartialRelation) -> Vec<Relation> {
        self.insert_capped(work, partial, u64::MAX)
            .expect("uncapped signed graph insertion")
    }

    pub fn insert_capped(
        &mut self,
        work: &Work,
        partial: PartialRelation,
        cap: u64,
    ) -> Result<Vec<Relation>, WorkCapExceeded> {
        cap_guard(work, cap)?;
        assert!(partial.u != partial.v);
        self.stats.accepted_edges += 1;
        work.graph();
        let u = partial.u;
        let v = partial.v;
        let component_u = self.component[u];
        let component_v = self.component[v];
        if component_u == component_v {
            work.cycle_path();
            let left = partial.su * self.gamma[u];
            let right = partial.sv * self.gamma[v];
            let residual = partial.residual_mod(work, self.r);
            let eliminated = add_scaled(work, self.r, &residual, &self.expressions[u], -left);
            let eliminated = add_scaled(work, self.r, &eliminated, &self.expressions[v], -right);
            let anchor_coefficient = left * self.anchor[u] + right * self.anchor[v];
            if anchor_coefficient == 0 {
                self.stats.even_cycles += 1;
                cap_guard(work, cap)?;
                return Ok(vec![eliminated]);
            }
            self.stats.odd_cycles += 1;
            let inverse = scalar_inverse(work, factor_mod(self.r, anchor_coefficient), self.r)
                .expect("odd-prime anchor coefficient is invertible");
            let inverse = if inverse > i64::MAX as u64 {
                panic!("toy scalar exceeds signed relation representation")
            } else {
                inverse as i64
            };
            let anchor_expression = scale_relation(work, self.r, &eliminated, inverse);
            self.set_anchor(work, component_u, &anchor_expression, cap)?;
            self.stats.anchored_components += 1;
            let mut projections = Vec::new();
            for edge in self.component_tree_edges(component_u) {
                cap_guard(work, cap)?;
                if let Some(projection) = self.projection(work, &edge) {
                    projections.push(projection);
                }
                cap_guard(work, cap)?;
            }
            let closing = self
                .projection(work, &partial)
                .expect("odd cycle anchored its component");
            projections.push(closing);
            cap_guard(work, cap)?;
            return Ok(projections);
        }

        self.stats.tree_edges += 1;
        let left = partial.su * self.gamma[u];
        let right = partial.sv * self.gamma[v];
        self.regauge(work, component_v, left * right, cap)?;
        let normalized = left;
        let residual = scale_relation(
            work,
            self.r,
            &partial.residual_mod(work, self.r),
            normalized,
        );
        let anchor_u = self.anchor[u];
        let anchor_v = self.anchor[v];
        let expression_u = self.expressions[u].clone();
        let expression_v = self.expressions[v].clone();
        let connecting = add_scaled(work, self.r, &residual, &expression_u, -1);
        let connecting = add_scaled(work, self.r, &connecting, &expression_v, -1);
        let component_u_edges_before_connect =
            (anchor_u != 0 && anchor_v == 0).then(|| self.component_tree_edges(component_u));
        self.tree.push(TreeEdge {
            partial: partial.clone(),
            component: component_u,
        });
        let mut projections = Vec::new();
        match (anchor_u, anchor_v) {
            (0, 0) => {
                self.merge_components(work, component_u, component_v, cap)?;
                if let Some(projection) = self.projection(work, &partial) {
                    projections.push(projection);
                }
            }
            (0, _) => {
                let anchor_expression = scale_relation(work, self.r, &connecting, anchor_v);
                self.set_anchor(work, component_v, &anchor_expression, cap)?;
                self.stats.anchored_components += 1;
                for edge in self.component_tree_edges(component_v) {
                    cap_guard(work, cap)?;
                    if let Some(projection) = self.projection(work, &edge) {
                        projections.push(projection);
                    }
                    cap_guard(work, cap)?;
                }
                for edge in &mut self.tree {
                    if edge.component == component_v {
                        edge.component = component_u;
                    }
                }
                self.merge_components(work, component_u, component_v, cap)?;
                if let Some(projection) = self.projection(work, &partial) {
                    projections.push(projection);
                }
            }
            (_, 0) => {
                let anchor_expression = scale_relation(work, self.r, &connecting, anchor_u);
                self.set_anchor(work, component_u, &anchor_expression, cap)?;
                self.stats.anchored_components += 1;
                for edge in
                    component_u_edges_before_connect.expect("captured before connecting edge")
                {
                    cap_guard(work, cap)?;
                    if let Some(projection) = self.projection(work, &edge) {
                        projections.push(projection);
                    }
                    cap_guard(work, cap)?;
                }
                self.merge_components(work, component_u, component_v, cap)?;
                if let Some(projection) = self.projection(work, &partial) {
                    projections.push(projection);
                }
            }
            (_, _) => {
                let new_anchor_v = -anchor_v * anchor_u;
                let anchor_scale = anchor_v;
                let vertices = self.components[component_v].clone();
                for vertex in vertices {
                    cap_guard(work, cap)?;
                    work.graph();
                    self.stats.expression_updates += 1;
                    let old_anchor = self.anchor[vertex];
                    self.expressions[vertex] = add_scaled(
                        work,
                        self.r,
                        &self.expressions[vertex],
                        &connecting,
                        old_anchor * anchor_scale,
                    );
                    self.anchor[vertex] = old_anchor * new_anchor_v;
                }
                self.merge_components(work, component_u, component_v, cap)?;
            }
        }
        cap_guard(work, cap)?;
        Ok(projections)
    }
}

#[derive(Debug)]
pub struct BaseCollector {
    pub public: PublicInstance,
    pub base: FactorBase,
    pub rank: RankSystem,
    pub relations: Vec<Relation>,
    pub recovered: Option<u64>,
    pub independent: usize,
    pub duplicates: usize,
    pub trivial: usize,
    pub failed_replay: usize,
    sparse_normalization: bool,
    reduced_arithmetic: bool,
    signed_arithmetic: bool,
    cancelling_arithmetic: bool,
    reciprocal_normalization: bool,
}

impl BaseCollector {
    pub fn new(public: PublicInstance, base: FactorBase) -> Self {
        let rank = RankSystem::new(public.curve.r, base.len() + 1);
        Self {
            public,
            base,
            rank,
            relations: Vec::new(),
            recovered: None,
            independent: 0,
            duplicates: 0,
            trivial: 0,
            failed_replay: 0,
            sparse_normalization: false,
            reduced_arithmetic: false,
            signed_arithmetic: false,
            cancelling_arithmetic: false,
            reciprocal_normalization: false,
        }
    }

    pub fn new_reciprocal(public: PublicInstance, base: FactorBase) -> Self {
        let mut collector = Self::new_cancelling(public, base);
        collector.reciprocal_normalization = true;
        collector
    }

    pub fn new_cancelling(public: PublicInstance, base: FactorBase) -> Self {
        let mut collector = Self::new(public, base);
        collector.cancelling_arithmetic = true;
        collector
    }

    pub fn new_signed(public: PublicInstance, base: FactorBase) -> Self {
        let mut collector = Self::new(public, base);
        collector.signed_arithmetic = true;
        collector
    }

    pub fn new_reduced(public: PublicInstance, base: FactorBase) -> Self {
        let mut collector = Self::new(public, base);
        collector.reduced_arithmetic = true;
        collector
    }

    pub fn new_sparse_normalized(public: PublicInstance, base: FactorBase) -> Self {
        let mut collector = Self::new(public, base);
        collector.sparse_normalization = true;
        collector
    }

    pub fn push(&mut self, relation: Relation) -> bool {
        self.public.curve.work.graph();
        if relation.coeffs.is_empty() && relation.da == 0 && relation.db == 0 {
            self.trivial += 1;
            return false;
        }
        if !verify_relation(&self.public, &self.base, &relation) {
            self.failed_replay += 1;
            return false;
        }
        let (row, rhs) = relation.row(
            &self.public.curve.work,
            self.public.curve.r,
            self.base.len() + 1,
        );
        self.relations.push(relation);
        let independent = if self.reciprocal_normalization {
            self.rank
                .insert_reciprocal(&self.public.curve.work, row, rhs)
        } else if self.cancelling_arithmetic {
            self.rank
                .insert_cancelling(&self.public.curve.work, row, rhs)
        } else if self.signed_arithmetic {
            self.rank.insert_signed(&self.public.curve.work, row, rhs)
        } else if self.reduced_arithmetic {
            self.rank.insert_reduced(&self.public.curve.work, row, rhs)
        } else if self.sparse_normalization {
            self.rank
                .insert_sparse_normalized(&self.public.curve.work, row, rhs)
        } else {
            self.rank.insert(&self.public.curve.work, row, rhs)
        };
        if !independent {
            self.duplicates += 1;
            return false;
        }
        self.independent += 1;
        if self.rank.rank() == self.base.len() + 1 && self.recovered.is_none() {
            self.public.curve.work.sge_la();
            let solution = self.rank.solution().expect("full-rank RREF has a solution");
            let d = solution[self.base.len()];
            self.public.curve.work.replay();
            if self.public.curve.mul_point(&self.public.curve.g, d) == self.public.q {
                self.recovered = Some(d);
            }
        }
        true
    }

    pub fn complete(&self) -> bool {
        self.rank.rank() == self.base.len() + 1 && self.recovered.is_some()
    }
}

#[derive(Debug)]
pub struct Dense2lpCollector {
    pub base: BaseCollector,
    pub pool: FactorBase,
    pub graph: FastSignedLpGraph,
    pub partials: Vec<PartialRelation>,
    pub failed_partial_replay: usize,
}

impl Dense2lpCollector {
    pub fn new(public: PublicInstance, base: FactorBase, pool: FactorBase) -> Self {
        let graph = FastSignedLpGraph::new(&public.curve.work, public.curve.r, pool.len());
        Self {
            base: BaseCollector::new(public, base),
            pool,
            graph,
            partials: Vec::new(),
            failed_partial_replay: 0,
        }
    }

    pub fn new_reciprocal(public: PublicInstance, base: FactorBase, pool: FactorBase) -> Self {
        let graph = SignedLpGraph::new(&public.curve.work, public.curve.r, pool.len());
        Self {
            base: BaseCollector::new_reciprocal(public, base),
            pool,
            graph,
            partials: Vec::new(),
            failed_partial_replay: 0,
        }
    }

    pub fn new_cancelling(public: PublicInstance, base: FactorBase, pool: FactorBase) -> Self {
        let graph = SignedLpGraph::new(&public.curve.work, public.curve.r, pool.len());
        Self {
            base: BaseCollector::new_cancelling(public, base),
            pool,
            graph,
            partials: Vec::new(),
            failed_partial_replay: 0,
        }
    }

    pub fn new_signed(public: PublicInstance, base: FactorBase, pool: FactorBase) -> Self {
        let graph = SignedLpGraph::new(&public.curve.work, public.curve.r, pool.len());
        Self {
            base: BaseCollector::new_signed(public, base),
            pool,
            graph,
            partials: Vec::new(),
            failed_partial_replay: 0,
        }
    }

    pub fn new_reduced(public: PublicInstance, base: FactorBase, pool: FactorBase) -> Self {
        let graph = SignedLpGraph::new(&public.curve.work, public.curve.r, pool.len());
        Self {
            base: BaseCollector::new_reduced(public, base),
            pool,
            graph,
            partials: Vec::new(),
            failed_partial_replay: 0,
        }
    }

    pub fn new_sparse_normalized(
        public: PublicInstance,
        base: FactorBase,
        pool: FactorBase,
    ) -> Self {
        let graph = SignedLpGraph::new(&public.curve.work, public.curve.r, pool.len());
        Self {
            base: BaseCollector::new_sparse_normalized(public, base),
            pool,
            graph,
            partials: Vec::new(),
            failed_partial_replay: 0,
        }
    }

    pub fn accept(&mut self, partial: PartialRelation) {
        self.accept_capped(partial, u64::MAX)
            .expect("uncapped dense relation acceptance");
    }

    pub fn accept_capped(
        &mut self,
        partial: PartialRelation,
        cap: u64,
    ) -> Result<(), WorkCapExceeded> {
        cap_guard(&self.base.public.curve.work, cap)?;
        if !verify_partial_relation(&self.base.public, &self.base.base, &self.pool, &partial) {
            self.failed_partial_replay += 1;
            return Ok(());
        }
        cap_guard(&self.base.public.curve.work, cap)?;
        let projections =
            self.graph
                .insert_capped(&self.base.public.curve.work, partial.clone(), cap)?;
        self.partials.push(partial);
        for projection in projections {
            cap_guard(&self.base.public.curve.work, cap)?;
            self.base.push(projection);
            cap_guard(&self.base.public.curve.work, cap)?;
            if self.base.complete() {
                break;
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct GraphSummary {
    pub vertices: usize,
    pub edges: usize,
    pub components: usize,
    pub cycle_rank: usize,
    pub two_core_vertices: usize,
    pub two_core_edges: usize,
    pub giant_component: usize,
    pub giant_fraction: f64,
    pub delta: Option<f64>,
}

#[derive(Clone, Debug)]
pub struct SimpleGraph {
    vertices: usize,
    edges: HashSet<(usize, usize)>,
}

impl SimpleGraph {
    pub fn new(vertices: usize) -> Self {
        Self {
            vertices,
            edges: HashSet::new(),
        }
    }

    pub fn from_partials(vertices: usize, partials: &[PartialRelation], work: &Work) -> Self {
        let mut graph = Self::new(vertices);
        for partial in partials {
            work.hash();
            work.probe();
            work.graph();
            graph.add_edge(partial.u, partial.v);
        }
        graph
    }

    fn add_edge(&mut self, u: usize, v: usize) -> bool {
        if u == v || u >= self.vertices || v >= self.vertices {
            return false;
        }
        self.edges.insert((u.min(v), u.max(v)))
    }

    fn remove_edge(&mut self, edge: (usize, usize)) {
        self.edges.remove(&(edge.0.min(edge.1), edge.0.max(edge.1)));
    }

    fn edge_list(&self) -> Vec<(usize, usize)> {
        let mut edges: Vec<_> = self.edges.iter().copied().collect();
        edges.sort_unstable();
        edges
    }

    pub fn summary(&self, work: &Work) -> GraphSummary {
        let mut adjacency = vec![Vec::new(); self.vertices];
        for &(u, v) in &self.edges {
            work.graph();
            adjacency[u].push(v);
            adjacency[v].push(u);
        }
        let mut visited = vec![false; self.vertices];
        let mut components = 0;
        let mut giant = 0;
        for start in 0..self.vertices {
            if visited[start] || adjacency[start].is_empty() {
                continue;
            }
            work.dsu();
            components += 1;
            let mut queue = VecDeque::from([start]);
            visited[start] = true;
            let mut size = 0;
            while let Some(vertex) = queue.pop_front() {
                work.dsu();
                size += 1;
                for &next in &adjacency[vertex] {
                    work.dsu();
                    if !visited[next] {
                        visited[next] = true;
                        queue.push_back(next);
                    }
                }
            }
            giant = giant.max(size);
        }
        let active_vertices = adjacency
            .iter()
            .filter(|neighbors| !neighbors.is_empty())
            .count();
        let cycle_rank = self.edges.len() + components - active_vertices;
        let mut core = vec![true; self.vertices];
        let mut degree: Vec<_> = adjacency.iter().map(Vec::len).collect();
        let mut queue: VecDeque<_> = (0..self.vertices)
            .filter(|&vertex| degree[vertex] < 2)
            .collect();
        while let Some(vertex) = queue.pop_front() {
            if !core[vertex] {
                continue;
            }
            work.graph();
            core[vertex] = false;
            for &next in &adjacency[vertex] {
                if core[next] {
                    work.graph();
                    degree[next] -= 1;
                    if degree[next] < 2 {
                        queue.push_back(next);
                    }
                }
            }
        }
        let two_core_vertices = core.iter().filter(|&&keep| keep).count();
        let two_core_edges = self
            .edges
            .iter()
            .filter(|&&(u, v)| core[u] && core[v])
            .count();
        let delta = (cycle_rank > 0 && active_vertices > 1)
            .then(|| (cycle_rank as f64).ln() / (active_vertices as f64).ln() - 1.0);
        GraphSummary {
            vertices: active_vertices,
            edges: self.edges.len(),
            components,
            cycle_rank,
            two_core_vertices,
            two_core_edges,
            giant_component: giant,
            giant_fraction: if active_vertices == 0 {
                0.0
            } else {
                giant as f64 / active_vertices as f64
            },
            delta,
        }
    }
}

pub fn splitmix64(work: &Work, state: &mut u64) -> u64 {
    work.hash();
    *state = state.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

pub fn rewire(graph: &SimpleGraph, work: &Work, state: &mut u64) -> SimpleGraph {
    let mut output = SimpleGraph {
        vertices: graph.vertices,
        edges: graph.edges.clone(),
    };
    let swaps = (4 * graph.edges.len()).max(1);
    let max_attempts = (40 * swaps).max(100);
    let mut completed = 0;
    for _ in 0..max_attempts {
        if completed == swaps || output.edges.len() < 2 {
            break;
        }
        let edges = output.edge_list();
        let first = splitmix64(work, state) as usize % edges.len();
        let mut second = splitmix64(work, state) as usize % edges.len();
        if first == second {
            second = (second + 1) % edges.len();
        }
        let (a, b) = edges[first];
        let (c, d) = edges[second];
        let flip = splitmix64(work, state) & 1 == 1;
        let (new_first, new_second) = if flip {
            ((a, d), (c, b))
        } else {
            ((a, c), (b, d))
        };
        work.hash();
        work.hash();
        work.probe();
        work.probe();
        work.graph();
        if new_first.0 == new_first.1
            || new_second.0 == new_second.1
            || (new_first.0.min(new_first.1), new_first.0.max(new_first.1))
                == (
                    new_second.0.min(new_second.1),
                    new_second.0.max(new_second.1),
                )
            || output
                .edges
                .contains(&(new_first.0.min(new_first.1), new_first.0.max(new_first.1)))
            || output.edges.contains(&(
                new_second.0.min(new_second.1),
                new_second.0.max(new_second.1),
            ))
        {
            continue;
        }
        for _ in 0..4 {
            work.hash();
            work.probe();
        }
        output.remove_edge((a, b));
        output.remove_edge((c, d));
        output.add_edge(new_first.0, new_first.1);
        output.add_edge(new_second.0, new_second.1);
        completed += 1;
    }
    output
}

pub fn erdos_renyi(vertices: usize, edges: usize, work: &Work, state: &mut u64) -> SimpleGraph {
    let mut graph = SimpleGraph::new(vertices);
    let target = edges.min(vertices.saturating_mul(vertices.saturating_sub(1)) / 2);
    if target == vertices.saturating_mul(vertices.saturating_sub(1)) / 2 {
        for u in 0..vertices {
            for v in u + 1..vertices {
                work.hash();
                work.probe();
                work.graph();
                graph.add_edge(u, v);
            }
        }
        return graph;
    }
    let max_attempts = (100 * target.saturating_mul(target + 1)).max(1000);
    for _ in 0..max_attempts {
        if graph.edges.len() == target || vertices < 2 {
            break;
        }
        let u = splitmix64(work, state) as usize % vertices;
        let v = splitmix64(work, state) as usize % vertices;
        work.hash();
        work.probe();
        work.graph();
        graph.add_edge(u, v);
    }
    graph
}

pub fn active_graph(partials: &[PartialRelation], pool_size: usize, work: &Work) -> SimpleGraph {
    let full = SimpleGraph::from_partials(pool_size, partials, work);
    let mut used: Vec<_> = partials.iter().flat_map(|edge| [edge.u, edge.v]).collect();
    used.sort_unstable();
    used.dedup();
    let mut mapping = HashMap::new();
    for (index, vertex) in used.iter().copied().enumerate() {
        work.hash();
        work.probe();
        work.graph();
        mapping.insert(vertex, index);
    }
    let mut compact = SimpleGraph::new(used.len());
    for (u, v) in full.edge_list() {
        work.hash();
        work.hash();
        work.probe();
        work.probe();
        work.graph();
        compact.add_edge(mapping[&u], mapping[&v]);
    }
    compact
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::quasilinear_relations::generate_instance;

    fn fixture() -> (PublicInstance, FactorBase, FactorBase) {
        let raw = generate_instance(12, 11);
        let public = PublicInstance::from_raw(&raw);
        let base = FactorBase::build(&public.curve, 4).unwrap();
        let pool =
            super::super::quasilinear_relations::build_disjoint_pool(&public.curve, &base, 6)
                .unwrap();
        (public, base, pool)
    }

    fn planted(
        public: &PublicInstance,
        base: &FactorBase,
        pool: &FactorBase,
        base_index: usize,
        u: usize,
        su: i64,
        v: usize,
        sv: i64,
    ) -> PartialRelation {
        let mut target = base.points[base_index];
        target = public
            .curve
            .add_point(&target, &public.curve.mul_signed(&pool.points[u], su));
        target = public
            .curve
            .add_point(&target, &public.curve.mul_signed(&pool.points[v], sv));
        let da = (0..public.curve.r)
            .find(|&scalar| public.curve.mul_point(&public.curve.g, scalar) == target)
            .expect("whole prime-order synthetic group");
        PartialRelation {
            da,
            db: 0,
            base_index,
            base_coefficient: 1,
            u,
            su,
            v,
            sv,
            extra_base_coefficients: Vec::new(),
        }
    }

    #[test]
    fn even_cycle_projects_and_raw_tree_edges_have_no_rank_credit() {
        let (public, base, pool) = fixture();
        let mut collector = Dense2lpCollector::new(public, base, pool);
        let edges = [(0, 1), (1, 2), (2, 3)];
        for (index, &(u, v)) in edges.iter().enumerate() {
            let partial = planted(
                &collector.base.public,
                &collector.base.base,
                &collector.pool,
                index,
                u,
                1,
                v,
                1,
            );
            collector.accept(partial);
        }
        assert_eq!(collector.base.rank.rank(), 0);
        assert_eq!(collector.graph.stats().tree_edges, 3);
        let closing = planted(
            &collector.base.public,
            &collector.base.base,
            &collector.pool,
            3,
            3,
            1,
            0,
            1,
        );
        collector.accept(closing);
        assert_eq!(collector.graph.stats().even_cycles, 1);
        assert_eq!(collector.graph.stats().odd_cycles, 0);
        assert!(collector.base.rank.rank() > 0);
        assert_eq!(collector.base.failed_replay, 0);
        for relation in &collector.base.relations {
            assert!(verify_relation(
                &collector.base.public,
                &collector.base.base,
                relation
            ));
        }
    }

    #[test]
    fn odd_cycle_anchors_component_and_replays_every_projection() {
        let (public, base, pool) = fixture();
        let mut collector = Dense2lpCollector::new(public, base, pool);
        for (index, (u, v)) in [(0, 1), (1, 2), (2, 0)].into_iter().enumerate() {
            let partial = planted(
                &collector.base.public,
                &collector.base.base,
                &collector.pool,
                index,
                u,
                1,
                v,
                1,
            );
            collector.accept(partial);
        }
        assert_eq!(collector.graph.stats().odd_cycles, 1);
        assert_eq!(collector.graph.stats().anchored_components, 1);
        assert_eq!(collector.base.rank.rank(), 0);
        assert_eq!(collector.base.trivial, 3);
        let dependent = planted(
            &collector.base.public,
            &collector.base.base,
            &collector.pool,
            3,
            0,
            1,
            1,
            1,
        );
        collector.accept(dependent);
        assert!(collector.base.rank.rank() > 0);
        assert_eq!(collector.base.failed_replay, 0);
        for relation in &collector.base.relations {
            assert!(verify_relation(
                &collector.base.public,
                &collector.base.base,
                relation
            ));
        }
    }

    #[test]
    fn joining_two_anchored_components_emits_replayed_base_relation() {
        let (public, base, pool) = fixture();
        let mut collector = Dense2lpCollector::new(public, base, pool);
        for vertices in [[0, 1, 2], [3, 4, 5]] {
            for (base_index, edge) in [(0, 1), (1, 2), (2, 0)].into_iter().enumerate() {
                let partial = planted(
                    &collector.base.public,
                    &collector.base.base,
                    &collector.pool,
                    base_index,
                    vertices[edge.0],
                    1,
                    vertices[edge.1],
                    1,
                );
                collector.accept(partial);
            }
        }
        assert_eq!(collector.graph.stats().anchored_components, 2);
        assert_eq!(collector.base.rank.rank(), 0);
        let connecting = planted(
            &collector.base.public,
            &collector.base.base,
            &collector.pool,
            3,
            0,
            1,
            3,
            1,
        );
        collector.accept(connecting);
        assert!(collector.base.rank.rank() > 0);
        assert_eq!(collector.base.failed_replay, 0);
        assert!(collector.base.relations.iter().any(|relation| {
            !relation.coeffs.is_empty()
                && verify_relation(&collector.base.public, &collector.base.base, relation)
        }));
    }

    #[test]
    fn anchored_to_unanchored_merge_emits_connecting_projection_once() {
        let work = Work::default();
        let mut graph = SignedLpGraph::new(&work, 101, 4);
        for (index, (u, v)) in [(0, 1), (1, 2), (2, 0)].into_iter().enumerate() {
            let partial = PartialRelation {
                da: (index * 7 + 1) as u64,
                db: (index * 11 + 2) as u64,
                base_index: index,
                base_coefficient: 1,
                u,
                su: 1,
                v,
                sv: 1,
                extra_base_coefficients: Vec::new(),
            };
            graph.insert(&work, partial);
        }
        let connecting = PartialRelation {
            da: 42,
            db: 17,
            base_index: 3,
            base_coefficient: 1,
            u: 3,
            su: 1,
            v: 0,
            sv: 1,
            extra_base_coefficients: Vec::new(),
        };
        assert_eq!(graph.insert(&work, connecting).len(), 1);
    }

    #[test]
    fn multibase_partials_replay_normalize_and_reject_mutations() {
        let (public, base, pool) = fixture();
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
        let before = public.curve.work.snapshot();
        assert!(verify_partial_relation(&public, &base, &pool, &partial));
        let after = public.curve.work.snapshot();
        assert!(after.fp_add >= before.fp_add + 2);
        let relation = partial.residual_mod(&public.curve.work, public.curve.r);
        assert_eq!(relation.coeffs, vec![(0, -1), (1, 2), (2, -1)]);
        let mut base_target = public.curve.sub_point(&target, &pool.points[0]);
        base_target = public.curve.sub_point(&base_target, &pool.points[1]);
        let full_da = (0..public.curve.r)
            .find(|&scalar| public.curve.mul_point(&public.curve.g, scalar) == base_target)
            .unwrap();
        let full_relation = Relation::new(
            &public.curve.work,
            public.curve.r,
            full_da,
            0,
            relation.coeffs.clone(),
        );
        assert!(verify_relation(&public, &base, &full_relation));
        let mut collector = BaseCollector::new(public, base);
        assert!(collector.push(full_relation));
        assert_eq!(collector.rank.rank(), 1);
        let (public, base, pool) = fixture();
        let mut mutated = partial.clone();
        mutated.extra_base_coefficients[1].1 += 1;
        assert!(!verify_partial_relation(&public, &base, &pool, &mutated));
        let mut unsorted = partial.clone();
        unsorted.extra_base_coefficients.swap(0, 1);
        assert!(!verify_partial_relation(&public, &base, &pool, &unsorted));
        let mut zero = partial;
        zero.extra_base_coefficients[2].1 = 0;
        assert!(!verify_partial_relation(&public, &base, &pool, &zero));
        let (public, base, pool) = fixture();
        let mut collector = Dense2lpCollector::new(public, base, pool);
        collector.accept(mutated);
        assert!(collector.partials.is_empty());
        assert_eq!(collector.base.rank.rank(), 0);
        assert_eq!(collector.failed_partial_replay, 1);
    }

    #[test]
    fn capped_projection_batch_stops_without_rank_credit() {
        let (public, base, pool) = fixture();
        let mut collector = Dense2lpCollector::new(public, base, pool);
        let partial = planted(
            &collector.base.public,
            &collector.base.base,
            &collector.pool,
            0,
            0,
            1,
            1,
            1,
        );
        assert!(collector.accept_capped(partial, 0).is_err());
        assert_eq!(collector.base.rank.rank(), 0);
        assert!(collector.partials.is_empty());
    }

    #[test]
    fn trivial_projection_has_no_rank_credit() {
        let (public, base, _) = fixture();
        let mut collector = BaseCollector::new(public, base);
        assert!(!collector.push(Relation::new(
            &collector.public.curve.work,
            collector.public.curve.r,
            0,
            0,
            Vec::new(),
        )));
        assert_eq!(collector.trivial, 1);
        assert_eq!(collector.rank.rank(), 0);
    }

    #[test]
    fn mutation_wrong_target_and_pool_permutation_are_rejected() {
        let (mut public, base, mut pool) = fixture();
        let partial = planted(&public, &base, &pool, 0, 0, 1, 1, -1);
        assert!(verify_partial_relation(&public, &base, &pool, &partial));
        let mut mutated = partial.clone();
        mutated.da = (mutated.da + 1) % public.curve.r;
        assert!(!verify_partial_relation(&public, &base, &pool, &mutated));
        let original_q = public.q;
        let target = public.curve.mul_point(&public.curve.g, partial.da);
        let mut targeted = partial.clone();
        targeted.db = 1;
        targeted.da = (0..public.curve.r)
            .find(|&da| public.curve.combine(&public.q, da, 1) == target)
            .unwrap();
        assert!(verify_partial_relation(&public, &base, &pool, &targeted));
        public.q = public.curve.add_point(&public.q, &public.curve.g);
        assert!(!verify_partial_relation(&public, &base, &pool, &targeted));
        public.q = original_q;
        pool.points.swap(0, 1);
        assert!(!verify_partial_relation(&public, &base, &pool, &partial));
        let base_log = (0..public.curve.r)
            .find(|&scalar| public.curve.mul_point(&public.curve.g, scalar) == base.points[0])
            .unwrap();
        let valid = Relation::new(
            &public.curve.work,
            public.curve.r,
            base_log,
            0,
            vec![(0, 1)],
        );
        let mut collector = BaseCollector::new(public, base);
        assert!(collector.push(valid.clone()));
        let rank = collector.rank.rank();
        let mut mutated = valid;
        mutated.da = (mutated.da + 1) % collector.public.curve.r;
        assert!(!collector.push(mutated));
        assert_eq!(collector.rank.rank(), rank);
        assert_eq!(collector.failed_replay, 1);
    }

    #[test]
    fn rewire_preserves_degrees_and_density_controls_separate_forest_from_dense() {
        let work = Work::default();
        let mut graph = SimpleGraph::new(6);
        for (u, v) in [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)] {
            graph.add_edge(u, v);
        }
        let degrees = |graph: &SimpleGraph| {
            let mut degrees = vec![0; graph.vertices];
            for &(u, v) in &graph.edges {
                degrees[u] += 1;
                degrees[v] += 1;
            }
            degrees.sort_unstable();
            degrees
        };
        let mut state = 19;
        let rewired = rewire(&graph, &work, &mut state);
        assert_eq!(degrees(&graph), degrees(&rewired));
        let forest = SimpleGraph::new(6);
        let forest_summary = forest.summary(&work);
        assert_eq!(forest_summary.cycle_rank, 0);
        assert_eq!(forest_summary.two_core_vertices, 0);
        let dense = erdos_renyi(6, 15, &work, &mut state);
        let dense_summary = dense.summary(&work);
        assert_eq!(dense_summary.cycle_rank, 10);
        assert_eq!(dense_summary.two_core_vertices, 6);
        assert!(dense_summary.delta.unwrap() > 0.25);
        assert!(work.snapshot().complete_work() > 0);
    }

    #[test]
    fn complete_work_includes_new_graph_and_replay_categories() {
        let work = Work::default();
        work.graph();
        work.dsu();
        work.cycle_path();
        work.replay();
        work.sge_la();
        work.poly();
        let snapshot = work.snapshot();
        assert_eq!(snapshot.complete_work(), 6);
        assert_eq!(snapshot.f_mul_eq(), 0);
    }
}
