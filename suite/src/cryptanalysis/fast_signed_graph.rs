use super::dense_2lp_relations::{
    add_scaled, cap_guard, scale_relation, PartialRelation, SignedGraphStats,
};
use super::quasilinear_relations::{scalar_inverse, Relation, Work, WorkCapExceeded};

#[derive(Clone, Debug)]
struct LazyTransform {
    anchor_scale: i64,
    expression_scale: i64,
    expression_anchor: Relation,
    gamma_scale: i64,
}

impl LazyTransform {
    fn identity(work: &Work, r: u64) -> Self {
        Self {
            anchor_scale: 1,
            expression_scale: 1,
            expression_anchor: Relation::new(work, r, 0, 0, Vec::new()),
            gamma_scale: 1,
        }
    }
}

#[derive(Clone, Debug)]
struct ComponentEdge {
    id: usize,
    partial: PartialRelation,
}

#[derive(Clone, Debug)]
struct Component {
    parent: Option<(usize, LazyTransform)>,
    vertices: Vec<usize>,
    edges: Vec<ComponentEdge>,
}

#[derive(Debug)]
pub struct FastSignedLpGraph {
    r: u64,
    initial_gamma: Vec<i64>,
    initial_anchor: Vec<i64>,
    initial_expressions: Vec<Relation>,
    home: Vec<usize>,
    component: Vec<usize>,
    components: Vec<Component>,
    next_edge_id: usize,
    stats: SignedGraphStats,
}

impl FastSignedLpGraph {
    pub fn new(work: &Work, r: u64, vertices: usize) -> Self {
        Self {
            r,
            initial_gamma: vec![1; vertices],
            initial_anchor: vec![1; vertices],
            initial_expressions: (0..vertices)
                .map(|_| Relation::new(work, r, 0, 0, Vec::new()))
                .collect(),
            home: (0..vertices).collect(),
            component: (0..vertices).collect(),
            components: (0..vertices)
                .map(|vertex| Component {
                    parent: None,
                    vertices: vec![vertex],
                    edges: Vec::new(),
                })
                .collect(),
            next_edge_id: 0,
            stats: SignedGraphStats::default(),
        }
    }

    pub fn stats(&self) -> &SignedGraphStats {
        &self.stats
    }

    fn evaluate(
        &self,
        work: &Work,
        vertex: usize,
        cap: u64,
    ) -> Result<(i64, Relation, i64), WorkCapExceeded> {
        let mut anchor = self.initial_anchor[vertex];
        let mut expression = self.initial_expressions[vertex].clone();
        let mut gamma = self.initial_gamma[vertex];
        let mut component = self.home[vertex];
        for _ in 0..self.components.len() {
            cap_guard(work, cap)?;
            let Some((parent, transform)) = &self.components[component].parent else {
                return Ok((anchor, expression, gamma));
            };
            work.graph();
            work.cycle_path();
            let old_anchor = anchor;
            expression = scale_relation(work, self.r, &expression, transform.expression_scale);
            expression = add_scaled(
                work,
                self.r,
                &expression,
                &transform.expression_anchor,
                old_anchor,
            );
            anchor *= transform.anchor_scale;
            gamma *= transform.gamma_scale;
            component = *parent;
        }
        panic!("component parent cycle")
    }

    fn projection(
        &self,
        work: &Work,
        partial: &PartialRelation,
        cap: u64,
    ) -> Result<Option<Relation>, WorkCapExceeded> {
        let (anchor_u, expression_u, gamma_u) = self.evaluate(work, partial.u, cap)?;
        let (anchor_v, expression_v, gamma_v) = self.evaluate(work, partial.v, cap)?;
        if anchor_u != 0 || anchor_v != 0 {
            return Ok(None);
        }
        work.cycle_path();
        let left = partial.su * gamma_u;
        let right = partial.sv * gamma_v;
        let residual = partial.residual_mod(work, self.r);
        let eliminated = add_scaled(work, self.r, &residual, &expression_u, -left);
        Ok(Some(add_scaled(
            work,
            self.r,
            &eliminated,
            &expression_v,
            -right,
        )))
    }

    fn ordered_edges(
        &self,
        work: &Work,
        component: usize,
        cap: u64,
    ) -> Result<Vec<PartialRelation>, WorkCapExceeded> {
        let mut output = Vec::with_capacity(self.components[component].edges.len());
        for edge in &self.components[component].edges {
            cap_guard(work, cap)?;
            work.graph();
            output.push(edge.partial.clone());
        }
        Ok(output)
    }

    fn make_root(
        &mut self,
        work: &Work,
        cap: u64,
        links: Vec<(usize, LazyTransform)>,
        new_edge: Option<ComponentEdge>,
    ) -> Result<usize, WorkCapExceeded> {
        let mut vertices = Vec::new();
        let mut edges = Vec::new();
        for (component, _) in &links {
            vertices.extend(self.components[*component].vertices.iter().copied());
            edges.extend(self.components[*component].edges.iter().cloned());
        }
        if let Some(edge) = new_edge {
            edges.push(edge);
        }
        edges.sort_unstable_by_key(|edge| edge.id);
        for edge in &edges {
            cap_guard(work, cap)?;
            work.graph();
            let _ = edge.id;
        }
        let root = self.components.len();
        self.components.push(Component {
            parent: None,
            vertices: vertices.clone(),
            edges,
        });
        for (component, transform) in links {
            self.components[component].parent = Some((root, transform));
        }
        for vertex in vertices {
            cap_guard(work, cap)?;
            work.dsu();
            self.component[vertex] = root;
        }
        Ok(root)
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
            let (anchor_u, expression_u, gamma_u) = self.evaluate(work, u, cap)?;
            let (anchor_v, expression_v, gamma_v) = self.evaluate(work, v, cap)?;
            let left = partial.su * gamma_u;
            let right = partial.sv * gamma_v;
            let residual = partial.residual_mod(work, self.r);
            let eliminated = add_scaled(work, self.r, &residual, &expression_u, -left);
            let eliminated = add_scaled(work, self.r, &eliminated, &expression_v, -right);
            let anchor_coefficient = left * anchor_u + right * anchor_v;
            if anchor_coefficient == 0 {
                self.stats.even_cycles += 1;
                cap_guard(work, cap)?;
                return Ok(vec![eliminated]);
            }
            self.stats.odd_cycles += 1;
            let inverse = scalar_inverse(work, factor_mod(self.r, anchor_coefficient), self.r)
                .expect("odd-prime anchor coefficient is invertible");
            let anchor_expression = scale_relation(work, self.r, &eliminated, inverse as i64);
            let transform = LazyTransform {
                anchor_scale: 0,
                expression_scale: 1,
                expression_anchor: anchor_expression,
                gamma_scale: 1,
            };
            let root = self.make_root(work, cap, vec![(component_u, transform)], None)?;
            self.stats.anchored_components += 1;
            let mut projections = Vec::new();
            for edge in self.ordered_edges(work, root, cap)? {
                if let Some(projection) = self.projection(work, &edge, cap)? {
                    projections.push(projection);
                }
                cap_guard(work, cap)?;
            }
            let closing = self
                .projection(work, &partial, cap)?
                .expect("odd cycle anchored its component");
            projections.push(closing);
            cap_guard(work, cap)?;
            return Ok(projections);
        }

        self.stats.tree_edges += 1;
        let (anchor_u, expression_u, gamma_u) = self.evaluate(work, u, cap)?;
        let (old_anchor_v, old_expression_v, gamma_v) = self.evaluate(work, v, cap)?;
        let left = partial.su * gamma_u;
        let right = partial.sv * gamma_v;
        let gauge = left * right;
        let anchor_v = gauge * old_anchor_v;
        let expression_v = scale_relation(work, self.r, &old_expression_v, gauge);
        let residual = scale_relation(work, self.r, &partial.residual_mod(work, self.r), left);
        let connecting = add_scaled(work, self.r, &residual, &expression_u, -1);
        let connecting = add_scaled(work, self.r, &connecting, &expression_v, -1);
        let edge = ComponentEdge {
            id: self.next_edge_id,
            partial: partial.clone(),
        };
        self.next_edge_id += 1;
        let mut propagation = Vec::new();
        let transform_u;
        let transform_v;
        match (anchor_u, anchor_v) {
            (0, 0) => {
                transform_u = LazyTransform::identity(work, self.r);
                transform_v = LazyTransform {
                    anchor_scale: gauge,
                    expression_scale: gauge,
                    expression_anchor: Relation::new(work, self.r, 0, 0, Vec::new()),
                    gamma_scale: gauge,
                };
            }
            (0, _) => {
                transform_u = LazyTransform::identity(work, self.r);
                transform_v = LazyTransform {
                    anchor_scale: 0,
                    expression_scale: gauge,
                    expression_anchor: scale_relation(work, self.r, &connecting, old_anchor_v),
                    gamma_scale: gauge,
                };
                propagation = self.ordered_edges(work, component_v, cap)?;
                self.stats.anchored_components += 1;
            }
            (_, 0) => {
                transform_u = LazyTransform {
                    anchor_scale: 0,
                    expression_scale: 1,
                    expression_anchor: scale_relation(work, self.r, &connecting, anchor_u),
                    gamma_scale: 1,
                };
                transform_v = LazyTransform {
                    anchor_scale: gauge,
                    expression_scale: gauge,
                    expression_anchor: Relation::new(work, self.r, 0, 0, Vec::new()),
                    gamma_scale: gauge,
                };
                propagation = self.ordered_edges(work, component_u, cap)?;
                self.stats.anchored_components += 1;
            }
            (_, _) => {
                transform_u = LazyTransform::identity(work, self.r);
                transform_v = LazyTransform {
                    anchor_scale: -old_anchor_v * anchor_u,
                    expression_scale: gauge,
                    expression_anchor: scale_relation(work, self.r, &connecting, old_anchor_v),
                    gamma_scale: gauge,
                };
            }
        }
        let root = self.make_root(
            work,
            cap,
            vec![(component_u, transform_u), (component_v, transform_v)],
            Some(edge),
        )?;
        let _ = root;
        let mut projections = Vec::new();
        for edge in propagation {
            if let Some(projection) = self.projection(work, &edge, cap)? {
                projections.push(projection);
            }
            cap_guard(work, cap)?;
        }
        if matches!((anchor_u, anchor_v), (0, 0) | (0, _) | (_, 0)) {
            if let Some(projection) = self.projection(work, &partial, cap)? {
                projections.push(projection);
            }
        }
        cap_guard(work, cap)?;
        Ok(projections)
    }
}

fn factor_mod(r: u64, factor: i64) -> u64 {
    let magnitude = factor.unsigned_abs() % r;
    if factor < 0 {
        (r - magnitude) % r
    } else {
        magnitude
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::dense_2lp_relations::SignedLpGraph;

    #[test]
    fn lazy_graph_matches_legacy_projection_and_emission_order() {
        let r = 101;
        let mut legacy = SignedLpGraph::new(&Work::default(), r, 9);
        let mut fast = FastSignedLpGraph::new(&Work::default(), r, 9);
        let mut state = 19u64;
        for index in 0..90 {
            state = state
                .wrapping_add(0x9e3779b97f4a7c15)
                .wrapping_mul(0xbf58476d1ce4e5b9);
            let u = (state as usize) % 9;
            let mut v = (state.rotate_left(17) as usize) % 9;
            if u == v {
                v = (v + 1) % 9;
            }
            let partial = PartialRelation {
                da: ((index * 7 + u) as u64) % r,
                db: ((index * 11 + v) as u64) % r,
                base_index: index % 4,
                base_coefficient: if index % 5 == 0 { -1 } else { 1 },
                u,
                su: if index % 2 == 0 { 1 } else { -1 },
                v,
                sv: if index % 3 == 0 { -1 } else { 1 },
            };
            let expected = legacy.insert(&Work::default(), partial.clone());
            let actual = fast.insert(&Work::default(), partial);
            assert_eq!(actual, expected, "projection mismatch at insertion {index}");
        }
        assert_eq!(fast.stats().accepted_edges, legacy.stats().accepted_edges);
        assert_eq!(fast.stats().tree_edges, legacy.stats().tree_edges);
        assert_eq!(fast.stats().even_cycles, legacy.stats().even_cycles);
        assert_eq!(fast.stats().odd_cycles, legacy.stats().odd_cycles);
    }

    #[test]
    fn unanchored_u_anchored_v_merge_emits_connecting_projection_once() {
        let work = Work::default();
        let r = 101;
        let mut legacy = SignedLpGraph::new(&work, r, 4);
        let mut fast = FastSignedLpGraph::new(&work, r, 4);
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
            };
            assert_eq!(fast.insert(&work, partial.clone()), legacy.insert(&work, partial));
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
        };
        let expected = legacy.insert(&work, connecting.clone());
        let actual = fast.insert(&work, connecting);
        assert_eq!(actual.len(), 1);
        assert_eq!(actual, expected);
    }
}
