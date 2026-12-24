pub mod analysis;

use super::*;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TropicalArm {
    Unshifted,
    FullShift,
    TropicalShift,
    NullValuation,
}

impl TropicalArm {
    pub const ALL: [Self; 4] = [
        Self::Unshifted,
        Self::FullShift,
        Self::TropicalShift,
        Self::NullValuation,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Self::Unshifted => "unshifted_f4",
            Self::FullShift => "full_shift_f4",
            Self::TropicalShift => "tropical_shift_f4",
            Self::NullValuation => "null_valuation_f4",
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub struct TropicalStats {
    pub valuation_lookups: u64,
    pub minimum_comparisons: u64,
    pub initial_support_inserts: u64,
    pub graph_node_inserts: u64,
    pub graph_edge_inserts: u64,
    pub graph_lookups: u64,
    pub support_union_inserts: u64,
    pub nonconvexity_tests: u64,
    pub graph_nodes: u64,
    pub graph_edges: u64,
    pub retained_shift_nodes: u64,
    pub nonconvex_cells: u64,
    pub lifted_terms: u64,
    pub shifted_polynomial_terms: u64,
    pub pre_elimination_rows: u64,
    pub pre_elimination_cols: u64,
    pub pre_elimination_nonzeros: u64,
    pub max_pre_elimination_rows: usize,
    pub max_pre_elimination_cols: usize,
    pub max_pre_elimination_elements: usize,
    pub f4_pair_matrix_elements: Vec<usize>,
    pub max_f4_matrix_elements: usize,
    pub saturation_checks: u64,
    pub saturation_rejections: u64,
    pub direct_cells: u64,
    pub direct_evaluations: u64,
    pub tropical_screen_skips: u64,
    pub max_auxiliary_bytes: u64,
}

impl TropicalStats {
    pub fn tropical_integer_ops(&self) -> u64 {
        self.valuation_lookups
            + self.minimum_comparisons
            + self.initial_support_inserts
            + self.graph_node_inserts
            + self.graph_edge_inserts
            + self.graph_lookups
            + self.support_union_inserts
            + self.nonconvexity_tests
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct ShiftSelection {
    pub left: [u64; 2],
    pub selected: Vec<[u32; 2]>,
    pub nonconvex: bool,
}

#[derive(Clone, Debug)]
pub struct TropicalOutput {
    pub relations: RelationMap,
    pub work: Work,
    pub stats: TropicalStats,
    pub selections: Vec<ShiftSelection>,
    pub complete: bool,
    pub errors: Vec<String>,
}

impl TropicalOutput {
    pub fn relation_records(&self) -> Vec<(RelationKey, Witness)> {
        self.relations.iter().map(|(&k, &w)| (k, w)).collect()
    }

    pub fn complete_work(&self) -> u64 {
        self.work.charged_work() + self.stats.tropical_integer_ops()
    }

    pub fn logical_retained_bytes(&self) -> u64 {
        self.work.logical_retained_bytes() + self.stats.max_auxiliary_bytes
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct MatrixGate {
    pub compared: bool,
    pub pass: bool,
    pub one_sided: bool,
    pub full_elements: u64,
    pub tropical_elements: u64,
}

pub fn matrix_gate(
    full_elements: u64,
    tropical_elements: u64,
    full_work: u64,
    tropical_work: u64,
) -> MatrixGate {
    let compared = full_elements > 0 && tropical_elements > 0;
    let one_sided = (full_elements > 0) != (tropical_elements > 0);
    let pass = compared
        && tropical_elements.saturating_mul(10) <= full_elements.saturating_mul(9)
        && tropical_work < full_work;
    MatrixGate {
        compared,
        pass,
        one_sided,
        full_elements,
        tropical_elements,
    }
}

pub fn matrix_gate_admitted(gates: &[MatrixGate]) -> bool {
    let compared = gates.iter().filter(|gate| gate.compared).count();
    compared > 0
        && gates
            .iter()
            .all(|gate| !gate.one_sided && (!gate.compared || gate.pass))
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct LiftTerm {
    exponent: [u32; 2],
    coefficient: u64,
    valuation: i64,
}

#[derive(Clone, Debug)]
struct LiftedPolynomial {
    terms: Vec<LiftTerm>,
    null_valuation: bool,
}

impl LiftedPolynomial {
    fn new(
        cf: &mut CounterField,
        stats: &mut TropicalStats,
        poly: &Poly,
        null_valuation: bool,
    ) -> Self {
        let p = cf.p;
        let mut coefficients = BTreeMap::new();
        for (exponent, coefficient) in poly {
            debug_assert_eq!(exponent.len(), 2);
            cf.work.key_inserts += 1;
            coefficients.insert([exponent[0], exponent[1]], *coefficient);
        }
        let degree = poly
            .iter()
            .map(|(exponent, _)| exponent[0] + exponent[1])
            .max()
            .unwrap_or(0);
        let mut terms = Vec::new();
        for i in 0..=degree {
            for j in 0..=(degree - i) {
                let exponent = [i, j];
                cf.work.key_lookups += 1;
                stats.graph_lookups += 1;
                stats.valuation_lookups += 1;
                let coefficient = coefficients.get(&exponent).copied().unwrap_or(0);
                let (lifted, valuation) = if coefficient == 0 {
                    (p, 1)
                } else {
                    (coefficient, 0)
                };
                terms.push(LiftTerm {
                    exponent,
                    coefficient: lifted,
                    valuation: if null_valuation { 0 } else { valuation },
                });
            }
        }
        stats.lifted_terms += terms.len() as u64;
        Self {
            terms,
            null_valuation,
        }
    }

    fn validate(&self, p: u64) -> Result<(), String> {
        for term in &self.terms {
            let expected = if term.coefficient == p { 1 } else { 0 };
            if term.coefficient == 0
                || term.coefficient > p
                || (!self.null_valuation && term.valuation != expected)
                || (self.null_valuation && term.valuation != 0)
            {
                return Err(format!("invalid lifted valuation at {:?}", term.exponent));
            }
        }
        Ok(())
    }

    fn initial_support(&self, weight: [i64; 2], stats: &mut TropicalStats) -> Vec<[u32; 2]> {
        let mut minimum = i64::MAX;
        for term in &self.terms {
            stats.valuation_lookups += 1;
            stats.minimum_comparisons += 1;
            let value = term.valuation
                + i64::from(term.exponent[0]) * weight[0]
                + i64::from(term.exponent[1]) * weight[1];
            minimum = minimum.min(value);
        }
        let mut initial = Vec::new();
        for term in &self.terms {
            stats.valuation_lookups += 1;
            stats.minimum_comparisons += 1;
            let value = term.valuation
                + i64::from(term.exponent[0]) * weight[0]
                + i64::from(term.exponent[1]) * weight[1];
            if value == minimum {
                stats.initial_support_inserts += 1;
                initial.push(term.exponent);
            }
        }
        initial
    }
}

fn graph_nodes(stats: &mut TropicalStats, cf: &mut CounterField) -> BTreeSet<[u32; 2]> {
    let mut nodes = BTreeSet::new();
    for i in 0..=2 {
        for j in 0..=(2 - i) {
            stats.graph_node_inserts += 1;
            stats.graph_nodes += 1;
            cf.work.key_inserts += 1;
            nodes.insert([i, j]);
        }
    }
    nodes
}

fn graph_edges(
    stats: &mut TropicalStats,
    cf: &mut CounterField,
    nodes: &BTreeSet<[u32; 2]>,
) -> BTreeSet<([u32; 2], [u32; 2])> {
    let mut edges = BTreeSet::new();
    for &node in nodes {
        for step in [[1, 0], [0, 1]] {
            let next = [node[0] + step[0], node[1] + step[1]];
            stats.graph_lookups += 1;
            cf.work.key_lookups += 1;
            if nodes.contains(&next) {
                stats.graph_edge_inserts += 1;
                stats.graph_edges += 1;
                cf.work.key_inserts += 1;
                edges.insert((node, next));
            }
        }
    }
    edges
}

fn midpoint_hole(
    selected: &BTreeSet<[u32; 2]>,
    nodes: &BTreeSet<[u32; 2]>,
    stats: Option<&mut TropicalStats>,
) -> bool {
    let selected: Vec<_> = selected.iter().copied().collect();
    let mut stats = stats;
    for (i, a) in selected.iter().enumerate() {
        for c in &selected[i + 1..] {
            if let Some(stats) = stats.as_deref_mut() {
                stats.nonconvexity_tests += 1;
            }
            let sum = [a[0] + c[0], a[1] + c[1]];
            if sum[0] % 2 == 0 && sum[1] % 2 == 0 {
                let midpoint = [sum[0] / 2, sum[1] / 2];
                if nodes.contains(&midpoint) && !selected.contains(&midpoint) {
                    return true;
                }
            }
        }
    }
    false
}

struct ShiftGraph {
    selected: Vec<[u32; 2]>,
    nonconvex: bool,
    auxiliary_bytes: u64,
}

fn shift_graph(
    cf: &mut CounterField,
    stats: &mut TropicalStats,
    poly: &Poly,
    arm: TropicalArm,
) -> Result<ShiftGraph, String> {
    if arm == TropicalArm::Unshifted {
        return Ok(ShiftGraph {
            selected: vec![[0, 0]],
            nonconvex: false,
            auxiliary_bytes: 0,
        });
    }
    let nodes = graph_nodes(stats, cf);
    let edges = graph_edges(stats, cf, &nodes);
    let lifted = if arm == TropicalArm::FullShift {
        None
    } else {
        let lifted = LiftedPolynomial::new(cf, stats, poly, arm == TropicalArm::NullValuation);
        lifted.validate(cf.p)?;
        Some(lifted)
    };
    let mut selected = BTreeSet::new();
    for &node in &nodes {
        let retain = arm == TropicalArm::FullShift
            || lifted.as_ref().is_some_and(|lift| {
                lift.initial_support([node[0] as i64, node[1] as i64], stats)
                    .len()
                    >= 2
            });
        if retain || node == [0, 0] {
            cf.work.key_inserts += 1;
            selected.insert(node);
        }
    }
    stats.retained_shift_nodes += selected.len() as u64;
    let nonconvex = matches!(arm, TropicalArm::TropicalShift | TropicalArm::NullValuation)
        && midpoint_hole(&selected, &nodes, Some(stats));
    if nonconvex {
        stats.nonconvex_cells += 1;
    }
    let lifted_terms = lifted.as_ref().map_or(0, |lift| lift.terms.len() as u64);
    let auxiliary_bytes =
        24 * lifted_terms + 16 * (nodes.len() + edges.len() + selected.len()) as u64;
    stats.max_auxiliary_bytes = stats.max_auxiliary_bytes.max(auxiliary_bytes);
    Ok(ShiftGraph {
        selected: selected.into_iter().collect(),
        nonconvex,
        auxiliary_bytes,
    })
}

fn shift_polynomial(cf: &mut CounterField, poly: &Poly, exponent: [u32; 2]) -> Poly {
    let monomial = vec![(vec![exponent[0], exponent[1]], 1)];
    poly_mul(cf, poly, &monomial, 2)
}

fn input_dimensions(cf: &mut CounterField, stats: &mut TropicalStats, input: &[Poly]) {
    let mut support = BTreeSet::new();
    for poly in input {
        for (exponent, _) in poly {
            stats.support_union_inserts += 1;
            cf.work.key_inserts += 1;
            support.insert(exponent.clone());
        }
    }
    let rows = input.len();
    let cols = support.len();
    let nonzeros = input.iter().map(Vec::len).sum::<usize>();
    stats.pre_elimination_rows += rows as u64;
    stats.pre_elimination_cols += cols as u64;
    stats.pre_elimination_nonzeros += nonzeros as u64;
    stats.max_pre_elimination_rows = stats.max_pre_elimination_rows.max(rows);
    stats.max_pre_elimination_cols = stats.max_pre_elimination_cols.max(cols);
    stats.max_pre_elimination_elements = stats
        .max_pre_elimination_elements
        .max(rows.saturating_mul(cols));
}

pub fn shift_selections(
    instance: &PublicInstance,
    arm: TropicalArm,
) -> Result<Vec<ShiftSelection>, String> {
    let mut cf = CounterField::new(instance.p);
    prepare(instance, &mut cf)?;
    let mut stats = TropicalStats::default();
    let s4_expanded = expanded_s4_poly(&mut cf, instance);
    let mut selections = Vec::new();
    for (i, &x) in instance.base.iter().enumerate() {
        for &y in &instance.base[i..] {
            let a = s3_coeffs_counted(&mut cf, instance, x, y);
            let left = left_features_counted(&mut cf, &a);
            let (expanded, _) = expanded_s5_poly(&mut cf, &s4_expanded, &left);
            let graph = shift_graph(&mut cf, &mut stats, &expanded, arm)?;
            selections.push(ShiftSelection {
                left: [x, y],
                selected: graph.selected,
                nonconvex: graph.nonconvex,
            });
        }
    }
    Ok(selections)
}

pub fn evaluate_shift(
    instance: &PublicInstance,
    arm: TropicalArm,
) -> Result<TropicalOutput, String> {
    let mut cf = CounterField::new(instance.p);
    let mut stats = TropicalStats::default();
    let lifts = prepare(instance, &mut cf)?;
    let mut s4_expanded = expanded_s4_poly(&mut cf, instance);
    s4_expanded.sort_by(|a, b| a.0.cmp(&b.0));
    let membership_z = membership_poly(&mut cf, instance, 0);
    let membership_w = membership_poly(&mut cf, instance, 1);
    let mut relations = RelationMap::new();
    let mut selections = Vec::new();
    let mut errors = Vec::new();
    let mut complete = true;
    for (i, &x) in instance.base.iter().enumerate() {
        for &y in &instance.base[i..] {
            let a = s3_coeffs_counted(&mut cf, instance, x, y);
            let left = left_features_counted(&mut cf, &a);
            let (expanded, construction_payload) = expanded_s5_poly(&mut cf, &s4_expanded, &left);
            let graph = shift_graph(&mut cf, &mut stats, &expanded, arm)?;
            selections.push(ShiftSelection {
                left: [x, y],
                selected: graph.selected.clone(),
                nonconvex: graph.nonconvex,
            });
            let mut shifted = Vec::new();
            for &exponent in &graph.selected {
                shifted.push(shift_polynomial(&mut cf, &expanded, exponent));
            }
            stats.shifted_polynomial_terms += shifted.iter().map(Vec::len).sum::<usize>() as u64;
            let mut input = shifted.clone();
            input.push(membership_z.clone());
            input.push(membership_w.clone());
            input_dimensions(&mut cf, &mut stats, &input);
            let ((report, normalized_terms), counts) = with_field_op_counting(|| {
                let normalized: Vec<Poly> = input
                    .iter()
                    .map(|poly| normalise(poly, instance.p, Ordering::Grevlex))
                    .collect();
                let normalized_terms = normalized.iter().map(|poly| poly.len()).sum::<usize>();
                let report = solve(
                    &normalized,
                    2,
                    instance.p,
                    &F4Options::new(Ordering::Grevlex, 12).with_budget(Duration::from_secs(5)),
                );
                (report, normalized_terms)
            });
            cf.work.add_f4_counts(counts);
            cf.work.f4_runs += report.f4_runs as u64;
            cf.work.f4_matrix_rows += report.max_rows as u64;
            cf.work.f4_max_rows = cf.work.f4_max_rows.max(report.max_rows);
            cf.work.f4_max_cols = cf.work.f4_max_cols.max(report.max_cols);
            let matrix_elements = report.max_rows.saturating_mul(report.max_cols);
            stats.f4_pair_matrix_elements.push(matrix_elements);
            stats.max_f4_matrix_elements = stats.max_f4_matrix_elements.max(matrix_elements);
            let returned_candidates = match &report.verdict {
                Verdict::Solutions(roots) => roots.len() * 2,
                _ => 0,
            };
            match report.verdict {
                Verdict::Inconsistent => {}
                Verdict::Solutions(roots) => {
                    for root in roots {
                        cf.work.f4_candidates += 1;
                        let z = root[0];
                        let w = root[1];
                        let mut accepted = true;
                        for poly in &input {
                            stats.saturation_checks += 1;
                            if poly_eval_values(&mut cf, poly, &[z, w]) != 0 {
                                accepted = false;
                            }
                        }
                        let expanded_value = poly_eval_values(&mut cf, &expanded, &[z, w]);
                        let d = s4_coeffs_counted(&mut cf, instance, z, w);
                        let direct_value = resultant_quadratic_quartic(&mut cf, &a, &d);
                        if expanded_value != direct_value {
                            complete = false;
                            errors.push(format!(
                                "expanded/direct mismatch at ({x},{y},{z},{w}): expanded={expanded_value}, direct={direct_value}"
                            ));
                            continue;
                        }
                        if !accepted || expanded_value != 0 {
                            stats.saturation_rejections += 1;
                            cf.work.f4_candidate_rejections += 1;
                            continue;
                        }
                        extract_signs(
                            instance,
                            &mut cf,
                            &lifts,
                            [x, y, z.min(w), z.max(w)],
                            &mut relations,
                        )?;
                    }
                }
                Verdict::Undetermined => {
                    complete = false;
                    errors.push(format!("tropical F4 undetermined at left pair ({x},{y})"));
                }
            }
            if report.timed_out {
                complete = false;
                errors.push(format!("tropical F4 timed out at left pair ({x},{y})"));
            }
            let solver_payload = input.iter().map(Vec::len).sum::<usize>()
                + normalized_terms
                + report.max_basis_terms
                + returned_candidates
                + matrix_elements;
            let persistent = s4_expanded.len() + membership_z.len() + membership_w.len() + 15;
            let field_payload = persistent + construction_payload.max(solver_payload);
            cf.work.f4_pair_payloads.push(field_payload);
            stats.max_auxiliary_bytes = stats.max_auxiliary_bytes.max(graph.auxiliary_bytes);
        }
    }
    verify_output(instance, &mut cf, &relations)?;
    cf.work.retained_field_elements =
        cf.work.f4_pair_payloads.iter().max().copied().unwrap_or(0) as u64;
    cf.work.retained_point_records = (2 * instance.base.len()) as u64;
    Ok(TropicalOutput {
        relations,
        work: cf.work,
        stats,
        selections,
        complete,
        errors,
    })
}

pub fn evaluate_cell_screen(instance: &PublicInstance) -> Result<TropicalOutput, String> {
    let mut cf = CounterField::new(instance.p);
    let mut stats = TropicalStats::default();
    let lifts = prepare(instance, &mut cf)?;
    let mut s4_expanded = expanded_s4_poly(&mut cf, instance);
    s4_expanded.sort_by(|a, b| a.0.cmp(&b.0));
    let mut relations = RelationMap::new();
    let errors = Vec::new();
    for (i, &x) in instance.base.iter().enumerate() {
        for &y in &instance.base[i..] {
            let a = s3_coeffs_counted(&mut cf, instance, x, y);
            let left = left_features_counted(&mut cf, &a);
            let (expanded, construction_payload) = expanded_s5_poly(&mut cf, &s4_expanded, &left);
            let lifted = LiftedPolynomial::new(&mut cf, &mut stats, &expanded, false);
            lifted.validate(instance.p)?;
            let weights = [[0, 0], [1, 0], [0, 1], [1, 1]];
            let initial_sizes: Vec<usize> = weights
                .iter()
                .map(|&weight| lifted.initial_support(weight, &mut stats).len())
                .collect();
            let auxiliary = 24 * lifted.terms.len() as u64;
            stats.max_auxiliary_bytes = stats.max_auxiliary_bytes.max(auxiliary);
            cf.work.retained_field_elements = cf
                .work
                .retained_field_elements
                .max((s4_expanded.len() + construction_payload + expanded.len()) as u64);
            for &z in &instance.base {
                for &w in &instance.base {
                    stats.direct_cells += 1;
                    cf.work.grid_cells += 1;
                    let weight_index = match (z == 0, w == 0) {
                        (false, false) => 0,
                        (true, false) => 1,
                        (false, true) => 2,
                        (true, true) => 3,
                    };
                    stats.graph_lookups += 1;
                    if initial_sizes[weight_index] < 2 {
                        stats.tropical_screen_skips += 1;
                        continue;
                    }
                    stats.direct_evaluations += 1;
                    let d = s4_coeffs_counted(&mut cf, instance, z, w);
                    let value = resultant_quadratic_quartic(&mut cf, &a, &d);
                    if value != 0 {
                        continue;
                    }
                    let gcd = cf.poly_gcd(&a, &d);
                    let has_finite = gcd.len() > 1;
                    let mut rational = false;
                    for u in 0..instance.p {
                        cf.work.root_field_scans += 1;
                        if cf.poly_eval(&a, u) == 0 && cf.poly_eval(&d, u) == 0 {
                            rational = true;
                            break;
                        }
                    }
                    if has_finite {
                        cf.work.finite_inner_cells += 1;
                        if !rational {
                            cf.work.nonrational_inner_cells += 1;
                        }
                    } else {
                        cf.work.identity_inner_cells += 1;
                    }
                    extract_signs(
                        instance,
                        &mut cf,
                        &lifts,
                        [x, y, z.min(w), z.max(w)],
                        &mut relations,
                    )?;
                }
            }
        }
    }
    verify_output(instance, &mut cf, &relations)?;
    cf.work.retained_point_records = (2 * instance.base.len()) as u64;
    Ok(TropicalOutput {
        relations,
        work: cf.work,
        stats,
        selections: Vec::new(),
        complete: errors.is_empty(),
        errors,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn control_instance() -> PublicInstance {
        PublicInstance {
            p: 103,
            a: 0,
            b: 5,
            base: vec![2, 3, 19],
            target: (102, 2),
        }
    }

    #[test]
    fn valuation_and_initial_support_controls_are_exact() {
        let instance = control_instance();
        let mut cf = CounterField::new(instance.p);
        let mut stats = TropicalStats::default();
        let poly = vec![(vec![1, 0], 1), (vec![0, 1], 1)];
        let lifted = LiftedPolynomial::new(&mut cf, &mut stats, &poly, false);
        lifted.validate(instance.p).unwrap();
        assert_eq!(lifted.terms.len(), 3);
        assert_eq!(lifted.initial_support([1, 1], &mut stats).len(), 3);
        assert_eq!(lifted.initial_support([0, 0], &mut stats).len(), 2);
        let singleton = vec![(vec![1, 0], 1)];
        let lifted = LiftedPolynomial::new(&mut cf, &mut stats, &singleton, false);
        assert_eq!(lifted.initial_support([0, 0], &mut stats).len(), 1);
        let mut mutated = lifted.clone();
        mutated.terms[0].valuation = 7;
        assert!(mutated.validate(instance.p).is_err());
        let null = LiftedPolynomial::new(&mut cf, &mut stats, &poly, true);
        assert_eq!(null.initial_support([0, 0], &mut stats).len(), 3);
        assert_eq!(null.initial_support([2, 2], &mut stats).len(), 1);
    }

    #[test]
    fn nonconvex_midpoint_controls_are_decided() {
        let instance = control_instance();
        let mut cf = CounterField::new(instance.p);
        let mut stats = TropicalStats::default();
        let nodes = graph_nodes(&mut stats, &mut cf);
        let holed = BTreeSet::from([[0, 0], [0, 2]]);
        assert!(midpoint_hole(&holed, &nodes, None));
        let full = nodes.clone();
        assert!(!midpoint_hole(&full, &nodes, None));
    }

    #[test]
    fn selected_shifts_stay_in_the_original_ideal() {
        let instance = control_instance();
        let mut cf = CounterField::new(instance.p);
        let s4 = expanded_s4_poly(&mut cf, &instance);
        let a = s3_coeffs_counted(&mut cf, &instance, 2, 3);
        let left = left_features_counted(&mut cf, &a);
        let (expanded, _) = expanded_s5_poly(&mut cf, &s4, &left);
        for arm in TropicalArm::ALL {
            let mut stats = TropicalStats::default();
            let graph = shift_graph(&mut cf, &mut stats, &expanded, arm).unwrap();
            assert!(graph.selected.contains(&[0, 0]));
            for exponent in graph.selected {
                let shifted = shift_polynomial(&mut cf, &expanded, exponent);
                for z in 0..instance.p {
                    for w in 0..instance.p {
                        let direct = poly_eval_values(&mut cf, &expanded, &[z, w]);
                        if direct == 0 {
                            assert_eq!(poly_eval_values(&mut cf, &shifted, &[z, w]), 0);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn matrix_gate_requires_both_nonzero_and_rejects_contrary_cells() {
        let zero_zero = matrix_gate(0, 0, 100, 50);
        assert!(!zero_zero.compared);
        assert!(!zero_zero.pass);
        assert!(!matrix_gate_admitted(&[zero_zero]));
        let full_only = matrix_gate(100, 0, 100, 1);
        assert!(full_only.one_sided);
        assert!(!full_only.pass);
        assert!(!matrix_gate_admitted(&[full_only]));
        let tropical_only = matrix_gate(0, 100, 100, 1);
        assert!(tropical_only.one_sided);
        assert!(!tropical_only.pass);
        assert!(!matrix_gate_admitted(&[tropical_only]));
        let passing = matrix_gate(100, 90, 100, 99);
        assert!(passing.compared && passing.pass);
        assert!(matrix_gate_admitted(&[zero_zero, passing]));
        let contrary = matrix_gate(100, 91, 100, 99);
        assert!(contrary.compared && !contrary.pass);
        assert!(!matrix_gate_admitted(&[passing, contrary]));
        let work_contrary = matrix_gate(100, 90, 100, 100);
        assert!(!matrix_gate_admitted(&[passing, work_contrary]));
    }

    #[test]
    fn null_and_tropical_share_nonconvexity_accounting() {
        let instance = control_instance();
        let mut cf = CounterField::new(instance.p);
        let s4 = expanded_s4_poly(&mut cf, &instance);
        let a = s3_coeffs_counted(&mut cf, &instance, 2, 3);
        let left = left_features_counted(&mut cf, &a);
        let (expanded, _) = expanded_s5_poly(&mut cf, &s4, &left);
        let mut tropical_stats = TropicalStats::default();
        let tropical = shift_graph(
            &mut cf,
            &mut tropical_stats,
            &expanded,
            TropicalArm::TropicalShift,
        )
        .unwrap();
        let mut null_stats = TropicalStats::default();
        let null = shift_graph(
            &mut cf,
            &mut null_stats,
            &expanded,
            TropicalArm::NullValuation,
        )
        .unwrap();
        assert_eq!(tropical.selected, null.selected);
        assert!(tropical.nonconvex && null.nonconvex);
        assert_eq!(
            tropical_stats.nonconvexity_tests,
            null_stats.nonconvexity_tests
        );
        assert!(null_stats.nonconvexity_tests > 0);
        let mut unshifted_stats = TropicalStats::default();
        let unshifted = shift_graph(
            &mut cf,
            &mut unshifted_stats,
            &expanded,
            TropicalArm::Unshifted,
        )
        .unwrap();
        assert_eq!(unshifted.selected, vec![[0, 0]]);
        assert_eq!(unshifted_stats.tropical_integer_ops(), 0);
    }

    #[test]
    fn shift_arms_match_direct_when_complete_and_reject_bad_targets() {
        let instance = control_instance();
        let direct = evaluate(&instance, EvaluatorArm::DirectGrid).unwrap();
        for arm in TropicalArm::ALL {
            let output = evaluate_shift(&instance, arm).unwrap();
            if output.complete {
                assert_eq!(output.relations, direct.relations, "{}", arm.name());
            } else {
                assert!(!output.errors.is_empty());
            }
            independent_group_replay(&instance, &output.relations).unwrap();
            assert_eq!(
                output.complete_work(),
                output.work.charged_work() + output.stats.tropical_integer_ops()
            );
        }
        let off_curve = PublicInstance {
            target: (instance.target.0, (instance.target.1 + 1) % instance.p),
            ..instance.clone()
        };
        for arm in TropicalArm::ALL {
            assert!(evaluate_shift(&off_curve, arm).is_err());
            assert!(shift_selections(&off_curve, arm).is_err());
        }
    }
}
