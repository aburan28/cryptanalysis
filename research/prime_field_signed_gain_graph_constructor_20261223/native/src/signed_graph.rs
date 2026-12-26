use std::collections::VecDeque;

use crate::poly_index::SignedEdge;
use crate::{OpCounter, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, tonelli_shanks};

#[derive(Clone, Debug)]
pub struct SignedLabelRecovery {
    pub labels: Vec<Option<(u64, u64)>>,
    pub labeled_count: usize,
    pub unresolved_components: Vec<Vec<usize>>,
    pub zero_relation_certificates: Vec<(u64, u64)>,
    pub unbalanced_root_constraints: usize,
    pub balanced_cycle_relations: usize,
}

#[inline]
fn pair_plus(a: (u64, u64), b: (u64, u64), r: u64, ops: &mut OpCounter) -> (u64, u64) {
    ops.fr_add += 2;
    (mod_add(a.0, b.0, r), mod_add(a.1, b.1, r))
}

#[inline]
fn pair_scale_sign(sign: i8, a: (u64, u64), r: u64, ops: &mut OpCounter) -> (u64, u64) {
    if sign >= 0 {
        (a.0 % r, a.1 % r)
    } else {
        ops.fr_add += 2;
        (mod_neg(a.0 % r, r), mod_neg(a.1 % r, r))
    }
}

#[inline]
fn pair_scale_scalar(c: u64, a: (u64, u64), r: u64, ops: &mut OpCounter) -> (u64, u64) {
    ops.fr_mul += 2;
    (mod_mul(c, a.0, r), mod_mul(c, a.1, r))
}

#[inline]
fn pair_minus(a: (u64, u64), b: (u64, u64), r: u64, ops: &mut OpCounter) -> (u64, u64) {
    ops.fr_add += 2;
    (mod_sub(a.0, b.0, r), mod_sub(a.1, b.1, r))
}

/// Exact Rust port of `docs/known-label-pair-index-20261029/signed_labels.py::recover_signed_labels`.
pub fn recover_signed_labels(
    vertex_count: usize,
    edges: &[SignedEdge],
    order: u64,
    anchors: &[(usize, (u64, u64))],
    ops: &mut OpCounter,
) -> Result<SignedLabelRecovery, &'static str> {
    if order <= 3 || order.is_multiple_of(2) {
        return Err("odd prime order greater than three required");
    }
    let mut anchor_map: Vec<Option<(u64, u64)>> = vec![None; vertex_count];
    for &(idx, lbl) in anchors {
        if idx >= vertex_count {
            return Err("invalid anchor");
        }
        anchor_map[idx] = Some((lbl.0 % order, lbl.1 % order));
    }

    type SignedAdjEdge = (usize, i8, (u64, u64));
    let mut adjacency: Vec<Vec<SignedAdjEdge>> = vec![Vec::new(); vertex_count];
    for e in edges {
        if (e.sign != -1 && e.sign != 1) || e.i >= vertex_count || e.j >= vertex_count {
            return Err("invalid signed edge");
        }
        let t = (e.label.0 % order, e.label.1 % order);
        // R_i + s * R_j = T  =>  R_j = (-s) * R_i + s * T  and  R_i = (-s) * R_j + T
        adjacency[e.i].push((e.j, -e.sign, pair_scale_sign(e.sign, t, order, ops)));
        adjacency[e.j].push((e.i, -e.sign, t));
        ops.table_ops += 2;
    }

    let mut labels: Vec<Option<(u64, u64)>> = vec![None; vertex_count];
    let mut unresolved = Vec::new();
    let mut certificates: Vec<(u64, u64)> = Vec::new();
    let mut visited = vec![false; vertex_count];
    let mut coeff: Vec<i8> = vec![0; vertex_count];
    let mut offset: Vec<(u64, u64)> = vec![(0, 0); vertex_count];
    let mut unbalanced_root_constraints = 0usize;
    let mut balanced_cycle_relations = 0usize;

    let mut push_cert = |val: (u64, u64)| {
        if val != (0, 0) && !certificates.contains(&val) {
            certificates.push(val);
        }
    };

    for root in 0..vertex_count {
        if visited[root] {
            continue;
        }
        coeff[root] = 1;
        offset[root] = (0, 0);
        let mut component = Vec::new();
        let mut queue = VecDeque::new();
        queue.push_back(root);
        let mut root_label: Option<(u64, u64)> = None;

        let max_bfs_steps = vertex_count.saturating_add(edges.len().saturating_mul(2)).saturating_add(4);
        for _ in 0..max_bfs_steps {
            let Some(i) = queue.pop_front() else {
                break;
            };
            if visited[i] {
                continue;
            }
            visited[i] = true;
            component.push(i);
            ops.table_ops += 1;

            if let Some(anc) = anchor_map[i] {
                let diff = pair_minus(anc, offset[i], order, ops);
                let cand = pair_scale_sign(coeff[i], diff, order, ops);
                if let Some(rl) = root_label {
                    let defect = pair_minus(rl, cand, order, ops);
                    push_cert(defect);
                } else {
                    root_label = Some(cand);
                }
            }

            for &(j, a_mult, t_off) in &adjacency[i] {
                if coeff[j] == 0 {
                    coeff[j] = a_mult * coeff[i];
                    let scaled = pair_scale_sign(a_mult, offset[i], order, ops);
                    offset[j] = pair_plus(scaled, t_off, order, ops);
                    queue.push_back(j);
                }
                // c = (coeff[j] - a_mult * coeff[i]) mod order
                let c_signed = (coeff[j] as i64) - (a_mult as i64) * (coeff[i] as i64);
                let c_mod = c_signed.rem_euclid(order as i64) as u64;
                let predicted = pair_plus(pair_scale_sign(a_mult, offset[i], order, ops), t_off, order, ops);
                let residual = pair_minus(predicted, offset[j], order, ops);
                if c_mod != 0 {
                    unbalanced_root_constraints += 1;
                    let inv_c = mod_inv(c_mod, order, ops, true);
                    let cand = pair_scale_scalar(inv_c, residual, order, ops);
                    if let Some(rl) = root_label {
                        let defect = pair_minus(rl, cand, order, ops);
                        push_cert(defect);
                    } else {
                        root_label = Some(cand);
                    }
                } else {
                    if residual != (0, 0) {
                        balanced_cycle_relations += 1;
                    }
                    push_cert(residual);
                }
            }
        }

        if let Some(rl) = root_label {
            for &v in &component {
                let scaled = pair_scale_sign(coeff[v], rl, order, ops);
                labels[v] = Some(pair_plus(scaled, offset[v], order, ops));
            }
        } else {
            unresolved.push(component);
        }
    }

    let labeled_count = labels.iter().filter(|x| x.is_some()).count();
    Ok(SignedLabelRecovery {
        labels,
        labeled_count,
        unresolved_components: unresolved,
        zero_relation_certificates: certificates,
        unbalanced_root_constraints,
        balanced_cycle_relations,
    })
}

/// Exact Rust port of `docs/known-label-next-leads-20261028/label_graph.py::prony_parameters`.
/// Recovers `(k, (i + j) mod order, (i * j) mod order)` from signed moments `s_m = i^m + j^m - k^m mod order`.
pub fn prony_parameters(
    s1: u64,
    s2: u64,
    s3: u64,
    order: u64,
    ops: &mut OpCounter,
) -> Result<(u64, u64, u64), &'static str> {
    if order <= 3 {
        return Err("prime order greater than three required");
    }
    let s1m = s1 % order;
    let s2m = s2 % order;
    let s3m = s3 % order;
    let inv2 = order.div_ceil(2);
    let s1_sq = mod_mul(s1m, s1m, order);
    let delta = mod_mul(mod_sub(s1_sq, s2m, order), inv2, order);
    ops.fr_mul += 2;
    ops.fr_add += 1;
    if delta == 0 {
        return Err("degenerate signed signature");
    }
    let s1_cu = mod_mul(s1_sq, s1m, order);
    let three_s1_s2 = mod_mul(3 % order, mod_mul(s1m, s2m, order), order);
    let two_s3 = mod_mul(2 % order, s3m, order);
    let num = mod_sub(mod_sub(three_s1_s2, s1_cu, order), two_s3, order);
    let six_delta = mod_mul(6 % order, delta, order);
    let inv_six_delta = mod_inv(six_delta, order, ops, true);
    let k = mod_mul(num, inv_six_delta, order);
    let sum_ij = mod_add(s1m, k, order);
    let prod_ij = mod_add(delta, mod_mul(k, s1m, order), order);
    ops.fr_mul += 7;
    ops.fr_add += 4;
    Ok((k, sum_ij, prod_ij))
}

/// Full Prony one-minus triple decoder: recovers `(i, j, k)` with `i < j`, `i, j, k < bound`, all distinct.
pub fn decode_prony_one_minus_triple(
    s1: u64,
    s2: u64,
    s3: u64,
    bound: u64,
    order: u64,
    ops: &mut OpCounter,
) -> Option<(u64, u64, u64)> {
    let (k, sum_ij, prod_ij) = prony_parameters(s1, s2, s3, order, ops).ok()?;
    if k >= bound {
        return None;
    }
    // Solve X^2 - sum_ij * X + prod_ij = 0 mod order
    let disc = mod_sub(
        mod_mul(sum_ij, sum_ij, order),
        mod_mul(4 % order, prod_ij, order),
        order,
    );
    ops.fr_mul += 2;
    ops.fr_add += 1;
    let sqrt_d = tonelli_shanks(disc, order, ops)?;
    let inv2 = order.div_ceil(2);
    let r1 = mod_mul(mod_add(sum_ij, sqrt_d, order), inv2, order);
    let r2 = mod_mul(mod_sub(sum_ij, sqrt_d, order), inv2, order);
    ops.fr_mul += 2;
    ops.fr_add += 2;
    let (i, j) = if r1 < r2 { (r1, r2) } else { (r2, r1) };
    if i == j || i == k || j == k || j >= bound {
        return None;
    }
    Some((i, j, k))
}
