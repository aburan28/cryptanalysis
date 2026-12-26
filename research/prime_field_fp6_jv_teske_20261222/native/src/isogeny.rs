//! Exact 2-isogeny graph via modular polynomial Phi_2(X, Y), BFS shortest-path search,
//! and explicit Vélu 2-isogeny chain construction & point push.

use std::collections::{HashMap, VecDeque};

use crate::curve::{Curve, Point};
use crate::field::{Fp6, Tower};

/// Evaluate Phi_2(j, Y) as a degree-3 monic polynomial in Y over F_{p^6}.
/// Phi_2(X, Y) = X^3 + Y^3 - X^2 Y^2 + 1488(X^2 Y + X Y^2) - 162000(X^2 + Y^2)
///             + 40773375 X Y + 8748000000(X + Y) - 157464000000000
pub fn phi2_poly_y(t: &mut Tower, j: Fp6) -> [Fp6; 4] {
    let j2 = t.fp6_sqr(j);
    let j3 = t.fp6_mul(j2, j);

    let c1488 = t.fp6_from_i64(1488);
    let c162000 = t.fp6_from_i64(-162000);
    let c40773375 = t.fp6_from_i64(40773375);
    let c8748000000 = t.fp6_from_i64(8_748_000_000);
    let c_const = t.fp6_from_i64(-157_464_000_000_000);

    let c3 = Fp6::ONE;
    let t1488j = t.fp6_mul(c1488, j);
    let c2 = t.fp6_add(t.fp6_add(t.fp6_neg(j2), t1488j), c162000);
    let t1488j2 = t.fp6_mul(c1488, j2);
    let t407j = t.fp6_mul(c40773375, j);
    let c1 = t.fp6_add(t.fp6_add(t1488j2, t407j), c8748000000);
    let t162j2 = t.fp6_mul(c162000, j2);
    let t874j = t.fp6_mul(c8748000000, j);
    let c0 = t.fp6_add(t.fp6_add(t.fp6_add(j3, t162j2), t874j), c_const);
    [c0, c1, c2, c3]
}

/// Evaluate Phi_2(j1, j2) directly for testing symmetry / edge validity.
#[cfg(test)]
pub fn phi2_eval(t: &mut Tower, j1: Fp6, j2: Fp6) -> Fp6 {
    let p = phi2_poly_y(t, j1);
    let y2 = t.fp6_sqr(j2);
    let y3 = t.fp6_mul(y2, j2);
    let v0 = p[0];
    let v1 = t.fp6_mul(p[1], j2);
    let v2 = t.fp6_mul(p[2], y2);
    let v3 = t.fp6_mul(p[3], y3);
    t.fp6_add(t.fp6_add(v0, v1), t.fp6_add(v2, v3))
}

/// Return all F_{p^6}-rational 2-isogenous neighbor j-invariants (roots of Phi_2(j, Y) = 0).
pub fn two_isogeny_neighbors(t: &mut Tower, j: Fp6) -> Vec<Fp6> {
    let poly = phi2_poly_y(t, j);
    t.poly_roots(&poly)
}

/// Joux–Vitse subfield weakness predicate: j(E) in F_{p^2}.
pub fn is_jv_weak(j: Fp6) -> bool {
    j.is_in_fp2()
}

/// Check if an ordinary j-invariant (j != 0, 1728) admits full rational 2-torsion over F_{p^6}.
/// Note: full 2-torsion is invariant under quadratic twist!
pub fn j_has_full_two_torsion(t: &mut Tower, j: Fp6) -> bool {
    if let Some(c) = Curve::from_j(t, j) {
        c.has_full_two_torsion(t)
    } else {
        false
    }
}

/// Explicit Vélu 2-isogeny phi: E -> E' with kernel <(e, 0)> on E: y^2 = x^3 + a*x + b.
#[derive(Clone, Copy, Debug)]
pub struct Velu2 {
    pub codomain: Curve,
    pub e: Fp6,
    /// t_phi = 3*e^2 + a
    pub t_phi: Fp6,
}

impl Velu2 {
    pub fn from_kernel(t: &mut Tower, c: &Curve, e: Fp6) -> Self {
        let e2 = t.fp6_sqr(e);
        let three_e2 = t.fp6_mul(t.fp6_from_i64(3), e2);
        let t_phi = t.fp6_add(three_e2, c.a);
        let w = t.fp6_mul(e, t_phi);
        let five_t = t.fp6_mul(t.fp6_from_i64(5), t_phi);
        let a_prime = t.fp6_sub(c.a, five_t);
        let seven_w = t.fp6_mul(t.fp6_from_i64(7), w);
        let b_prime = t.fp6_sub(c.b, seven_w);
        Velu2 {
            codomain: Curve {
                a: a_prime,
                b: b_prime,
            },
            e,
            t_phi,
        }
    }

    pub fn eval(&self, t: &mut Tower, p: Point) -> Point {
        match p {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if x == self.e {
                    return Point::Inf;
                }
                let dx = t.fp6_sub(x, self.e);
                let dx_inv = t.fp6_inv(dx).unwrap();
                let dx_inv2 = t.fp6_sqr(dx_inv);
                let td = t.fp6_mul(self.t_phi, dx_inv);
                let x_prime = t.fp6_add(x, td);
                let td2 = t.fp6_mul(self.t_phi, dx_inv2);
                let factor = t.fp6_sub(Fp6::ONE, td2);
                let y_prime = t.fp6_mul(y, factor);
                Point::Aff(x_prime, y_prime)
            }
        }
    }
}

/// Shortest-path BFS from start `j_start` to nearest weak curve (`is_jv_weak(j)`).
/// Returns `Some(path)` where `path[0] == j_start` and `path.last()` is weak, or `None`
/// if no weak curve is found within `cap` visited vertices.
pub fn bfs_to_weak(t: &mut Tower, j_start: Fp6, cap: usize) -> Option<(Vec<Fp6>, usize)> {
    if is_jv_weak(j_start) {
        return Some((vec![j_start], 1));
    }
    let mut visited: HashMap<Fp6, Option<Fp6>> = HashMap::new();
    let mut queue: VecDeque<Fp6> = VecDeque::new();
    visited.insert(j_start, None);
    queue.push_back(j_start);

    while let Some(u) = queue.pop_front() {
        let nbrs = two_isogeny_neighbors(t, u);
        for v in nbrs {
            if visited.contains_key(&v) {
                continue;
            }
            visited.insert(v, Some(u));
            if is_jv_weak(v) {
                // Reconstruct shortest path u -> ... -> j_start
                let mut path = vec![v];
                let mut cur = v;
                while let Some(Some(prev)) = visited.get(&cur).copied() {
                    path.push(prev);
                    cur = prev;
                }
                path.reverse();
                return Some((path, visited.len()));
            }
            if visited.len() < cap {
                queue.push_back(v);
            }
        }
    }
    None
}

/// Explore the F_{p^6}-rational 2-isogeny component of `j_root` (up to `cap` vertices),
/// then run multi-source BFS from ALL weak vertices (`is_jv_weak`) in that component to
/// compute exact shortest-path distances `d_walk(j)` to the nearest weak curve.
/// Returns `Vec<(j, d_walk, has_full_2_torsion)>`.
pub fn explore_weak_component(t: &mut Tower, j_root: Fp6, cap: usize) -> Vec<(Fp6, usize, bool)> {
    let mut adj: HashMap<Fp6, Vec<Fp6>> = HashMap::new();
    let mut queue: VecDeque<Fp6> = VecDeque::new();
    adj.insert(j_root, vec![]);
    queue.push_back(j_root);

    while let Some(u) = queue.pop_front() {
        let nbrs = two_isogeny_neighbors(t, u);
        let mut clean = Vec::new();
        for v in nbrs {
            if v == u {
                continue;
            }
            clean.push(v);
            if !adj.contains_key(&v) && adj.len() < cap {
                adj.insert(v, vec![]);
                queue.push_back(v);
            }
        }
        adj.insert(u, clean);
    }

    // Symmetrize adjacency (since Phi_2 is symmetric, edges discovered before cap apply both ways)
    let nodes: Vec<Fp6> = adj.keys().copied().collect();
    let mut sym: HashMap<Fp6, Vec<Fp6>> = HashMap::new();
    for &u in &nodes {
        sym.entry(u).or_default();
    }
    for (&u, nbrs) in &adj {
        for &v in nbrs {
            if sym.contains_key(&v) {
                sym.get_mut(&u).unwrap().push(v);
                sym.get_mut(&v).unwrap().push(u);
            }
        }
    }
    for nbrs in sym.values_mut() {
        nbrs.sort();
        nbrs.dedup();
    }

    // Multi-source BFS from all weak vertices in the component
    let mut dist: HashMap<Fp6, usize> = HashMap::new();
    let mut bq: VecDeque<Fp6> = VecDeque::new();
    for &u in &nodes {
        if is_jv_weak(u) {
            dist.insert(u, 0);
            bq.push_back(u);
        }
    }
    while let Some(u) = bq.pop_front() {
        let du = dist[&u];
        for &v in &sym[&u] {
            if let std::collections::hash_map::Entry::Vacant(e) = dist.entry(v) {
                e.insert(du + 1);
                bq.push_back(v);
            }
        }
    }

    let mut out = Vec::with_capacity(nodes.len());
    for u in nodes {
        if let Some(&d) = dist.get(&u) {
            let full2 = j_has_full_two_torsion(t, u);
            out.push((u, d, full2));
        }
    }
    out
}

/// Build an explicit Vélu 2-isogeny chain along `j_path`, returning the chain of steps.
pub fn build_velu_chain(t: &mut Tower, start: Curve, j_path: &[Fp6]) -> Vec<Velu2> {
    assert!(!j_path.is_empty());
    let mut cur = start;
    let mut chain = Vec::with_capacity(j_path.len() - 1);
    for window in j_path.windows(2) {
        let target_j = window[1];
        let roots = cur.two_torsion_roots(t);
        let mut chosen = None;
        for e in roots {
            let iso = Velu2::from_kernel(t, &cur, e);
            if !iso.codomain.discriminant(t).is_zero() && iso.codomain.j_invariant(t) == target_j {
                chosen = Some(iso);
                break;
            }
        }
        let iso = chosen.expect("failed to match Vélu 2-isogeny kernel to target j");
        cur = iso.codomain;
        chain.push(iso);
    }
    chain
}

/// Discover curves `E` in the `F_{p^6}`-rational 2-isogeny class of `weak_curve` that are
/// genuinely NON-weak (`d_walk >= 1` to the nearest `j in F_{p^2}`) and reachable via explicit
/// Vélu 2-isogenies (preserving exact cardinality `N_6` and subgroup order `r`, no twist ambiguity).
/// Returns `(curve, d_walk)` sorted by `d_walk` ascending.
pub fn find_nonweak_curves_from_weak(
    t: &mut Tower,
    weak_curve: Curve,
    bfs_cap: usize,
) -> Vec<(Curve, usize)> {
    let mut visited: HashMap<Fp6, Curve> = HashMap::new();
    let mut queue: VecDeque<Curve> = VecDeque::new();
    let j0 = weak_curve.j_invariant(t);
    visited.insert(j0, weak_curve);
    queue.push_back(weak_curve);

    let mut nonweak = Vec::new();
    while let Some(cur) = queue.pop_front() {
        let j_cur = cur.j_invariant(t);
        for e in cur.two_torsion_roots(t) {
            let iso = Velu2::from_kernel(t, &cur, e);
            if iso.codomain.discriminant(t).is_zero() {
                continue;
            }
            let j_next = iso.codomain.j_invariant(t);
            if j_next == j_cur || visited.contains_key(&j_next) {
                continue;
            }
            if !is_jv_weak(j_next) && iso.codomain.has_full_two_torsion(t) {
                if let Some((path, _)) = bfs_to_weak(t, j_next, bfs_cap) {
                    let d = path.len() - 1;
                    if d >= 1 {
                        nonweak.push((iso.codomain, d));
                    }
                }
            }
            if visited.len() < bfs_cap {
                visited.insert(j_next, iso.codomain);
                queue.push_back(iso.codomain);
            }
        }
    }
    nonweak.sort_by_key(|&(_, d)| d);
    nonweak
}
