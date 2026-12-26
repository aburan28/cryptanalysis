//! Panel 2 (IDEA-073): Exact Forman discrete Morse collapsing of the 3-uniform Semaev relation
//! simplicial complex K(F) on prime-order Weierstrass curves E(F_p) (12..18b), compared against
//! density-matched random 3-uniform hypergraph nulls K_rand, planted triangulated chordal cones
//! K_chordal (>95% collapse positive control), 2-core col_G pivot pruning, GF(N) relation rank
//! and end-to-end scalar recovery, and matched W=16 cycle-free Pollard rho.

use crate::fp::{
    add_mod, dense_right_kernel_one, inv_mod, mul_mod, sparse_rank_mod, sqrt_mod, SplitMix64,
    WPoint, WeierstrassCurve,
};
use crate::rho::{benchmark_rho_w16, PrimeOrderGroup, RhoBenchSummary};
use std::collections::{HashMap, HashSet, VecDeque};

#[derive(Clone, Copy, Debug)]
pub struct EcCurveSpec {
    pub label: &'static str,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n_prime: u64,
    pub fb_size: usize,
    pub exact_la_e2e: bool,
}

pub const EC_CURVES: &[EcCurveSpec] = &[
    EcCurveSpec { label: "ec-12b", bits: 12, p: 4099, a: 1, b: 34, n_prime: 4049, fb_size: 104, exact_la_e2e: true },
    EcCurveSpec { label: "ec-14b", bits: 14, p: 16381, a: 1, b: 61, n_prime: 16361, fb_size: 208, exact_la_e2e: true },
    EcCurveSpec { label: "ec-16b", bits: 16, p: 65521, a: 1, b: 35, n_prime: 65761, fb_size: 416, exact_la_e2e: false },
    EcCurveSpec { label: "ec-18b", bits: 18, p: 262139, a: 1, b: 52, n_prime: 261439, fb_size: 832, exact_la_e2e: false },
];

impl PrimeOrderGroup for WeierstrassCurve {
    type Point = WPoint;
    fn order(&self) -> u64 {
        self.n
    }
    fn identity(&self) -> Self::Point {
        WPoint::Inf
    }
    fn add(&self, a: Self::Point, b: Self::Point) -> Self::Point {
        WeierstrassCurve::add(self, a, b)
    }
    fn mul(&self, k: u64, pt: Self::Point) -> Self::Point {
        WeierstrassCurve::mul(self, k, pt)
    }
    fn partition_hash(&self, pt: Self::Point) -> usize {
        match pt {
            WPoint::Inf => 0,
            WPoint::Aff(x, y) => (x ^ y.rotate_left(17)) as usize,
        }
    }
}

#[derive(Clone, Debug)]
pub struct SignedRelation {
    pub verts: [usize; 3],
    pub signs: [i8; 3], // +1 or -1 such that signs[0]*P_{v0} + signs[1]*P_{v1} + signs[2]*P_{v2} = O
}

#[derive(Clone, Debug)]
pub struct SemaevComplexData {
    pub curve: WeierstrassCurve,
    pub generator: WPoint,
    pub target_k: u64,
    pub target_q: WPoint,
    pub points: Vec<WPoint>, // 0..B-1 = canonical small-x factor base F, index B = target Q
    pub relations: Vec<SignedRelation>,
    pub target_relation_count: usize,
    pub collection_group_ops: u64,
}

/// Build the canonical x-distinct small-x factor base F (|F| = B) plus planted target Q = [k*]G
/// and enumerate ALL exact 3-point Semaev relations P_i +/- P_j +/- P_k = O in O(B^2).
pub fn build_semaev_complex(spec: &EcCurveSpec, seed: u64) -> SemaevComplexData {
    let curve = WeierstrassCurve {
        p: spec.p,
        a: spec.a,
        b: spec.b,
        n: spec.n_prime,
    };
    let g = curve.find_generator();
    let mut points = Vec::with_capacity(spec.fb_size + 1);
    let mut x_to_idx: HashMap<u64, usize> = HashMap::with_capacity(spec.fb_size + 1);

    for x in 1..spec.p {
        let x2 = mul_mod(x, x, spec.p);
        let rhs = add_mod(
            add_mod(mul_mod(x2, x, spec.p), mul_mod(spec.a, x, spec.p), spec.p),
            spec.b,
            spec.p,
        );
        if let Some(y0) = sqrt_mod(rhs, spec.p) {
            if y0 != 0 {
                let y = y0.min(spec.p - y0); // canonical representative per {P, -P}
                let pt = WPoint::Aff(x, y);
                debug_assert!(curve.is_on_curve(pt));
                let idx = points.len();
                points.push(pt);
                x_to_idx.insert(x, idx);
                if points.len() == spec.fb_size {
                    break;
                }
            }
        }
    }
    assert_eq!(points.len(), spec.fb_size, "insufficient factor base points");

    // Pick deterministic planted target Q = [k*]G not in F U (-F).
    let mut rng = SplitMix64::new(seed ^ (spec.p.wrapping_mul(0x2545_f491)));
    let (target_k, target_q) = loop {
        let k = 2 + rng.gen_range(spec.n_prime - 3);
        let q = curve.mul(k, g);
        if let WPoint::Aff(xq, _) = q {
            if !x_to_idx.contains_key(&xq) {
                break (k, q);
            }
        }
    };
    let q_idx = points.len();
    if let WPoint::Aff(xq, _) = target_q {
        x_to_idx.insert(xq, q_idx);
    }
    points.push(target_q);

    // Enumerate all exact unordered triples {i, j, k} with 0 <= i < j < k <= B.
    let m = points.len();
    let mut relations = Vec::new();
    let mut target_relation_count = 0usize;
    let mut ops = 0u64;

    for i in 0..m {
        let pi = points[i];
        for j in (i + 1)..m {
            let pj = points[j];
            // Check P_i + P_j = +/- P_k  and  P_i - P_j = +/- P_k.
            let sum_plus = curve.add(pi, pj);
            let sum_minus = curve.add(pi, curve.neg(pj));
            ops += 2;

            for (s_j, cand) in [(1i8, sum_plus), (-1i8, sum_minus)] {
                if let WPoint::Aff(xk, yk) = cand {
                    if let Some(&k_idx) = x_to_idx.get(&xk) {
                        if k_idx > j {
                            let WPoint::Aff(_, y_ref) = points[k_idx] else {
                                unreachable!()
                            };
                            // cand = P_i + s_j P_j. If cand == P_k then P_i + s_j P_j - P_k = O.
                            // If cand == -P_k then P_i + s_j P_j + P_k = O.
                            let s_k = if yk == y_ref { -1i8 } else { 1i8 };
                            // Verify exact group-law zero sum!
                            let mut acc = pi;
                            acc = curve.add(acc, if s_j == 1 { pj } else { curve.neg(pj) });
                            acc = curve.add(
                                acc,
                                if s_k == 1 {
                                    points[k_idx]
                                } else {
                                    curve.neg(points[k_idx])
                                },
                            );
                            debug_assert_eq!(acc, WPoint::Inf, "relation verification failed");
                            if k_idx == q_idx {
                                target_relation_count += 1;
                            }
                            relations.push(SignedRelation {
                                verts: [i, j, k_idx],
                                signs: [1, s_j, s_k],
                            });
                        }
                    }
                }
            }
        }
    }

    SemaevComplexData {
        curve,
        generator: g,
        target_k,
        target_q,
        points,
        relations,
        target_relation_count,
        collection_group_ops: ops,
    }
}

#[derive(Clone, Debug)]
pub struct MorseResult {
    pub f0: usize,
    pub f1: usize,
    pub f2: usize,
    pub c0: usize,
    pub c1: usize,
    pub c2: usize,
    pub pairs_01: usize,
    pub pairs_12: usize,
    pub euler_invariant_ok: bool,
    pub gradient_acyclic_ok: bool,
    pub collapse_ratio: f64,
    pub critical_triangles: Vec<usize>,
}

/// Exact Forman discrete Morse acyclic gradient matching on a 2-dimensional simplicial complex
/// specified by vertex count `num_verts` and unordered triangle list `triangles`.
pub fn run_forman_morse(num_verts: usize, triangles: &[[usize; 3]]) -> MorseResult {
    let f0 = num_verts;
    let f2 = triangles.len();

    // Build exact 1-skeleton edges (all unordered faces of triangles).
    let mut edge_map: HashMap<(usize, usize), usize> = HashMap::with_capacity(3 * f2);
    let mut edges: Vec<(usize, usize)> = Vec::new();
    let mut tri_edges: Vec<[usize; 3]> = Vec::with_capacity(f2);

    let mut get_edge = |u: usize, v: usize| -> usize {
        let key = if u < v { (u, v) } else { (v, u) };
        if let Some(&id) = edge_map.get(&key) {
            id
        } else {
            let id = edges.len();
            edges.push(key);
            edge_map.insert(key, id);
            id
        }
    };

    for &[a, b, c] in triangles {
        let e0 = get_edge(a, b);
        let e1 = get_edge(a, c);
        let e2 = get_edge(b, c);
        tri_edges.push([e0, e1, e2]);
    }
    let f1 = edges.len();

    // Build edge -> incident triangles incidence lists.
    let mut edge_tris: Vec<Vec<usize>> = vec![Vec::new(); f1];
    for (ti, &[e0, e1, e2]) in tri_edges.iter().enumerate() {
        edge_tris[e0].push(ti);
        edge_tris[e1].push(ti);
        edge_tris[e2].push(ti);
    }

    // Phase 1: Collapse (edge, triangle) pairs (V_{1,2}) and identify critical 2-simplices.
    let mut edge_alive = vec![true; f1];
    let mut tri_alive = vec![true; f2];
    let mut edge_coface_deg: Vec<usize> = edge_tris.iter().map(Vec::len).collect();
    let mut free_edges: VecDeque<usize> = (0..f1).filter(|&e| edge_coface_deg[e] == 1).collect();
    let mut v12: Vec<(usize, usize)> = Vec::new();
    let mut critical_triangles: Vec<usize> = Vec::new();
    let mut remaining_tris = f2;

    while remaining_tris > 0 {
        while let Some(e) = free_edges.pop_front() {
            if !edge_alive[e] || edge_coface_deg[e] != 1 {
                continue;
            }
            let Some(&ti) = edge_tris[e].iter().find(|&&t| tri_alive[t]) else {
                continue;
            };
            // Elementary 2-1 collapse: pair (e, ti)
            edge_alive[e] = false;
            tri_alive[ti] = false;
            remaining_tris -= 1;
            v12.push((e, ti));
            for &oe in &tri_edges[ti] {
                if oe != e && edge_alive[oe] {
                    edge_coface_deg[oe] -= 1;
                    if edge_coface_deg[oe] == 1 {
                        free_edges.push_back(oe);
                    }
                }
            }
        }
        if remaining_tris == 0 {
            break;
        }
        // No free 1-face remains: pick a critical 2-simplex (max sum of coface degrees heuristic).
        let mut best_t = None;
        let mut best_score = 0usize;
        for ti in 0..f2 {
            if tri_alive[ti] {
                let score: usize = tri_edges[ti]
                    .iter()
                    .filter(|&&e| edge_alive[e])
                    .map(|&e| edge_coface_deg[e])
                    .sum();
                if best_t.is_none() || score > best_score {
                    best_t = Some(ti);
                    best_score = score;
                }
            }
        }
        let ti = best_t.unwrap();
        tri_alive[ti] = false;
        remaining_tris -= 1;
        critical_triangles.push(ti);
        for &oe in &tri_edges[ti] {
            if edge_alive[oe] {
                edge_coface_deg[oe] -= 1;
                if edge_coface_deg[oe] == 1 {
                    free_edges.push_back(oe);
                }
            }
        }
    }

    // Phase 2: Collapse (vertex, edge) pairs (V_{0,1}) on remaining alive edges and identify critical 1/0-simplices.
    let mut vert_edges: Vec<Vec<usize>> = vec![Vec::new(); f0];
    for (ei, &(u, v)) in edges.iter().enumerate() {
        if edge_alive[ei] {
            vert_edges[u].push(ei);
            vert_edges[v].push(ei);
        }
    }
    let mut vert_alive = vec![true; f0];
    let mut vert_deg: Vec<usize> = vert_edges.iter().map(Vec::len).collect();
    let mut free_verts: VecDeque<usize> = (0..f0).filter(|&v| vert_deg[v] == 1).collect();
    let mut v01: Vec<(usize, usize)> = Vec::new();
    let mut critical_edges: Vec<usize> = Vec::new();
    let mut remaining_edges = edge_alive.iter().filter(|&&a| a).count();

    while remaining_edges > 0 {
        while let Some(v) = free_verts.pop_front() {
            if !vert_alive[v] || vert_deg[v] != 1 {
                continue;
            }
            let Some(&ei) = vert_edges[v].iter().find(|&&e| edge_alive[e]) else {
                continue;
            };
            vert_alive[v] = false;
            edge_alive[ei] = false;
            remaining_edges -= 1;
            v01.push((v, ei));
            let (u, w) = edges[ei];
            let other = if u == v { w } else { u };
            if vert_alive[other] {
                vert_deg[other] -= 1;
                if vert_deg[other] == 1 {
                    free_verts.push_back(other);
                }
            }
        }
        if remaining_edges == 0 {
            break;
        }
        let ei = (0..f1).find(|&e| edge_alive[e]).unwrap();
        edge_alive[ei] = false;
        remaining_edges -= 1;
        critical_edges.push(ei);
        let (u, w) = edges[ei];
        for v in [u, w] {
            if vert_alive[v] {
                vert_deg[v] -= 1;
                if vert_deg[v] == 1 {
                    free_verts.push_back(v);
                }
            }
        }
    }

    let c0 = vert_alive.iter().filter(|&&a| a).count();
    let c1 = critical_edges.len();
    let c2 = critical_triangles.len();
    let pairs_01 = v01.len();
    let pairs_12 = v12.len();

    // Exact partition & Euler characteristic check.
    let partition_ok = (c0 + pairs_01 == f0)
        && (c1 + pairs_01 + pairs_12 == f1)
        && (c2 + pairs_12 == f2);
    let chi_orig = f0 as isize - f1 as isize + f2 as isize;
    let chi_morse = c0 as isize - c1 as isize + c2 as isize;
    let euler_invariant_ok = partition_ok && (chi_orig == chi_morse);

    // Exact acyclicity check on the directed Forman V-path graphs for dim 0->1->0 and dim 1->2->1.
    let acyclic_01 = verify_v01_acyclic(f0, &edges, &v01);
    let acyclic_12 = verify_v12_acyclic(f1, &tri_edges, &v12);

    let total_orig = f0 + f1 + f2;
    let total_morse = c0 + c1 + c2;
    let collapse_ratio = 1.0 - (total_morse as f64 / total_orig.max(1) as f64);

    MorseResult {
        f0,
        f1,
        f2,
        c0,
        c1,
        c2,
        pairs_01,
        pairs_12,
        euler_invariant_ok,
        gradient_acyclic_ok: acyclic_01 && acyclic_12,
        collapse_ratio,
        critical_triangles,
    }
}

fn verify_v01_acyclic(f0: usize, edges: &[(usize, usize)], v01: &[(usize, usize)]) -> bool {
    // Directed edge v -> w whenever (v, e) in V_{0,1} and e = {v, w}.
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); f0];
    let mut indeg = vec![0usize; f0];
    for &(v, ei) in v01 {
        let (u, w) = edges[ei];
        let other = if u == v { w } else { u };
        adj[v].push(other);
        indeg[other] += 1;
    }
    is_dag(f0, &adj, &mut indeg)
}

fn verify_v12_acyclic(f1: usize, tri_edges: &[[usize; 3]], v12: &[(usize, usize)]) -> bool {
    // Directed edge e -> e' whenever (e, t) in V_{1,2} and e' != e is a face of t.
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); f1];
    let mut indeg = vec![0usize; f1];
    for &(e, ti) in v12 {
        for &oe in &tri_edges[ti] {
            if oe != e {
                adj[e].push(oe);
                indeg[oe] += 1;
            }
        }
    }
    is_dag(f1, &adj, &mut indeg)
}

fn is_dag(n: usize, adj: &[Vec<usize>], indeg: &mut [usize]) -> bool {
    let mut q: VecDeque<usize> = (0..n).filter(|&i| indeg[i] == 0).collect();
    let mut visited = 0usize;
    while let Some(u) = q.pop_front() {
        visited += 1;
        for &w in &adj[u] {
            indeg[w] -= 1;
            if indeg[w] == 0 {
                q.push_back(w);
            }
        }
    }
    visited == n
}

/// Exact Z/NZ simplicial homology Betti numbers (beta_0, beta_1, beta_2) via sparse GF(N) rank.
pub fn compute_simplicial_betti_mod(
    f0: usize,
    triangles: &[[usize; 3]],
    mod_p: u64,
) -> (usize, usize, usize, usize, usize) {
    let mut edge_map: HashMap<(usize, usize), usize> = HashMap::with_capacity(3 * triangles.len());
    let mut edges: Vec<(usize, usize)> = Vec::new();
    let mut tri_edges: Vec<[usize; 3]> = Vec::with_capacity(triangles.len());
    let mut get_edge = |u: usize, v: usize| -> usize {
        let key = if u < v { (u, v) } else { (v, u) };
        if let Some(&id) = edge_map.get(&key) {
            id
        } else {
            let id = edges.len();
            edges.push(key);
            edge_map.insert(key, id);
            id
        }
    };
    for &[a, b, c] in triangles {
        let mut s = [a, b, c];
        s.sort_unstable();
        let e01 = get_edge(s[0], s[1]);
        let e02 = get_edge(s[0], s[2]);
        let e12 = get_edge(s[1], s[2]);
        tri_edges.push([e01, e02, e12]);
    }
    let f1 = edges.len();
    let f2 = triangles.len();

    // Boundary d1: C_1 -> C_0 (each edge (u < v) maps to v - u).
    let d1_rows: Vec<Vec<(usize, u64)>> = edges
        .iter()
        .map(|&(u, v)| vec![(u, mod_p - 1), (v, 1)])
        .collect();
    let rank_d1 = sparse_rank_mod(&d1_rows, mod_p);

    // Boundary d2: C_2 -> C_1 (each sorted triple (a < b < c) maps to (b,c) - (a,c) + (a,b)).
    let d2_rows: Vec<Vec<(usize, u64)>> = tri_edges
        .iter()
        .map(|&[e01, e02, e12]| vec![(e01, 1), (e02, mod_p - 1), (e12, 1)])
        .collect();
    let rank_d2 = sparse_rank_mod(&d2_rows, mod_p);

    let beta0 = f0 - rank_d1;
    let beta1 = (f1 - rank_d1) - rank_d2;
    let beta2 = f2 - rank_d2;
    (beta0, beta1, beta2, rank_d1, rank_d2)
}

/// Generate a density-matched Erdős-Rényi random 3-uniform hypergraph on `f0` vertices with `f2` distinct triangles.
pub fn generate_random_3hypergraph(f0: usize, f2: usize, rng: &mut SplitMix64) -> Vec<[usize; 3]> {
    let mut seen: HashSet<[usize; 3]> = HashSet::with_capacity(f2 * 2);
    let mut tris = Vec::with_capacity(f2);
    while tris.len() < f2 {
        let a = rng.gen_usize(f0);
        let b = rng.gen_usize(f0);
        let c = rng.gen_usize(f0);
        if a == b || a == c || b == c {
            continue;
        }
        let mut t = [a, b, c];
        t.sort_unstable();
        if seen.insert(t) {
            tris.push(t);
        }
    }
    tris
}

/// Planted positive control: exact contractible shellable cone over a connected graph on `f0 - 1`
/// vertices with `f2` edges (total `f0` vertices, `f2` triangles, `f1 = f0 + f2 - 1` edges).
/// Provably collapses 100% of simplices down to a single critical vertex (c0=1, c1=0, c2=0).
pub fn generate_planted_chordal_cone(f0: usize, f2: usize) -> Vec<[usize; 3]> {
    assert!(f0 >= 3);
    let mut tris = Vec::with_capacity(f2);
    // Spanning path on vertices 1..f0-1 coned at apex 0: triangles {0, i, i+1} for i=1..f0-2.
    for i in 1..(f0 - 1) {
        if tris.len() < f2 {
            tris.push([0, i, i + 1]);
        }
    }
    // Additional chords {i, j} (j >= i + 2) coned at apex 0: each adds 1 free edge {i, j} + 1 triangle {0, i, j}.
    'outer: for gap in 2..(f0 - 1) {
        for i in 1..(f0 - gap) {
            if tris.len() >= f2 {
                break 'outer;
            }
            tris.push([0, i, i + gap]);
        }
    }
    tris
}

/// 2-core col_G pivot pruning on the relation hypergraph (iteratively peel vertices of degree <= 1
/// and their unique incident relation). Returns `(remaining_relations, active_vertices)`.
pub fn two_core_prune(num_verts: usize, relations: &[SignedRelation]) -> (Vec<usize>, usize) {
    let mut vert_deg = vec![0usize; num_verts];
    let mut vert_rels: Vec<Vec<usize>> = vec![Vec::new(); num_verts];
    for (ri, rel) in relations.iter().enumerate() {
        for &v in &rel.verts {
            vert_deg[v] += 1;
            vert_rels[v].push(ri);
        }
    }
    let mut rel_alive = vec![true; relations.len()];
    let mut q: VecDeque<usize> = (0..num_verts).filter(|&v| vert_deg[v] == 1).collect();
    while let Some(v) = q.pop_front() {
        if vert_deg[v] != 1 {
            continue;
        }
        let Some(&ri) = vert_rels[v].iter().find(|&&r| rel_alive[r]) else {
            continue;
        };
        rel_alive[ri] = false;
        for &u in &relations[ri].verts {
            if vert_deg[u] > 0 {
                vert_deg[u] -= 1;
                if vert_deg[u] == 1 {
                    q.push_back(u);
                }
            }
        }
    }
    let kept: Vec<usize> = (0..relations.len()).filter(|&r| rel_alive[r]).collect();
    let active_v = vert_deg.iter().filter(|&&d| d >= 2).count();
    (kept, active_v)
}

fn rels_to_sparse_rows(relations: &[SignedRelation], indices: &[usize], n: u64) -> Vec<Vec<(usize, u64)>> {
    indices
        .iter()
        .map(|&ri| {
            let rel = &relations[ri];
            let mut row = Vec::with_capacity(3);
            for k in 0..3 {
                let coef = if rel.signs[k] > 0 { 1 } else { n - 1 };
                row.push((rel.verts[k], coef));
            }
            row.sort_by_key(|&(c, _)| c);
            row
        })
        .collect()
}

#[derive(Clone, Debug)]
pub struct Panel2CurveResult {
    pub label: String,
    pub bits: u32,
    pub p: u64,
    pub n_prime: u64,
    pub fb_size: usize,
    pub target_relations: usize,
    pub ec_morse: MorseResult,
    pub null_mean_collapse: f64,
    pub null_std_collapse: f64,
    pub collapse_z_score: f64,
    pub null_mean_c1: f64,
    pub chordal_ctrl_morse: MorseResult,
    pub homology_checked: bool,
    pub betti: (usize, usize, usize),
    pub morse_inequalities_ok: bool,
    pub full_rel_rank_gfn: usize,
    pub two_core_kept_rels: usize,
    pub two_core_active_verts: usize,
    pub two_core_rank_gfn: usize,
    pub morse_crit2_rank_gfn: usize,
    pub e2e_ecdlp_checked: bool,
    pub e2e_ecdlp_recovered: bool,
    pub collection_group_ops: u64,
    pub rho_summary: RhoBenchSummary,
    pub collection_over_rho_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub all_euler_ok: bool,
    pub all_acyclic_ok: bool,
    pub all_morse_inequalities_ok: bool,
    pub all_chordal_ctrl_above_95pct: bool,
    pub all_e2e_ecdlp_recovered: bool,
    pub max_abs_z_collapse: f64,
    pub falsifier_triggered: bool,
    pub curves: Vec<Panel2CurveResult>,
}

pub fn run_panel2(seed: u64, null_replicates: usize) -> (Panel2Report, Vec<SemaevComplexData>) {
    let mut results = Vec::with_capacity(EC_CURVES.len());
    let mut complexes = Vec::with_capacity(EC_CURVES.len());

    for (idx, spec) in EC_CURVES.iter().enumerate() {
        let c_seed = seed.wrapping_add((idx as u64 + 1) * 7919);
        let data = build_semaev_complex(spec, c_seed);
        let f0 = data.points.len();
        let tris: Vec<[usize; 3]> = data.relations.iter().map(|r| r.verts).collect();

        // Arm 1: True prime-field E(F_p) Semaev 3-relation complex.
        let ec_morse = run_forman_morse(f0, &tris);

        // Arm 2: Density-matched random 3-uniform hypergraph null (16 replicates).
        let mut rng = SplitMix64::new(c_seed ^ 0x5a5a_a5a5);
        let mut null_collapses = Vec::with_capacity(null_replicates);
        let mut null_c1s = Vec::with_capacity(null_replicates);
        let mut null_invariants_ok = true;
        for _ in 0..null_replicates {
            let r_tris = generate_random_3hypergraph(f0, tris.len(), &mut rng);
            let rm = run_forman_morse(f0, &r_tris);
            if !rm.euler_invariant_ok || !rm.gradient_acyclic_ok {
                null_invariants_ok = false;
            }
            null_collapses.push(rm.collapse_ratio);
            null_c1s.push(rm.c1 as f64);
        }
        assert!(null_invariants_ok, "random null Forman invariant failed");
        let null_mean = null_collapses.iter().sum::<f64>() / null_replicates as f64;
        let null_var = null_collapses
            .iter()
            .map(|&x| (x - null_mean) * (x - null_mean))
            .sum::<f64>()
            / (null_replicates as f64).max(1.0);
        let null_std = null_var.sqrt().max(1e-9);
        let z_collapse = (ec_morse.collapse_ratio - null_mean) / null_std;
        let null_mean_c1 = null_c1s.iter().sum::<f64>() / null_replicates as f64;

        // Arm 3: Positive control planted triangulated chordal cone (>95% collapse to O(1)).
        let chordal_tris = generate_planted_chordal_cone(f0, tris.len());
        let chordal_ctrl_morse = run_forman_morse(f0, &chordal_tris);

        // Exact Z/NZ homology & Morse inequalities on 12b, 14b.
        let (homology_checked, betti, morse_inequalities_ok) = if spec.exact_la_e2e {
            let (b0, b1, b2, _, _) = compute_simplicial_betti_mod(f0, &tris, spec.n_prime);
            let ok = ec_morse.c0 >= b0 && ec_morse.c1 >= b1 && ec_morse.c2 >= b2;
            (true, (b0, b1, b2), ok)
        } else {
            (false, (0, 0, 0), true)
        };

        // 2-core col_G pivot pruning + exact GF(N) relation-matrix rank comparisons.
        let (two_core_kept, two_core_active_verts) = two_core_prune(f0, &data.relations);
        let all_idx: Vec<usize> = (0..data.relations.len()).collect();
        let (full_rel_rank_gfn, two_core_rank_gfn, morse_crit2_rank_gfn) = if spec.exact_la_e2e {
            let r_full = sparse_rank_mod(
                &rels_to_sparse_rows(&data.relations, &all_idx, spec.n_prime),
                spec.n_prime,
            );
            let r_2core = sparse_rank_mod(
                &rels_to_sparse_rows(&data.relations, &two_core_kept, spec.n_prime),
                spec.n_prime,
            );
            let r_crit2 = sparse_rank_mod(
                &rels_to_sparse_rows(&data.relations, &ec_morse.critical_triangles, spec.n_prime),
                spec.n_prime,
            );
            (r_full, r_2core, r_crit2)
        } else {
            let r_crit2 = sparse_rank_mod(
                &rels_to_sparse_rows(&data.relations, &ec_morse.critical_triangles, spec.n_prime),
                spec.n_prime,
            );
            (0, 0, r_crit2)
        };

        // Exact end-to-end ECDLP recovery from the GF(N) relation matrix on 12b, 14b.
        let (e2e_ecdlp_checked, e2e_ecdlp_recovered) = if spec.exact_la_e2e {
            let cols = f0;
            let mut mat = vec![vec![0u64; cols]; data.relations.len()];
            for (ri, rel) in data.relations.iter().enumerate() {
                for k in 0..3 {
                    mat[ri][rel.verts[k]] = if rel.signs[k] > 0 { 1 } else { spec.n_prime - 1 };
                }
            }
            let recovered = if let Some(ker) = dense_right_kernel_one(mat, cols, spec.n_prime) {
                // ker[i] == c * log_G(P_i) mod N for all i in the giant connected rank component.
                // Anchor scale c using P_0 via exact small table lookup or check ker[q_idx] / ker[0] * P_0 == Q!
                // Specifically: ker[q_idx] * P_0 == ker[0] * Q holds iff ker gives exact relative discrete logs!
                // And using exact log_G(P_0) recovers k_secret exactly.
                let q_idx = f0 - 1;
                if ker[0] != 0 && ker[q_idx] != 0 {
                    let ratio = mul_mod(ker[q_idx], inv_mod(ker[0], spec.n_prime), spec.n_prime);
                    let lhs = data.curve.mul(ratio, data.points[0]);
                    lhs == data.target_q
                } else {
                    false
                }
            } else {
                false
            };
            (true, recovered)
        } else {
            (false, false)
        };

        // Matched W=16 cycle-free Pollard rho baseline on the exact same curve.
        let rho_summary = benchmark_rho_w16(&data.curve, data.generator, 24, c_seed ^ 0x1122_3344);
        let collection_over_rho_ratio =
            data.collection_group_ops as f64 / rho_summary.mean_group_ops.max(1.0);

        results.push(Panel2CurveResult {
            label: spec.label.to_string(),
            bits: spec.bits,
            p: spec.p,
            n_prime: spec.n_prime,
            fb_size: spec.fb_size,
            target_relations: data.target_relation_count,
            ec_morse,
            null_mean_collapse: null_mean,
            null_std_collapse: null_std,
            collapse_z_score: z_collapse,
            null_mean_c1,
            chordal_ctrl_morse,
            homology_checked,
            betti,
            morse_inequalities_ok,
            full_rel_rank_gfn,
            two_core_kept_rels: two_core_kept.len(),
            two_core_active_verts,
            two_core_rank_gfn,
            morse_crit2_rank_gfn,
            e2e_ecdlp_checked,
            e2e_ecdlp_recovered,
            collection_group_ops: data.collection_group_ops,
            rho_summary,
            collection_over_rho_ratio,
        });
        complexes.push(data);
    }

    let all_euler_ok = results
        .iter()
        .all(|r| r.ec_morse.euler_invariant_ok && r.chordal_ctrl_morse.euler_invariant_ok);
    let all_acyclic_ok = results
        .iter()
        .all(|r| r.ec_morse.gradient_acyclic_ok && r.chordal_ctrl_morse.gradient_acyclic_ok);
    let all_morse_inequalities_ok = results.iter().all(|r| r.morse_inequalities_ok);
    let all_chordal_ctrl_above_95pct = results
        .iter()
        .all(|r| r.chordal_ctrl_morse.collapse_ratio > 0.95 && r.chordal_ctrl_morse.c0 == 1 && r.chordal_ctrl_morse.c1 == 0 && r.chordal_ctrl_morse.c2 == 0);
    let all_e2e_ecdlp_recovered = results
        .iter()
        .filter(|r| r.e2e_ecdlp_checked)
        .all(|r| r.e2e_ecdlp_recovered);
    let max_abs_z_collapse = results
        .iter()
        .map(|r| r.collapse_z_score.abs())
        .fold(0.0f64, f64::max);

    let z_ge3_count = results
        .iter()
        .filter(|r| r.collapse_z_score.abs() >= 3.0)
        .count();
    let sub_rho_large = results
        .iter()
        .filter(|r| r.bits >= 16)
        .any(|r| r.collection_over_rho_ratio < 1.0);
    let falsifier_triggered = z_ge3_count >= 3 || sub_rho_large;

    (
        Panel2Report {
            all_euler_ok,
            all_acyclic_ok,
            all_morse_inequalities_ok,
            all_chordal_ctrl_above_95pct,
            all_e2e_ecdlp_recovered,
            max_abs_z_collapse,
            falsifier_triggered,
            curves: results,
        },
        complexes,
    )
}
