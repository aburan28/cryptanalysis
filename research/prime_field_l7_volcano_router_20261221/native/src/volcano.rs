/// `F_p`-rational `{2, 3, 5, 7}` isogeny-volcano builder, local endomorphism conductor
/// classifier (`f(E_v)` via Kohel floor-distance theorem), and Dijkstra priced path router.
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap, VecDeque};

use crate::curve::{
    CurveFp, Point, QuadraticCharacterTable, canonicalize_fp_isomorphism,
};
use crate::fp::{FpOpCounter, FpOpWeights, SplitMix64};
use crate::isogeny::{RationalIsogeny, discover_rational_l_isogenies};

#[derive(Clone, Debug)]
pub struct ClassSpec {
    pub id: String,
    pub description: String,
    pub p: u64,
    pub trace: i64,
    pub group_order: u64,
    pub prime_subgroup_r: u64,
    pub cofactor: u64,
    pub d0: i64,
    pub fmax: u64,
    pub expected_vertices: usize,
    pub crater_seed_curve: (u64, u64),
    pub factor_base_b0: usize,
    pub lp_band_b1: usize,
}

#[derive(Clone, Debug)]
pub struct VolcanoVertex {
    pub index: usize,
    pub curve: CurveFp,
    pub signed_a: i64,
    pub j_invariant: u64,
    pub verified_group_order: u64,
    pub conductor_f: u64,
    pub subgroup_out_deg: BTreeMap<u64, usize>,
}

#[derive(Clone, Debug)]
pub struct VolcanoEdge {
    pub edge_index: usize,
    pub src: usize,
    pub dst: usize,
    pub isogeny: RationalIsogeny,
}

#[derive(Clone, Debug)]
pub struct DijkstraRoutes {
    pub dist_price: Vec<u64>,
    pub hop_count: Vec<usize>,
    pub composed_degree: Vec<u64>,
    /// Sequence of `edge_index` from `start_vertex` to `v`.
    pub path_edges: Vec<Vec<usize>>,
}

#[derive(Clone, Debug)]
pub struct IsogenyVolcanoGraph {
    pub frobenius_disc: i64,
    pub vertices: Vec<VolcanoVertex>,
    pub edges: Vec<VolcanoEdge>,
    pub start_vertex: usize,
    pub crater_vertex: usize,
    pub dijkstra: DijkstraRoutes,
}

impl IsogenyVolcanoGraph {
    /// Transport a point `pt` from `start_vertex` to `dst_vertex` along the Dijkstra shortest
    /// priced path, counting every `F_p` field operation.
    pub fn transport_along_shortest_path(
        &self,
        dst_vertex: usize,
        mut pt: Point,
        counter: &mut FpOpCounter,
    ) -> Point {
        for &eidx in &self.dijkstra.path_edges[dst_vertex] {
            let edge = &self.edges[eidx];
            pt = edge.isogeny.eval_point_c(pt, counter);
        }
        assert!(self.vertices[dst_vertex].curve.is_on_curve(pt));
        pt
    }

    /// Select the optimal destination vertex minimizing `dist_price[v] + terminal_cost[v]`,
    /// breaking ties deterministically by `(total_cost, hop_count[v], v)`.
    pub fn select_routed_vertex(&self, terminal_cost: &[u64]) -> (usize, u64) {
        assert_eq!(terminal_cost.len(), self.vertices.len());
        let mut best_v = 0usize;
        let mut best_key = (u64::MAX, usize::MAX, usize::MAX);
        for (v, &t_cost) in terminal_cost.iter().enumerate() {
            let d = self.dijkstra.dist_price[v];
            assert!(d < u64::MAX, "volcano component is connected");
            let tot = d.saturating_add(t_cost);
            let key = (tot, self.dijkstra.hop_count[v], v);
            if key < best_key {
                best_key = key;
                best_v = v;
            }
        }
        (best_v, best_key.0)
    }

    /// Undirected / shortest-hop distance between two vertices in the `{2, 3, 5, 7}` graph.
    pub fn unweighted_hop_distance(&self, u: usize, target: usize) -> usize {
        if u == target {
            return 0;
        }
        let n = self.vertices.len();
        let mut dist = vec![usize::MAX; n];
        let mut q = VecDeque::new();
        dist[u] = 0;
        q.push_back(u);
        while let Some(cur) = q.pop_front() {
            let next_d = dist[cur] + 1;
            for e in &self.edges {
                if e.src == cur && dist[e.dst] == usize::MAX {
                    if e.dst == target {
                        return next_d;
                    }
                    dist[e.dst] = next_d;
                    q.push_back(e.dst);
                }
            }
        }
        panic!("volcano graph is connected");
    }
}

/// Factor `Delta_Frob = t^2 - 4p < 0` into `(D_0, f_max)` where `D_0 < 0` is a fundamental
/// discriminant and `Delta_Frob = D_0 * f_max^2`.
pub fn decompose_frobenius_discriminant(p: u64, trace: i64) -> (i64, i64, u64) {
    let disc = trace * trace - 4 * (p as i64);
    assert!(disc < 0, "ordinary curve requires t^2 - 4p < 0");
    let mut abs_m = (-disc) as u64;
    let mut s = 1u64;
    let mut d = 2u64;
    while d * d <= abs_m {
        while abs_m.is_multiple_of(d * d) {
            abs_m /= d * d;
            s *= d;
        }
        d += 1;
    }
    let d_sf = -(abs_m as i64);
    // Fundamental discriminant check: d_sf == 1 (mod 4) vs 2,3 (mod 4)
    if d_sf.rem_euclid(4) == 1 {
        assert_eq!(d_sf * ((s * s) as i64), disc);
        (disc, d_sf, s)
    } else {
        assert_eq!(s % 2, 0, "t^2 - 4p == 0 or 1 mod 4 forces 2 | s");
        let d0 = 4 * d_sf;
        let fmax = s / 2;
        assert_eq!(d0 * ((fmax * fmax) as i64), disc);
        (disc, d0, fmax)
    }
}

fn kronecker_d0_l(d0: i64, l: u64) -> i32 {
    if l == 2 {
        if d0.rem_euclid(2) == 0 {
            return 0;
        }
        let r8 = d0.rem_euclid(8);
        return if r8 == 1 { 1 } else { -1 };
    }
    let a = d0.rem_euclid(l as i64) as u64;
    crate::fp::legendre_symbol(a, l)
}

pub fn build_volcano_graph(
    spec: &ClassSpec,
    degrees: &[u64],
    weights: FpOpWeights,
    root_seed: u64,
) -> IsogenyVolcanoGraph {
    let (frob_disc, d0_calc, fmax_calc) = decompose_frobenius_discriminant(spec.p, spec.trace);
    assert_eq!(d0_calc, spec.d0, "fundamental discriminant D_0 mismatch");
    assert_eq!(fmax_calc, spec.fmax, "max conductor f_max mismatch");
    assert_eq!(
        (spec.p as i64) + 1 - spec.trace,
        spec.group_order as i64,
        "Hasse trace order mismatch"
    );
    assert_eq!(spec.cofactor * spec.prime_subgroup_r, spec.group_order);

    let mut rng = SplitMix64::new(root_seed ^ (spec.p.wrapping_mul(0x9E37_79B9)));
    let raw_seed = CurveFp::new(spec.p, spec.crater_seed_curve.0, spec.crater_seed_curve.1);
    assert!(raw_seed.discriminant_nonzero());
    let (canon_seed, _) = canonicalize_fp_isomorphism(&raw_seed);

    let char_table = QuadraticCharacterTable::new(spec.p);
    assert_eq!(char_table.exact_group_order(&canon_seed), spec.group_order);

    // Phase 1: Discover all F_p-isomorphism classes reachable via degrees in {2, 3, 5, 7}.
    let mut discovered: Vec<CurveFp> = vec![canon_seed];
    let mut raw_isos_by_curve: BTreeMap<CurveFp, Vec<RationalIsogeny>> = BTreeMap::new();
    let mut queue = VecDeque::new();
    queue.push_back(canon_seed);

    while let Some(cur) = queue.pop_front() {
        let mut all_out = Vec::new();
        for &l in degrees {
            let isos = discover_rational_l_isogenies(&cur, l, weights, &mut rng);
            for iso in isos {
                if !discovered.contains(&iso.dst) {
                    discovered.push(iso.dst);
                    queue.push_back(iso.dst);
                }
                all_out.push(iso);
            }
        }
        raw_isos_by_curve.insert(cur, all_out);
    }

    // Sort discovered curves deterministically so vertex numbering is 100% canonical.
    discovered.sort_by_key(|c| (c.a.min(c.p - c.a), c.a, c.b.min(c.p - c.b), c.b));
    assert_eq!(
        discovered.len(),
        spec.expected_vertices,
        "class {} discovered {} vertices, expected {}",
        spec.id,
        discovered.len(),
        spec.expected_vertices
    );

    let curve_to_idx: BTreeMap<CurveFp, usize> = discovered
        .iter()
        .copied()
        .enumerate()
        .map(|(i, c)| (c, i))
        .collect();

    let mut vertices = Vec::with_capacity(discovered.len());
    let mut edges = Vec::new();
    for (v_idx, &curve) in discovered.iter().enumerate() {
        let exact_ord = char_table.exact_group_order(&curve);
        assert_eq!(
            exact_ord, spec.group_order,
            "Tate isogeny group-order invariance failed on vertex {v_idx}"
        );
        let mut deg_map: BTreeMap<u64, usize> = degrees.iter().map(|&l| (l, 0usize)).collect();
        let out_isos = raw_isos_by_curve.get(&curve).expect("discovered curve");
        for iso in out_isos {
            *deg_map.get_mut(&iso.degree).expect("tracked degree") += 1;
            let dst_idx = curve_to_idx[&iso.dst];
            let edge_index = edges.len();
            edges.push(VolcanoEdge {
                edge_index,
                src: v_idx,
                dst: dst_idx,
                isogeny: iso.clone(),
            });
        }
        vertices.push(VolcanoVertex {
            index: v_idx,
            curve,
            signed_a: curve.signed_a(),
            j_invariant: curve.j_invariant(),
            verified_group_order: exact_ord,
            conductor_f: 1,
            subgroup_out_deg: deg_map,
        });
    }

    // Phase 2: Exact volcano local endomorphism conductor f(E_v) via Kohel's floor-distance theorem.
    let n = vertices.len();
    let mut conductors = vec![1u64; n];
    let mut rem_fmax = spec.fmax;
    for &l in degrees {
        let mut k = 0u32;
        while rem_fmax.is_multiple_of(l) {
            rem_fmax /= l;
            k += 1;
        }
        if k == 0 {
            // Volcano of height 0: every vertex sits at v_l(f) = 0 with 1 + (D_0 / l) subgroups.
            let expected_deg = (1 + kronecker_d0_l(spec.d0, l)) as usize;
            for vert in &vertices {
                assert_eq!(
                    vert.subgroup_out_deg[&l], expected_deg,
                    "height-0 {l}-volcano subgroup count mismatch on {}",
                    spec.id
                );
            }
            continue;
        }

        // Floor vertices in each l-connected component are uniquely characterized by deg_l(w) == 1.
        let mut dist_to_floor = vec![u32::MAX; n];
        let mut bfs = VecDeque::new();
        for (idx, vert) in vertices.iter().enumerate() {
            let dl = vert.subgroup_out_deg[&l];
            assert!(
                dl == 1 || dl == (l as usize + 1),
                "unexpected {l}-isogeny subgroup out-degree {dl} on {}",
                spec.id
            );
            if dl == 1 {
                dist_to_floor[idx] = 0;
                bfs.push_back(idx);
            }
        }
        assert!(
            !bfs.is_empty(),
            "height-{k} {l}-volcano must have floor vertices"
        );
        // Undirected BFS along degree-l edges (since every l-isogeny has its dual l-isogeny).
        while let Some(u) = bfs.pop_front() {
            let nd = dist_to_floor[u] + 1;
            for e in &edges {
                if e.isogeny.degree == l {
                    if e.src == u && dist_to_floor[e.dst] == u32::MAX {
                        dist_to_floor[e.dst] = nd;
                        bfs.push_back(e.dst);
                    } else if e.dst == u && dist_to_floor[e.src] == u32::MAX {
                        dist_to_floor[e.src] = nd;
                        bfs.push_back(e.src);
                    }
                }
            }
        }
        for v_idx in 0..n {
            let d_floor = dist_to_floor[v_idx];
            assert!(
                d_floor <= k,
                "distance to {l}-volcano floor {d_floor} exceeds height {k}"
            );
            let exp_l = k - d_floor;
            conductors[v_idx] *= l.pow(exp_l);
        }
    }
    assert_eq!(
        rem_fmax, 1,
        "all prime factors of f_max={} must belong to {:?}",
        spec.fmax, degrees
    );

    for (v_idx, vert) in vertices.iter_mut().enumerate() {
        vert.conductor_f = conductors[v_idx];
    }

    // Verify special CM crater j-invariants (D_0 = -3 -> j = 0 at f = 1; D_0 = -4 -> j = 1728 at f = 1).
    let crater_vertex = vertices
        .iter()
        .find(|v| v.conductor_f == 1)
        .expect("every class has at least one crater vertex f=1")
        .index;
    if spec.d0 == -3 {
        assert_eq!(vertices[crater_vertex].j_invariant, 0);
    } else if spec.d0 == -4 {
        assert_eq!(vertices[crater_vertex].j_invariant, 1728 % spec.p);
    }

    // Set challenge starting vertex v_0 to the canonically first floor vertex (f == f_max).
    let start_vertex = vertices
        .iter()
        .find(|v| v.conductor_f == spec.fmax)
        .expect("every class has at least one floor vertex f=f_max")
        .index;

    let dijkstra = run_dijkstra(n, &edges, start_vertex);

    IsogenyVolcanoGraph {
        frobenius_disc: frob_disc,
        vertices,
        edges,
        start_vertex,
        crater_vertex,
        dijkstra,
    }
}

pub fn run_dijkstra(num_vertices: usize, edges: &[VolcanoEdge], start: usize) -> DijkstraRoutes {
    let mut dist_price = vec![u64::MAX; num_vertices];
    let mut hop_count = vec![usize::MAX; num_vertices];
    let mut composed_degree = vec![1u64; num_vertices];
    let mut prev_edge: Vec<Option<usize>> = vec![None; num_vertices];

    dist_price[start] = 0;
    hop_count[start] = 0;
    // Min-heap ordered by (dist_price, hop_count, vertex_idx)
    let mut heap = BinaryHeap::new();
    heap.push(Reverse((0u64, 0usize, start)));

    while let Some(Reverse((d_u, h_u, u))) = heap.pop() {
        if (d_u, h_u) > (dist_price[u], hop_count[u]) {
            continue;
        }
        for e in edges {
            if e.src != u {
                continue;
            }
            let cand_d = d_u.saturating_add(e.isogeny.iso1_edge_price);
            let cand_h = h_u + 1;
            if (cand_d, cand_h) < (dist_price[e.dst], hop_count[e.dst]) {
                dist_price[e.dst] = cand_d;
                hop_count[e.dst] = cand_h;
                composed_degree[e.dst] = composed_degree[u].saturating_mul(e.isogeny.degree);
                prev_edge[e.dst] = Some(e.edge_index);
                heap.push(Reverse((cand_d, cand_h, e.dst)));
            }
        }
    }

    let mut path_edges = vec![Vec::new(); num_vertices];
    for v in 0..num_vertices {
        assert!(dist_price[v] < u64::MAX, "unreachable vertex {v} from {start}");
        let mut rev = Vec::new();
        let mut cur = v;
        while cur != start {
            let eidx = prev_edge[cur].expect("predecessor exists");
            rev.push(eidx);
            cur = edges[eidx].src;
        }
        rev.reverse();
        path_edges[v] = rev;
    }

    // Verify Bellman-Dijkstra triangle relaxation inequality (matching Lean `DijkstraTable.relax`).
    for e in edges {
        assert!(dist_price[e.dst] <= dist_price[e.src] + e.isogeny.iso1_edge_price);
    }

    DijkstraRoutes {
        dist_price,
        hop_count,
        composed_degree,
        path_edges,
    }
}
