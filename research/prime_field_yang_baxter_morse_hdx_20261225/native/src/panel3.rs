//! Panel 3 (IDEA-164): Garland High-Dimensional Expander (HDX) vertex-link spectral audit Lk(v),
//! 1-skeleton spectral gap & Fiedler Cheeger conductance vs matched random 3-hypergraph null and
//! planted 2-cluster non-expander positive control, plus exact Miller-function 1-cochain and
//! 2-coboundary operator delta^1 over F_p.

use crate::fp::{
    add_mod, mul_mod, sparse_rank_mod, sqrt_mod, sub_mod, SplitMix64, WPoint, WeierstrassCurve,
};
use crate::panel2::{generate_random_3hypergraph, SemaevComplexData, EC_CURVES};
use std::collections::{HashMap, HashSet, VecDeque};

/// Spectral properties of a simple undirected graph via shifted orthogonalized power iteration
/// on M = 0.5 * (I + D^{-1/2} A D^{-1/2}) and Fiedler Cheeger conductance sweep.
#[derive(Clone, Debug)]
pub struct GraphSpectrum {
    pub active_vertices: usize,
    pub edges: usize,
    pub max_degree: usize,
    pub connected_components: usize,
    pub lambda2_norm: f64,
    pub cheeger_h0: f64,
}

fn compute_graph_spectrum(num_verts: usize, raw_edges: &[(usize, usize)], iters: usize) -> GraphSpectrum {
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); num_verts];
    let mut seen: HashSet<(usize, usize)> = HashSet::with_capacity(raw_edges.len() * 2);
    for &(u, v) in raw_edges {
        if u == v {
            continue;
        }
        let key = if u < v { (u, v) } else { (v, u) };
        if seen.insert(key) {
            adj[key.0].push(key.1);
            adj[key.1].push(key.0);
        }
    }
    let active_nodes: Vec<usize> = (0..num_verts).filter(|&v| !adj[v].is_empty()).collect();
    let max_degree = adj.iter().map(Vec::len).max().unwrap_or(0);
    if active_nodes.len() <= 1 {
        return GraphSpectrum {
            active_vertices: active_nodes.len(),
            edges: seen.len(),
            max_degree,
            connected_components: active_nodes.len(),
            lambda2_norm: 1.0,
            cheeger_h0: 0.0,
        };
    }

    // Find connected components among active vertices.
    let mut comp_id = vec![usize::MAX; num_verts];
    let mut comps: Vec<Vec<usize>> = Vec::new();
    for &start in &active_nodes {
        if comp_id[start] != usize::MAX {
            continue;
        }
        let cid = comps.len();
        let mut comp = Vec::new();
        let mut q = VecDeque::new();
        comp_id[start] = cid;
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            comp.push(u);
            for &w in &adj[u] {
                if comp_id[w] == usize::MAX {
                    comp_id[w] = cid;
                    q.push_back(w);
                }
            }
        }
        comps.push(comp);
    }

    if comps.len() > 1 {
        return GraphSpectrum {
            active_vertices: active_nodes.len(),
            edges: seen.len(),
            max_degree,
            connected_components: comps.len(),
            lambda2_norm: 1.0,
            cheeger_h0: 0.0,
        };
    }

    // Single connected component: compress indices to 0..m.
    let m = active_nodes.len();
    let mut remap = vec![usize::MAX; num_verts];
    for (i, &v) in active_nodes.iter().enumerate() {
        remap[v] = i;
    }
    let mut cadj: Vec<Vec<usize>> = vec![Vec::new(); m];
    let mut deg = vec![0usize; m];
    for (i, &v) in active_nodes.iter().enumerate() {
        for &w in &adj[v] {
            cadj[i].push(remap[w]);
        }
        deg[i] = cadj[i].len();
    }

    // Normalized Perron eigenvector: phi_0[i] = sqrt(deg[i]) / sqrt(sum deg).
    let vol: f64 = deg.iter().sum::<usize>() as f64;
    let sqrt_deg: Vec<f64> = deg.iter().map(|&d| (d as f64).sqrt()).collect();
    let inv_sqrt_deg: Vec<f64> = sqrt_deg.iter().map(|&s| 1.0 / s).collect();
    let phi0: Vec<f64> = sqrt_deg.iter().map(|&s| s / vol.sqrt()).collect();

    // Deterministic initial vector orthogonal to phi0.
    let mut rng = SplitMix64::new(0x164_0000_0001 ^ (m as u64 * 1009) ^ (seen.len() as u64));
    let mut x: Vec<f64> = (0..m)
        .map(|_| ((rng.next_u64() & 0xffff) as f64) / 32768.0 - 1.0)
        .collect();

    let project_and_norm = |v: &mut [f64]| {
        let dot: f64 = v.iter().zip(phi0.iter()).map(|(a, b)| a * b).sum();
        for (vi, &p0) in v.iter_mut().zip(phi0.iter()) {
            *vi -= dot * p0;
        }
        let nrm = v.iter().map(|a| a * a).sum::<f64>().sqrt();
        if nrm > 1e-15 {
            for vi in v.iter_mut() {
                *vi /= nrm;
            }
        }
    };

    project_and_norm(&mut x);
    let mut y = vec![0.0f64; m];
    let mut mu2 = 0.0f64;
    for _ in 0..iters {
        // y = M x = 0.5 * (x + D^{-1/2} A D^{-1/2} x)
        for i in 0..m {
            let mut sum = 0.0;
            for &j in &cadj[i] {
                sum += x[j] * inv_sqrt_deg[j];
            }
            y[i] = 0.5 * (x[i] + inv_sqrt_deg[i] * sum);
        }
        // Rayleigh quotient before re-normalizing
        mu2 = x.iter().zip(y.iter()).map(|(a, b)| a * b).sum();
        x.copy_from_slice(&y);
        project_and_norm(&mut x);
    }
    let lambda2 = (2.0 * mu2 - 1.0).clamp(-1.0, 1.0);

    // Fiedler sweep conductance h_0 using f[i] = x[i] / sqrt(deg[i]).
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| {
        let fa = x[a] * inv_sqrt_deg[a];
        let fb = x[b] * inv_sqrt_deg[b];
        fa.total_cmp(&fb)
    });
    let mut in_s = vec![false; m];
    let mut vol_s = 0usize;
    let total_vol: usize = deg.iter().sum();
    let mut cut = 0usize;
    let mut best_h = 1.0f64;
    for &u in &order[..(m - 1)] {
        in_s[u] = true;
        vol_s += deg[u];
        for &w in &cadj[u] {
            if in_s[w] {
                cut -= 1;
            } else {
                cut += 1;
            }
        }
        let denom = vol_s.min(total_vol - vol_s);
        if denom > 0 {
            let cond = cut as f64 / denom as f64;
            if cond < best_h {
                best_h = cond;
            }
        }
    }

    GraphSpectrum {
        active_vertices: m,
        edges: seen.len(),
        max_degree,
        connected_components: 1,
        lambda2_norm: lambda2,
        cheeger_h0: best_h,
    }
}

/// Extract 1-skeleton edges from a 3-uniform triangle list.
fn one_skeleton_edges(triangles: &[[usize; 3]]) -> Vec<(usize, usize)> {
    let mut out = Vec::with_capacity(triangles.len() * 3);
    for &[a, b, c] in triangles {
        out.push((a, b));
        out.push((a, c));
        out.push((b, c));
    }
    out
}

/// Exact Garland vertex-link audit across every active vertex v in a 2-complex.
#[derive(Clone, Debug)]
pub struct LinkAudit {
    pub active_vertices: usize,
    pub nontrivial_link_vertices: usize, // |V(Lk(v))| >= 4
    pub trivial_small_links: usize,      // |V(Lk(v))| <= 3 (single edge or 2-edge path)
    pub max_link_degree: usize,
    pub vertices_with_deg_le2: usize,
    pub garland_hdx_passes: usize, // non-trivial links (|V(Lk(v))| >= 4) with lambda2(Lk(v)) < 0.5
    pub min_link_lambda2: f64,     // minimum lambda2 over non-trivial links
    pub mean_link_lambda2: f64,    // mean lambda2 over non-trivial links
}

fn audit_vertex_links(f0: usize, triangles: &[[usize; 3]]) -> LinkAudit {
    let mut link_edges: Vec<Vec<(usize, usize)>> = vec![Vec::new(); f0];
    for &[a, b, c] in triangles {
        link_edges[a].push((b, c));
        link_edges[b].push((a, c));
        link_edges[c].push((a, b));
    }
    let mut active_vertices = 0usize;
    let mut nontrivial_link_vertices = 0usize;
    let mut trivial_small_links = 0usize;
    let mut max_link_degree = 0usize;
    let mut vertices_with_deg_le2 = 0usize;
    let mut garland_hdx_passes = 0usize;
    let mut min_l2 = f64::INFINITY;
    let mut sum_l2 = 0.0f64;

    for edges in &link_edges {
        if edges.is_empty() {
            continue;
        }
        active_vertices += 1;
        // Build compact vertex map for Lk(v)
        let mut map: HashMap<usize, usize> = HashMap::new();
        let mut comp_edges = Vec::with_capacity(edges.len());
        for &(u, w) in edges {
            let len_u = map.len();
            let iu = *map.entry(u).or_insert(len_u);
            let len_w = map.len();
            let iw = *map.entry(w).or_insert(len_w);
            comp_edges.push((iu, iw));
        }
        let spec = compute_graph_spectrum(map.len(), &comp_edges, 80);
        if spec.max_degree > max_link_degree {
            max_link_degree = spec.max_degree;
        }
        if spec.max_degree <= 2 {
            vertices_with_deg_le2 += 1;
        }
        if map.len() >= 4 {
            nontrivial_link_vertices += 1;
            if spec.lambda2_norm < 0.5 {
                garland_hdx_passes += 1;
            }
            if spec.lambda2_norm < min_l2 {
                min_l2 = spec.lambda2_norm;
            }
            sum_l2 += spec.lambda2_norm;
        } else {
            trivial_small_links += 1;
        }
    }

    LinkAudit {
        active_vertices,
        nontrivial_link_vertices,
        trivial_small_links,
        max_link_degree,
        vertices_with_deg_le2,
        garland_hdx_passes,
        min_link_lambda2: if nontrivial_link_vertices > 0 { min_l2 } else { 1.0 },
        mean_link_lambda2: if nontrivial_link_vertices > 0 {
            sum_l2 / nontrivial_link_vertices as f64
        } else {
            1.0
        },
    }
}

/// Planted 2-cluster non-expander positive control: split vertices into two balanced halves
/// [0..half) and [half..f0); place 95% of triangles strictly inside one cluster and 5% across.
pub fn generate_planted_2cluster_complex(
    f0: usize,
    f2: usize,
    intra_num: u64,
    intra_den: u64,
    rng: &mut SplitMix64,
) -> Vec<[usize; 3]> {
    let half = f0 / 2;
    let mut seen: HashSet<[usize; 3]> = HashSet::with_capacity(f2 * 2);
    let mut tris = Vec::with_capacity(f2);
    while tris.len() < f2 {
        let is_intra = rng.gen_range(intra_den) < intra_num;
        let (a, b, c) = if is_intra {
            let c0 = (rng.next_u64() & 1) == 0;
            let (lo, hi) = if c0 { (0, half) } else { (half, f0) };
            let span = hi - lo;
            (
                lo + rng.gen_usize(span),
                lo + rng.gen_usize(span),
                lo + rng.gen_usize(span),
            )
        } else {
            (
                rng.gen_usize(half),
                half + rng.gen_usize(f0 - half),
                rng.gen_usize(f0),
            )
        };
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

/// Find an auxiliary evaluation point R on E(F_p) avoiding all factor-base/target x-coordinates
/// and avoiding all chord lines of `data.relations`.
fn find_safe_miller_eval_point(data: &SemaevComplexData) -> WPoint {
    let curve = data.curve;
    let mut forbidden_x: HashSet<u64> = HashSet::with_capacity(data.points.len());
    for &pt in &data.points {
        if let WPoint::Aff(x, _) = pt {
            forbidden_x.insert(x);
        }
    }
    for x in (1..curve.p).rev() {
        if forbidden_x.contains(&x) {
            continue;
        }
        let x2 = mul_mod(x, x, curve.p);
        let rhs = add_mod(
            add_mod(mul_mod(x2, x, curve.p), mul_mod(curve.a, x, curve.p), curve.p),
            curve.b,
            curve.p,
        );
        if let Some(y) = sqrt_mod(rhs, curve.p) {
            if y == 0 {
                continue;
            }
            let r = WPoint::Aff(x, y);
            let mut ok = true;
            for rel in &data.relations {
                let p0 = signed_pt(&curve, data.points[rel.verts[0]], rel.signs[0]);
                let p1 = signed_pt(&curve, data.points[rel.verts[1]], rel.signs[1]);
                if curve.miller_line(p0, p1, r) == 0 {
                    ok = false;
                    break;
                }
            }
            if ok {
                return r;
            }
        }
    }
    panic!("no safe Miller evaluation point found");
}

#[inline]
fn signed_pt(curve: &WeierstrassCurve, pt: WPoint, sgn: i8) -> WPoint {
    if sgn > 0 { pt } else { curve.neg(pt) }
}

/// Compute exact discrete logs k_u (mod N) of every point in `points` via O(N) table walk of [m]G.
fn exact_discrete_logs(curve: &WeierstrassCurve, g: WPoint, points: &[WPoint]) -> Vec<u64> {
    let mut wanted: HashMap<WPoint, usize> = HashMap::with_capacity(points.len());
    for (i, &pt) in points.iter().enumerate() {
        wanted.insert(pt, i);
    }
    let mut logs = vec![0u64; points.len()];
    let mut found = 0usize;
    let mut cur = WPoint::Inf;
    for m in 0..curve.n {
        if let Some(&idx) = wanted.get(&cur) {
            logs[idx] = m;
            found += 1;
            if found == points.len() {
                break;
            }
        }
        cur = curve.add(cur, g);
    }
    assert_eq!(found, points.len(), "failed to find all discrete logs on E(F_p)");
    logs
}

#[derive(Clone, Debug)]
pub struct Panel3CurveResult {
    pub label: String,
    pub bits: u32,
    pub p: u64,
    pub n_prime: u64,
    pub ec_link_audit: LinkAudit,
    pub null_mean_max_link_deg: f64,
    pub ec_skel_lambda2: f64,
    pub ec_skel_cheeger_h0: f64,
    pub null_mean_skel_lambda2: f64,
    pub null_std_skel_lambda2: f64,
    pub skel_lambda2_z: f64,
    pub null_mean_skel_cheeger_h0: f64,
    pub null_std_skel_cheeger_h0: f64,
    pub skel_cheeger_z: f64,
    pub planted_2cluster_lambda2: f64,
    pub planted_2cluster_cheeger_h0: f64,
    pub planted_2cluster_flagged: bool,
    pub miller_relations_checked: usize,
    pub miller_collinear_exact: usize,
    pub dlog_cocycle_exact: usize,
    pub coboundary_rank_checked: bool,
    pub unweighted_d1_rank_fp: usize,
    pub miller_weighted_d1_rank_fp: usize,
    pub null_mean_weighted_d1_rank_fp: f64,
    pub miller_rank_gap: isize,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub total_ec_active_vertices: usize,
    pub total_ec_deg_le2_vertices: usize,
    pub max_ec_link_degree: usize,
    pub garland_hdx_pass_count: usize,
    pub planted_2cluster_flagged: usize,
    pub total_miller_relations: usize,
    pub total_miller_collinear_exact: usize,
    pub total_dlog_cocycle_exact: usize,
    pub max_abs_z_skel_lambda2: f64,
    pub max_abs_z_skel_cheeger: f64,
    pub max_abs_miller_rank_gap: usize,
    pub falsifier_triggered: bool,
    pub curves: Vec<Panel3CurveResult>,
}

pub fn run_panel3(
    complexes: &[SemaevComplexData],
    seed: u64,
    null_replicates: usize,
    power_iters: usize,
) -> Panel3Report {
    let mut curves = Vec::with_capacity(complexes.len());

    for (idx, (spec, data)) in EC_CURVES.iter().zip(complexes.iter()).enumerate() {
        let c_seed = seed.wrapping_add((idx as u64 + 1) * 104729);
        let f0 = data.points.len();
        let tris: Vec<[usize; 3]> = data.relations.iter().map(|r| r.verts).collect();

        // 1. Exact vertex-link audit Lk(v) for E(F_p).
        let ec_link_audit = audit_vertex_links(f0, &tris);

        // 2. Exact 1-skeleton spectrum for E(F_p).
        let ec_skel = compute_graph_spectrum(f0, &one_skeleton_edges(&tris), power_iters);

        // 3. Matched random 3-uniform hypergraph null (16 replicates).
        let mut rng = SplitMix64::new(c_seed ^ 0xdead_beef);
        let mut null_l2s = Vec::with_capacity(null_replicates);
        let mut null_hs = Vec::with_capacity(null_replicates);
        let mut null_max_degs = Vec::with_capacity(null_replicates);
        for _ in 0..null_replicates {
            let r_tris = generate_random_3hypergraph(f0, tris.len(), &mut rng);
            let r_link = audit_vertex_links(f0, &r_tris);
            let r_skel = compute_graph_spectrum(f0, &one_skeleton_edges(&r_tris), power_iters);
            null_max_degs.push(r_link.max_link_degree as f64);
            null_l2s.push(r_skel.lambda2_norm);
            null_hs.push(r_skel.cheeger_h0);
        }
        let null_mean_max_link_deg =
            null_max_degs.iter().sum::<f64>() / null_replicates as f64;
        let null_mean_l2 = null_l2s.iter().sum::<f64>() / null_replicates as f64;
        let null_std_l2 = (null_l2s
            .iter()
            .map(|&x| (x - null_mean_l2).powi(2))
            .sum::<f64>()
            / null_replicates as f64)
            .sqrt()
            .max(1e-9);
        let skel_lambda2_z = (ec_skel.lambda2_norm - null_mean_l2) / null_std_l2;

        let null_mean_h = null_hs.iter().sum::<f64>() / null_replicates as f64;
        let null_std_h = (null_hs
            .iter()
            .map(|&x| (x - null_mean_h).powi(2))
            .sum::<f64>()
            / null_replicates as f64)
            .sqrt()
            .max(1e-9);
        let skel_cheeger_z = (ec_skel.cheeger_h0 - null_mean_h) / null_std_h;

        // 4. Planted 2-cluster non-expander positive control (95% intra-cluster triangles).
        let p2c_tris = generate_planted_2cluster_complex(f0, tris.len(), 95, 100, &mut rng);
        let p2c_skel = compute_graph_spectrum(f0, &one_skeleton_edges(&p2c_tris), power_iters);
        let planted_2cluster_flagged =
            p2c_skel.lambda2_norm > 0.90 && p2c_skel.cheeger_h0 < 0.15;

        // 5. Exact Miller chord-line 1-cochain collinearity + discrete-log 1-cocycle delta^1(delta^0 k) == 0.
        let r_eval = find_safe_miller_eval_point(data);
        let dlogs = exact_discrete_logs(&data.curve, data.generator, &data.points);
        let mut miller_collinear_exact = 0usize;
        let mut dlog_cocycle_exact = 0usize;

        for rel in &data.relations {
            let p0 = signed_pt(&data.curve, data.points[rel.verts[0]], rel.signs[0]);
            let p1 = signed_pt(&data.curve, data.points[rel.verts[1]], rel.signs[1]);
            let p2 = signed_pt(&data.curve, data.points[rel.verts[2]], rel.signs[2]);
            let l01 = data.curve.miller_line(p0, p1, r_eval);
            let l12 = data.curve.miller_line(p1, p2, r_eval);
            let l20 = data.curve.miller_line(p2, p0, r_eval);
            if l01 != 0 && l01 == l12 && l12 == l20 {
                miller_collinear_exact += 1;
            }
            // Exact discrete-log 1-cocycle omega(u, v) = k_u - k_v mod N:
            // (delta^1 omega)(i, j, k) = omega(i, j) + omega(j, k) - omega(i, k) == 0 mod N.
            let n = spec.n_prime;
            let k0 = dlogs[rel.verts[0]];
            let k1 = dlogs[rel.verts[1]];
            let k2 = dlogs[rel.verts[2]];
            let w01 = sub_mod(k0, k1, n);
            let w12 = sub_mod(k1, k2, n);
            let w02 = sub_mod(k0, k2, n);
            let cob = sub_mod(add_mod(w01, w12, n), w02, n);
            if cob == 0 {
                dlog_cocycle_exact += 1;
            }
        }

        // 6. Exact 2-coboundary operator delta^1: C^1(K, F_p) -> C^2(K, F_p) and Miller-weighted delta^1_M
        // on 12b and 14b, compared against 16 random F_p^*-weighted coboundary nulls.
        let (
            coboundary_rank_checked,
            unweighted_d1_rank_fp,
            miller_weighted_d1_rank_fp,
            null_mean_weighted_d1_rank_fp,
            miller_rank_gap,
        ) = if spec.exact_la_e2e {
            let mut edge_map: HashMap<(usize, usize), usize> =
                HashMap::with_capacity(3 * data.relations.len());
            let mut get_edge = |u: usize, v: usize| -> usize {
                let key = if u < v { (u, v) } else { (v, u) };
                let next_id = edge_map.len();
                *edge_map.entry(key).or_insert(next_id)
            };
            let mut unw_rows = Vec::with_capacity(data.relations.len());
            let mut mil_rows = Vec::with_capacity(data.relations.len());
            let mut tri_edge_ids = Vec::with_capacity(data.relations.len());
            for rel in &data.relations {
                let [v0, v1, v2] = rel.verts;
                let e01 = get_edge(v0, v1);
                let e12 = get_edge(v1, v2);
                let e02 = get_edge(v0, v2);
                tri_edge_ids.push([e01, e12, e02]);
                let mut urow = vec![(e01, 1u64), (e12, 1u64), (e02, spec.p - 1)];
                urow.sort_by_key(|&(c, _)| c);
                unw_rows.push(urow);

                let p0 = signed_pt(&data.curve, data.points[v0], rel.signs[0]);
                let p1 = signed_pt(&data.curve, data.points[v1], rel.signs[1]);
                let p2 = signed_pt(&data.curve, data.points[v2], rel.signs[2]);
                let g01 = data.curve.miller_ratio(p0, p1, r_eval);
                let g12 = data.curve.miller_ratio(p1, p2, r_eval);
                let g02 = data.curve.miller_ratio(p0, p2, r_eval);
                let mut mrow = vec![
                    (e01, g01),
                    (e12, g12),
                    (e02, sub_mod(0, g02, spec.p)),
                ];
                mrow.sort_by_key(|&(c, _)| c);
                mil_rows.push(mrow);
            }
            let r_unw = sparse_rank_mod(&unw_rows, spec.p);
            let r_mil = sparse_rank_mod(&mil_rows, spec.p);

            let mut null_ranks = Vec::with_capacity(null_replicates);
            for _ in 0..null_replicates {
                let mut r_rows = Vec::with_capacity(tri_edge_ids.len());
                for &[e01, e12, e02] in &tri_edge_ids {
                    let w0 = 1 + rng.gen_range(spec.p - 1);
                    let w1 = 1 + rng.gen_range(spec.p - 1);
                    let w2 = 1 + rng.gen_range(spec.p - 1);
                    let mut row = vec![(e01, w0), (e12, w1), (e02, w2)];
                    row.sort_by_key(|&(c, _)| c);
                    r_rows.push(row);
                }
                null_ranks.push(sparse_rank_mod(&r_rows, spec.p) as f64);
            }
            let mean_null_r = null_ranks.iter().sum::<f64>() / null_replicates as f64;
            let gap = r_mil as isize - mean_null_r.round() as isize;
            (true, r_unw, r_mil, mean_null_r, gap)
        } else {
            (false, 0, 0, 0.0, 0)
        };

        curves.push(Panel3CurveResult {
            label: spec.label.to_string(),
            bits: spec.bits,
            p: spec.p,
            n_prime: spec.n_prime,
            ec_link_audit,
            null_mean_max_link_deg,
            ec_skel_lambda2: ec_skel.lambda2_norm,
            ec_skel_cheeger_h0: ec_skel.cheeger_h0,
            null_mean_skel_lambda2: null_mean_l2,
            null_std_skel_lambda2: null_std_l2,
            skel_lambda2_z,
            null_mean_skel_cheeger_h0: null_mean_h,
            null_std_skel_cheeger_h0: null_std_h,
            skel_cheeger_z,
            planted_2cluster_lambda2: p2c_skel.lambda2_norm,
            planted_2cluster_cheeger_h0: p2c_skel.cheeger_h0,
            planted_2cluster_flagged,
            miller_relations_checked: data.relations.len(),
            miller_collinear_exact,
            dlog_cocycle_exact,
            coboundary_rank_checked,
            unweighted_d1_rank_fp,
            miller_weighted_d1_rank_fp,
            null_mean_weighted_d1_rank_fp,
            miller_rank_gap,
        });
    }

    let total_ec_active_vertices: usize = curves.iter().map(|c| c.ec_link_audit.active_vertices).sum();
    let total_ec_deg_le2_vertices: usize = curves
        .iter()
        .map(|c| c.ec_link_audit.vertices_with_deg_le2)
        .sum();
    let max_ec_link_degree = curves
        .iter()
        .map(|c| c.ec_link_audit.max_link_degree)
        .max()
        .unwrap_or(0);
    let garland_hdx_pass_count: usize = curves
        .iter()
        .map(|c| c.ec_link_audit.garland_hdx_passes)
        .sum();
    let planted_2cluster_flagged = curves.iter().filter(|c| c.planted_2cluster_flagged).count();
    let total_miller_relations: usize = curves.iter().map(|c| c.miller_relations_checked).sum();
    let total_miller_collinear_exact: usize = curves.iter().map(|c| c.miller_collinear_exact).sum();
    let total_dlog_cocycle_exact: usize = curves.iter().map(|c| c.dlog_cocycle_exact).sum();
    let max_abs_z_skel_lambda2 = curves
        .iter()
        .map(|c| c.skel_lambda2_z.abs())
        .fold(0.0f64, f64::max);
    let max_abs_z_skel_cheeger = curves
        .iter()
        .map(|c| c.skel_cheeger_z.abs())
        .fold(0.0f64, f64::max);
    let max_abs_miller_rank_gap = curves
        .iter()
        .filter(|c| c.coboundary_rank_checked)
        .map(|c| c.miller_rank_gap.unsigned_abs())
        .max()
        .unwrap_or(0);

    let l2_z_ge3 = curves.iter().filter(|c| c.skel_lambda2_z.abs() >= 3.0).count();
    let h0_z_ge3 = curves.iter().filter(|c| c.skel_cheeger_z.abs() >= 3.0).count();
    let falsifier_triggered =
        garland_hdx_pass_count > 0 || l2_z_ge3 >= 3 || h0_z_ge3 >= 3 || max_abs_miller_rank_gap > 2;

    Panel3Report {
        total_ec_active_vertices,
        total_ec_deg_le2_vertices,
        max_ec_link_degree,
        garland_hdx_pass_count,
        planted_2cluster_flagged,
        total_miller_relations,
        total_miller_collinear_exact,
        total_dlog_cocycle_exact,
        max_abs_z_skel_lambda2,
        max_abs_z_skel_cheeger,
        max_abs_miller_rank_gap,
        falsifier_triggered,
        curves,
    }
}
