//! Panel 2: Smooth Good-Reduction `E(F_p)` Berkovich Collapse (`v_p(Delta)=0`,
//! `v_p(j)>=0`, trivial 1-vertex dual graph `|Jac({v_0})|=1`) and Synthetic
//! Factor-Base Chip-Firing / Relation-Graph `Jac(G_B)` Audit (`|B| in {16, 32, 64}`).

use std::collections::{HashSet, VecDeque};

use crate::ecc::{generate_prime_order_curve, mod_add, mod_inv, mod_mul, mod_sub, CurveFp, PointFp, SplitMix64, tonelli_shanks};
use crate::panel1_chipfiring::{bareiss_jordan_solve, MultiGraph};

const RANK_MOD: u64 = (1u64 << 61) - 1; // Mersenne prime 2^61 - 1

/// Compute exact rank of a vertex-edge incidence matrix over Q (exact via mod 2^61-1
/// because every oriented graph incidence matrix is totally unimodular!).
fn incidence_rank(num_v: usize, edges: &[(usize, usize)]) -> usize {
    let m = edges.len();
    if m == 0 || num_v == 0 {
        return 0;
    }
    let mut mat = vec![vec![0u64; m]; num_v];
    for (col, &(u, v)) in edges.iter().enumerate() {
        mat[u][col] = 1;
        mat[v][col] = RANK_MOD - 1;
    }
    let mut rank = 0usize;
    for col in 0..m {
        let mut piv = None;
        for row in rank..num_v {
            if mat[row][col] != 0 {
                piv = Some(row);
                break;
            }
        }
        let Some(p_row) = piv else { continue };
        mat.swap(rank, p_row);
        let inv = mod_inv(mat[rank][col], RANK_MOD).unwrap();
        for c in col..m {
            mat[rank][c] = mod_mul(mat[rank][c], inv, RANK_MOD);
        }
        for r in (rank + 1)..num_v {
            let factor = mat[r][col];
            if factor != 0 {
                for c in col..m {
                    let sub = mod_mul(factor, mat[rank][c], RANK_MOD);
                    mat[r][c] = mod_sub(mat[r][c], sub, RANK_MOD);
                }
            }
        }
        rank += 1;
        if rank == num_v {
            break;
        }
    }
    rank
}

/// Partition vertices `0..n` into connected components.
fn connected_components(n: usize, edges: &[(usize, usize)]) -> Vec<Vec<usize>> {
    let mut adj = vec![Vec::new(); n];
    for &(u, v) in edges {
        adj[u].push(v);
        adj[v].push(u);
    }
    let mut vis = vec![false; n];
    let mut comps = Vec::new();
    for s in 0..n {
        if vis[s] {
            continue;
        }
        let mut q = VecDeque::new();
        q.push_back(s);
        vis[s] = true;
        let mut comp = Vec::new();
        while let Some(u) = q.pop_front() {
            comp.push(u);
            for &w in &adj[u] {
                if !vis[w] {
                    vis[w] = true;
                    q.push_back(w);
                }
            }
        }
        comp.sort_unstable();
        comps.push(comp);
    }
    comps
}

/// Symmetric Jacobi eigensolver for small dense symmetric matrices (n <= 64).
/// Returns `(eigenvalues, eigenvectors_as_columns)`.
fn jacobi_symmetric_eigen(mut a: Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a.len();
    let mut v = vec![vec![0.0f64; n]; n];
    for i in 0..n {
        v[i][i] = 1.0;
    }
    let max_sweeps = 40;
    for _ in 0..max_sweeps {
        let mut max_off = 0.0f64;
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p][q];
                if apq.abs() > max_off {
                    max_off = apq.abs();
                }
                if apq.abs() < 1e-12 {
                    continue;
                }
                let app = a[p][p];
                let aqq = a[q][q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                a[p][p] = app - t * apq;
                a[q][q] = aqq + t * apq;
                a[p][q] = 0.0;
                a[q][p] = 0.0;
                for r in 0..n {
                    if r != p && r != q {
                        let arp = a[r][p];
                        let arq = a[r][q];
                        a[r][p] = c * arp - s * arq;
                        a[p][r] = a[r][p];
                        a[r][q] = s * arp + c * arq;
                        a[q][r] = a[r][q];
                    }
                    let vrp = v[r][p];
                    let vrq = v[r][q];
                    v[r][p] = c * vrp - s * vrq;
                    v[r][q] = s * vrp + c * vrq;
                }
            }
        }
        if max_off < 1e-10 {
            break;
        }
    }
    let vals: Vec<f64> = (0..n).map(|i| a[i][i]).collect();
    (vals, v)
}

/// Invert a positive-definite `(m x m)` reduced Laplacian in `f64` to get diagonal
/// effective-resistance potentials `(L_0^{-1})_{ii}` and `log2(det(L_0))`.
fn reduced_laplacian_inv_diag_and_log2det(l0: &[Vec<f64>]) -> (Vec<f64>, f64) {
    let m = l0.len();
    if m == 0 {
        return (Vec::new(), 0.0);
    }
    let mut a = vec![vec![0.0f64; 2 * m]; m];
    for i in 0..m {
        for j in 0..m {
            a[i][j] = l0[i][j];
        }
        a[i][m + i] = 1.0;
    }
    let mut log2_det = 0.0f64;
    for k in 0..m {
        let mut piv = k;
        let mut best = a[k][k].abs();
        for r in (k + 1)..m {
            if a[r][k].abs() > best {
                best = a[r][k].abs();
                piv = r;
            }
        }
        if piv != k {
            a.swap(k, piv);
        }
        let diag = a[k][k];
        log2_det += diag.abs().log2();
        let inv_d = 1.0 / diag;
        for c in k..(2 * m) {
            a[k][c] *= inv_d;
        }
        for r in 0..m {
            if r == k {
                continue;
            }
            let f = a[r][k];
            if f.abs() > 1e-15 {
                for c in k..(2 * m) {
                    a[r][c] -= f * a[k][c];
                }
            }
        }
    }
    let diag_inv: Vec<f64> = (0..m).map(|i| a[i][m + i]).collect();
    (diag_inv, log2_det)
}

/// Equal-frequency quantile binning into `nbins` bins (0..nbins-1).
fn quantile_bins(vals: &[f64], nbins: usize) -> Vec<usize> {
    let n = vals.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| vals[i].total_cmp(&vals[j]).then(i.cmp(&j)));
    let mut bins = vec![0usize; n];
    for (rank, &idx) in order.iter().enumerate() {
        bins[idx] = (rank * nbins) / n;
    }
    bins
}

/// Empirical mutual information (in bits) between two discrete bin arrays.
fn mutual_info_bits(a: &[usize], b: &[usize], na: usize, nb: usize) -> f64 {
    let n = a.len() as f64;
    let mut joint = vec![0usize; na * nb];
    let mut pa = vec![0usize; na];
    let mut pb = vec![0usize; nb];
    for (&x, &y) in a.iter().zip(b.iter()) {
        joint[x * nb + y] += 1;
        pa[x] += 1;
        pb[y] += 1;
    }
    let mut mi = 0.0f64;
    for i in 0..na {
        for j in 0..nb {
            let c = joint[i * nb + j];
            if c > 0 {
                let pxy = (c as f64) / n;
                let px = (pa[i] as f64) / n;
                let py = (pb[j] as f64) / n;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    mi
}

/// Permutation-null Z-score for empirical MI between continuous feature `feat` and discrete logs `ks`.
fn mi_zscore(feat: &[f64], ks: &[u64], nbins: usize, n_perm: usize, rng: &mut SplitMix64) -> (f64, f64) {
    let fb = quantile_bins(feat, nbins);
    let kf: Vec<f64> = ks.iter().map(|&k| k as f64).collect();
    let kb = quantile_bins(&kf, nbins);
    let obs = mutual_info_bits(&fb, &kb, nbins, nbins);

    let mut perm = kb.clone();
    let mut nulls = Vec::with_capacity(n_perm);
    for _ in 0..n_perm {
        for i in (1..perm.len()).rev() {
            let j = rng.gen_range((i + 1) as u64) as usize;
            perm.swap(i, j);
        }
        nulls.push(mutual_info_bits(&fb, &perm, nbins, nbins));
    }
    let mean = nulls.iter().sum::<f64>() / (n_perm as f64);
    let var = nulls
        .iter()
        .map(|&v| (v - mean) * (v - mean))
        .sum::<f64>()
        / ((n_perm - 1).max(1) as f64);
    let sd = var.sqrt().max(1e-9);
    (obs, (obs - mean) / sd)
}

#[derive(Clone, Debug)]
pub struct GoodReductionCurveResult {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub vp_delta: u32,
    pub vp_j: i32,
    pub good_reduction: bool,
    pub dual_graph_vertices: usize,
    pub dual_graph_jac_order: usize,
}

#[derive(Clone, Debug)]
pub struct FactorBaseGraphAudit {
    pub curve_idx: usize,
    pub bits: u32,
    pub fb_size: usize,
    pub topology: String,
    pub num_edges: usize,
    pub components: usize,
    pub incidence_rank: usize,
    pub h1_rank: usize,
    pub expected_h1: usize,
    pub h1_exact_match: bool,
    pub jac_log2_order: f64,
    pub jac_exact_checked: bool,
    pub new_dlog_relations: usize,
    pub fiedler_mi_bits: f64,
    pub fiedler_mi_z: f64,
    pub potential_mi_bits: f64,
    pub potential_mi_z: f64,
    pub dhar_mi_bits: f64,
    pub dhar_mi_z: f64,
}

fn build_factor_base(curve: &CurveFp, size: usize) -> Vec<(u64, PointFp, u64)> {
    let (m, tbl) = curve.bsgs_table();
    let mut fb = Vec::with_capacity(size);
    for x in 1..curve.p {
        if let Some(y) = tonelli_shanks(curve.rhs(x), curve.p) {
            if y != 0 {
                let yc = y.min(curve.p - y);
                let pt = PointFp::Aff(x, yc);
                let k = curve.dlog_with_table(pt, m, &tbl);
                fb.push((x, pt, k));
                if fb.len() == size {
                    break;
                }
            }
        }
    }
    assert_eq!(fb.len(), size);
    fb
}

fn build_topology_edges(
    curve: &CurveFp,
    fb: &[(u64, PointFp, u64)],
    topology: &str,
    rng: &mut SplitMix64,
) -> (Vec<(usize, usize)>, bool) {
    let n = fb.len();
    let mut edge_set: HashSet<(usize, usize)> = HashSet::new();
    let add = |u: usize, v: usize, set: &mut HashSet<(usize, usize)>| {
        if u != v {
            let e = if u < v { (u, v) } else { (v, u) };
            set.insert(e);
        }
    };

    match topology {
        "x_chord" => {
            // 4-regular x-proximity chord graph (fb is sorted by ascending x)
            for i in 0..n {
                add(i, (i + 1) % n, &mut edge_set);
                add(i, (i + 2) % n, &mut edge_set);
            }
            let mut edges: Vec<(usize, usize)> = edge_set.into_iter().collect();
            edges.sort_unstable();
            (edges, false)
        }
        "shift_cayley" => {
            // +G shift nearest-x Cayley subgraph: connect i to 2 vertices in B minimizing |x(P_i + G) - x_j|
            for i in 0..n {
                let shifted = curve.add(fb[i].1, curve.gen);
                let target_x = match shifted {
                    PointFp::Inf => 0,
                    PointFp::Aff(sx, _) => sx,
                };
                let mut dists: Vec<(u64, usize)> = (0..n)
                    .filter(|&j| j != i)
                    .map(|j| (fb[j].0.abs_diff(target_x), j))
                    .collect();
                dists.sort_unstable();
                add(i, dists[0].1, &mut edge_set);
                add(i, dists[1].1, &mut edge_set);
            }
            let mut edges: Vec<(usize, usize)> = edge_set.into_iter().collect();
            edges.sort_unstable();
            (edges, false)
        }
        "rel_graph_under" | "rel_graph_over" => {
            let target_r = if topology == "rel_graph_under" {
                (3 * n) / 4
            } else {
                (3 * n) / 2
            };
            // Collect genuine verified E(F_p) difference relations P_u - P_v = c_e * G
            while edge_set.len() < target_r {
                let u = rng.gen_range(n as u64) as usize;
                let v = rng.gen_range(n as u64) as usize;
                if u == v {
                    continue;
                }
                let e = if u < v { (u, v) } else { (v, u) };
                if edge_set.contains(&e) {
                    continue;
                }
                // Verify exact E(F_p) group relation P_u - P_v == c_e * G
                let c_e = mod_sub(fb[e.0].2, fb[e.1].2, curve.order);
                let lhs = curve.sub(fb[e.0].1, fb[e.1].1);
                let rhs = curve.mul(curve.gen, c_e);
                assert_eq!(lhs, rhs, "collected relation edge must verify on E(F_p)");
                edge_set.insert(e);
            }
            let mut edges: Vec<(usize, usize)> = edge_set.into_iter().collect();
            edges.sort_unstable();
            (edges, true)
        }
        _ => panic!("unknown topology {topology}"),
    }
}

pub fn run_panel2(
    stream_curves: u64,
    stream_graph: u64,
    stream_perm: u64,
    bit_schedule: &[u32],
    fb_sizes: &[usize],
    mi_bins: usize,
    mi_perm_reps: usize,
) -> (Vec<GoodReductionCurveResult>, Vec<FactorBaseGraphAudit>) {
    let mut rng_c = SplitMix64::new(stream_curves);
    let mut rng_g = SplitMix64::new(stream_graph);
    let mut rng_p = SplitMix64::new(stream_perm);

    let mut curve_results = Vec::new();
    let mut graph_audits = Vec::new();
    let topologies = ["x_chord", "shift_cayley", "rel_graph_under", "rel_graph_over"];

    for (c_idx, &bits) in bit_schedule.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_c);
        let vp_d = curve.v_p_discriminant();
        let vp_j = curve.v_p_j_invariant();
        let disc_mod_p = curve.discriminant_mod_p();
        let good = disc_mod_p != 0 && vp_d == 0 && vp_j >= 0;
        assert!(good, "prime-order curve must have smooth good reduction");

        curve_results.push(GoodReductionCurveResult {
            curve_idx: c_idx,
            bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            order: curve.order,
            vp_delta: vp_d,
            vp_j,
            good_reduction: good,
            dual_graph_vertices: 1,
            dual_graph_jac_order: 1,
        });

        let max_b = *fb_sizes.iter().max().unwrap();
        let full_fb = build_factor_base(&curve, max_b);

        for &fb_size in fb_sizes {
            let fb = &full_fb[..fb_size];
            let ks: Vec<u64> = fb.iter().map(|t| t.2).collect();

            for &topo in &topologies {
                let (edges, is_rel_graph) = build_topology_edges(&curve, fb, topo, &mut rng_g);
                let num_e = edges.len();
                let comps = connected_components(fb_size, &edges);
                let num_c = comps.len();
                let inc_rank = incidence_rank(fb_size, &edges);
                let h1_rank = num_e - inc_rank;
                let expected_h1 = num_e + num_c - fb_size;
                let h1_ok = h1_rank == expected_h1;
                assert!(
                    h1_ok,
                    "homology rank mismatch on curve {c_idx} B={fb_size} {topo}: {h1_rank} != {expected_h1}"
                );

                // Compute componentwise Jac(G), Dhar q-reduced chip counts, Laplacian potentials & Fiedler vector
                let mut fiedler_feat = vec![0.0f64; fb_size];
                let mut potential_feat = vec![0.0f64; fb_size];
                let mut dhar_feat = vec![0.0f64; fb_size];
                let mut jac_log2_sum = 0.0f64;
                let mut exact_checked = true;

                // Build adjacency for elementary firing test
                let mut deg = vec![0usize; fb_size];
                let mut adj = vec![Vec::new(); fb_size];
                for &(u, v) in &edges {
                    deg[u] += 1;
                    deg[v] += 1;
                    adj[u].push(v);
                    adj[v].push(u);
                }

                for comp in &comps {
                    let cn = comp.len();
                    if cn <= 1 {
                        continue;
                    }
                    let mut local_idx = vec![usize::MAX; fb_size];
                    for (li, &v) in comp.iter().enumerate() {
                        local_idx[v] = li;
                    }
                    let mut mg = MultiGraph::new("comp", "fb", cn);
                    let mut lap_f64 = vec![vec![0.0f64; cn]; cn];
                    for &(u, v) in &edges {
                        let lu = local_idx[u];
                        let lv = local_idx[v];
                        if lu != usize::MAX && lv != usize::MAX {
                            mg.add_edge(lu, lv, 1);
                            lap_f64[lu][lv] -= 1.0;
                            lap_f64[lv][lu] -= 1.0;
                            lap_f64[lu][lu] += 1.0;
                            lap_f64[lv][lv] += 1.0;
                        }
                    }

                    // Exact Bareiss det(L_0) on components of size <= 32, f64 log-det on > 32
                    let l0_f64: Vec<Vec<f64>> = (0..(cn - 1))
                        .map(|i| lap_f64[i][..(cn - 1)].to_vec())
                        .collect();
                    let (diag_inv, log2_det_f64) = reduced_laplacian_inv_diag_and_log2det(&l0_f64);
                    if cn <= 32 {
                        let l0_big = mg.reduced_laplacian();
                        let (kap, _, _) = bareiss_jordan_solve(&l0_big, &[]);
                        let exact_l2 = kap.log2_abs();
                        assert!(
                            (exact_l2 - log2_det_f64).abs() < 1e-4,
                            "f64 log2 det mismatch vs exact Bareiss: {exact_l2} vs {log2_det_f64}"
                        );
                        jac_log2_sum += exact_l2;
                    } else {
                        exact_checked = false;
                        jac_log2_sum += log2_det_f64;
                    }

                    for i in 0..(cn - 1) {
                        potential_feat[comp[i]] = diag_inv[i];
                    }
                    potential_feat[comp[cn - 1]] = 0.0;

                    // Dhar q-reduced chip sum for canonical divisor (v) - (q)
                    let q = cn - 1;
                    for li in 0..q {
                        let mut d = vec![0i64; cn];
                        d[li] = 2; // test non-trivial degree-2 effective shift reduced mod L(G)
                        d[q] = -2;
                        let red = mg.dhar_reduce_q(d);
                        let chip_sum: i64 = red[..q].iter().sum();
                        dhar_feat[comp[li]] = chip_sum as f64;
                    }

                    // Fiedler eigenvector (2nd smallest eigenvalue of component Laplacian)
                    let (evals, evecs) = jacobi_symmetric_eigen(lap_f64);
                    let mut idx_sort: Vec<usize> = (0..cn).collect();
                    idx_sort.sort_by(|&a, &b| evals[a].total_cmp(&evals[b]));
                    let fiedler_col = idx_sort[1];
                    for li in 0..cn {
                        fiedler_feat[comp[li]] = evecs[li][fiedler_col];
                    }
                }

                // Test whether ANY elementary chip-firing vector L(G) e_v yields a new E(F_p)
                // discrete-log relation not already in the edge incidence span.
                // Note: for rel_graph, every row of L(G) = B * B^T is strictly in RowSpace(B^T),
                // so rank([B^T; L(G)]) == rank(B^T) == |V| - c unconditionally (0 new relations!).
                // For non-rel graphs (x_chord, shift_cayley), check whether any vertex firing vector
                // satisfies sum_u (L e_v)_u * k_u == 0 (mod N) (homogeneous relation in E(F_p)).
                let mut new_rels = 0usize;
                if is_rel_graph {
                    // Explicitly check rank of stacked matrix [B^T; L(G)] == inc_rank
                    let mut stacked = vec![vec![0u64; fb_size]; num_e + fb_size];
                    for (r, &(u, v)) in edges.iter().enumerate() {
                        stacked[r][u] = 1;
                        stacked[r][v] = RANK_MOD - 1;
                    }
                    for v in 0..fb_size {
                        stacked[num_e + v][v] = (deg[v] as u64) % RANK_MOD;
                        for &u in &adj[v] {
                            stacked[num_e + v][u] =
                                mod_sub(stacked[num_e + v][u], 1, RANK_MOD);
                        }
                    }
                    // Compute rank of stacked (num_e + fb_size) x fb_size
                    let mut rk = 0usize;
                    let nrows = stacked.len();
                    for col in 0..fb_size {
                        let mut piv = None;
                        for r in rk..nrows {
                            if stacked[r][col] != 0 {
                                piv = Some(r);
                                break;
                            }
                        }
                        let Some(pr) = piv else { continue };
                        stacked.swap(rk, pr);
                        let inv = mod_inv(stacked[rk][col], RANK_MOD).unwrap();
                        for c in col..fb_size {
                            stacked[rk][c] = mod_mul(stacked[rk][c], inv, RANK_MOD);
                        }
                        for r in (rk + 1)..nrows {
                            let f = stacked[r][col];
                            if f != 0 {
                                for c in col..fb_size {
                                    let s = mod_mul(f, stacked[rk][c], RANK_MOD);
                                    stacked[r][c] = mod_sub(stacked[r][c], s, RANK_MOD);
                                }
                            }
                        }
                        rk += 1;
                    }
                    new_rels = rk - inc_rank;
                    assert_eq!(new_rels, 0, "Laplacian rows must lie in incidence row space");
                } else {
                    for v in 0..fb_size {
                        if deg[v] == 0 {
                            continue;
                        }
                        let mut acc = mod_mul(deg[v] as u64, ks[v], curve.order);
                        for &u in &adj[v] {
                            acc = mod_sub(acc, ks[u], curve.order);
                        }
                        if acc == 0 {
                            new_rels += 1;
                        }
                    }
                }

                let (f_mi, f_z) = mi_zscore(&fiedler_feat, &ks, mi_bins, mi_perm_reps, &mut rng_p);
                let (p_mi, p_z) = mi_zscore(&potential_feat, &ks, mi_bins, mi_perm_reps, &mut rng_p);
                let (d_mi, d_z) = mi_zscore(&dhar_feat, &ks, mi_bins, mi_perm_reps, &mut rng_p);

                graph_audits.push(FactorBaseGraphAudit {
                    curve_idx: c_idx,
                    bits,
                    fb_size,
                    topology: topo.to_string(),
                    num_edges: num_e,
                    components: num_c,
                    incidence_rank: inc_rank,
                    h1_rank,
                    expected_h1,
                    h1_exact_match: h1_ok,
                    jac_log2_order: jac_log2_sum,
                    jac_exact_checked: exact_checked,
                    new_dlog_relations: new_rels,
                    fiedler_mi_bits: f_mi,
                    fiedler_mi_z: f_z,
                    potential_mi_bits: p_mi,
                    potential_mi_z: p_z,
                    dhar_mi_bits: d_mi,
                    dhar_mi_z: d_z,
                });
            }
        }
    }

    // Sanity check unused import silence if mod_add wasn't needed
    let _ = mod_add(0, 0, RANK_MOD);

    (curve_results, graph_audits)
}
