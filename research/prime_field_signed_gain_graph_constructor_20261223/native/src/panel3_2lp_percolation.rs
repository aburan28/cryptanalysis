use std::collections::VecDeque;
use std::time::Instant;

use crate::{
    AffinePoint, CurveFp, HomogeneousEliminator, OpCounter, SplitMix64, cyclefree_pollard_rho,
    mod_add, mod_mul, mod_neg, mod_sub,
};

#[derive(Clone, Copy, Debug)]
pub struct Panel3RungSpec {
    pub bits: u32,
    pub p: u64,
    pub fb_b: usize,
    pub lp_l: usize,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub gx: u64,
    pub gy: u64,
}

pub const PANEL3_RUNGS: [Panel3RungSpec; 4] = [
    Panel3RungSpec { bits: 16, p: 65557,   fb_b: 9,  lp_l: 84,  a: 1, b: 4,  r: 65537,   gx: 3, gy: 16246 },
    Panel3RungSpec { bits: 18, p: 262501,  fb_b: 12, lp_l: 147, a: 1, b: 74, r: 263167,  gx: 1, gy: 2510 },
    Panel3RungSpec { bits: 20, p: 1048681, fb_b: 16, lp_l: 256, a: 1, b: 24, r: 1046657, gx: 1, gy: 85298 },
    Panel3RungSpec { bits: 22, p: 4195441, fb_b: 21, lp_l: 446, a: 1, b: 4,  r: 4195307, gx: 1, gy: 832100 },
];

#[derive(Clone, Copy)]
struct ThreeFbEntry {
    x: u64,
    y: u64,
    idx: [u8; 3],
    sgn: [i8; 3],
}

struct ThreeFbTable {
    mask: usize,
    head: Vec<u32>,
    entries: Vec<(ThreeFbEntry, u32)>,
}

impl ThreeFbTable {
    fn build(curve: &CurveFp, fb: &[AffinePoint], ops: &mut OpCounter) -> Self {
        let nb = fb.len();
        let mut triples = Vec::new();
        // First build all pairs B_i ± B_j
        let mut pair_lhs = Vec::new();
        let mut pair_rhs = Vec::new();
        let mut pair_meta = Vec::new();
        for i in 0..nb {
            for j in i..nb {
                pair_lhs.push(fb[i]);
                pair_rhs.push(fb[j]);
                pair_meta.push((i as u8, j as u8, 1i8));
                if i != j {
                    pair_lhs.push(fb[i]);
                    pair_rhs.push(curve.neg(fb[j]));
                    pair_meta.push((i as u8, j as u8, -1i8));
                }
            }
        }
        let pair_pts = curve.batch_add(&pair_lhs, &pair_rhs, ops);

        let mut tri_lhs = Vec::new();
        let mut tri_rhs = Vec::new();
        for (p_pt, (i, j, s2)) in pair_pts.into_iter().zip(pair_meta) {
            for (k_usize, &fb_k) in fb.iter().enumerate().skip(j as usize) {
                let k = k_usize as u8;
                tri_lhs.push(p_pt);
                tri_rhs.push(fb_k);
                triples.push(([i, j, k], [1i8, s2, 1i8]));
                if !(s2 == 1 && j == k && i == j) {
                    tri_lhs.push(p_pt);
                    tri_rhs.push(curve.neg(fb_k));
                    triples.push(([i, j, k], [1i8, s2, -1i8]));
                }
            }
        }
        let tri_pts = curve.batch_add(&tri_lhs, &tri_rhs, ops);

        let cap = (tri_pts.len() * 2 + 16).next_power_of_two();
        let mask = cap - 1;
        let mut head = vec![u32::MAX; cap];
        let mut entries = Vec::with_capacity(tri_pts.len());
        for (pt, (idx, sgn)) in tri_pts.into_iter().zip(triples) {
            if let AffinePoint::Finite(x, y) = pt {
                let b = (x.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize) & mask;
                let pos = entries.len() as u32;
                entries.push((ThreeFbEntry { x, y, idx, sgn }, head[b]));
                head[b] = pos;
                ops.table_ops += 1;
            }
        }
        Self { mask, head, entries }
    }

    #[inline]
    fn find_first(&self, x: u64, y: u64, ops: &mut OpCounter) -> Option<([u8; 3], [i8; 3])> {
        let b = (x.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize) & self.mask;
        ops.table_ops += 1;
        let mut cur = self.head[b];
        const MAX_BUCKET: usize = 256;
        for _ in 0..MAX_BUCKET {
            if cur == u32::MAX {
                break;
            }
            let (ent, next) = self.entries[cur as usize];
            ops.table_ops += 1;
            if ent.x == x {
                if ent.y == y {
                    return Some((ent.idx, ent.sgn));
                } else {
                    return Some((ent.idx, [-ent.sgn[0], -ent.sgn[1], -ent.sgn[2]]));
                }
            }
            cur = next;
        }
        None
    }
}

fn enumerate_fb_and_lp(
    curve: &CurveFp,
    fb_b: usize,
    lp_l: usize,
    ops: &mut OpCounter,
) -> (Vec<AffinePoint>, Vec<AffinePoint>) {
    let mut fb = Vec::with_capacity(fb_b);
    let mut lp = Vec::with_capacity(lp_l);
    let max_scan = (fb_b + lp_l) * 8 + 64;
    for x in (1u64..).take(max_scan) {
        if x >= curve.p || (fb.len() == fb_b && lp.len() == lp_l) {
            break;
        }
        if let Some(pt) = curve.lift_x(x, ops) {
            if fb.len() < fb_b {
                fb.push(pt);
            } else {
                lp.push(pt);
            }
        }
    }
    assert_eq!(fb.len(), fb_b);
    assert_eq!(lp.len(), lp_l);
    (fb, lp)
}

#[derive(Clone, Copy, Debug)]
struct SignedMultiEdge {
    u: usize,
    v: usize,
    sign: i8,
}

#[derive(Clone, Copy, Debug, Default)]
struct GraphPercolationStats {
    core_vertices: usize,
    cycle_rank: usize,
    unbalanced_cycles: usize,
    short_cycles_c3_c4: usize,
}

fn analyze_signed_multigraph(num_v: usize, edges: &[SignedMultiEdge]) -> GraphPercolationStats {
    // 1. Spanning forest on whole multigraph: exact cycle rank & balanced (+1) vs unbalanced (-1) fundamental cycles
    let mut adj: Vec<Vec<(usize, i8, usize)>> = vec![Vec::new(); num_v];
    let mut deg = vec![0usize; num_v];
    for (eidx, e) in edges.iter().enumerate() {
        // R_u + sign * R_v = ... => multiplier along edge is `-sign`
        let mult = -e.sign;
        adj[e.u].push((e.v, mult, eidx));
        adj[e.v].push((e.u, mult, eidx));
        deg[e.u] += 1;
        deg[e.v] += 1;
    }

    let mut visited = vec![false; num_v];
    let mut tree_sign = vec![0i8; num_v];
    let mut in_tree = vec![false; edges.len()];
    for root in 0..num_v {
        if visited[root] {
            continue;
        }
        visited[root] = true;
        tree_sign[root] = 1;
        let mut q = VecDeque::new();
        q.push_back(root);
        while let Some(u) = q.pop_front() {
            for &(v, mult, eidx) in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    in_tree[eidx] = true;
                    tree_sign[v] = mult * tree_sign[u];
                    q.push_back(v);
                }
            }
        }
    }

    let mut balanced_cycles = 0usize;
    let mut unbalanced_cycles = 0usize;
    for (eidx, e) in edges.iter().enumerate() {
        if in_tree[eidx] {
            continue;
        }
        let mult = -e.sign;
        // Closed walk multiplier: tree_sign[u] * mult * tree_sign[v] (since tree_sign in {+1, -1})
        let prod = tree_sign[e.u] * mult * tree_sign[e.v];
        if prod == 1 {
            balanced_cycles += 1;
        } else {
            unbalanced_cycles += 1;
        }
    }
    let cycle_rank = balanced_cycles + unbalanced_cycles;

    // 2. Iterative 2-core peeling (degree < 2 removal)
    let mut active_v = vec![true; num_v];
    let mut cur_deg = deg;
    let mut peel_q = VecDeque::new();
    for (v, &dv) in cur_deg.iter().enumerate() {
        if dv < 2 {
            active_v[v] = false;
            peel_q.push_back(v);
        }
    }
    while let Some(u) = peel_q.pop_front() {
        for &(v, _, _) in &adj[u] {
            if active_v[v] {
                cur_deg[v] = cur_deg[v].saturating_sub(1);
                if cur_deg[v] < 2 {
                    active_v[v] = false;
                    peel_q.push_back(v);
                }
            }
        }
    }
    let core_vertices = active_v.iter().filter(|&&b| b).count();

    // 3. Short-cycle count (parallel 2-cycles + triangles C_3 + simple 4-cycles C_4) on the multigraph
    // Sensitive to clustering beyond degree sequence!
    let mut pair_mult = vec![0usize; num_v * num_v];
    let mut simple_nbrs: Vec<Vec<usize>> = vec![Vec::new(); num_v];
    let mut c2_parallel = 0usize;
    for e in edges {
        let (a, b) = if e.u < e.v { (e.u, e.v) } else { (e.v, e.u) };
        let cell = a * num_v + b;
        if pair_mult[cell] == 0 {
            simple_nbrs[a].push(b);
            simple_nbrs[b].push(a);
        } else {
            c2_parallel += 1;
        }
        pair_mult[cell] += 1;
    }
    for row in &mut simple_nbrs {
        row.sort_unstable();
    }
    // Triangles u < v < w
    let mut c3 = 0usize;
    for u in 0..num_v {
        for &v in &simple_nbrs[u] {
            if v <= u {
                continue;
            }
            for &w in &simple_nbrs[v] {
                if w <= v {
                    continue;
                }
                if pair_mult[u * num_v + w] > 0 {
                    c3 += 1;
                }
            }
        }
    }
    // Simple 4-cycles: for each start u, count pairs of common neighbors > u among v > u
    let mut c4 = 0usize;
    let mut wedge_cnt = vec![0usize; num_v];
    let mut touched = Vec::new();
    for u in 0..num_v {
        touched.clear();
        for &v in &simple_nbrs[u] {
            if v == u {
                continue;
            }
            for &w in &simple_nbrs[v] {
                if w > u && w != v {
                    if wedge_cnt[w] == 0 {
                        touched.push(w);
                    }
                    wedge_cnt[w] += 1;
                }
            }
        }
        for &w in &touched {
            let cw = wedge_cnt[w];
            if cw >= 2 {
                c4 += cw * (cw - 1) / 2;
            }
            wedge_cnt[w] = 0;
        }
    }
    // Each undirected 4-cycle has a unique minimum vertex `u` and two paths u-v1-w and u-v2-w to its opposite `w > u`!
    let short_cycles_c3_c4 = c2_parallel + c3 + c4;

    GraphPercolationStats {
        core_vertices,
        cycle_rank,
        unbalanced_cycles,
        short_cycles_c3_c4,
    }
}

/// Degree-sequence-preserving configuration-model signed multigraph rewire null (stub matching avoiding self-loops).
fn sample_configuration_rewire_null(
    num_v: usize,
    edges: &[SignedMultiEdge],
    rng: &mut SplitMix64,
) -> Vec<SignedMultiEdge> {
    let m = edges.len();
    if m == 0 {
        return Vec::new();
    }
    let mut stubs = Vec::with_capacity(2 * m);
    let mut signs = Vec::with_capacity(m);
    for e in edges {
        stubs.push(e.u);
        stubs.push(e.v);
        signs.push(e.sign);
    }
    // Fisher-Yates shuffle of stubs and signs
    for i in (1..stubs.len()).rev() {
        let j = rng.next_range((i + 1) as u64) as usize;
        stubs.swap(i, j);
    }
    for i in (1..signs.len()).rev() {
        let j = rng.next_range((i + 1) as u64) as usize;
        signs.swap(i, j);
    }
    let mut out = Vec::with_capacity(m);
    for k in 0..m {
        let u = stubs[2 * k];
        let mut v = stubs[2 * k + 1];
        if u == v {
            // Repair rare self-loop by swapping with another pair that doesn't create a self-loop
            for other in 0..m {
                if other != k && stubs[2 * other] != u && stubs[2 * other + 1] != u {
                    stubs.swap(2 * k + 1, 2 * other + 1);
                    v = stubs[2 * k + 1];
                    break;
                }
            }
            if u == v {
                v = (u + 1) % num_v;
            }
        }
        out.push(SignedMultiEdge {
            u,
            v,
            sign: signs[k],
        });
    }
    out
}

/// Erdős–Rényi uniform random signed multigraph on `num_v` vertices with `m` edges.
fn sample_erdos_renyi_null(num_v: usize, m: usize, rng: &mut SplitMix64) -> Vec<SignedMultiEdge> {
    let mut out = Vec::with_capacity(m);
    for _ in 0..m {
        let u = rng.next_range(num_v as u64) as usize;
        let mut v = rng.next_range((num_v - 1) as u64) as usize;
        if v >= u {
            v += 1;
        }
        let sign = if (rng.next_u64() & 1) == 0 { 1i8 } else { -1i8 };
        out.push(SignedMultiEdge { u, v, sign });
    }
    out
}

/// Harvest genuine elliptic `m = 5` `3+2` MITM `2LP` signed edges up to `target_edges`,
/// drawing fresh uniform unordered pairs `(u, v, sign)` across the full `binom(|L|, 2) * 2`
/// large-prime domain on every probe batch (no small cyclic pair pool).
fn harvest_elliptic_2lp_multigraph(
    curve: &CurveFp,
    t3b: &ThreeFbTable,
    lp: &[AffinePoint],
    target_q: AffinePoint,
    target_edges: usize,
    seed: u64,
) -> Vec<SignedMultiEdge> {
    let mut ops = OpCounter::default();
    let nl = lp.len();
    let r = curve.r;
    let mut rng = SplitMix64::new(seed);

    let mut edges = Vec::with_capacity(target_edges);
    let a0 = 1 + rng.next_range(r - 1);
    let b0 = 1 + rng.next_range(r - 1);
    let mut r_pt = curve.lin_comb(a0, b0, target_q, &mut ops);
    let step_pt = curve.lin_comb(
        1 + rng.next_range(r - 1),
        1 + rng.next_range(r - 1),
        target_q,
        &mut ops,
    );

    const CHUNK: usize = 64;
    const MAX_PROBES: usize = 8192;
    for _ in 0..MAX_PROBES {
        if edges.len() >= target_edges {
            break;
        }
        r_pt = curve.add(r_pt, step_pt, &mut ops);
        if r_pt == AffinePoint::Infinity {
            continue;
        }
        let mut pair_lhs = Vec::with_capacity(CHUNK);
        let mut pair_rhs = Vec::with_capacity(CHUNK);
        let mut meta = Vec::with_capacity(CHUNK);
        for _ in 0..CHUNK {
            let i = rng.next_range(nl as u64) as usize;
            let mut j = rng.next_range((nl - 1) as u64) as usize;
            if j >= i {
                j += 1;
            }
            let (u, v) = if i < j { (i, j) } else { (j, i) };
            let sign = if (rng.next_u64() & 1) == 0 { 1i8 } else { -1i8 };
            pair_lhs.push(lp[u]);
            pair_rhs.push(if sign == 1 { lp[v] } else { curve.neg(lp[v]) });
            meta.push((u, v, sign));
        }
        let neg_pairs: Vec<AffinePoint> = curve
            .batch_add(&pair_lhs, &pair_rhs, &mut ops)
            .into_iter()
            .map(|pt| curve.neg(pt))
            .collect();
        let lhs = vec![r_pt; CHUNK];
        let diffs = curve.batch_add(&lhs, &neg_pairs, &mut ops);
        for (d_pt, (u, v, sign)) in diffs.into_iter().zip(meta) {
            if let AffinePoint::Finite(dx, dy) = d_pt
                && t3b.find_first(dx, dy, &mut ops).is_some()
            {
                edges.push(SignedMultiEdge { u, v, sign });
                if edges.len() >= target_edges {
                    break;
                }
            }
        }
    }
    assert_eq!(
        edges.len(),
        target_edges,
        "harvest_elliptic_2lp_multigraph reached MAX_PROBES before target_edges"
    );
    edges
}

/// Streaming `{±1}`-signed Large-Prime Gain Forest over `ROOT (0)` + `1..=nl` large primes!
/// Each edge `(x, y)` carries `R_x + sign * R_y = sum c_j B_j - ([a]P + [b]Q)` (where `R_0 = O`).
/// Whenever an edge connects two vertices already in the same component with unbalanced or root-connected
/// cancellation, it emits an exact full `B`-only relation `sum coeff[j] * B_j = [a]P + [b]Q`!
struct StreamingSignedLpForest {
    r: u64,
    nb: usize,
    // parent_root[v]: None if unvisited, Some((comp_root, mult_to_root in {+1,-1}, fb_vec, a, b))
    // Invariant: R_v = mult * R_{root} + (sum fb_vec[j] B_j - [a]P - [b]Q)
    // Wait: even cleaner over F_r! Express every vertex `v` in a component as:
    // `L_v = mult[v] * L_{comp_root} + sum_{j < nb} fb[v][j] * B_j + a[v] * P + b[v] * Q` (where `L_0 := O`, so `comp_root == 0` means anchored to `O`!).
    comp_root: Vec<usize>,
    mult: Vec<i8>,
    fb_off: Vec<Vec<u64>>,
    a_off: Vec<u64>,
    b_off: Vec<u64>,
    members: Vec<Vec<usize>>,
}

impl StreamingSignedLpForest {
    fn new(nl: usize, nb: usize, r: u64) -> Self {
        let total = nl + 1; // 0 is ROOT (O), 1..=nl are L_0..L_{nl-1}
        let mut comp_root = Vec::with_capacity(total);
        let mut mult = vec![1i8; total];
        let fb_off = vec![vec![0u64; nb]; total];
        let a_off = vec![0u64; total];
        let b_off = vec![0u64; total];
        let mut members = Vec::with_capacity(total);
        for v in 0..total {
            comp_root.push(v);
            members.push(vec![v]);
        }
        // For v == 0 (`O`), L_0 = 0 * L_0 + 0! Set mult[0] = 0 so ANY cycle on component 0 cancels L_0 trivially!
        mult[0] = 0;
        Self {
            r,
            nb,
            comp_root,
            mult,
            fb_off,
            a_off,
            b_off,
            members,
        }
    }

    /// Insert relation: `s_u * L_u + s_v * L_v + sum fb_rel[j] * B_j = [rel_a]P + [rel_b]Q`,
    /// where `u, v in 0..=nl` (`0` means `O` for 1LP!), `s_u, s_v in {-1, 0, +1}`.
    /// Equivalently: `s_u * L_u + s_v * L_v = [rel_a]P + [rel_b]Q - sum fb_rel[j] * B_j`.
    /// Returns `Some((full_fb_coeffs, full_a, full_b))` iff large primes cancel completely (or unbalanced cycle fixes root)!
    fn insert_partial(
        &mut self,
        endpoints: ((usize, i8), (usize, i8)),
        fb_rel: &[u64],
        rel_ab: (u64, u64),
        ops: &mut OpCounter,
    ) -> Option<(Vec<u64>, u64, u64)> {
        let ((u, s_u), (v, s_v)) = endpoints;
        let (rel_a, rel_b) = rel_ab;
        let r = self.r;
        let nb = self.nb;
        ops.table_ops += 2;

        // Substitute L_u = mult[u]*L_{ru} + Off_u and L_v = mult[v]*L_{rv} + Off_v:
        // (s_u * mult[u]) * L_{ru} + (s_v * mult[v]) * L_{rv}
        //   = ([rel_a]P + [rel_b]Q - sum fb_rel B_j) - s_u * Off_u - s_v * Off_v
        // Write RHS as `sum rhs_fb[j] * B_j + [rhs_a]P + [rhs_b]Q`:
        let mut rhs_fb = vec![0u64; nb];
        for j in 0..nb {
            let mut val = mod_neg(fb_rel[j] % r, r);
            if s_u == 1 {
                val = mod_sub(val, self.fb_off[u][j], r);
            } else if s_u == -1 {
                val = mod_add(val, self.fb_off[u][j], r);
            }
            if s_v == 1 {
                val = mod_sub(val, self.fb_off[v][j], r);
            } else if s_v == -1 {
                val = mod_add(val, self.fb_off[v][j], r);
            }
            rhs_fb[j] = val;
        }
        let mut rhs_a = rel_a % r;
        let mut rhs_b = rel_b % r;
        for &(vx, sv) in &[(u, s_u), (v, s_v)] {
            if sv == 1 {
                rhs_a = mod_sub(rhs_a, self.a_off[vx], r);
                rhs_b = mod_sub(rhs_b, self.b_off[vx], r);
            } else if sv == -1 {
                rhs_a = mod_add(rhs_a, self.a_off[vx], r);
                rhs_b = mod_add(rhs_b, self.b_off[vx], r);
            }
        }
        ops.fr_add += (3 * nb + 6) as u64;

        let ru = self.comp_root[u];
        let rv = self.comp_root[v];
        let cu = (s_u as i16) * (self.mult[u] as i16); // in {-1, 0, +1}
        let cv = (s_v as i16) * (self.mult[v] as i16); // in {-1, 0, +1}

        if ru == rv {
            let c_tot = cu + cv; // in {-2, -1, 0, +1, +2}
            if c_tot == 0 {
                // Exact balanced cancellation! 0 = sum rhs_fb[j] B_j + [rhs_a]P + [rhs_b]Q
                // => sum (-rhs_fb[j]) B_j = [rhs_a]P + [rhs_b]Q
                let full_fb: Vec<u64> = rhs_fb.into_iter().map(|c| mod_neg(c, r)).collect();
                return Some((full_fb, rhs_a, rhs_b));
            } else {
                // Unbalanced cycle (`c_tot = ±2` or `±1`)! Solves `L_{ru}` explicitly and anchors the whole component to `0` (`O`)!
                let inv2 = r.div_ceil(2);
                let scale = match c_tot {
                    1 => 1,
                    -1 => r - 1,
                    2 => inv2,
                    -2 => r - inv2,
                    _ => unreachable!(),
                };
                let root_fb: Vec<u64> = rhs_fb.into_iter().map(|c| mod_mul(c, scale, r)).collect();
                let root_a = mod_mul(rhs_a, scale, r);
                let root_b = mod_mul(rhs_b, scale, r);
                ops.fr_mul += (nb + 2) as u64;

                let mems = std::mem::take(&mut self.members[ru]);
                for w in mems {
                    let mw = self.mult[w];
                    for (j, &rfb) in root_fb.iter().enumerate().take(nb) {
                        if mw == 1 {
                            self.fb_off[w][j] = mod_add(self.fb_off[w][j], rfb, r);
                        } else if mw == -1 {
                            self.fb_off[w][j] = mod_sub(self.fb_off[w][j], rfb, r);
                        }
                    }
                    if mw == 1 {
                        self.a_off[w] = mod_add(self.a_off[w], root_a, r);
                        self.b_off[w] = mod_add(self.b_off[w], root_b, r);
                    } else if mw == -1 {
                        self.a_off[w] = mod_sub(self.a_off[w], root_a, r);
                        self.b_off[w] = mod_sub(self.b_off[w], root_b, r);
                    }
                    self.comp_root[w] = 0;
                    self.mult[w] = 0;
                    self.members[0].push(w);
                }
                return None;
            }
        }

        // Different components `ru != rv`: merge smaller into larger (always keeping `0` as target root if either is `0`!)
        let (keep, absorb, c_keep, c_abs) = if ru == 0 {
            (0, rv, cu, cv)
        } else if rv == 0 {
            (0, ru, cv, cu)
        } else if self.members[ru].len() >= self.members[rv].len() {
            (ru, rv, cu, cv)
        } else {
            (rv, ru, cv, cu)
        };
        // c_keep * L_{keep} + c_abs * L_{absorb} = RHS, with c_abs in {-1, +1}
        // => L_{absorb} = (-c_abs * c_keep) * L_{keep} + c_abs * RHS
        assert!(c_abs == 1 || c_abs == -1);
        let new_mult_abs = (-(c_abs * c_keep)) as i8; // 0 if keep == 0, else ±1
        let abs_fb: Vec<u64> = rhs_fb
            .into_iter()
            .map(|c| if c_abs == 1 { c } else { mod_neg(c, r) })
            .collect();
        let abs_a = if c_abs == 1 { rhs_a } else { mod_neg(rhs_a, r) };
        let abs_b = if c_abs == 1 { rhs_b } else { mod_neg(rhs_b, r) };

        let mems = std::mem::take(&mut self.members[absorb]);
        for w in mems {
            let mw = self.mult[w]; // in {-1, +1}
            for (j, &afb) in abs_fb.iter().enumerate().take(nb) {
                if mw == 1 {
                    self.fb_off[w][j] = mod_add(self.fb_off[w][j], afb, r);
                } else if mw == -1 {
                    self.fb_off[w][j] = mod_sub(self.fb_off[w][j], afb, r);
                }
            }
            if mw == 1 {
                self.a_off[w] = mod_add(self.a_off[w], abs_a, r);
                self.b_off[w] = mod_add(self.b_off[w], abs_b, r);
            } else if mw == -1 {
                self.a_off[w] = mod_sub(self.a_off[w], abs_a, r);
                self.b_off[w] = mod_sub(self.b_off[w], abs_b, r);
            }
            self.comp_root[w] = keep;
            self.mult[w] = mw * new_mult_abs;
            self.members[keep].push(w);
            ops.fr_add += (nb + 2) as u64;
        }
        None
    }
}

#[derive(Clone, Copy, Debug)]
struct WholeSolveIcOutcome {
    x_recovered: u64,
    probes: usize,
    delta_at_stop: f64,
    ops30: u64,
    wall_ns: u64,
}

fn run_whole_solve_ic_arm(
    curve: &CurveFp,
    fb_b: usize,
    lp_l: usize,
    target_q: AffinePoint,
    probe_seed: u64,
    enable_2lp: bool,
    min_delta_before_stop: f64,
) -> WholeSolveIcOutcome {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let r = curve.r;
    let (fb, lp) = enumerate_fb_and_lp(curve, fb_b, lp_l, &mut ops);
    let t3b = ThreeFbTable::build(curve, &fb, &mut ops);

    // Precompute 0LP shifts -(B_i ± B_j)
    let mut v2b_lhs = Vec::new();
    let mut v2b_rhs = Vec::new();
    let mut v2b_meta = Vec::new();
    for i in 0..fb_b {
        for j in i..fb_b {
            v2b_lhs.push(fb[i]);
            v2b_rhs.push(fb[j]);
            v2b_meta.push((i, j, 1i8));
            if i != j {
                v2b_lhs.push(fb[i]);
                v2b_rhs.push(curve.neg(fb[j]));
                v2b_meta.push((i, j, -1i8));
            }
        }
    }
    let v2b_neg: Vec<AffinePoint> = curve
        .batch_add(&v2b_lhs, &v2b_rhs, &mut ops)
        .into_iter()
        .map(|pt| curve.neg(pt))
        .collect();

    // Deterministic pool of 1LP shifts -(B_i ± L_u)
    let mut rng = SplitMix64::new(probe_seed);
    let pool_1lp_len = (4 * lp_l).max(128);
    let mut p1_lhs = Vec::with_capacity(pool_1lp_len);
    let mut p1_rhs = Vec::with_capacity(pool_1lp_len);
    let mut p1_meta = Vec::with_capacity(pool_1lp_len);
    for _ in 0..pool_1lp_len {
        let bi = rng.next_range(fb_b as u64) as usize;
        let lu = rng.next_range(lp_l as u64) as usize;
        let s = if (rng.next_u64() & 1) == 0 { 1i8 } else { -1i8 };
        p1_lhs.push(fb[bi]);
        p1_rhs.push(if s == 1 { lp[lu] } else { curve.neg(lp[lu]) });
        p1_meta.push((bi, lu, s));
    }
    let v1lp_neg: Vec<AffinePoint> = curve
        .batch_add(&p1_lhs, &p1_rhs, &mut ops)
        .into_iter()
        .map(|pt| curve.neg(pt))
        .collect();

    // Deterministic pool of 2LP shifts -(L_u ± L_v) (built & charged only when `enable_2lp` is true!)
    let (v2lp_neg, p2_meta) = if enable_2lp {
        let pool_2lp_len = (4 * lp_l).max(128);
        let mut p2_lhs = Vec::with_capacity(pool_2lp_len);
        let mut p2_rhs = Vec::with_capacity(pool_2lp_len);
        let mut meta = Vec::with_capacity(pool_2lp_len);
        for _ in 0..pool_2lp_len {
            let u = rng.next_range(lp_l as u64) as usize;
            let mut v = rng.next_range((lp_l - 1) as u64) as usize;
            if v >= u {
                v += 1;
            }
            let s = if (rng.next_u64() & 1) == 0 { 1i8 } else { -1i8 };
            p2_lhs.push(lp[u]);
            p2_rhs.push(if s == 1 { lp[v] } else { curve.neg(lp[v]) });
            meta.push((u, v, s));
        }
        let neg_pts = curve
            .batch_add(&p2_lhs, &p2_rhs, &mut ops)
            .into_iter()
            .map(|pt| curve.neg(pt))
            .collect();
        (neg_pts, meta)
    } else {
        (Vec::new(), Vec::new())
    };

    let mut elim = HomogeneousEliminator::new(fb_b, r);
    let mut forest = StreamingSignedLpForest::new(lp_l, fb_b, r);

    let mut r_a = 1 + rng.next_range(r - 1);
    let mut r_b = 1 + rng.next_range(r - 1);
    let mut r_pt = curve.lin_comb(r_a, r_b, target_q, &mut ops);
    let step_a = 1 + rng.next_range(r - 1);
    let step_b = 1 + rng.next_range(r - 1);
    let step_pt = curve.lin_comb(step_a, step_b, target_q, &mut ops);

    let k1_per_probe = 2 * fb_b;
    let k2_per_probe = if enable_2lp {
        if min_delta_before_stop > 0.0 {
            4 * fb_b
        } else {
            2 * fb_b
        }
    } else {
        0
    };
    let min_2lp_edges = (min_delta_before_stop * (lp_l as f64)).ceil() as usize;

    let mut cur_1lp = 0usize;
    let mut cur_2lp = 0usize;
    let mut lp2_edges = 0usize;
    let mut solved_x: Option<u64> = None;
    let max_probes = 8192usize;
    let mut probes_done = 0usize;

    for probe in 1..=max_probes {
        probes_done = probe;
        r_pt = curve.add(r_pt, step_pt, &mut ops);
        r_a = mod_add(r_a, step_a, r);
        r_b = mod_add(r_b, step_b, r);
        ops.fr_add += 2;

        if r_pt == AffinePoint::Infinity {
            if r_b != 0 {
                let row = vec![0u64; fb_b];
                if let Some(xc) = elim.insert_and_try_solve(row, r_a, r_b, &mut ops)
                    && curve.scalar_mul(xc, curve.generator, &mut ops) == target_q
                {
                    solved_x = Some(xc);
                }
            }
            if solved_x.is_some() && lp2_edges >= min_2lp_edges {
                break;
            }
            continue;
        }

        // Fuse 0LP + 1LP + 2LP shifts for this probe into ONE Montgomery batch_add!
        let total_shifts = v2b_neg.len() + k1_per_probe + k2_per_probe;
        let lhs = vec![r_pt; total_shifts];
        let mut rhs = Vec::with_capacity(total_shifts);
        rhs.extend_from_slice(&v2b_neg);
        let c1_start = cur_1lp;
        for _ in 0..k1_per_probe {
            rhs.push(v1lp_neg[cur_1lp]);
            cur_1lp = (cur_1lp + 1) % v1lp_neg.len();
        }
        let c2_start = cur_2lp;
        for _ in 0..k2_per_probe {
            rhs.push(v2lp_neg[cur_2lp]);
            cur_2lp = (cur_2lp + 1) % v2lp_neg.len();
        }
        let diffs = curve.batch_add(&lhs, &rhs, &mut ops);

        // 1. Process 0LP hits (unless we are forcing 2LP supercritical collection before full solve)
        let n0 = v2b_neg.len();
        if min_2lp_edges == 0 || lp2_edges >= min_2lp_edges {
            for (idx0, &d_pt) in diffs[..n0].iter().enumerate() {
                if let AffinePoint::Finite(dx, dy) = d_pt
                    && let Some((t_idx, t_sgn)) = t3b.find_first(dx, dy, &mut ops)
                {
                    let (i4, i5, s5) = v2b_meta[idx0];
                    let mut row = vec![0u64; fb_b];
                    for m in 0..3 {
                        let col = t_idx[m] as usize;
                        if t_sgn[m] == 1 {
                            row[col] = mod_add(row[col], 1, r);
                        } else {
                            row[col] = mod_sub(row[col], 1, r);
                        }
                    }
                    row[i4] = mod_add(row[i4], 1, r);
                    if s5 == 1 {
                        row[i5] = mod_add(row[i5], 1, r);
                    } else {
                        row[i5] = mod_sub(row[i5], 1, r);
                    }
                    if let Some(xc) = elim.insert_and_try_solve(row, r_a, r_b, &mut ops)
                        && curve.scalar_mul(xc, curve.generator, &mut ops) == target_q
                    {
                        solved_x = Some(xc);
                        break;
                    }
                }
            }
        }

        // 2. Process 1LP hits (edges `(0, lu + 1)`)
        if solved_x.is_none() || lp2_edges < min_2lp_edges {
            for t in 0..k1_per_probe {
                let d_pt = diffs[n0 + t];
                if let AffinePoint::Finite(dx, dy) = d_pt
                    && let Some((t_idx, t_sgn)) = t3b.find_first(dx, dy, &mut ops)
                {
                    let (bi, lu, s_lu) = p1_meta[(c1_start + t) % p1_meta.len()];
                    let mut row = vec![0u64; fb_b];
                    for m in 0..3 {
                        let col = t_idx[m] as usize;
                        if t_sgn[m] == 1 {
                            row[col] = mod_add(row[col], 1, r);
                        } else {
                            row[col] = mod_sub(row[col], 1, r);
                        }
                    }
                    row[bi] = mod_add(row[bi], 1, r);
                    if let Some((full_fb, fa, fb_val)) =
                        forest.insert_partial(((0, 0), (lu + 1, s_lu)), &row, (r_a, r_b), &mut ops)
                        && (min_2lp_edges == 0 || lp2_edges >= min_2lp_edges)
                        && let Some(xc) = elim.insert_and_try_solve(full_fb, fa, fb_val, &mut ops)
                        && curve.scalar_mul(xc, curve.generator, &mut ops) == target_q
                    {
                        solved_x = Some(xc);
                    }
                }
            }
        }

        // 3. Process 2LP hits (signed edges `(u + 1, v + 1)`)
        if enable_2lp && (solved_x.is_none() || lp2_edges < min_2lp_edges) {
            for t in 0..k2_per_probe {
                let d_pt = diffs[n0 + k1_per_probe + t];
                if let AffinePoint::Finite(dx, dy) = d_pt
                    && let Some((t_idx, t_sgn)) = t3b.find_first(dx, dy, &mut ops)
                {
                    let (u, v, s_v) = p2_meta[(c2_start + t) % p2_meta.len()];
                    lp2_edges += 1;
                    let mut row = vec![0u64; fb_b];
                    for m in 0..3 {
                        let col = t_idx[m] as usize;
                        if t_sgn[m] == 1 {
                            row[col] = mod_add(row[col], 1, r);
                        } else {
                            row[col] = mod_sub(row[col], 1, r);
                        }
                    }
                    if let Some((full_fb, fa, fb_val)) =
                        forest.insert_partial(((u + 1, 1), (v + 1, s_v)), &row, (r_a, r_b), &mut ops)
                        && let Some(xc) = elim.insert_and_try_solve(full_fb, fa, fb_val, &mut ops)
                        && curve.scalar_mul(xc, curve.generator, &mut ops) == target_q
                    {
                        solved_x = Some(xc);
                    }
                }
            }
        }

        if solved_x.is_some() && lp2_edges >= min_2lp_edges {
            break;
        }
    }

    let x_rec = solved_x.expect("WholeSolveIcArm must recover discrete log within MAX_PROBES");
    WholeSolveIcOutcome {
        x_recovered: x_rec,
        probes: probes_done,
        delta_at_stop: (lp2_edges as f64) / (lp_l as f64),
        ops30: ops.ops30(),
        wall_ns: t0.elapsed().as_nanos() as u64,
    }
}

#[derive(Clone, Debug)]
pub struct Panel3PercolationCell {
    pub bits: u32,
    pub p: u64,
    pub fb_b: usize,
    pub lp_l: usize,
    pub stream: &'static str,
    pub delta_target: f64,
    pub edges_m: usize,
    pub instances: usize,
    pub ell_mean_core_frac: f64,
    pub rewire_mean_core_frac: f64,
    pub er_mean_core_frac: f64,
    pub ell_mean_cycle_rank: f64,
    pub rewire_mean_cycle_rank: f64,
    pub er_mean_cycle_rank: f64,
    pub cycle_rank_rewire_z: f64,
    pub ell_mean_short_cycles: f64,
    pub rewire_mean_short_cycles: f64,
    pub short_cycle_rewire_z: f64,
    pub ell_unbalanced_cycle_frac: f64,
    pub rewire_unbalanced_cycle_frac: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3WholeSolveCell {
    pub bits: u32,
    pub p: u64,
    pub r: u64,
    pub fb_b: usize,
    pub lp_l: usize,
    pub stream: &'static str,
    pub instances: usize,
    pub verified_runs: usize,
    pub lp1_mean_ops30: f64,
    pub lp1_mean_wall_ns: f64,
    pub lp1_mean_probes: f64,
    pub lp2_mean_ops30: f64,
    pub lp2_mean_wall_ns: f64,
    pub lp2_mean_probes: f64,
    pub lp2_mean_natural_delta: f64,
    pub lp2_super_mean_ops30: f64,
    pub lp2_super_mean_wall_ns: f64,
    pub lp2_super_mean_delta: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_ns: f64,
}

pub fn run_panel3_sweep(master_seed: u64) -> (Vec<Panel3PercolationCell>, Vec<Panel3WholeSolveCell>) {
    const NULL_REPS: usize = 32;
    const DELTAS: [f64; 3] = [0.20, 0.60, 1.10];

    let mut perc_rows = Vec::new();
    let mut solve_rows = Vec::new();

    for spec in &PANEL3_RUNGS {
        let curve = CurveFp::new(spec.p, spec.a, spec.b, spec.r, spec.gx, spec.gy);
        let mut setup_ops = OpCounter::default();
        let (fb, lp) = enumerate_fb_and_lp(&curve, spec.fb_b, spec.lp_l, &mut setup_ops);
        let t3b = ThreeFbTable::build(&curve, &fb, &mut setup_ops);

        for &(stream_name, stream_dom, idx_offset) in &[
            ("A", 0x6666_5169_2026_1223u64, 0usize),
            ("A_prime", 0x7777_5169_2026_1223u64, 4usize),
        ] {
            let inst_count = 4usize;

            // 3A. Controlled Percolation & Configuration-Model Rewire / Erdos-Renyi Nulls
            for (d_idx, &delta_t) in DELTAS.iter().enumerate() {
                let edges_m = ((delta_t * (spec.lp_l as f64)).round() as usize).max(2);
                let mut sum_ell_core = 0.0;
                let mut sum_rew_core = 0.0;
                let mut sum_er_core = 0.0;
                let mut sum_ell_cyc = 0.0;
                let mut sum_rew_cyc = 0.0;
                let mut sum_er_cyc = 0.0;
                let mut sum_var_rew_cyc = 0.0;
                let mut sum_ell_short = 0.0;
                let mut sum_rew_short = 0.0;
                let mut sum_var_rew_short = 0.0;
                let mut ell_unbal_tot = 0usize;
                let mut ell_cyc_tot = 0usize;
                let mut rew_unbal_tot = 0usize;
                let mut rew_cyc_tot = 0usize;

                for k in 0..inst_count {
                    let gidx = idx_offset + k;
                    let mut trng = SplitMix64::from_domain(
                        master_seed,
                        stream_dom,
                        spec.p,
                        gidx as u64,
                    );
                    let x_secret = 2 + trng.next_range(spec.r - 3);
                    let mut d_ops = OpCounter::default();
                    let target_q = curve.scalar_mul(x_secret, curve.generator, &mut d_ops);

                    let hseed = SplitMix64::from_domain(
                        master_seed,
                        0x8888_5169_2026_1223,
                        (spec.p << 4) | (d_idx as u64),
                        gidx as u64,
                    )
                    .next_u64();
                    let ell_edges = harvest_elliptic_2lp_multigraph(
                        &curve, &t3b, &lp, target_q, edges_m, hseed,
                    );
                    let ell_st = analyze_signed_multigraph(spec.lp_l, &ell_edges);

                    let mut rew_rng = SplitMix64::from_domain(
                        master_seed,
                        0x9999_5169_2026_1223,
                        (spec.p << 4) | (d_idx as u64),
                        gidx as u64,
                    );
                    let mut er_rng = SplitMix64::from_domain(
                        master_seed,
                        0xAAAA_5169_2026_1223,
                        (spec.p << 4) | (d_idx as u64),
                        gidx as u64,
                    );

                    let mut rew_cycs = Vec::with_capacity(NULL_REPS);
                    let mut rew_shorts = Vec::with_capacity(NULL_REPS);
                    let mut rew_cores = 0.0;
                    let mut er_cores = 0.0;
                    let mut er_cycs = 0.0;
                    for _ in 0..NULL_REPS {
                        let rw = sample_configuration_rewire_null(spec.lp_l, &ell_edges, &mut rew_rng);
                        let rwst = analyze_signed_multigraph(spec.lp_l, &rw);
                        rew_cores += (rwst.core_vertices as f64) / (spec.lp_l as f64);
                        rew_cycs.push(rwst.cycle_rank as f64);
                        rew_shorts.push(rwst.short_cycles_c3_c4 as f64);
                        rew_unbal_tot += rwst.unbalanced_cycles;
                        rew_cyc_tot += rwst.cycle_rank;

                        let er = sample_erdos_renyi_null(spec.lp_l, edges_m, &mut er_rng);
                        let erst = analyze_signed_multigraph(spec.lp_l, &er);
                        er_cores += (erst.core_vertices as f64) / (spec.lp_l as f64);
                        er_cycs += erst.cycle_rank as f64;
                    }

                    let m_rew_cyc = rew_cycs.iter().sum::<f64>() / (NULL_REPS as f64);
                    let v_rew_cyc = rew_cycs
                        .iter()
                        .map(|&v| (v - m_rew_cyc) * (v - m_rew_cyc))
                        .sum::<f64>()
                        / ((NULL_REPS - 1) as f64);
                    let m_rew_short = rew_shorts.iter().sum::<f64>() / (NULL_REPS as f64);
                    let v_rew_short = rew_shorts
                        .iter()
                        .map(|&v| (v - m_rew_short) * (v - m_rew_short))
                        .sum::<f64>()
                        / ((NULL_REPS - 1) as f64);

                    sum_ell_core += (ell_st.core_vertices as f64) / (spec.lp_l as f64);
                    sum_rew_core += rew_cores / (NULL_REPS as f64);
                    sum_er_core += er_cores / (NULL_REPS as f64);
                    sum_ell_cyc += ell_st.cycle_rank as f64;
                    sum_rew_cyc += m_rew_cyc;
                    sum_er_cyc += er_cycs / (NULL_REPS as f64);
                    sum_var_rew_cyc += v_rew_cyc;
                    sum_ell_short += ell_st.short_cycles_c3_c4 as f64;
                    sum_rew_short += m_rew_short;
                    sum_var_rew_short += v_rew_short;
                    ell_unbal_tot += ell_st.unbalanced_cycles;
                    ell_cyc_tot += ell_st.cycle_rank;
                }

                let inv = 1.0 / (inst_count as f64);
                let se_cyc = (sum_var_rew_cyc.max(0.25)).sqrt();
                let z_cyc = (sum_ell_cyc - sum_rew_cyc) / se_cyc;
                let se_short = (sum_var_rew_short.max(0.25)).sqrt();
                let z_short = (sum_ell_short - sum_rew_short) / se_short;

                perc_rows.push(Panel3PercolationCell {
                    bits: spec.bits,
                    p: spec.p,
                    fb_b: spec.fb_b,
                    lp_l: spec.lp_l,
                    stream: stream_name,
                    delta_target: delta_t,
                    edges_m,
                    instances: inst_count,
                    ell_mean_core_frac: sum_ell_core * inv,
                    rewire_mean_core_frac: sum_rew_core * inv,
                    er_mean_core_frac: sum_er_core * inv,
                    ell_mean_cycle_rank: sum_ell_cyc * inv,
                    rewire_mean_cycle_rank: sum_rew_cyc * inv,
                    er_mean_cycle_rank: sum_er_cyc * inv,
                    cycle_rank_rewire_z: z_cyc,
                    ell_mean_short_cycles: sum_ell_short * inv,
                    rewire_mean_short_cycles: sum_rew_short * inv,
                    short_cycle_rewire_z: z_short,
                    ell_unbalanced_cycle_frac: if ell_cyc_tot > 0 {
                        (ell_unbal_tot as f64) / (ell_cyc_tot as f64)
                    } else {
                        0.0
                    },
                    rewire_unbalanced_cycle_frac: if rew_cyc_tot > 0 {
                        (rew_unbal_tot as f64) / (rew_cyc_tot as f64)
                    } else {
                        0.0
                    },
                });
            }

            // 3B. Whole-Solve Adaptive Rank-Stopped IC vs Forced Supercritical 2LP vs W=16 Pollard rho
            let mut lp1_ops = 0u64;
            let mut lp1_wall = 0u64;
            let mut lp1_probes = 0usize;
            let mut lp2_ops = 0u64;
            let mut lp2_wall = 0u64;
            let mut lp2_probes = 0usize;
            let mut lp2_nat_delta = 0.0;
            let mut lp2_sup_ops = 0u64;
            let mut lp2_sup_wall = 0u64;
            let mut lp2_sup_delta = 0.0;
            let mut rho_ops = 0u64;
            let mut rho_wall = 0u64;
            let mut verified = 0usize;

            for k in 0..inst_count {
                let gidx = idx_offset + k;
                let mut trng = SplitMix64::from_domain(
                    master_seed,
                    stream_dom,
                    spec.p,
                    gidx as u64,
                );
                let x_secret = 2 + trng.next_range(spec.r - 3);
                let mut d_ops = OpCounter::default();
                let target_q = curve.scalar_mul(x_secret, curve.generator, &mut d_ops);

                let pseed = SplitMix64::from_domain(
                    master_seed,
                    0x8888_5169_2026_1223,
                    spec.p,
                    (gidx as u64) + 1000,
                )
                .next_u64();

                let out_1lp = run_whole_solve_ic_arm(
                    &curve, spec.fb_b, spec.lp_l, target_q, pseed, false, 0.0,
                );
                assert_eq!(out_1lp.x_recovered, x_secret);

                let out_2lp = run_whole_solve_ic_arm(
                    &curve, spec.fb_b, spec.lp_l, target_q, pseed, true, 0.0,
                );
                assert_eq!(out_2lp.x_recovered, x_secret);

                let out_2lp_sup = run_whole_solve_ic_arm(
                    &curve, spec.fb_b, spec.lp_l, target_q, pseed, true, 0.60,
                );
                assert_eq!(out_2lp_sup.x_recovered, x_secret);

                let rseed = SplitMix64::from_domain(
                    master_seed,
                    0xCAFE_5169_2026_1223,
                    spec.p,
                    (gidx as u64) + 1000,
                )
                .next_u64();
                let t0_r = Instant::now();
                let out_rho = cyclefree_pollard_rho(&curve, target_q, rseed);
                let w_rho = t0_r.elapsed().as_nanos() as u64;
                assert_eq!(out_rho.x_recovered, x_secret);

                verified += 4;
                lp1_ops += out_1lp.ops30;
                lp1_wall += out_1lp.wall_ns;
                lp1_probes += out_1lp.probes;
                lp2_ops += out_2lp.ops30;
                lp2_wall += out_2lp.wall_ns;
                lp2_probes += out_2lp.probes;
                lp2_nat_delta += out_2lp.delta_at_stop;
                lp2_sup_ops += out_2lp_sup.ops30;
                lp2_sup_wall += out_2lp_sup.wall_ns;
                lp2_sup_delta += out_2lp_sup.delta_at_stop;
                rho_ops += out_rho.ops.ops30();
                rho_wall += w_rho;
            }

            let inv = 1.0 / (inst_count as f64);
            solve_rows.push(Panel3WholeSolveCell {
                bits: spec.bits,
                p: spec.p,
                r: spec.r,
                fb_b: spec.fb_b,
                lp_l: spec.lp_l,
                stream: stream_name,
                instances: inst_count,
                verified_runs: verified,
                lp1_mean_ops30: (lp1_ops as f64) * inv,
                lp1_mean_wall_ns: (lp1_wall as f64) * inv,
                lp1_mean_probes: (lp1_probes as f64) * inv,
                lp2_mean_ops30: (lp2_ops as f64) * inv,
                lp2_mean_wall_ns: (lp2_wall as f64) * inv,
                lp2_mean_probes: (lp2_probes as f64) * inv,
                lp2_mean_natural_delta: lp2_nat_delta * inv,
                lp2_super_mean_ops30: (lp2_sup_ops as f64) * inv,
                lp2_super_mean_wall_ns: (lp2_sup_wall as f64) * inv,
                lp2_super_mean_delta: lp2_sup_delta * inv,
                rho_mean_ops30: (rho_ops as f64) * inv,
                rho_mean_wall_ns: (rho_wall as f64) * inv,
            });
        }
    }

    (perc_rows, solve_rows)
}
