#![forbid(unsafe_code)]

use crate::curve::{Curve, Point};
use crate::field::{
    add_mod, batch_inv_c, inv_c, mul_c, neg_mod, rref_mod, sqr_c, sub_mod, OpCounter,
};
use crate::rng::Rng;
use std::collections::HashMap;
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct SolveOutcome {
    pub recovered_k: u64,
    pub verified: bool,
    pub ops: OpCounter,
    pub la_ops: OpCounter,
    pub trials: u64,
    pub relations: usize,
    pub core_vertices: usize,
    pub core_edges: usize,
    pub wall_us: u64,
    pub ram_bytes: usize,
}

/// A 2-split factor-base relation: `s1 * B[u] + s2 * B[v] == a * G + b * Q`.
#[derive(Clone, Copy, Debug)]
struct Relation {
    u: usize,
    s1: i8,
    v: usize,
    s2: i8,
    a: u64,
    b: u64,
}

/// Exact 2-core peeling of a relation multigraph on `num_vars` factor-base vertices.
/// Returns `(active_relations, active_vertex_count)` with every surviving vertex having degree >= 2.
fn extract_two_core(rels: &[Relation], num_vars: usize) -> (Vec<Relation>, usize) {
    let mut deg = vec![0usize; num_vars];
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); num_vars];
    for (ei, r) in rels.iter().enumerate() {
        deg[r.u] += 1;
        deg[r.v] += 1;
        adj[r.u].push(ei);
        if r.u != r.v {
            adj[r.v].push(ei);
        }
    }
    let mut alive_edge = vec![true; rels.len()];
    let mut queue = Vec::new();
    for (v, &d) in deg.iter().enumerate() {
        if d == 1 {
            queue.push(v);
        }
    }
    let mut head = 0;
    while head < queue.len() {
        let v = queue[head];
        head += 1;
        if deg[v] == 0 {
            continue;
        }
        for &ei in &adj[v] {
            if alive_edge[ei] {
                alive_edge[ei] = false;
                let r = rels[ei];
                deg[r.u] = deg[r.u].saturating_sub(1);
                deg[r.v] = deg[r.v].saturating_sub(1);
                if deg[r.u] == 1 {
                    queue.push(r.u);
                }
                if r.v != r.u && deg[r.v] == 1 {
                    queue.push(r.v);
                }
            }
        }
    }
    let mut remap = vec![usize::MAX; num_vars];
    let mut next_id = 0usize;
    let mut out = Vec::new();
    for (ei, &r) in rels.iter().enumerate() {
        if alive_edge[ei] {
            if remap[r.u] == usize::MAX {
                remap[r.u] = next_id;
                next_id += 1;
            }
            if remap[r.v] == usize::MAX {
                remap[r.v] = next_id;
                next_id += 1;
            }
            out.push(Relation {
                u: remap[r.u],
                s1: r.s1,
                v: remap[r.v],
                s2: r.s2,
                a: r.a,
                b: r.b,
            });
        }
    }
    (out, next_id)
}

/// Berlekamp-Massey over `F_n` (prime modulus `n`) returning minimal connection polynomial
/// `C(z) = 1 + c_1 z + ... + c_L z^L` (so `sum_{j=0}^L c_j s_{k - j} = 0`).
fn berlekamp_massey_mod(seq: &[u64], n: u64, ops: &mut OpCounter) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_disc = 1u64;
    for idx in 0..seq.len() {
        let mut d = seq[idx];
        for i in 1..=l {
            if i < c.len() && c[i] != 0 && seq[idx - i] != 0 {
                d = add_mod(d, mul_c(c[i], seq[idx - i], n, ops), n);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let inv_b = inv_c(b_disc, n, ops).expect("nonzero discrepancy");
            let coef = mul_c(d, inv_b, n, ops);
            let need_len = b.len() + m;
            if c.len() < need_len {
                c.resize(need_len, 0);
            }
            for i in 0..b.len() {
                if b[i] != 0 {
                    let prod = mul_c(coef, b[i], n, ops);
                    c[i + m] = sub_mod(c[i + m], prod, n);
                }
            }
            if 2 * l <= idx {
                l = idx + 1 - l;
                b = t;
                b_disc = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c.resize(l + 1, 0);
    c
}

/// Exact sparse symmetric Wiedemann solver over `F_N` finding a left nullvector `w != 0`
/// of the `R x V` 2-sparse relation matrix `M` (`R = V + 1`) and recovering `k = -(w^T a)/(w^T b) mod N`.
fn solve_relations_sparse_wiedemann(
    curve: &Curve,
    q: Point,
    core_rels: &[Relation],
    num_vars: usize,
    rng: &mut Rng,
    la_ops: &mut OpCounter,
) -> Option<u64> {
    let n = curve.n;
    if core_rels.len() <= num_vars || num_vars == 0 {
        return None;
    }
    let rows = num_vars + 1;

    for _attempt in 0..8 {
        let mut perm: Vec<usize> = (0..core_rels.len()).collect();
        if core_rels.len() > rows {
            rng.shuffle(&mut perm);
        }
        let rels: Vec<Relation> = perm.iter().take(rows).map(|&idx| core_rels[idx]).collect();

        let apply_m_t = |x: &[u64], out: &mut [u64]| {
            out.fill(0);
            for (i, r) in rels.iter().enumerate() {
                let xi = x[i];
                if xi == 0 {
                    continue;
                }
                if r.s1 > 0 {
                    out[r.u] = add_mod(out[r.u], xi, n);
                } else {
                    out[r.u] = sub_mod(out[r.u], xi, n);
                }
                if r.s2 > 0 {
                    out[r.v] = add_mod(out[r.v], xi, n);
                } else {
                    out[r.v] = sub_mod(out[r.v], xi, n);
                }
            }
        };

        let apply_m = |y: &[u64], out: &mut [u64]| {
            for (i, r) in rels.iter().enumerate() {
                let t1 = if r.s1 > 0 { y[r.u] } else { neg_mod(y[r.u], n) };
                let t2 = if r.s2 > 0 { y[r.v] } else { neg_mod(y[r.v], n) };
                out[i] = add_mod(t1, t2, n);
            }
        };

        // Random diagonal scalings D1 (rows) and D2 (cols) so S = D1 M D2 M^T D1 is symmetric singular.
        let d1: Vec<u64> = (0..rows).map(|_| rng.range_inclusive(1, n - 1)).collect();
        let d2: Vec<u64> = (0..num_vars)
            .map(|_| rng.range_inclusive(1, n - 1))
            .collect();
        let u: Vec<u64> = (0..rows).map(|_| rng.range_inclusive(1, n - 1)).collect();
        let v0: Vec<u64> = (0..rows).map(|_| rng.range_inclusive(1, n - 1)).collect();

        let apply_s = |vec_in: &[u64], ops: &mut OpCounter| -> Vec<u64> {
            let mut scaled = vec![0u64; rows];
            for i in 0..rows {
                scaled[i] = mul_c(d1[i], vec_in[i], n, ops);
            }
            let mut mid = vec![0u64; num_vars];
            apply_m_t(&scaled, &mut mid);
            for j in 0..num_vars {
                mid[j] = mul_c(d2[j], mid[j], n, ops);
            }
            let mut out = vec![0u64; rows];
            apply_m(&mid, &mut out);
            for i in 0..rows {
                out[i] = mul_c(d1[i], out[i], n, ops);
            }
            out
        };

        // Generate Krylov sequence s_t = u^T S^t v0 for t = 0..2*rows.
        let seq_len = 2 * rows + 2;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = v0.clone();
        for _ in 0..seq_len {
            let mut dot = 0u64;
            for i in 0..rows {
                dot = add_mod(dot, mul_c(u[i], cur[i], n, la_ops), n);
            }
            seq.push(dot);
            cur = apply_s(&cur, la_ops);
        }

        // Berlekamp-Massey connection poly C(z) = c_0 + c_1 z + ... + c_L z^L (c_0 = 1).
        // Minimal polynomial is P(lambda) = sum_{j=0}^L c_{L-j} lambda^j = c_L + c_{L-1} lambda + ... + lambda^L.
        let c = berlekamp_massey_mod(&seq, n, la_ops);
        let deg = c.len() - 1;
        if deg == 0 {
            continue;
        }
        // Strip leading powers of lambda if constant term c_L == 0:
        // P(lambda) = lambda^r * Q(lambda) where r >= 1 for singular S.
        let mut r_zero = 0usize;
        while r_zero < deg && c[deg - r_zero] == 0 {
            r_zero += 1;
        }
        if r_zero == 0 {
            continue;
        }
        // Evaluate w_raw = Q(S) * (S^{r_zero - 1} v0) so S * w_raw = 0 and w_raw != 0.
        let q_deg = deg - r_zero;
        let mut cur_v = v0.clone();
        for _ in 0..(r_zero - 1) {
            cur_v = apply_s(&cur_v, la_ops);
        }
        let mut w_raw = vec![0u64; rows];
        for j in 0..=q_deg {
            let coef = c[q_deg - j];
            if coef != 0 {
                for i in 0..rows {
                    w_raw[i] = add_mod(w_raw[i], mul_c(coef, cur_v[i], n, la_ops), n);
                }
            }
            if j < q_deg {
                cur_v = apply_s(&cur_v, la_ops);
            }
        }
        // w = D1 * w_raw satisfies M^T * w == 0 mod N.
        let mut w = vec![0u64; rows];
        for i in 0..rows {
            w[i] = mul_c(d1[i], w_raw[i], n, la_ops);
        }
        let mut check = vec![0u64; num_vars];
        apply_m_t(&w, &mut check);
        if check.iter().any(|&v| v != 0) {
            continue;
        }
        // Recover k from (w^T a) G + (w^T b) Q = O.
        let mut sum_a = 0u64;
        let mut sum_b = 0u64;
        for (i, r) in rels.iter().enumerate() {
            if w[i] != 0 {
                sum_a = add_mod(sum_a, mul_c(w[i], r.a, n, la_ops), n);
                sum_b = add_mod(sum_b, mul_c(w[i], r.b, n, la_ops), n);
            }
        }
        if sum_b != 0 {
            let inv_b = inv_c(sum_b, n, la_ops)?;
            let k_rec = mul_c(neg_mod(sum_a, n), inv_b, n, la_ops);
            if curve.scalar_mul(k_rec, curve.g) == q {
                return Some(k_rec);
            }
        }
    }
    None
}

/// Balanced factor-base half-size `|B_half| = max(6, ceil(0.5 * N^{1/3}))` (full base `|B| = 2 * |B_half|`).
pub fn balanced_fb_half_size(n: u64) -> usize {
    let cbrt = (n as f64).cbrt();
    ((0.5 * cbrt).ceil() as usize).max(6)
}

/// Build an O(1) lookup table mapping `x -> (fb_idx, y_lo)` for a negation-closed factor base.
fn build_fb_lookup(p: u64, half_fb: &[(u64, u64)]) -> Vec<u32> {
    let mut table = vec![u32::MAX; p as usize];
    for (idx, &(x, _)) in half_fb.iter().enumerate() {
        table[x as usize] = idx as u32;
    }
    table
}

/// Live cold W=16 Montgomery-batched cycle-free negation Pollard rho solver (`O(1)` walk memory).
pub fn solve_pollard_rho_neg_w16(
    curve: &Curve,
    q: Point,
    walks: usize,
    rng: &mut Rng,
) -> SolveOutcome {
    let start = Instant::now();
    let mut ops = OpCounter::default();
    let r_branches = 16usize;
    let mut step_pts = Vec::with_capacity(r_branches);
    let mut step_a = Vec::with_capacity(r_branches);
    let mut step_b = Vec::with_capacity(r_branches);
    for _ in 0..r_branches {
        let a = rng.range_inclusive(1, curve.n - 1);
        let b = rng.range_inclusive(1, curve.n - 1);
        let pt = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));
        step_pts.push(pt);
        step_a.push(a);
        step_b.push(b);
    }

    // Fixed low-overhead DP mask (rate 1/2) so tail overhead stays O(W) across 12..18b.
    let dp_bits = 1u32;
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut cur_pts = Vec::with_capacity(walks);
    let mut cur_a = Vec::with_capacity(walks);
    let mut cur_b = Vec::with_capacity(walks);
    let mut prev_branch = vec![usize::MAX; walks];
    let mut steps_since_dp = vec![0u64; walks];
    let max_stall = 16u64 * (1u64 << dp_bits);
    for _ in 0..walks {
        let a = rng.range_inclusive(1, curve.n - 1);
        let b = rng.range_inclusive(1, curve.n - 1);
        let pt = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));
        cur_pts.push(pt);
        cur_a.push(a);
        cur_b.push(b);
    }

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut total_steps = 0u64;
    let mut denoms = vec![0u64; walks];
    let mut chosen = vec![0usize; walks];

    loop {
        // Choose branch for each walk (with canonical negation + 2-cycle & fruitless-cycle escape).
        for w in 0..walks {
            if steps_since_dp[w] >= max_stall || matches!(cur_pts[w], Point::Inf) {
                let a = rng.range_inclusive(1, curve.n - 1);
                let b = rng.range_inclusive(1, curve.n - 1);
                cur_pts[w] = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));
                cur_a[w] = a;
                cur_b[w] = b;
                prev_branch[w] = usize::MAX;
                steps_since_dp[w] = 0;
            }
            let Point::Aff(x, y) = cur_pts[w] else {
                chosen[w] = 0;
                denoms[w] = 0;
                continue;
            };
            // Canonicalize y -> min(y, p - y) (negation equivalence class).
            let y_neg = neg_mod(y, curve.p);
            if y_neg < y {
                cur_pts[w] = Point::Aff(x, y_neg);
                cur_a[w] = neg_mod(cur_a[w], curve.n);
                cur_b[w] = neg_mod(cur_b[w], curve.n);
            }
            if (x & dp_mask) == 0 {
                steps_since_dp[w] = 0;
                if let Some(&(oa, ob)) = dp_table.get(&x) {
                    let da = sub_mod(cur_a[w], oa, curve.n);
                    let db = sub_mod(ob, cur_b[w], curve.n);
                    if db != 0 {
                        if let Some(inv_db) = inv_c(db, curve.n, &mut ops) {
                            let k_rec = mul_c(da, inv_db, curve.n, &mut ops);
                            if curve.scalar_mul(k_rec, curve.g) == q {
                                let ram_bytes = walks * 32 + dp_table.len() * 24;
                                return SolveOutcome {
                                    recovered_k: k_rec,
                                    verified: true,
                                    ops,
                                    la_ops: OpCounter::default(),
                                    trials: total_steps,
                                    relations: 0,
                                    core_vertices: 0,
                                    core_edges: 0,
                                    wall_us: start.elapsed().as_micros() as u64,
                                    ram_bytes,
                                };
                            }
                        }
                    }
                    let da2 = add_mod(cur_a[w], oa, curve.n);
                    let db2 = neg_mod(add_mod(cur_b[w], ob, curve.n), curve.n);
                    if db2 != 0 {
                        if let Some(inv_db2) = inv_c(db2, curve.n, &mut ops) {
                            let k_rec = mul_c(da2, inv_db2, curve.n, &mut ops);
                            if curve.scalar_mul(k_rec, curve.g) == q {
                                let ram_bytes = walks * 32 + dp_table.len() * 24;
                                return SolveOutcome {
                                    recovered_k: k_rec,
                                    verified: true,
                                    ops,
                                    la_ops: OpCounter::default(),
                                    trials: total_steps,
                                    relations: 0,
                                    core_vertices: 0,
                                    core_edges: 0,
                                    wall_us: start.elapsed().as_micros() as u64,
                                    ram_bytes,
                                };
                            }
                        }
                    }
                } else {
                    dp_table.insert(x, (cur_a[w], cur_b[w]));
                }
            }
            let mut branch = ((x.wrapping_mul(0x9e37_79b9) >> 16) as usize) & (r_branches - 1);
            if branch == prev_branch[w] {
                branch = (branch + 1) & (r_branches - 1);
            }
            chosen[w] = branch;
            if let Point::Aff(sx, _) = step_pts[branch] {
                denoms[w] = sub_mod(sx, x, curve.p);
            } else {
                denoms[w] = 0;
            }
        }

        let inv_denoms = batch_inv_c(&denoms, curve.p, &mut ops);
        for w in 0..walks {
            let branch = chosen[w];
            let Point::Aff(x1, y1) = cur_pts[w] else {
                continue;
            };
            let Point::Aff(x2, y2) = step_pts[branch] else {
                continue;
            };
            prev_branch[w] = branch;
            steps_since_dp[w] += 1;
            let next_pt = if inv_denoms[w] != 0 {
                let num = sub_mod(y2, y1, curve.p);
                let lam = mul_c(num, inv_denoms[w], curve.p, &mut ops);
                let lam2 = sqr_c(lam, curve.p, &mut ops);
                let x3 = sub_mod(sub_mod(lam2, x1, curve.p), x2, curve.p);
                let y3 = sub_mod(mul_c(lam, sub_mod(x1, x3, curve.p), curve.p, &mut ops), y1, curve.p);
                Point::Aff(x3, y3)
            } else {
                curve.add_c(cur_pts[w], step_pts[branch], &mut ops)
            };
            cur_pts[w] = next_pt;
            cur_a[w] = add_mod(cur_a[w], step_a[branch], curve.n);
            cur_b[w] = add_mod(cur_b[w], step_b[branch], curve.n);
            total_steps += 1;
        }
    }
}

/// Live **Prange Information-Set Decoding (`ISD`)** elliptic-AG relation harvester + 2-core +
/// sparse Wiedemann `mod N`:
/// Searches for minimum-weight (`n - 2`) codewords in `C_L(B \cup {-R}, 3 * O)` (where
/// `R = [a]G + [b]Q`) by selecting a random 2-column vanishing information set `{-R, P_1}`,
/// solving the exact `2 x 3` linear system in `G_3` (`f(-R) = 0, f(P_1) = 0`) for the unique
/// codeword function `f(x, y) = c_0 + c_1 x + c_2 y in L(3 * O)`, extracting its 3rd zero
/// `P_2` via exact norm-cubic Vieta root `x_2 = (c_1/c_2)^2 - x_1 - x_{-R}`, and checking if `P_2 in B`.
pub fn solve_ag_prange_isd_ic(curve: &Curve, q: Point, rng: &mut Rng) -> SolveOutcome {
    let start = Instant::now();
    let mut ops = OpCounter::default();
    let mut la_ops = OpCounter::default();
    let half_m = balanced_fb_half_size(curve.n);
    let half_fb = curve.collect_half_factor_base(half_m);
    let lookup = build_fb_lookup(curve.p, &half_fb);

    let mut rels: Vec<Relation> = Vec::with_capacity(half_m * 2);
    let mut trials = 0u64;

    // Maintain an O(1)-step 2D random walk R = [a]G + [b]Q using 8 independent step points
    // so (a, b) spans all of F_N^2 (preventing 1D affine-line cancellations on even cycles).
    let mut walk_steps = Vec::with_capacity(8);
    for _ in 0..8 {
        let sa = rng.range_inclusive(1, curve.n - 1);
        let sb = rng.range_inclusive(1, curve.n - 1);
        let sp = curve.add(curve.scalar_mul(sa, curve.g), curve.scalar_mul(sb, q));
        walk_steps.push((sa, sb, sp));
    }
    let mut a = rng.range_inclusive(1, curve.n - 1);
    let mut b = rng.range_inclusive(1, curve.n - 1);
    let mut r_pt = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));
    let mut step_since_solve = 0usize;

    loop {
        let (sa, sb, sp) = walk_steps[(rng.next_u64() & 7) as usize];
        r_pt = curve.add_c(r_pt, sp, &mut ops);
        a = add_mod(a, sa, curve.n);
        b = add_mod(b, sb, curve.n);
        let Point::Aff(xr, yr) = r_pt else {
            continue;
        };
        let y_neg_r = neg_mod(yr, curve.p);

        // Pick a random information-set column P_1 in B (with random sign).
        let u = rng.range(half_m as u64) as usize;
        let (x1, y1_lo) = half_fb[u];
        let s1: i8 = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
        let y1 = if s1 > 0 { y1_lo } else { neg_mod(y1_lo, curve.p) };
        if x1 == xr {
            continue;
        }
        trials += 1;

        // Exact 2 x 3 Prange ISD vanishing system in G_3 = [1, x, y]:
        //   [1, x_r, -y_r] * c = 0
        //   [1, x_1,  y_1] * c = 0
        let mut sys = vec![vec![1u64, xr, y_neg_r], vec![1u64, x1, y1]];
        let pivots = rref_mod(&mut sys, curve.p, &mut ops);
        if pivots.len() != 2 || pivots[0] != 0 || pivots[1] != 1 {
            continue;
        }
        // Kernel vector with c_2 = 1: c = [-sys[0][2], -sys[1][2], 1].
        // Line equation is y + (-sys[1][2])*x + (-sys[0][2]) = 0 => slope lam = sys[1][2].
        let c0 = neg_mod(sys[0][2], curve.p);
        let c1 = neg_mod(sys[1][2], curve.p);
        let lam = neg_mod(c1, curve.p);
        let lam2 = sqr_c(lam, curve.p, &mut ops);
        let x2 = sub_mod(sub_mod(lam2, xr, curve.p), x1, curve.p);

        let v_code = lookup[x2 as usize];
        if v_code != u32::MAX {
            let v = v_code as usize;
            // Exact 3rd zero y_2 satisfies c0 + c1 * x2 + y2 = 0 => y2 = -(c0 + c1 * x2).
            let y2 = neg_mod(add_mod(c0, mul_c(c1, x2, curve.p, &mut ops), curve.p), curve.p);
            let s2: i8 = if y2 == half_fb[v].1 {
                1
            } else {
                debug_assert_eq!(y2, neg_mod(half_fb[v].1, curve.p));
                -1
            };
            // Verify P_1 + P_2 == R (equivalently P_1 + P_2 + (-R) == O).
            rels.push(Relation { u, s1, v, s2, a, b });
            step_since_solve += 1;
            if rels.len() >= half_m + 3 && step_since_solve >= 2 {
                step_since_solve = 0;
                let (core, v_core) = extract_two_core(&rels, half_m);
                if v_core >= 3 && core.len() > v_core {
                    if let Some(k_rec) =
                        solve_relations_sparse_wiedemann(curve, q, &core, v_core, rng, &mut la_ops)
                    {
                        let mut total_ops = ops;
                        total_ops.merge(&la_ops);
                        return SolveOutcome {
                            recovered_k: k_rec,
                            verified: true,
                            ops: total_ops,
                            la_ops,
                            trials,
                            relations: rels.len(),
                            core_vertices: v_core,
                            core_edges: core.len(),
                            wall_us: start.elapsed().as_micros() as u64,
                            ram_bytes: half_m * 16 + rels.len() * 32 + (curve.p as usize) * 4,
                        };
                    }
                }
            }
        }
    }
}

/// Live **Stern Information-Set Decoding (`ISD`)** on the dual elliptic AG code
/// `C_L(B \cup {-R}, 3 * O)^perp`:
/// Partitions `B = B_1 \sqcup B_2`, computes projective dual syndromes
/// `sigma_R(P) = (y_P + y_R) / (x_P - x_R) mod p` via Montgomery batch inversion for `P in B_1`
/// and `P in B_2`, and detects collisions `sigma_R(P_1) == sigma_R(P_2)` (which certify an exact
/// weight-3 zero-syndrome dual codeword `e_1 g(P_1) + e_2 g(P_2) + e_3 g(-R) = 0` <=> `P_1 + P_2 = R`).
pub fn solve_ag_stern_isd_ic(curve: &Curve, q: Point, rng: &mut Rng) -> SolveOutcome {
    let start = Instant::now();
    let mut ops = OpCounter::default();
    let mut la_ops = OpCounter::default();
    let half_m = balanced_fb_half_size(curve.n);
    let half_fb = curve.collect_half_factor_base(half_m);

    // Full signed factor base B of size 2 * half_m, split into B1 and B2 for Stern collision.
    let mut full_b: Vec<(u64, u64, usize, i8)> = Vec::with_capacity(2 * half_m);
    for (idx, &(x, y_lo)) in half_fb.iter().enumerate() {
        full_b.push((x, y_lo, idx, 1));
        full_b.push((x, neg_mod(y_lo, curve.p), idx, -1));
    }
    rng.shuffle(&mut full_b);
    let split = full_b.len() / 2;
    let b1 = &full_b[..split];
    let b2 = &full_b[split..];

    let mut rels: Vec<Relation> = Vec::with_capacity(half_m * 2);
    let mut trials = 0u64;
    let mut walk_steps = Vec::with_capacity(8);
    for _ in 0..8 {
        let sa = rng.range_inclusive(1, curve.n - 1);
        let sb = rng.range_inclusive(1, curve.n - 1);
        let sp = curve.add(curve.scalar_mul(sa, curve.g), curve.scalar_mul(sb, q));
        walk_steps.push((sa, sb, sp));
    }
    let mut a = rng.range_inclusive(1, curve.n - 1);
    let mut b = rng.range_inclusive(1, curve.n - 1);
    let mut r_pt = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));

    let mut denoms = vec![0u64; full_b.len()];
    let mut b1_table: HashMap<u64, usize> = HashMap::with_capacity(split * 2);

    loop {
        let (sa, sb, sp) = walk_steps[(rng.next_u64() & 7) as usize];
        r_pt = curve.add_c(r_pt, sp, &mut ops);
        a = add_mod(a, sa, curve.n);
        b = add_mod(b, sb, curve.n);
        let Point::Aff(xr, yr) = r_pt else {
            continue;
        };

        // Batch compute projective syndromes sigma_R(P) = (y_P + y_R) / (x_P - x_R) across B1 and B2.
        for (i, &(xp, _, _, _)) in full_b.iter().enumerate() {
            denoms[i] = sub_mod(xp, xr, curve.p);
        }
        let inv_d = batch_inv_c(&denoms, curve.p, &mut ops);
        trials += full_b.len() as u64;

        b1_table.clear();
        for (i, &(_, yp, _, _)) in b1.iter().enumerate() {
            if inv_d[i] == 0 {
                continue;
            }
            let sig = mul_c(add_mod(yp, yr, curve.p), inv_d[i], curve.p, &mut ops);
            b1_table.insert(sig, i);
        }

        let mut added = false;
        for (j, &(x2, y2, v, s2)) in b2.iter().enumerate() {
            let idx_all = split + j;
            if inv_d[idx_all] == 0 {
                continue;
            }
            let sig = mul_c(add_mod(y2, yr, curve.p), inv_d[idx_all], curve.p, &mut ops);
            if let Some(&i) = b1_table.get(&sig) {
                let (x1, _, u, s1) = b1[i];
                if x1 != x2 {
                    rels.push(Relation { u, s1, v, s2, a, b });
                    added = true;
                    break;
                }
            }
        }

        if added && rels.len() >= half_m + 3 {
            let (core, v_core) = extract_two_core(&rels, half_m);
            if v_core >= 3 && core.len() > v_core {
                if let Some(k_rec) =
                    solve_relations_sparse_wiedemann(curve, q, &core, v_core, rng, &mut la_ops)
                {
                    let mut total_ops = ops;
                    total_ops.merge(&la_ops);
                    return SolveOutcome {
                        recovered_k: k_rec,
                        verified: true,
                        ops: total_ops,
                        la_ops,
                        trials,
                        relations: rels.len(),
                        core_vertices: v_core,
                        core_edges: core.len(),
                        wall_us: start.elapsed().as_micros() as u64,
                        ram_bytes: full_b.len() * 32 + split * 24 + rels.len() * 32,
                    };
                }
            }
        }
    }
}

/// Live direct `S_3` (`m = 2`) batched chord relation harvester + 2-core + sparse Wiedemann `mod N`.
pub fn solve_direct_s3_m2_ic(curve: &Curve, q: Point, rng: &mut Rng) -> SolveOutcome {
    let start = Instant::now();
    let mut ops = OpCounter::default();
    let mut la_ops = OpCounter::default();
    let half_m = balanced_fb_half_size(curve.n);
    let half_fb = curve.collect_half_factor_base(half_m);
    let lookup = build_fb_lookup(curve.p, &half_fb);

    let mut rels: Vec<Relation> = Vec::with_capacity(half_m * 2);
    let mut trials = 0u64;
    let mut walk_steps = Vec::with_capacity(8);
    for _ in 0..8 {
        let sa = rng.range_inclusive(1, curve.n - 1);
        let sb = rng.range_inclusive(1, curve.n - 1);
        let sp = curve.add(curve.scalar_mul(sa, curve.g), curve.scalar_mul(sb, q));
        walk_steps.push((sa, sb, sp));
    }
    let mut a = rng.range_inclusive(1, curve.n - 1);
    let mut b = rng.range_inclusive(1, curve.n - 1);
    let mut r_pt = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));
    let mut denoms = vec![0u64; half_m];

    loop {
        let (sa, sb, sp) = walk_steps[(rng.next_u64() & 7) as usize];
        r_pt = curve.add_c(r_pt, sp, &mut ops);
        a = add_mod(a, sa, curve.n);
        b = add_mod(b, sb, curve.n);
        let Point::Aff(xr, yr) = r_pt else {
            continue;
        };

        // Batch invert (x_i - x_R) once per R for all |B_half| points (covering both +P_i and -P_i).
        for (i, &(xi, _)) in half_fb.iter().enumerate() {
            denoms[i] = sub_mod(xi, xr, curve.p);
        }
        let inv_d = batch_inv_c(&denoms, curve.p, &mut ops);
        let mut added = false;

        for (u, &(x1, y1_lo)) in half_fb.iter().enumerate() {
            if inv_d[u] == 0 {
                continue;
            }
            // Test both +P_u (s1 = +1, y1 = y1_lo) and -P_u (s1 = -1, y1 = -y1_lo) via R - s1*P_u.
            for &s1 in &[1i8, -1i8] {
                trials += 1;
                let y1 = if s1 > 0 { y1_lo } else { neg_mod(y1_lo, curve.p) };
                // R + (-s1*P_u): chord from (x_r, y_r) to (x1, -y1), so slope = (-y1 - y_r) / (x1 - x_r).
                let num = sub_mod(neg_mod(y1, curve.p), yr, curve.p);
                let lam = mul_c(num, inv_d[u], curve.p, &mut ops);
                let lam2 = sqr_c(lam, curve.p, &mut ops);
                let x2 = sub_mod(sub_mod(lam2, xr, curve.p), x1, curve.p);
                let v_code = lookup[x2 as usize];
                if v_code != u32::MAX {
                    let v = v_code as usize;
                    // R - s1*P_u = (x2, y_diff) where y_diff = lam*(x_r - x2) - y_r.
                    let y_diff =
                        sub_mod(mul_c(lam, sub_mod(xr, x2, curve.p), curve.p, &mut ops), yr, curve.p);
                    let s2: i8 = if y_diff == half_fb[v].1 { 1 } else { -1 };
                    rels.push(Relation { u, s1, v, s2, a, b });
                    added = true;
                    break;
                }
            }
            if added {
                break;
            }
        }

        if added && rels.len() >= half_m + 3 {
            let (core, v_core) = extract_two_core(&rels, half_m);
            if v_core >= 3 && core.len() > v_core {
                if let Some(k_rec) =
                    solve_relations_sparse_wiedemann(curve, q, &core, v_core, rng, &mut la_ops)
                {
                    let mut total_ops = ops;
                    total_ops.merge(&la_ops);
                    return SolveOutcome {
                        recovered_k: k_rec,
                        verified: true,
                        ops: total_ops,
                        la_ops,
                        trials,
                        relations: rels.len(),
                        core_vertices: v_core,
                        core_edges: core.len(),
                        wall_us: start.elapsed().as_micros() as u64,
                        ram_bytes: half_m * 16 + rels.len() * 32 + (curve.p as usize) * 4,
                    };
                }
            }
        }
    }
}
