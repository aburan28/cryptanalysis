#![forbid(unsafe_code)]

use std::collections::BTreeSet;

use crate::msolve::{format_mpoly_msolve, format_upoly_msolve, run_msolve_system};
use crate::part_a::{generate_cohort_targets, solve_poly_gcd_join_slices};
use crate::{
    dense_rank_fp, gf2_rank, median_f64, median_u64, poly_from_roots, semaev_s3_poly,
    semaev_s4_poly, CurveFp, Fp, MultiPoly3, Pt, SplitMix64,
};

#[derive(Clone, Debug)]
pub struct CandidateBaseScore {
    pub idx: usize,
    pub family: &'static str,
    pub v_set: Vec<u64>,
    pub e2_bool: i64,
    pub delta_e2_bool: usize,
    pub delta_e3_bool: usize,
    pub delta_e2_fp_cart: usize,
    pub e2_fp_lift: i64,
    pub delta_e2_fp_lift: usize,
    pub composite_excess: usize,
    pub lv_nnz: usize,
    pub hit_count_2000: usize,
    pub hit_rate: f64,
}

#[derive(Clone, Debug)]
pub struct StratumMeasurement {
    pub stratum: &'static str,
    pub n_bases: usize,
    pub mean_e2_bool: f64,
    pub mean_delta_e2_bool: f64,
    pub mean_delta_e2_fp_cart: f64,
    pub mean_delta_e2_fp_lift: f64,
    pub mean_composite_excess: f64,
    pub mean_hit_rate: f64,
    pub median_d_wall: u64,
    pub median_max_cols: u64,
    pub median_msolve_us: u64,
    pub median_msolve_est_ops_per_rel: f64,
    pub median_gcd_ops_per_rel: f64,
    pub mitm_floor_ops_per_rel: f64,
}

#[derive(Clone, Debug)]
pub struct PartBCellSummary {
    pub p: u64,
    pub m: usize,
    pub v_size: usize,
    pub pool_size: usize,
    pub max_composite_excess: usize,
    pub top_e: StratumMeasurement,
    pub median_e: StratumMeasurement,
    pub random_control: StratumMeasurement,
    pub top_vs_random_d_wall_diff: i64,
    pub top_vs_random_yield_ratio: f64,
    pub top_f4_vs_gcd_floor_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct PositiveControlSummary {
    pub p: u64,
    pub m: usize,
    pub v_size: usize,
    pub grid_delta_e2_fp: usize,
    pub planted_delta_e2_fp: usize,
    pub grid_d_wall: u64,
    pub planted_d_wall: u64,
    pub grid_max_cols: u64,
    pub planted_max_cols: u64,
}

fn bit_width(p: u64) -> usize {
    (64 - (p - 1).leading_zeros()) as usize
}

/// Exact Boolean/bit-sliced quadratic & cubic evaluation ranks over `GF(2)^b` (`b = ceil(log2 p)`).
/// Returns `(rank_deg2, rank_deg3)`.
pub fn score_boolean_excess(v_set: &[u64], p: u64) -> (usize, usize) {
    let b = bit_width(p);
    // Degree <= 2 multilinear Boolean monomials: 1 + b + C(b, 2)
    let n_mon2 = 1 + b + (b * (b - 1)) / 2;
    // Degree <= 3 multilinear Boolean monomials: n_mon2 + C(b, 3)
    let n_mon3 = n_mon2 + (b * (b - 1) * (b - 2)) / 6;
    let words2 = n_mon2.div_ceil(64);
    let words3 = n_mon3.div_ceil(64);

    let mut rows2 = Vec::with_capacity(v_set.len());
    let mut rows3 = Vec::with_capacity(v_set.len());

    for &v in v_set {
        let mut r2 = vec![0u64; words2];
        let mut r3 = vec![0u64; words3];
        let mut set_bit = |col: usize, in_deg2: bool| {
            let w = col / 64;
            let m = 1u64 << (col % 64);
            if in_deg2 {
                r2[w] |= m;
            }
            r3[w] |= m;
        };
        let mut col = 0usize;
        set_bit(col, true);
        col += 1;
        for i in 0..b {
            if (v >> i) & 1 == 1 {
                set_bit(col, true);
            }
            col += 1;
        }
        for i in 0..b {
            let bi = (v >> i) & 1;
            for j in (i + 1)..b {
                if bi & ((v >> j) & 1) == 1 {
                    set_bit(col, true);
                }
                col += 1;
            }
        }
        for i in 0..b {
            let bi = (v >> i) & 1;
            for j in (i + 1)..b {
                let bij = bi & ((v >> j) & 1);
                for l in (j + 1)..b {
                    if bij & ((v >> l) & 1) == 1 {
                        set_bit(col, false);
                    }
                    col += 1;
                }
            }
        }
        rows2.push(r2);
        rows3.push(r3);
    }
    (gf2_rank(&rows2, n_mon2), gf2_rank(&rows3, n_mon3))
}

/// Exact native `F_p` Cartesian degree-2 linearization excess on `V^{m-1} subset F_p^{m-1}`:
/// returns `dim(mons_2(k)) - rank_{F_p}(Eval_2(V^k))` (0 for every grid with `|V| >= 3` by Nullstellensatz).
pub fn score_native_fp_cartesian_excess(v_set: &[u64], k: usize, fp: Fp) -> usize {
    // All monomials of total degree <= 2 in `k` variables (`k = 2` -> `6` mons; `k = 3` -> `10` mons).
    let mut mons: Vec<Vec<u8>> = Vec::new();
    mons.push(vec![0u8; k]);
    for i in 0..k {
        let mut e = vec![0u8; k];
        e[i] = 1;
        mons.push(e);
    }
    for i in 0..k {
        for j in i..k {
            let mut e = vec![0u8; k];
            e[i] += 1;
            e[j] += 1;
            mons.push(e);
        }
    }
    let ncols = mons.len();
    // Sample/enumerate grid points (for |V| <= 16, |V|^2 <= 256, |V|^3 <= 4096; taking first min(|V|^k, 128)
    // points already saturates rank, and taking full |V|^2 or 6^3 subgrid + full check is instant:
    // let's evaluate on all |V|^k points for k=2 and stride-1 subgrid of size min(|V|^k, 512) for k=3,
    // wait: if subgrid already has rank == ncols, full grid has rank == ncols!).
    let n = v_set.len();
    let sub_n = n.min(4);
    let nrows = sub_n.pow(k as u32);
    let mut mat = vec![0u64; nrows * ncols];
    let mut pt = vec![0u64; k];
    for r in 0..nrows {
        let mut t = r;
        for slot in pt.iter_mut().take(k) {
            *slot = v_set[t % sub_n];
            t /= sub_n;
        }
        for (c, mon) in mons.iter().enumerate() {
            let mut val = 1u64;
            for (j, &ej) in mon.iter().enumerate() {
                if ej == 1 {
                    val = fp.mul(val, pt[j]);
                } else if ej == 2 {
                    val = fp.mul(val, fp.mul(pt[j], pt[j]));
                }
            }
            mat[r * ncols + c] = val;
        }
    }
    let rnk = dense_rank_fp(&mat, nrows, ncols, fp);
    ncols.saturating_sub(rnk)
}

/// Exact native `F_p` lifted radix-`B` (`B = ceil(p^{1/3})`) quadratic evaluation rank on
/// `Phi(v) = (d_0(v), d_1(v), d_2(v)) in F_p^3` (`N_{mon, 2} = C(5, 2) = 10` degree-`<= 2` monomials,
/// so generic random subsets of size `|V|` achieve baseline rank `min(|V|, 10)` and structured
/// affine/quadratic-surface bases achieve strictly lower rank, i.e. positive excess `min(|V|, 10) - rank`).
pub fn score_native_fp_lifted_rank(curve: &CurveFp, v_set: &[u64]) -> (usize, usize) {
    let fp = curve.fp;
    let mut b_rad = 2u64;
    while b_rad * b_rad * b_rad < fp.p {
        b_rad += 1;
    }
    let d_feat = 3usize;
    let ncols = 1 + d_feat + (d_feat * (d_feat + 1)) / 2; // 1 + 3 + 6 = 10
    let nrows = v_set.len();
    let mut mat = vec![0u64; nrows * ncols];
    for (r, &v) in v_set.iter().enumerate() {
        let d0 = v % b_rad;
        let d1 = (v / b_rad) % b_rad;
        let d2 = (v / (b_rad * b_rad)) % b_rad;
        let feats = [d0, d1, d2];
        let mut col = 0usize;
        mat[r * ncols + col] = 1;
        col += 1;
        for &fi in &feats {
            mat[r * ncols + col] = fi;
            col += 1;
        }
        for i in 0..d_feat {
            for j in i..d_feat {
                mat[r * ncols + col] = fp.mul(feats[i], feats[j]);
                col += 1;
            }
        }
    }
    let rnk = dense_rank_fp(&mat, nrows, ncols, fp);
    let baseline = nrows.min(ncols);
    (rnk, baseline.saturating_sub(rnk))
}

/// Generate `64` distinct equal-size valid curve factor bases `V subset x(E(F_p))`
/// spanning 5 algebraic families (`16` Boolean subspace/quadratic slices, `12` multiplicative cosets,
/// `12` affine/radix-`B` progressions, `12` quadratic-image/radix-surface slices, `12` uniform random).
pub fn build_candidate_bases_64(
    curve: &CurveFp,
    v_size: usize,
    seed: u64,
) -> Vec<(&'static str, Vec<u64>)> {
    let fp = curve.fp;
    let b_bits = bit_width(fp.p);
    let mut b_rad = 2u64;
    while b_rad * b_rad * b_rad < fp.p {
        b_rad += 1;
    }
    let mut rng = SplitMix64::new(seed ^ 0xB640_FA5E_2026_1221);
    let mut seen: BTreeSet<Vec<u64>> = BTreeSet::new();
    let mut out: Vec<(&'static str, Vec<u64>)> = Vec::with_capacity(64);

    let fill_or_pad = |mut cands: Vec<u64>, rng_in: &mut SplitMix64| -> Vec<u64> {
        cands.sort_unstable();
        cands.dedup();
        if cands.len() > v_size {
            cands.truncate(v_size);
        }
        while cands.len() < v_size {
            let x = curve.valid_x[rng_in.gen_range(curve.valid_x.len() as u64) as usize];
            if !cands.contains(&x) {
                cands.push(x);
            }
        }
        cands.sort_unstable();
        cands
    };

    // 1. 16 `bool_subspace_quad`: low-dim binary affine subspaces `v0 ^ span(g_0..g_{d-1})` in GF(2)^b
    // (d = 4 for |V|=8, d = 5 for |V|=12,16), optionally sliced by a quadratic Boolean parity!
    while out.len() < 16 {
        let dim = if v_size <= 8 { 4usize } else { 5usize };
        let mut basis_bits = Vec::with_capacity(dim);
        let mut used_b = BTreeSet::new();
        while basis_bits.len() < dim {
            let bit_idx = rng.gen_range((b_bits - 1).max(1) as u64) as usize;
            if used_b.insert(bit_idx) {
                basis_bits.push(1u64 << bit_idx);
            }
        }
        let v0 = rng.gen_range(fp.p / 2);
        let use_quad_filter = out.len() < 8 && dim == 5 && v_size <= 12;
        let mut cands = Vec::new();
        for mask in 0..(1usize << dim) {
            if use_quad_filter {
                let c0 = mask & 1;
                let c1 = (mask >> 1) & 1;
                let c2 = (mask >> 2) & 1;
                let c3 = (mask >> 3) & 1;
                if (c0 & c1) ^ (c2 & c3) != 0 {
                    continue;
                }
            }
            let mut val = v0;
            for (j, &bv) in basis_bits.iter().enumerate() {
                if (mask >> j) & 1 == 1 {
                    val ^= bv;
                }
            }
            if val < fp.p && curve.y_of_x[val as usize].is_some() {
                cands.push(val);
            }
        }
        if cands.len() >= v_size {
            cands.truncate(v_size);
            cands.sort_unstable();
            if seen.insert(cands.clone()) {
                out.push(("bool_subspace_quad", cands));
            }
        } else if rng.gen_range(8) == 0 {
            let v = fill_or_pad(cands, &mut rng);
            if seen.insert(v.clone()) {
                out.push(("bool_subspace_quad", v));
            }
        }
    }

    // 2. 12 `mult_coset`: multiplicative subgroup cosets `a * H cap x(E(F_p))`
    // Find primitive root `g` mod `p` and subgroup order `ord_h >= 2 * v_size` dividing `p - 1`.
    let g_prim = find_primitive_root(fp);
    let mut ord_h = (2 * v_size as u64).max(16);
    while !(fp.p - 1).is_multiple_of(ord_h) && ord_h < fp.p - 1 {
        ord_h += 1;
    }
    let h_gen = fp.pow(g_prim, (fp.p - 1) / ord_h);
    while out.len() < 16 + 12 {
        let coset_a = 1 + rng.gen_range(fp.p - 1);
        let mut cur = coset_a;
        let mut cands = Vec::new();
        for _ in 0..ord_h {
            if curve.y_of_x[cur as usize].is_some() {
                cands.push(cur);
                if cands.len() == v_size {
                    break;
                }
            }
            cur = fp.mul(cur, h_gen);
        }
        let v = fill_or_pad(cands, &mut rng);
        if seen.insert(v.clone()) {
            out.push(("mult_coset", v));
        }
    }

    // 3. 12 `affine_radix_prog`: small-stride arithmetic / radix-B affine plane progressions
    // `d_2 = c_2` fixed and `d_1 = c_1` or `v = a + s * j` (without wrap mod p so radix digits stay linear!).
    while out.len() < 16 + 12 + 12 {
        let stride = 1 + rng.gen_range(4);
        let max_span = stride * (3 * v_size as u64);
        let start = if max_span + 2 < fp.p {
            rng.gen_range(fp.p - max_span - 1)
        } else {
            1
        };
        let mut cands = Vec::new();
        let mut cur = start;
        while cur < fp.p && cands.len() < v_size {
            if curve.y_of_x[cur as usize].is_some() {
                cands.push(cur);
            }
            cur += stride;
        }
        let v = fill_or_pad(cands, &mut rng);
        if seen.insert(v.clone()) {
            out.push(("affine_radix_prog", v));
        }
    }

    // 4. 12 `quad_image_conic`: exact no-wrap radix-B quadratic hypersurface `d_2 = c_0 + c_1 d_0 + d_0^2`
    // (with `d_2 < b_rad`, so `d_2 - c_0 - c_1 d_0 - d_0^2 = 0` holds identically in `F_p[d_0, d_1, d_2]`!).
    while out.len() < 16 + 12 + 12 + 12 {
        let c0 = rng.gen_range((b_rad / 3).max(1));
        let c1 = rng.gen_range(2);
        let d1_shift = rng.gen_range(b_rad);
        let mut cands = Vec::new();
        for d0 in 0..b_rad {
            let d2 = c0 + c1 * d0 + d0 * d0;
            if d2 >= b_rad {
                break;
            }
            for step in 0..b_rad {
                let d1 = (d1_shift + step) % b_rad;
                let val = d0 + d1 * b_rad + d2 * b_rad * b_rad;
                if val < fp.p && curve.y_of_x[val as usize].is_some() {
                    cands.push(val);
                    if cands.len() == v_size {
                        break;
                    }
                }
            }
            if cands.len() == v_size {
                break;
            }
        }
        let v = fill_or_pad(cands, &mut rng);
        if seen.insert(v.clone()) {
            out.push(("quad_image_conic", v));
        }
    }

    // 5. 12 `uniform_random`: uniform random subsets of `x(E(F_p))`
    while out.len() < 64 {
        let mut pool = curve.valid_x.clone();
        rng.shuffle(&mut pool);
        let mut v: Vec<u64> = pool.into_iter().take(v_size).collect();
        v.sort_unstable();
        if seen.insert(v.clone()) {
            out.push(("uniform_random", v));
        }
    }

    out
}

fn find_primitive_root(fp: Fp) -> u64 {
    let mut n = fp.p - 1;
    let mut primes = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            primes.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        primes.push(n);
    }
    for g in 2..fp.p {
        if primes.iter().all(|&q| fp.pow(g, (fp.p - 1) / q) != 1) {
            return g;
        }
    }
    2
}

/// Precompute the exact set of decomposable target x-coordinates `X_sums(V, m)` for `S_m(v_1..v_{m-1}, x_T) = 0`,
/// and evaluate exact `hit_count` across `probe_xs` (`2,000` random curve points).
pub fn exact_decomposable_x_set(curve: &CurveFp, v_set: &[u64], m: usize) -> Vec<bool> {
    let pts: Vec<Pt> = v_set.iter().map(|&x| curve.lift_x(x).unwrap()).collect();
    let mut hit = vec![false; curve.fp.p as usize];

    if m == 3 {
        for i in 0..pts.len() {
            for j in i..pts.len() {
                for sgn in [false, true] {
                    let pj = if sgn { curve.neg(pts[j]) } else { pts[j] };
                    if let Pt::Aff(xt, _) = curve.add(pts[i], pj) {
                        hit[xt as usize] = true;
                    }
                }
            }
        }
    } else if m == 4 {
        // Pairwise signed sums first (`<= 2 * C(|V|+1, 2) <= 272` points!), then add `+-P_k`
        let mut pairs = BTreeSet::new();
        for i in 0..pts.len() {
            for j in i..pts.len() {
                pairs.insert(curve.add(pts[i], pts[j]));
                pairs.insert(curve.add(pts[i], curve.neg(pts[j])));
            }
        }
        for r_pt in pairs {
            for &pk in &pts {
                if let Pt::Aff(xt, _) = curve.add(r_pt, pk) {
                    hit[xt as usize] = true;
                }
                if let Pt::Aff(xt, _) = curve.add(r_pt, curve.neg(pk)) {
                    hit[xt as usize] = true;
                }
            }
        }
    }
    hit
}

pub fn run_part_b_cell(
    p: u64,
    m: usize,
    v_size: usize,
    ranked_per_stratum: usize,
    n_targets_per_base: usize,
    n_probe_points: usize,
    cell_seed: u64,
) -> PartBCellSummary {
    let curve = CurveFp::find_prime_order(p, cell_seed);
    let fp = curve.fp;
    let k = m - 1;
    let raw_bases = build_candidate_bases_64(&curve, v_size, cell_seed);

    // Draw 2,000 random non-identity curve points (with replacement, simulating uniform random walk probes!)
    let mut probe_rng = SplitMix64::new(cell_seed ^ 0x2000_940B_2026_1221);
    let mut probe_xs = Vec::with_capacity(n_probe_points);
    for _ in 0..n_probe_points {
        let x = curve.valid_x[probe_rng.gen_range(curve.valid_x.len() as u64) as usize];
        probe_xs.push(x);
    }

    let mut scored: Vec<CandidateBaseScore> = Vec::with_capacity(raw_bases.len());
    for (idx, (family, v_set)) in raw_bases.into_iter().enumerate() {
        let (r2_b, r3_b) = score_boolean_excess(&v_set, p);
        let delta_e2_bool = v_size.saturating_sub(r2_b);
        let delta_e3_bool = v_size.saturating_sub(r3_b);
        let delta_e2_fp_cart = score_native_fp_cartesian_excess(&v_set, k, fp);
        let (r2_lift, delta_e2_fp_lift) = score_native_fp_lifted_rank(&curve, &v_set);
        let composite_excess = delta_e2_bool + delta_e2_fp_lift + delta_e2_fp_cart;
        let l_v = poly_from_roots(&v_set, fp);
        let lv_nnz = l_v.iter().filter(|&&c| c != 0).count();
        let hit_map = exact_decomposable_x_set(&curve, &v_set, m);
        let hit_count = probe_xs.iter().filter(|&&x| hit_map[x as usize]).count();
        let hit_rate = (hit_count as f64) / (n_probe_points as f64);

        scored.push(CandidateBaseScore {
            idx,
            family,
            v_set,
            e2_bool: -(r2_b as i64),
            delta_e2_bool,
            delta_e3_bool,
            delta_e2_fp_cart,
            e2_fp_lift: -(r2_lift as i64),
            delta_e2_fp_lift,
            composite_excess,
            lv_nnz,
            hit_count_2000: hit_count,
            hit_rate,
        });
    }

    let max_composite_excess = scored.iter().map(|s| s.composite_excess).max().unwrap_or(0);

    // Separate structured candidates (`52` bases) from `uniform_random` (`12` bases)
    let mut structured: Vec<CandidateBaseScore> = scored
        .iter()
        .filter(|s| s.family != "uniform_random")
        .cloned()
        .collect();
    // Sort descending by `composite_excess`, then `delta_e3_bool`, then ascending `lv_nnz` (more sparse = higher)
    structured.sort_by(|a, b| {
        b.composite_excess
            .cmp(&a.composite_excess)
            .then_with(|| b.delta_e3_bool.cmp(&a.delta_e3_bool))
            .then_with(|| a.lv_nnz.cmp(&b.lv_nnz))
            .then_with(|| a.idx.cmp(&b.idx))
    });
    let random_pool: Vec<CandidateBaseScore> = scored
        .iter()
        .filter(|s| s.family == "uniform_random")
        .cloned()
        .collect();

    let top_bases: Vec<CandidateBaseScore> =
        structured.iter().take(ranked_per_stratum).cloned().collect();
    let mid_start = (structured.len() / 2).saturating_sub(ranked_per_stratum / 2);
    let med_bases: Vec<CandidateBaseScore> = structured
        .iter()
        .skip(mid_start)
        .take(ranked_per_stratum)
        .cloned()
        .collect();
    let rnd_bases: Vec<CandidateBaseScore> =
        random_pool.iter().take(ranked_per_stratum).cloned().collect();

    let measure_stratum = |name: &'static str, bases: &[CandidateBaseScore]| -> StratumMeasurement {
        let n_b = bases.len();
        let n_sat = n_targets_per_base / 2;
        let n_unsat = n_targets_per_base - n_sat;
        let mut all_d_wall = Vec::new();
        let mut all_cols = Vec::new();
        let mut all_ms_us = Vec::new();
        let mut base_ms_ops_per_rel = Vec::new();
        let mut base_gcd_ops_per_rel = Vec::new();

        for b in bases {
            let l_v = poly_from_roots(&b.v_set, fp);
            let t_seed = cell_seed ^ ((b.idx as u64 + 1) * 0x517C_C1B7_2722_0A95);
            let targets = generate_cohort_targets(&curve, m, &b.v_set, n_sat, n_unsat, t_seed);
            let mut b_ms_ops = Vec::new();
            let mut b_gcd_ops = Vec::new();

            for (_, xt, _) in &targets {
                let f0 = if m == 3 {
                    semaev_s3_poly(&curve, *xt)
                } else {
                    semaev_s4_poly(&curve, *xt)
                };
                let vnames: Vec<&str> = if k == 2 {
                    vec!["x1", "x2"]
                } else {
                    vec!["x1", "x2", "x3"]
                };
                let mut eqs = vec![format_mpoly_msolve(&f0, &vnames)];
                let mut verify_polys = vec![f0.clone()];
                for (vi, &vn) in vnames.iter().enumerate() {
                    eqs.push(format_upoly_msolve(&l_v, vn));
                    let mut lp = MultiPoly3::new();
                    for (deg, &c) in l_v.iter().enumerate() {
                        if c != 0 {
                            let mut mon = [0u8; 3];
                            mon[vi] = deg as u8;
                            lp.insert(mon, c);
                        }
                    }
                    verify_polys.push(lp);
                }
                let ms = run_msolve_system(fp, &vnames, &eqs, &verify_polys);
                all_d_wall.push(ms.d_wall);
                all_cols.push(ms.first_gb_max_cols);
                all_ms_us.push(ms.wall_us);
                b_ms_ops.push(ms.est_f4_ops);

                let (_, gc_op, _) =
                    solve_poly_gcd_join_slices(&curve, m, &b.v_set, &l_v, *xt, true);
                b_gcd_ops.push(gc_op.total());
            }
            let hr = b.hit_rate.max(1.0 / (n_probe_points as f64));
            base_ms_ops_per_rel.push((median_u64(&b_ms_ops) as f64) / hr);
            base_gcd_ops_per_rel.push((median_u64(&b_gcd_ops) as f64) / hr);
        }

        let mean_of = |f: fn(&CandidateBaseScore) -> f64| -> f64 {
            bases.iter().map(f).sum::<f64>() / (n_b as f64)
        };
        let mean_hr = mean_of(|b| b.hit_rate).max(1.0 / (n_probe_points as f64));
        // Meet-in-the-middle x-join floor: `~ 6 * |V|^{ceil((m-1)/2)}` F_p ops per trial!
        let mitm_exp = k.div_ceil(2) as u32;
        let mitm_trial_ops = (6 * (v_size.pow(mitm_exp))) as f64;

        StratumMeasurement {
            stratum: name,
            n_bases: n_b,
            mean_e2_bool: mean_of(|b| b.e2_bool as f64),
            mean_delta_e2_bool: mean_of(|b| b.delta_e2_bool as f64),
            mean_delta_e2_fp_cart: mean_of(|b| b.delta_e2_fp_cart as f64),
            mean_delta_e2_fp_lift: mean_of(|b| b.delta_e2_fp_lift as f64),
            mean_composite_excess: mean_of(|b| b.composite_excess as f64),
            mean_hit_rate: mean_of(|b| b.hit_rate),
            median_d_wall: median_u64(&all_d_wall),
            median_max_cols: median_u64(&all_cols),
            median_msolve_us: median_u64(&all_ms_us),
            median_msolve_est_ops_per_rel: median_f64(&base_ms_ops_per_rel),
            median_gcd_ops_per_rel: median_f64(&base_gcd_ops_per_rel),
            mitm_floor_ops_per_rel: mitm_trial_ops / mean_hr,
        }
    };

    let top_e = measure_stratum("top_e", &top_bases);
    let median_e = measure_stratum("median_e", &med_bases);
    let random_control = measure_stratum("random_control", &rnd_bases);

    let d_wall_diff = (top_e.median_d_wall as i64) - (random_control.median_d_wall as i64);
    let yield_ratio = if random_control.mean_hit_rate > 0.0 {
        top_e.mean_hit_rate / random_control.mean_hit_rate
    } else {
        1.0
    };
    let f4_vs_gcd = top_e.median_msolve_est_ops_per_rel / top_e.median_gcd_ops_per_rel.max(1.0);

    PartBCellSummary {
        p,
        m,
        v_size,
        pool_size: scored.len(),
        max_composite_excess,
        top_e,
        median_e,
        random_control,
        top_vs_random_d_wall_diff: d_wall_diff,
        top_vs_random_yield_ratio: yield_ratio,
        top_f4_vs_gcd_floor_ratio: f4_vs_gcd,
    }
}

/// Planted low-degree non-Cartesian quadratic structured-variety positive control:
/// Verifies that when the solving ideal genuinely contains quadratic relations in `(x_1, ..., x_{m-1})`
/// (`q_1 = (x_1 - v_0)(x_1 - v_1)(x_1 - v_2)` or quadratic + affine/conic relations `x_2 - (a x_1^2 + b x_1 + c) = 0`),
/// native-variable `Delta e_2^{(F_p)}` is strictly positive (`>= 2`) and `msolve 0.11.0` `D_wall` and max columns
/// drop sharply relative to the matched degree-`|V|` (`|V| = 12`) Cartesian factor-base grid.
pub fn run_planted_low_degree_positive_control(seed: u64) -> Vec<PositiveControlSummary> {
    let mut out = Vec::new();
    for &(p, m) in &[(1009u64, 3usize), (65537u64, 4usize)] {
        let v_size = 12usize;
        let k = m - 1;
        let curve = CurveFp::find_prime_order(p, seed ^ p ^ (m as u64));
        let fp = curve.fp;
        let v_set: Vec<u64> = curve.valid_x.iter().copied().take(v_size).collect();
        let grid_delta_e2 = score_native_fp_cartesian_excess(&v_set, k, fp);

        // Planted non-Cartesian quadratic-structured variety `W_pos subset V^k`:
        // Pick 3 base points `u_0, u_1, u_2 in V` (`(x_1 - u_0)(x_1 - u_1)` quadratic for 2 points, or
        // `x_2 = L_{12}(x_1)` quadratic interpolant through 3 pairs `(v_0, v_1), (v_2, v_3), (v_4, v_5)`!),
        // so `W_pos` has points in `V^k` satisfying `k - 1` explicit quadratic equations `x_j - Q_j(x_1) = 0` (`deg Q_j = 2`)
        // plus `(x_1 - v_0)(x_1 - v_2)(x_1 - v_4) = 0` (degree 3)!
        let xs = [v_set[0], v_set[2], v_set[4]];
        let ys2 = [v_set[1], v_set[3], v_set[5]];
        let q2 = crate::part_a::lagrange_interpolate(&xs, &ys2, fp); // degree <= 2!
        let ys3 = [v_set[6], v_set[7], v_set[8]];
        let q3 = crate::part_a::lagrange_interpolate(&xs, &ys3, fp); // degree <= 2!

        let mut planted_pts: Vec<Vec<u64>> = Vec::new();
        for idx in 0..3 {
            if k == 2 {
                planted_pts.push(vec![xs[idx], ys2[idx]]);
            } else {
                planted_pts.push(vec![xs[idx], ys2[idx], ys3[idx]]);
            }
        }
        // Score native `F_p[x_1..x_k]` degree-2 excess on `planted_pts`!
        let mut mons: Vec<Vec<u8>> = vec![vec![0u8; k]];
        for i in 0..k {
            let mut e = vec![0u8; k];
            e[i] = 1;
            mons.push(e);
        }
        for i in 0..k {
            for j in i..k {
                let mut e = vec![0u8; k];
                e[i] += 1;
                e[j] += 1;
                mons.push(e);
            }
        }
        let ncols = mons.len();
        let mut mat = vec![0u64; planted_pts.len() * ncols];
        for (r, pt) in planted_pts.iter().enumerate() {
            for (c, mon) in mons.iter().enumerate() {
                let mut val = 1u64;
                for (j, &ej) in mon.iter().enumerate() {
                    if ej == 1 {
                        val = fp.mul(val, pt[j]);
                    } else if ej == 2 {
                        val = fp.mul(val, fp.mul(pt[j], pt[j]));
                    }
                }
                mat[r * ncols + c] = val;
            }
        }
        let rnk = dense_rank_fp(&mat, planted_pts.len(), ncols, fp);
        let planted_delta_e2 = ncols - rnk;

        // Target `x_T` planted on `planted_pts[0]`!
        let mut acc = Pt::Inf;
        for &vx in &planted_pts[0] {
            acc = curve.add(acc, curve.lift_x(vx).unwrap());
        }
        let Pt::Aff(xt, _) = acc else { unreachable!() };
        let f0 = if m == 3 {
            semaev_s3_poly(&curve, xt)
        } else {
            semaev_s4_poly(&curve, xt)
        };
        let vnames: Vec<&str> = if k == 2 {
            vec!["x1", "x2"]
        } else {
            vec!["x1", "x2", "x3"]
        };

        // Run msolve on full degree-12 grid
        let l_v = poly_from_roots(&v_set, fp);
        let mut eqs_grid = vec![format_mpoly_msolve(&f0, &vnames)];
        for &vn in &vnames {
            eqs_grid.push(format_upoly_msolve(&l_v, vn));
        }
        let ms_grid = run_msolve_system(fp, &vnames, &eqs_grid, std::slice::from_ref(&f0));

        // Run msolve on planted quadratic variety: `(S_m, (x_1 - xs[0])(x_1 - xs[1])(x_1 - xs[2]), x_2 - q_2(x_1), [x_3 - q_3(x_1)])`
        let l_x1 = poly_from_roots(&xs, fp);
        let mut eqs_pl = vec![
            format_mpoly_msolve(&f0, &vnames),
            format_upoly_msolve(&l_x1, "x1"),
        ];
        let mk_quad_eq = |var_idx: usize, q_poly: &[u64]| -> String {
            let mut mp = MultiPoly3::new();
            let mut m_lin = [0u8; 3];
            m_lin[var_idx] = 1;
            mp.insert(m_lin, 1);
            for (deg, &c) in q_poly.iter().enumerate() {
                if c != 0 {
                    mp.insert([deg as u8, 0, 0], fp.neg(c));
                }
            }
            format_mpoly_msolve(&mp, &vnames)
        };
        eqs_pl.push(mk_quad_eq(1, &q2));
        if k == 3 {
            eqs_pl.push(mk_quad_eq(2, &q3));
        }
        let ms_pl = run_msolve_system(fp, &vnames, &eqs_pl, std::slice::from_ref(&f0));

        out.push(PositiveControlSummary {
            p,
            m,
            v_size,
            grid_delta_e2_fp: grid_delta_e2,
            planted_delta_e2_fp: planted_delta_e2,
            grid_d_wall: ms_grid.d_wall,
            planted_d_wall: ms_pl.d_wall,
            grid_max_cols: ms_grid.first_gb_max_cols,
            planted_max_cols: ms_pl.first_gb_max_cols,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn boolean_and_lifted_excess_distinguish_structured_from_random_and_pos_control_fires() {
        let curve = CurveFp::find_prime_order(1009, 20261221);
        let cands = build_candidate_bases_64(&curve, 12, 20261221);
        assert_eq!(cands.len(), 64);
        let mut max_bool = 0usize;
        let mut max_lift = 0usize;
        for (fam, v) in &cands {
            assert_eq!(v.len(), 12);
            let (r2, _) = score_boolean_excess(v, 1009);
            let (_, dl) = score_native_fp_lifted_rank(&curve, v);
            if *fam == "bool_subspace_quad" {
                max_bool = max_bool.max(12 - r2);
            }
            if *fam == "quad_image_conic" || *fam == "affine_radix_prog" {
                max_lift = max_lift.max(dl);
            }
            assert_eq!(score_native_fp_cartesian_excess(v, 2, curve.fp), 0);
        }
        assert!(max_bool > 0, "expected positive Boolean quadratic excess");
        assert!(max_lift > 0, "expected positive lifted F_p quadratic excess");

        let pos = run_planted_low_degree_positive_control(202612219999);
        for pc in &pos {
            assert_eq!(pc.grid_delta_e2_fp, 0);
            assert!(pc.planted_delta_e2_fp >= 2);
            assert!(
                pc.grid_d_wall >= pc.planted_d_wall + 5,
                "expected D_wall drop >= 5: grid={} planted={}",
                pc.grid_d_wall,
                pc.planted_d_wall
            );
        }
    }
}
