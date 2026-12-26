//! Panel 3 — Additive-Combinatorics Elliptic Additive Energy E_+(A) & BSG
//! Approximate-Subgroup Audit across 48 strictly prime-order E(F_p) curves (12..20b),
//! 6 structured factor bases + random_subset_null at B ~ N^{1/3} and N^{1/2},
//! plus matched W=16 cycle-free Pollard rho benchmark.

use crate::fp::{
    batch_inv_mod, factor_u64, is_prime_u64, mod_add, mod_mul, mod_pow, mod_sub, pollard_rho_w16,
    poly_roots_fp, primitive_root, Curve, Point, SplitMix64, Velu3Isogeny,
};
use std::collections::HashSet;

#[derive(Clone, Copy, Debug)]
pub struct EnergyStats {
    pub b_size: usize,
    pub sumset_size: usize,
    pub doubling_k: f64,
    pub energy: u128,
    pub trivial_energy: u128,
    pub excess_energy: u128,
    pub excess_ratio: f64,
}

/// Exact elliptic additive energy E_+(A) = sum_S r_{A+A}(S)^2 and sumset size |A +_E A|
/// via Montgomery batch-inverted affine EC addition and sorted packed-key histogram.
pub fn compute_exact_additive_energy(curve: Curve, n: u64, pts: &[Point]) -> EnergyStats {
    let b = pts.len();
    let p = curve.p;
    assert!(p < (1u64 << 21), "packed key assumes p < 2^21");
    let mut xs = Vec::with_capacity(b);
    let mut ys = Vec::with_capacity(b);
    for &pt in pts {
        match pt {
            Point::Affine(x, y) => {
                xs.push(x);
                ys.push(y);
            }
            Point::Inf => panic!("factor base must consist of affine points"),
        }
    }

    // Total unordered pairs = b*(b+1)/2.
    // Pack each sum point into a u64: ((key) << 1) | weight_bit (0 => weight 1, 1 => weight 2)
    // Key for Affine(x, y) is (x << 21) | y; key for Inf is (1u64 << 42) - 1.
    let mut entries: Vec<u64> = Vec::with_capacity(b * (b + 1) / 2);
    let mut dens: Vec<u64> = Vec::with_capacity(b);

    for i in 0..b {
        let x1 = xs[i];
        let y1 = ys[i];
        // Diagonal pair (a_i, a_i) -> 2 * a_i with weight 1
        let dbl = curve.add(Point::Affine(x1, y1), Point::Affine(x1, y1));
        let dbl_key = match dbl {
            Point::Inf => (1u64 << 42) - 1,
            Point::Affine(x, y) => (x << 21) | y,
        };
        entries.push(dbl_key << 1);

        // Off-diagonal pairs (a_i, a_j), j > i -> weight 2
        let count = b - 1 - i;
        if count == 0 {
            continue;
        }
        dens.clear();
        for &xj in xs.iter().skip(i + 1) {
            dens.push(mod_sub(xj, x1, p));
        }
        batch_inv_mod(&mut dens, p);

        for (offset, &inv_dx) in dens.iter().enumerate() {
            let j = i + 1 + offset;
            let x2 = xs[j];
            let y2 = ys[j];
            let key = if x1 == x2 {
                if mod_add(y1, y2, p) == 0 {
                    (1u64 << 42) - 1
                } else {
                    match curve.add(Point::Affine(x1, y1), Point::Affine(x2, y2)) {
                        Point::Inf => (1u64 << 42) - 1,
                        Point::Affine(x, y) => (x << 21) | y,
                    }
                }
            } else {
                let dy = mod_sub(y2, y1, p);
                let lam = mod_mul(dy, inv_dx, p);
                let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                (x3 << 21) | y3
            };
            entries.push((key << 1) | 1);
        }
    }

    entries.sort_unstable();

    let mut sumset_size = 0usize;
    let mut energy = 0u128;
    let mut idx = 0usize;
    while idx < entries.len() {
        let cur_key = entries[idx] >> 1;
        let mut mult = 0u128;
        while idx < entries.len() && (entries[idx] >> 1) == cur_key {
            mult += if (entries[idx] & 1) == 1 { 2 } else { 1 };
            idx += 1;
        }
        sumset_size += 1;
        energy += mult * mult;
    }

    let b128 = b as u128;
    let trivial = 2 * b128 * b128 - b128;
    assert!(
        energy >= trivial,
        "E_+(A)={energy} violated trivial diagonal bound {trivial}"
    );
    let excess = energy - trivial;
    let expected_b4_n = (b as f64).powi(4) / (n as f64);
    let excess_ratio = (excess as f64) / expected_b4_n;

    EnergyStats {
        b_size: b,
        sumset_size,
        doubling_k: (sumset_size as f64) / (b as f64),
        energy,
        trivial_energy: trivial,
        excess_energy: excess,
        excess_ratio,
    }
}

fn build_interval_x(curve: Curve, b: usize) -> Vec<Point> {
    let mut out = Vec::with_capacity(b);
    for x in 1..curve.p {
        if let Some(pt) = curve.lift_x_canonical(x) {
            out.push(pt);
            if out.len() == b {
                break;
            }
        }
    }
    assert_eq!(out.len(), b, "interval_x failed to find {b} points");
    out
}

fn build_arith_prog_x(curve: Curve, b: usize, rng: &mut SplitMix64) -> Vec<Point> {
    let p = curve.p;
    let x0 = 1 + rng.gen_range(p - 1);
    let step = 3 + rng.gen_range(p - 4);
    let mut out = Vec::with_capacity(b);
    let mut cur = x0;
    for _ in 0..p {
        if let Some(pt) = curve.lift_x_canonical(cur) {
            out.push(pt);
            if out.len() == b {
                break;
            }
        }
        cur = mod_add(cur, step, p);
    }
    assert_eq!(out.len(), b, "arith_prog_x failed to find {b} points");
    out
}

fn build_qr_subgroup_x(curve: Curve, b: usize) -> Vec<Point> {
    let p = curve.p;
    let g = primitive_root(p);
    // Find divisors of p - 1 in ascending order and pick the smallest subgroup H (or coset) with >= b curve points
    let mut divs = vec![1u64];
    for q in factor_u64(p - 1) {
        let len = divs.len();
        for i in 0..len {
            divs.push(divs[i] * q);
        }
        divs.sort_unstable();
        divs.dedup();
    }
    for &ord in &divs {
        if (ord as usize) < 2 * b {
            continue;
        }
        let gen = mod_pow(g, (p - 1) / ord, p);
        // Try cosets c * H for c = 1, g, g^2...
        for coset_pow in 0..4u64 {
            let mut x = mod_pow(g, coset_pow, p);
            let mut out = Vec::with_capacity(b);
            for _ in 0..ord {
                if let Some(pt) = curve.lift_x_canonical(x) {
                    out.push(pt);
                    if out.len() == b {
                        return out;
                    }
                }
                x = mod_mul(x, gen, p);
            }
        }
    }
    // Fallback: quadratic-residue subgroup (order (p-1)/2) or full cyclic order <g>
    let mut x = 1u64;
    let mut out = Vec::with_capacity(b);
    for _ in 1..p {
        if let Some(pt) = curve.lift_x_canonical(x) {
            out.push(pt);
            if out.len() == b {
                return out;
            }
        }
        x = mod_mul(x, g, p);
    }
    panic!("qr_subgroup_x failed to find {b} points");
}

fn build_small_y(curve: Curve, b: usize) -> Vec<Point> {
    let p = curve.p;
    let mut out = Vec::with_capacity(b);
    let mut seen_x = HashSet::with_capacity(b * 2);
    for y in 1..=(p - 1) / 2 {
        // Solve x^3 + a*x + (b - y^2) == 0 mod p
        let y2 = mod_mul(y, y, p);
        let c0 = mod_sub(curve.b, y2, p);
        let poly = [c0, curve.a, 0, 1];
        for x in poly_roots_fp(&poly, p) {
            if seen_x.insert(x) {
                let pt = Point::Affine(x, y);
                debug_assert!(curve.is_on_curve(pt));
                out.push(pt);
                if out.len() == b {
                    return out;
                }
            }
        }
    }
    panic!("small_y failed to find {b} points");
}

fn build_velu_image(iso: Velu3Isogeny, b: usize) -> Vec<Point> {
    let src_pts = build_interval_x(iso.source, b);
    let out: Vec<Point> = src_pts.into_iter().map(|pt| iso.eval(pt)).collect();
    // Verify distinctness & no opposite pairs
    let mut seen_x = HashSet::with_capacity(b * 2);
    for &pt in &out {
        match pt {
            Point::Affine(x, _) => {
                assert!(iso.target.is_on_curve(pt));
                assert!(seen_x.insert(x), "velu image must have distinct x-coords");
            }
            Point::Inf => panic!("velu image hit O on prime-order curve"),
        }
    }
    out
}

fn build_planted_group_ap(curve: Curve, g: Point, b: usize) -> Vec<Point> {
    let mut out = Vec::with_capacity(b);
    let mut cur = g;
    for _ in 0..b {
        out.push(cur);
        cur = curve.add(cur, g);
    }
    out
}

fn build_random_subset_null(curve: Curve, b: usize, rng: &mut SplitMix64) -> Vec<Point> {
    let p = curve.p;
    let mut out = Vec::with_capacity(b);
    let mut seen_x = HashSet::with_capacity(b * 2);
    while out.len() < b {
        let x = rng.gen_range(p);
        if seen_x.contains(&x) {
            continue;
        }
        if let Some(pt) = curve.lift_x_canonical(x) {
            seen_x.insert(x);
            out.push(pt);
        }
    }
    out
}

fn find_panel3_curves(seed: u64) -> Vec<(u32, Velu3Isogeny, u64)> {
    let bit_plan = [(12u32, 10usize), (14, 10), (16, 10), (18, 10), (20, 8)];
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(48);

    for (bits, target_count) in bit_plan {
        let mut p = (1u64 << bits) + 1;
        let mut found = 0usize;
        while found < target_count {
            while !is_prime_u64(p) {
                p += 2;
            }
            for _ in 0..80 {
                let a = if found < 2 && p % 3 == 1 {
                    0
                } else {
                    1 + rng.gen_range(p - 1)
                };
                let b = 1 + rng.gen_range(p - 1);
                if let Some(src) = Curve::new(p, a, b) {
                    let n = src.order_exact();
                    if is_prime_u64(n) {
                        if let Some(iso) = Velu3Isogeny::find_on_prime_order(src) {
                            out.push((bits, iso, n));
                            found += 1;
                            break;
                        }
                    }
                }
            }
            p += 2;
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct FamilyAggregate {
    pub family: String,
    pub regime: String,
    pub cells: usize,
    pub mean_k_over_half_b: f64,
    pub mean_doubling_k: f64,
    pub max_doubling_k: f64,
    pub mean_excess_ratio: f64,
    pub min_excess_ratio: f64,
    pub max_excess_ratio: f64,
    pub aggregate_z_vs_null: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Summary {
    pub curve_count: usize,
    pub velu_certified_count: usize,
    pub rho_verified_count: usize,
    pub rho_mean_s: f64,
    pub rho_min_s: f64,
    pub rho_max_s: f64,
    pub max_coord_abs_z: f64,
    pub min_coord_k_over_half_b_r13: f64,
    pub planted_ap_max_k: f64,
    pub planted_ap_min_separation: f64,
    pub planted_ap_mean_separation_r13: f64,
    pub planted_ap_mean_separation_r12: f64,
    pub planted_ap_exact_formula_matches: usize,
    pub planted_ap_total_cells: usize,
    pub aggregates: Vec<FamilyAggregate>,
}

pub fn run_panel3(seed: u64, rho_seed: u64) -> Panel3Summary {
    let curves = find_panel3_curves(seed);
    let mut rng = SplitMix64::new(seed ^ 0xB560_0003);

    let fam_names = [
        "interval_x",
        "arith_prog_x",
        "qr_subgroup_x",
        "small_y",
        "velu_isogeny_image",
        "planted_group_ap",
        "random_subset_null",
    ];
    let regimes = ["n_pow_1_3", "n_pow_1_2"];
    let null_draws = 8usize;

    // Accumulators indexed by [regime_idx][fam_idx]
    let mut sum_k_half_b = [[0.0f64; 7]; 2];
    let mut sum_k = [[0.0f64; 7]; 2];
    let mut max_k = [[0.0f64; 7]; 2];
    let mut sum_ratio = [[0.0f64; 7]; 2];
    let mut min_ratio = [[f64::INFINITY; 7]; 2];
    let mut max_ratio = [[0.0f64; 7]; 2];
    // For pooled standardized Z-score across all 48 curves: Z_cell = (excess_fam - mean_null) / std_null
    // Aggregate Z = sum(Z_cell) / sqrt(48)
    let mut sum_z = [[0.0f64; 7]; 2];
    let mut count_z = [[0usize; 7]; 2];

    let mut velu_certified_count = 0usize;
    let mut rho_verified_count = 0usize;
    let mut rho_s_vals = Vec::with_capacity(curves.len());
    let mut planted_ap_exact_matches = 0usize;
    let mut planted_ap_total_cells = 0usize;
    let mut planted_ap_min_separation = f64::INFINITY;

    for (c_idx, (_bits, iso, n)) in curves.iter().enumerate() {
        let curve = iso.target;
        let n = *n;
        if iso.certify() {
            velu_certified_count += 1;
        }
        let g = curve.generator_prime_order(n, seed ^ ((c_idx as u64 + 1) * 0x9e37));

        // Matched W=16 cycle-free Pollard rho benchmark on this prime-order curve
        let secret = 1 + rng.gen_range(n - 1);
        let q = curve.scalar_mul(secret, g);
        let (rec, ops) = pollard_rho_w16(curve, n, g, q, rho_seed ^ (c_idx as u64 + 17));
        if rec == secret && curve.scalar_mul(rec, g) == q {
            rho_verified_count += 1;
        }
        rho_s_vals.push((ops as f64) / (n as f64).sqrt());

        let b_13 = ((n as f64).cbrt().ceil() as usize).max(8);
        let b_12 = ((n as f64).sqrt().ceil() as usize).max(16);
        let bs = [b_13, b_12];

        for (r_idx, &b) in bs.iter().enumerate() {
            // Compute multi-draw random_subset_null reference mean & std for exact Z-score
            let mut null_stats = Vec::with_capacity(null_draws);
            for _ in 0..null_draws {
                let pts = build_random_subset_null(curve, b, &mut rng);
                null_stats.push(compute_exact_additive_energy(curve, n, &pts));
            }
            let null_mean_excess = null_stats
                .iter()
                .map(|s| s.excess_energy as f64)
                .sum::<f64>()
                / (null_draws as f64);
            let null_var = null_stats
                .iter()
                .map(|s| {
                    let d = (s.excess_energy as f64) - null_mean_excess;
                    d * d
                })
                .sum::<f64>()
                / ((null_draws - 1) as f64);
            // Theoretical Poisson std floor (sqrt(8 * B^4 / N) because each unordered quadruple contributes 8 ordered permutations)
            let theo_std = (8.0 * (b as f64).powi(4) / (n as f64)).sqrt().max(1.0);
            let null_std = null_var.sqrt().max(theo_std);

            let sets: [EnergyStats; 7] = [
                compute_exact_additive_energy(curve, n, &build_interval_x(curve, b)),
                compute_exact_additive_energy(curve, n, &build_arith_prog_x(curve, b, &mut rng)),
                compute_exact_additive_energy(curve, n, &build_qr_subgroup_x(curve, b)),
                compute_exact_additive_energy(curve, n, &build_small_y(curve, b)),
                compute_exact_additive_energy(curve, n, &build_velu_image(*iso, b)),
                compute_exact_additive_energy(curve, n, &build_planted_group_ap(curve, g, b)),
                null_stats[0],
            ];

            // Verify exact closed-form arithmetic progression theorems on planted_group_ap!
            let ap = sets[5];
            let b128 = b as u128;
            planted_ap_total_cells += 1;
            if ap.sumset_size == 2 * b - 1 && 3 * ap.energy == 2 * b128 * b128 * b128 + b128 {
                planted_ap_exact_matches += 1;
            }
            let max_coord_ratio = sets[0..5]
                .iter()
                .map(|s| s.excess_ratio.max(0.1))
                .fold(0.1f64, f64::max);
            let sep = ap.excess_ratio / max_coord_ratio;
            if sep < planted_ap_min_separation {
                planted_ap_min_separation = sep;
            }

            for (f_idx, st) in sets.iter().enumerate() {
                sum_k_half_b[r_idx][f_idx] += st.doubling_k / (0.5 * (b as f64));
                sum_k[r_idx][f_idx] += st.doubling_k;
                if st.doubling_k > max_k[r_idx][f_idx] {
                    max_k[r_idx][f_idx] = st.doubling_k;
                }
                sum_ratio[r_idx][f_idx] += st.excess_ratio;
                if st.excess_ratio < min_ratio[r_idx][f_idx] {
                    min_ratio[r_idx][f_idx] = st.excess_ratio;
                }
                if st.excess_ratio > max_ratio[r_idx][f_idx] {
                    max_ratio[r_idx][f_idx] = st.excess_ratio;
                }
                // Use exact theoretical expectation mu = B(B-1)^2(B-2)/(N-2) for clean unbiased Z
                let bf = b as f64;
                let nf = n as f64;
                let exact_mu = bf * (bf - 1.0).powi(2) * (bf - 2.0) / (nf - 2.0);
                let z = ((st.excess_energy as f64) - exact_mu) / null_std;
                sum_z[r_idx][f_idx] += z;
                count_z[r_idx][f_idx] += 1;
            }
        }
    }

    let n_curves = curves.len() as f64;
    let mut aggregates = Vec::new();
    let mut max_coord_abs_z = 0.0f64;
    let mut min_coord_k_over_half_b_r13 = f64::INFINITY;
    let mut planted_ap_max_k = 0.0f64;

    for (r_idx, regime) in regimes.iter().enumerate() {
        for (f_idx, fam) in fam_names.iter().enumerate() {
            let agg_z = sum_z[r_idx][f_idx] / (count_z[r_idx][f_idx] as f64).sqrt();
            let mean_khb = sum_k_half_b[r_idx][f_idx] / n_curves;
            if f_idx < 5 {
                if agg_z.abs() > max_coord_abs_z {
                    max_coord_abs_z = agg_z.abs();
                }
                if r_idx == 0 && mean_khb < min_coord_k_over_half_b_r13 {
                    min_coord_k_over_half_b_r13 = mean_khb;
                }
            }
            if f_idx == 5 && max_k[r_idx][f_idx] > planted_ap_max_k {
                planted_ap_max_k = max_k[r_idx][f_idx];
            }
            aggregates.push(FamilyAggregate {
                family: (*fam).to_string(),
                regime: (*regime).to_string(),
                cells: curves.len(),
                mean_k_over_half_b: mean_khb,
                mean_doubling_k: sum_k[r_idx][f_idx] / n_curves,
                max_doubling_k: max_k[r_idx][f_idx],
                mean_excess_ratio: sum_ratio[r_idx][f_idx] / n_curves,
                min_excess_ratio: min_ratio[r_idx][f_idx],
                max_excess_ratio: max_ratio[r_idx][f_idx],
                aggregate_z_vs_null: agg_z,
            });
        }
    }

    let rho_mean_s = rho_s_vals.iter().sum::<f64>() / (rho_s_vals.len() as f64);
    let rho_min_s = rho_s_vals.iter().copied().fold(f64::INFINITY, f64::min);
    let rho_max_s = rho_s_vals.iter().copied().fold(0.0f64, f64::max);

    let ap_r13 = aggregates
        .iter()
        .find(|a| a.regime == "n_pow_1_3" && a.family == "planted_group_ap")
        .unwrap()
        .mean_excess_ratio;
    let null_r13 = aggregates
        .iter()
        .find(|a| a.regime == "n_pow_1_3" && a.family == "random_subset_null")
        .unwrap()
        .mean_excess_ratio
        .max(0.1);
    let ap_r12 = aggregates
        .iter()
        .find(|a| a.regime == "n_pow_1_2" && a.family == "planted_group_ap")
        .unwrap()
        .mean_excess_ratio;
    let null_r12 = aggregates
        .iter()
        .find(|a| a.regime == "n_pow_1_2" && a.family == "random_subset_null")
        .unwrap()
        .mean_excess_ratio
        .max(0.1);

    Panel3Summary {
        curve_count: curves.len(),
        velu_certified_count,
        rho_verified_count,
        rho_mean_s,
        rho_min_s,
        rho_max_s,
        max_coord_abs_z,
        min_coord_k_over_half_b_r13,
        planted_ap_max_k,
        planted_ap_min_separation,
        planted_ap_mean_separation_r13: ap_r13 / null_r13,
        planted_ap_mean_separation_r12: ap_r12 / null_r12,
        planted_ap_exact_formula_matches: planted_ap_exact_matches,
        planted_ap_total_cells,
        aggregates,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_exact_ap_energy_and_cauchy_schwarz() {
        let c = Curve::new(4099, 7, 40).unwrap();
        let n = c.order_exact();
        let g = c.generator_prime_order(n, 42);
        let b = 25usize;
        let ap = build_planted_group_ap(c, g, b);
        let st = compute_exact_additive_energy(c, n, &ap);
        assert_eq!(st.sumset_size, 2 * b - 1);
        let b128 = b as u128;
        assert_eq!(3 * st.energy, 2 * b128 * b128 * b128 + b128);
        // Cauchy-Schwarz: B^4 <= |A+A| * E_+(A)
        assert!(b128.pow(4) <= (st.sumset_size as u128) * st.energy);
    }
}
