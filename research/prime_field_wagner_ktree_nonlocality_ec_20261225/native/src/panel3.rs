#![forbid(unsafe_code)]

use crate::ec::{centered_abs, generate_prime_order_curve, mod_add, Curve, Point};
use crate::prng::{binomial_z, mi_miller_madow_bits, roc_auc, SplitMix64};
use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct PrefixStratumRow {
    pub t: u32,
    pub total_pairs: u64,
    pub uniform_target: f64,
    pub xor_hits: u64,
    pub xor_rate: f64,
    pub modp_unsigned_hits: u64,
    pub modp_unsigned_rate: f64,
    pub modp_centered_same_hits: u64,
    pub modp_centered_same_rate: f64,
    pub modp_centered_half_hits: u64,
    pub modp_centered_half_rate: f64,
    pub ec_lowt_hits: u64,
    pub ec_lowt_rate: f64,
    pub ec_lowt_z_vs_unif: f64,
    pub ec_lowt_z_vs_modp50: f64,
    pub ec_top_smallx_hits: u64,
    pub ec_top_smallx_rate: f64,
    pub ec_top_smallx_z_vs_unif: f64,
    pub ec_top_smallx_z_vs_modp50: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3bCurveRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub t_bits: u32,
    pub list_size: u64,
    pub l01_merged: usize,
    pub l23_merged: usize,
    pub l01_survived_prefix: usize,
    pub l23_survived_prefix: usize,
    pub filtered_ec_collisions: usize,
    pub unfiltered_ec_collisions: usize,
    pub expected_unfiltered_generic: f64,
    pub auc_prefix_predict: f64,
    pub mi_raw_bits: f64,
    pub mi_bc_bits: f64,
    pub ops: u64,
}

#[derive(Clone, Debug)]
pub struct DavenportEcRow {
    pub curve_idx: usize,
    pub p: u64,
    pub n: u64,
    pub zero_subseqs_in_n_minus_1: u64,
    pub n_copies_is_inf: bool,
    pub exact_davenport_eq_n: bool,
}

#[derive(Clone, Debug)]
pub struct DavenportF2Row {
    pub dim_b: u32,
    pub trials: usize,
    pub zero_sum_found: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub cold_curves: Vec<Curve>,
    // 3A
    pub prefix_strata: Vec<PrefixStratumRow>,
    pub total_conditioned_pairs: u64,
    pub pooled_xor_rate: f64,
    pub pooled_modp_unsigned_rate: f64,
    pub pooled_modp_centered_same_rate: f64,
    pub pooled_modp_centered_half_rate: f64,
    pub pooled_ec_lowt_rate: f64,
    pub pooled_ec_top_smallx_rate: f64,
    pub pooled_unif_expected_rate: f64,
    pub pooled_ec_lowt_z_vs_modp50: f64,
    pub pooled_ec_top_smallx_z_vs_modp50: f64,
    pub max_abs_z_ec_vs_unif: f64,
    // 3B
    pub probe_rows: Vec<Panel3bCurveRow>,
    pub total_cold_curves: usize,
    pub curves_with_filtered_collision: usize,
    pub total_filtered_collisions: usize,
    pub total_unfiltered_collisions: usize,
    pub total_expected_unfiltered_generic: f64,
    pub mean_auc: f64,
    pub mean_mi_bc_bits: f64,
    pub max_mi_bc_bits: f64,
    // 3C
    pub davenport_ec_rows: Vec<DavenportEcRow>,
    pub davenport_f2_rows: Vec<DavenportF2Row>,
    pub davenport_ec_exact_count: usize,
    pub davenport_f2_total_trials: usize,
    pub davenport_f2_total_hits: usize,
}

fn sample_ec_point_lowt(curve: &Curve, t: u32, rng: &mut SplitMix64) -> Point {
    let step = 1u64 << t;
    let max_q = (curve.p.saturating_sub(1)) / step;
    loop {
        let q = rng.next_range(max_q + 1);
        let x = q * step;
        if x >= curve.p {
            continue;
        }
        let y2 = curve.rhs(x);
        if let Some(y) = crate::ec::mod_sqrt(y2, curve.p) {
            let y = if rng.next_u64() & 1 == 1 && y != 0 {
                curve.p - y
            } else {
                y
            };
            return Point::Affine(x, y);
        }
    }
}

fn sample_ec_point_top_smallx(curve: &Curve, t: u32, rng: &mut SplitMix64) -> Point {
    let bound = (curve.p >> t).max(2);
    loop {
        let x = rng.next_range(bound);
        let y2 = curve.rhs(x);
        if let Some(y) = crate::ec::mod_sqrt(y2, curve.p) {
            let y = if rng.next_u64() & 1 == 1 && y != 0 {
                curve.p - y
            } else {
                y
            };
            return Point::Affine(x, y);
        }
    }
}

/// Check via exact GF(2) Gaussian elimination whether a list of (b+1) vectors in F_2^b
/// admits a nonempty subset XORing to 0 (proving D(F_2^b) <= b + 1).
fn f2_has_nonempty_zero_sum(vecs: &[u64]) -> bool {
    let mut basis: Vec<(u64, u64)> = Vec::new();
    for (idx, &v_orig) in vecs.iter().enumerate() {
        let mut v = v_orig;
        let mut mask = 1u64 << idx;
        for &(bv, bmask) in &basis {
            let pivot = 63 - bv.leading_zeros();
            if (v >> pivot) & 1 == 1 {
                v ^= bv;
                mask ^= bmask;
            }
        }
        if v == 0 {
            // Verify the subset mask really XORs to 0 and is nonempty
            if mask == 0 {
                continue;
            }
            let mut check = 0u64;
            for (i, &w) in vecs.iter().enumerate() {
                if (mask >> i) & 1 == 1 {
                    check ^= w;
                }
            }
            return check == 0;
        }
        basis.push((v, mask));
    }
    false
}

pub struct Panel3Config<'a> {
    pub cold_bits_schedule: &'a [u32],
    pub prefix_t_values: &'a [u32],
    pub pairs_per_curve_t: u64,
    pub davenport_target_bits: &'a [u32],
    pub davenport_f2_dims: &'a [u32],
    pub davenport_f2_trials_per_dim: usize,
    pub seed_curves: u64,
    pub seed_3a: u64,
    pub seed_3b: u64,
    pub seed_3c: u64,
}

pub fn run_panel3(cfg: &Panel3Config<'_>) -> Panel3Result {
    let cold_bits_schedule = cfg.cold_bits_schedule;
    let prefix_t_values = cfg.prefix_t_values;
    let pairs_per_curve_t = cfg.pairs_per_curve_t;
    let davenport_target_bits = cfg.davenport_target_bits;
    let davenport_f2_dims = cfg.davenport_f2_dims;
    let davenport_f2_trials_per_dim = cfg.davenport_f2_trials_per_dim;
    let seed_curves = cfg.seed_curves;
    let seed_3a = cfg.seed_3a;
    let seed_3b = cfg.seed_3b;
    let seed_3c = cfg.seed_3c;
    let mut curve_rng = SplitMix64::new(seed_curves);
    let mut cold_curves = Vec::with_capacity(cold_bits_schedule.len());
    for &b in cold_bits_schedule {
        cold_curves.push(generate_prime_order_curve(b, &mut curve_rng));
    }

    // -------------------------------------------------------------------------
    // Panel 3A: 28,000 Conditioned Pairs Across t in {3, 4, 5, 6}
    // -------------------------------------------------------------------------
    let mut rng_3a = SplitMix64::new(seed_3a);
    let mut prefix_strata = Vec::with_capacity(prefix_t_values.len());

    let mut total_pairs_all = 0u64;
    let mut tot_xor = 0u64;
    let mut tot_modp_u = 0u64;
    let mut tot_modp_cs = 0u64;
    let mut tot_modp_ch = 0u64;
    let mut tot_ec_low = 0u64;
    let mut tot_ec_top = 0u64;
    let mut expected_unif_hits_all = 0.0;

    for &t in prefix_t_values {
        let mask_t = (1u64 << t) - 1;
        let mut xor_hits = 0u64;
        let mut modp_u_hits = 0u64;
        let mut modp_cs_hits = 0u64;
        let mut modp_ch_hits = 0u64;
        let mut ec_low_hits = 0u64;
        let mut ec_top_hits = 0u64;
        let mut n_stratum = 0u64;

        for curve in &cold_curves {
            let p = curve.p;
            let bound_t = (p >> t).max(2);
            let bound_half = (bound_t / 2).max(1);
            let full_mask = (1u64 << curve.bits) - 1;

            for _ in 0..pairs_per_curve_t {
                n_stratum += 1;

                // 1. F_2^b XOR low-t suffix
                let xu = (rng_3a.next_u64() & full_mask) & !mask_t;
                let xv = (rng_3a.next_u64() & full_mask) & !mask_t;
                if ((xu ^ xv) & mask_t) == 0 {
                    xor_hits += 1;
                }

                // 2a. Z/pZ unsigned small prefix: u, v < p / 2^t -> (u+v) mod p < p / 2^t (~50%)
                let mu = rng_3a.next_range(bound_t);
                let mv = rng_3a.next_range(bound_t);
                if mod_add(mu, mv, p) < bound_t {
                    modp_u_hits += 1;
                }

                // 2b. Z/pZ centered same-width: |u|, |v| < B -> |u+v| < B (~75%)
                let su = {
                    let mag = rng_3a.next_range(bound_t);
                    if mag > 0 && (rng_3a.next_u64() & 1 == 1) {
                        p - mag
                    } else {
                        mag
                    }
                };
                let sv = {
                    let mag = rng_3a.next_range(bound_t);
                    if mag > 0 && (rng_3a.next_u64() & 1 == 1) {
                        p - mag
                    } else {
                        mag
                    }
                };
                if centered_abs(mod_add(su, sv, p), p) < bound_t {
                    modp_cs_hits += 1;
                }

                // 2c. Z/pZ centered half-width: |u|, |v| < B/2 -> |u+v| < B (100%)
                let hu = {
                    let mag = rng_3a.next_range(bound_half);
                    if mag > 0 && (rng_3a.next_u64() & 1 == 1) {
                        p - mag
                    } else {
                        mag
                    }
                };
                let hv = {
                    let mag = rng_3a.next_range(bound_half);
                    if mag > 0 && (rng_3a.next_u64() & 1 == 1) {
                        p - mag
                    } else {
                        mag
                    }
                };
                if centered_abs(mod_add(hu, hv, p), p) < bound_t {
                    modp_ch_hits += 1;
                }

                // 3. Cold E(F_p) low-t suffix
                let u_low = sample_ec_point_lowt(curve, t, &mut rng_3a);
                let mut v_low = sample_ec_point_lowt(curve, t, &mut rng_3a);
                while v_low == curve.neg(u_low) {
                    v_low = sample_ec_point_lowt(curve, t, &mut rng_3a);
                }
                if let Point::Affine(xr, _) = curve.add(u_low, v_low) {
                    if (xr & mask_t) == 0 {
                        ec_low_hits += 1;
                    }
                }

                // 4. Cold E(F_p) top-t small-x prefix
                let u_top = sample_ec_point_top_smallx(curve, t, &mut rng_3a);
                let mut v_top = sample_ec_point_top_smallx(curve, t, &mut rng_3a);
                while v_top == curve.neg(u_top) {
                    v_top = sample_ec_point_top_smallx(curve, t, &mut rng_3a);
                }
                if let Point::Affine(xr, _) = curve.add(u_top, v_top) {
                    if xr < bound_t {
                        ec_top_hits += 1;
                    }
                }
            }
        }

        let unif = 1.0 / (1u64 << t) as f64;
        let nf = n_stratum as f64;
        total_pairs_all += n_stratum;
        tot_xor += xor_hits;
        tot_modp_u += modp_u_hits;
        tot_modp_cs += modp_cs_hits;
        tot_modp_ch += modp_ch_hits;
        tot_ec_low += ec_low_hits;
        tot_ec_top += ec_top_hits;
        expected_unif_hits_all += nf * unif;

        prefix_strata.push(PrefixStratumRow {
            t,
            total_pairs: n_stratum,
            uniform_target: unif,
            xor_hits,
            xor_rate: (xor_hits as f64) / nf,
            modp_unsigned_hits: modp_u_hits,
            modp_unsigned_rate: (modp_u_hits as f64) / nf,
            modp_centered_same_hits: modp_cs_hits,
            modp_centered_same_rate: (modp_cs_hits as f64) / nf,
            modp_centered_half_hits: modp_ch_hits,
            modp_centered_half_rate: (modp_ch_hits as f64) / nf,
            ec_lowt_hits: ec_low_hits,
            ec_lowt_rate: (ec_low_hits as f64) / nf,
            ec_lowt_z_vs_unif: binomial_z(ec_low_hits, n_stratum, unif),
            ec_lowt_z_vs_modp50: binomial_z(ec_low_hits, n_stratum, 0.5),
            ec_top_smallx_hits: ec_top_hits,
            ec_top_smallx_rate: (ec_top_hits as f64) / nf,
            ec_top_smallx_z_vs_unif: binomial_z(ec_top_hits, n_stratum, unif),
            ec_top_smallx_z_vs_modp50: binomial_z(ec_top_hits, n_stratum, 0.5),
        });
    }

    let max_abs_z_ec_vs_unif = prefix_strata
        .iter()
        .flat_map(|r| [r.ec_lowt_z_vs_unif.abs(), r.ec_top_smallx_z_vs_unif.abs()])
        .fold(0.0_f64, f64::max);

    let pooled_ec_lowt_z_vs_modp50 = binomial_z(tot_ec_low, total_pairs_all, 0.5);
    let pooled_ec_top_smallx_z_vs_modp50 = binomial_z(tot_ec_top, total_pairs_all, 0.5);

    // -------------------------------------------------------------------------
    // Panel 3B: Live O(N^{1/3}) Wagner 4-Tree EC Group-Collision Probe & Leakage
    // -------------------------------------------------------------------------
    let mut rng_3b = SplitMix64::new(seed_3b);
    let mut probe_rows = Vec::with_capacity(cold_curves.len());

    for (idx, curve) in cold_curves.iter().enumerate() {
        let k_secret = 1 + rng_3b.next_range(curve.n - 1);
        let q = curve.mul(curve.g, k_secret);

        let t_bits = curve.bits.div_ceil(3).max(4);
        let mask_t = (1u64 << t_bits) - 1;
        let l = ((curve.n as f64).cbrt().ceil() as usize).max(12);
        let cap = l;

        let mut ops = 0u64;
        let mut lists: [Vec<(Point, u64, u64)>; 4] =
            [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
        for lst in &mut lists {
            let da = 1 + rng_3b.next_range(curve.n - 1);
            let db = 1 + rng_3b.next_range(curve.n - 1);
            let stride = curve.add(curve.mul(curve.g, da), curve.mul(q, db));
            let mut a = 1 + rng_3b.next_range(curve.n - 1);
            let mut b = 1 + rng_3b.next_range(curve.n - 1);
            let mut cur = curve.add(curve.mul(curve.g, a), curve.mul(q, b));
            lst.reserve(l);
            while lst.len() < l {
                if cur != Point::Inf {
                    lst.push((cur, a, b));
                }
                cur = curve.add(cur, stride);
                a = mod_add(a, da, curve.n);
                b = mod_add(b, db, curve.n);
                ops += 1;
            }
        }

        // Level 1: genuine O(L) Wagner bucket-merge by low t_bits of x(P_1) + x(P_2) == 0 mod 2^t
        let merge_ec_level1 =
            |la: &[(Point, u64, u64)], lb: &[(Point, u64, u64)], ops: &mut u64| {
                let mut buckets: HashMap<u64, Vec<usize>> = HashMap::with_capacity(la.len());
                for (i, &(pt, _, _)) in la.iter().enumerate() {
                    if let Point::Affine(x, _) = pt {
                        buckets.entry(x & mask_t).or_default().push(i);
                        *ops += 1;
                    }
                }
                let mut merged = Vec::with_capacity(cap);
                let mut survived = Vec::new();
                'l1: for &(pt_b, ab, bb) in lb {
                    if let Point::Affine(xb, _) = pt_b {
                        let need = ((1u64 << t_bits) - (xb & mask_t)) & mask_t;
                        *ops += 1;
                        if let Some(idxs) = buckets.get(&need) {
                            for &i in idxs {
                                let (pt_a, aa, ba) = la[i];
                                let sum_pt = curve.add(pt_a, pt_b);
                                let sum_a = mod_add(aa, ab, curve.n);
                                let sum_b = mod_add(ba, bb, curve.n);
                                *ops += 1;
                                merged.push((sum_pt, sum_a, sum_b));
                                if let Point::Affine(xs, _) = sum_pt {
                                    if (xs & mask_t) == 0 {
                                        survived.push((sum_pt, sum_a, sum_b));
                                    }
                                }
                                if merged.len() >= cap {
                                    break 'l1;
                                }
                            }
                        }
                    }
                }
                (merged, survived)
            };

        let (l01_merged, l01_surv) = merge_ec_level1(&lists[0], &lists[1], &mut ops);
        let (l23_merged, l23_surv) = merge_ec_level1(&lists[2], &lists[3], &mut ops);

        // Level 2a: Filtered Wagner 4-Tree EC group collision check (U +_E V == O)
        let mut filt_tab: HashMap<Point, (u64, u64)> = HashMap::with_capacity(l01_surv.len());
        for &(pt, a, b) in &l01_surv {
            filt_tab.insert(pt, (a, b));
            ops += 1;
        }
        let mut filtered_ec_collisions = 0usize;
        for &(pt, a, b) in &l23_surv {
            ops += 1;
            if let Some(&(a01, b01)) = filt_tab.get(&curve.neg(pt)) {
                let tot_b = mod_add(b01, b, curve.n);
                let tot_a = mod_add(a01, a, curve.n);
                if tot_b != 0 && curve.add(curve.mul(curve.g, tot_a), curve.mul(q, tot_b)) == Point::Inf
                {
                    filtered_ec_collisions += 1;
                }
            }
        }

        // Level 2b: Unfiltered Level-2 collision check across all merged L01 x L23
        let mut full_tab: HashMap<Point, (u64, u64)> = HashMap::with_capacity(l01_merged.len());
        for &(pt, a, b) in &l01_merged {
            full_tab.insert(pt, (a, b));
        }
        let mut unfiltered_ec_collisions = 0usize;
        for &(pt, a, b) in &l23_merged {
            if let Some(&(a01, b01)) = full_tab.get(&curve.neg(pt)) {
                let tot_b = mod_add(b01, b, curve.n);
                let tot_a = mod_add(a01, a, curve.n);
                if tot_b != 0 && curve.add(curve.mul(curve.g, tot_a), curve.mul(q, tot_b)) == Point::Inf
                {
                    unfiltered_ec_collisions += 1;
                }
            }
        }
        let expected_unfiltered_generic =
            ((l01_merged.len() as f64) * (l23_merged.len() as f64)) / (curve.n as f64);

        // AUC & MI_bc over 2048 fresh random pairs (P1, P2) on this cold curve:
        // Feature: centered closeness of (x(P1) + x(P2)) mod p; Label: x(P1 +_E P2) < p / 4
        // MI: 4x4 binned (x(P1)+x(P2)) mod p vs x(P1 +_E P2)
        let mut auc_samples = Vec::with_capacity(2048);
        let mut mi_counts = vec![vec![0u64; 4]; 4];
        for _ in 0..2048 {
            let p1 = curve.random_point(&mut rng_3b);
            let mut p2 = curve.random_point(&mut rng_3b);
            while p2 == curve.neg(p1) {
                p2 = curve.random_point(&mut rng_3b);
            }
            if let (Point::Affine(x1, _), Point::Affine(x2, _), Point::Affine(xs, _)) =
                (p1, p2, curve.add(p1, p2))
            {
                let xsum = mod_add(x1, x2, curve.p);
                let score = 1.0 - (centered_abs(xsum, curve.p) as f64) / (curve.p as f64);
                let label = xs < (curve.p >> 2);
                auc_samples.push((score, label));
                let bx = (((xsum as u128) * 4) / (curve.p as u128)) as usize;
                let by = (((xs as u128) * 4) / (curve.p as u128)) as usize;
                mi_counts[bx.min(3)][by.min(3)] += 1;
            }
        }
        let auc_prefix_predict = roc_auc(&auc_samples);
        let (mi_raw_bits, mi_bc_bits) = mi_miller_madow_bits(&mi_counts);

        probe_rows.push(Panel3bCurveRow {
            curve_idx: idx,
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            t_bits,
            list_size: l as u64,
            l01_merged: l01_merged.len(),
            l23_merged: l23_merged.len(),
            l01_survived_prefix: l01_surv.len(),
            l23_survived_prefix: l23_surv.len(),
            filtered_ec_collisions,
            unfiltered_ec_collisions,
            expected_unfiltered_generic,
            auc_prefix_predict,
            mi_raw_bits,
            mi_bc_bits,
            ops,
        });
    }

    let mean_auc =
        probe_rows.iter().map(|r| r.auc_prefix_predict).sum::<f64>() / (probe_rows.len() as f64);
    let mean_mi_bc_bits =
        probe_rows.iter().map(|r| r.mi_bc_bits).sum::<f64>() / (probe_rows.len() as f64);
    let max_mi_bc_bits = probe_rows
        .iter()
        .map(|r| r.mi_bc_bits)
        .fold(0.0_f64, f64::max);

    // -------------------------------------------------------------------------
    // Panel 3C: Exact Davenport Constant D(Z/NZ) = N vs D(F_2^b) = b + 1
    // -------------------------------------------------------------------------
    let mut rng_3c = SplitMix64::new(seed_3c);
    let mut davenport_ec_rows = Vec::with_capacity(davenport_target_bits.len());
    for (idx, &bits) in davenport_target_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_3c);
        // Any nonempty subsequence of (N - 1) copies of G has length m in 1..=(N-1) and sum [m]G.
        let mut cur = Point::Inf;
        let mut zero_subseqs = 0u64;
        for _m in 1..curve.n {
            cur = curve.add(cur, curve.g);
            if cur == Point::Inf {
                zero_subseqs += 1;
            }
        }
        cur = curve.add(cur, curve.g);
        let n_copies_is_inf = cur == Point::Inf;
        davenport_ec_rows.push(DavenportEcRow {
            curve_idx: idx,
            p: curve.p,
            n: curve.n,
            zero_subseqs_in_n_minus_1: zero_subseqs,
            n_copies_is_inf,
            exact_davenport_eq_n: zero_subseqs == 0 && n_copies_is_inf,
        });
    }

    let mut davenport_f2_rows = Vec::with_capacity(davenport_f2_dims.len());
    for &dim_b in davenport_f2_dims {
        let mask = (1u64 << dim_b) - 1;
        let mut hits = 0usize;
        for _ in 0..davenport_f2_trials_per_dim {
            let mut vecs = Vec::with_capacity((dim_b + 1) as usize);
            for _ in 0..=(dim_b as usize) {
                vecs.push(rng_3c.next_u64() & mask);
            }
            if f2_has_nonempty_zero_sum(&vecs) {
                hits += 1;
            }
        }
        davenport_f2_rows.push(DavenportF2Row {
            dim_b,
            trials: davenport_f2_trials_per_dim,
            zero_sum_found: hits,
        });
    }

    let nf_all = total_pairs_all as f64;
    let total_cold_curves = probe_rows.len();
    let curves_with_filtered_collision = probe_rows
        .iter()
        .filter(|r| r.filtered_ec_collisions > 0)
        .count();
    let total_filtered_collisions = probe_rows.iter().map(|r| r.filtered_ec_collisions).sum();
    let total_unfiltered_collisions = probe_rows.iter().map(|r| r.unfiltered_ec_collisions).sum();
    let total_expected_unfiltered_generic = probe_rows
        .iter()
        .map(|r| r.expected_unfiltered_generic)
        .sum();
    let davenport_ec_exact_count = davenport_ec_rows
        .iter()
        .filter(|r| r.exact_davenport_eq_n)
        .count();
    let davenport_f2_total_trials = davenport_f2_rows.iter().map(|r| r.trials).sum();
    let davenport_f2_total_hits = davenport_f2_rows.iter().map(|r| r.zero_sum_found).sum();

    Panel3Result {
        cold_curves,
        prefix_strata,
        total_conditioned_pairs: total_pairs_all,
        pooled_xor_rate: (tot_xor as f64) / nf_all,
        pooled_modp_unsigned_rate: (tot_modp_u as f64) / nf_all,
        pooled_modp_centered_same_rate: (tot_modp_cs as f64) / nf_all,
        pooled_modp_centered_half_rate: (tot_modp_ch as f64) / nf_all,
        pooled_ec_lowt_rate: (tot_ec_low as f64) / nf_all,
        pooled_ec_top_smallx_rate: (tot_ec_top as f64) / nf_all,
        pooled_unif_expected_rate: expected_unif_hits_all / nf_all,
        pooled_ec_lowt_z_vs_modp50,
        pooled_ec_top_smallx_z_vs_modp50,
        max_abs_z_ec_vs_unif,
        probe_rows,
        total_cold_curves,
        curves_with_filtered_collision,
        total_filtered_collisions,
        total_unfiltered_collisions,
        total_expected_unfiltered_generic,
        mean_auc,
        mean_mi_bc_bits,
        max_mi_bc_bits,
        davenport_ec_rows,
        davenport_f2_rows,
        davenport_ec_exact_count,
        davenport_f2_total_trials,
        davenport_f2_total_hits,
    }
}
