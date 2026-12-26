use crate::ec::{generate_prime_order_curve, pollard_rho_w16, Curve, Point};
use crate::prng::SplitMix64;
use crate::stats::{ols_log2, OlsFit};
use std::collections::{BTreeMap, HashMap};
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct SternEcResult {
    #[allow(dead_code)]
    pub recovered: u64,
    pub verified: bool,
    pub partitions_tried: usize,
    pub group_ops: u64,
    pub peak_ram_entries: usize,
    pub wall_us: f64,
}

/// Sample a uniform scalar k in [1, order - 1] with exact Hamming weight w.
pub fn sample_low_weight_scalar(order: u64, bits: u32, w: usize, rng: &mut SplitMix64) -> u64 {
    let m = bits as usize;
    assert!(w <= m && w >= 1);
    let mut idxs: Vec<usize> = (0..m).collect();
    loop {
        rng.shuffle(&mut idxs);
        let mut k = 0u64;
        for &pos in idxs.iter().take(w) {
            k |= 1u64 << pos;
        }
        if k >= 1 && k < order && k.count_ones() as usize == w {
            return k;
        }
    }
}

/// Stern-style randomized-partition split-MITM for weight-4 EC targets:
/// Precomputes G_i = [2^i]G (m-1 doublings) and Q_i = Q - G_i (m additions),
/// then iterates random balanced m/2 | m/2 partitions L | R, storing G_i + G_j (i<j in L)
/// and probing Q_u - G_v (u<v in R) for exact collision.
pub fn stern_w4_ec_split_mitm(
    curve: &Curve,
    target: Point,
    max_partitions: usize,
    rng: &mut SplitMix64,
) -> SternEcResult {
    let t0 = Instant::now();
    let m = curve.bits as usize;
    let mut ops = 0u64;

    // Precompute G_i = [2^i]G
    let mut g_pow = Vec::with_capacity(m);
    let mut cur = curve.gen;
    g_pow.push(cur);
    for _ in 1..m {
        cur = curve.add_counted(cur, cur, &mut ops);
        g_pow.push(cur);
    }

    // Precompute Q_i = Q - G_i
    let mut q_minus_g = Vec::with_capacity(m);
    for &gi in &g_pow {
        q_minus_g.push(curve.add_counted(target, curve.neg(gi), &mut ops));
    }

    let half = m / 2;
    let mut perm: Vec<usize> = (0..m).collect();
    let mut table: HashMap<Point, u64> = HashMap::with_capacity(half * half);
    let mut peak_ram = 2 * m;

    for part in 1..=max_partitions {
        rng.shuffle(&mut perm);
        let left = &perm[..half];
        let right = &perm[half..];
        table.clear();

        for i in 0..left.len() {
            for j in (i + 1)..left.len() {
                let sum = curve.add_counted(g_pow[left[i]], g_pow[left[j]], &mut ops);
                let mask_l = (1u64 << left[i]) | (1u64 << left[j]);
                table.insert(sum, mask_l);
            }
        }
        peak_ram = peak_ram.max(table.len() + 2 * m);

        for u in 0..right.len() {
            for v in (u + 1)..right.len() {
                let probe = curve.add_counted(q_minus_g[right[u]], curve.neg(g_pow[right[v]]), &mut ops);
                if let Some(&mask_l) = table.get(&probe) {
                    let k_rec = mask_l | (1u64 << right[u]) | (1u64 << right[v]);
                    if k_rec < curve.order
                        && k_rec.count_ones() == 4
                        && curve.scalar_mul(k_rec, curve.gen) == target
                    {
                        return SternEcResult {
                            recovered: k_rec,
                            verified: true,
                            partitions_tried: part,
                            group_ops: ops,
                            peak_ram_entries: peak_ram,
                            wall_us: t0.elapsed().as_secs_f64() * 1e6,
                        };
                    }
                }
            }
        }
    }

    SternEcResult {
        recovered: 0,
        verified: false,
        partitions_tried: max_partitions,
        group_ops: ops,
        peak_ram_entries: peak_ram,
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
    }
}

#[derive(Clone, Debug)]
pub struct Panel2BitRow {
    pub bits: u32,
    pub curves: usize,
    pub targets: usize,
    pub mean_log2_n: f64,
    pub stern_verified: usize,
    pub rho_verified: usize,
    pub stern_mean_ops: f64,
    pub stern_mean_partitions: f64,
    pub stern_mean_ram: f64,
    pub stern_mean_wall_us: f64,
    pub rho_mean_ops: f64,
    pub rho_mean_wall_us: f64,
    pub rho_total_restarts: usize,
    pub speedup_rho_over_stern_ops: f64,
    pub speedup_rho_over_stern_wall: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub total_curves: usize,
    pub total_targets: usize,
    pub total_stern_verified: usize,
    pub total_rho_verified: usize,
    pub stern_ols: OlsFit,
    pub rho_ols: OlsFit,
    pub speedup_at_26b_ops: f64,
    pub speedup_ops30: f64,
    pub by_bit: Vec<Panel2BitRow>,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2(
    curve_bits: &[u32],
    targets_per_curve: usize,
    target_weight: usize,
    max_stern_partitions: usize,
    rho_walk_width: usize,
    rho_max_restarts: usize,
    rng_curves: &mut SplitMix64,
    rng_targets: &mut SplitMix64,
    rng_parts: &mut SplitMix64,
    rng_rho: &mut SplitMix64,
) -> Panel2Report {
    assert_eq!(target_weight, 4);
    let mut curves: Vec<Curve> = Vec::with_capacity(curve_bits.len());
    for (idx, &b) in curve_bits.iter().enumerate() {
        let fam = if idx % 3 == 2 { "j0" } else { "generic" };
        curves.push(generate_prime_order_curve(b, fam, false, rng_curves));
    }

    #[derive(Default)]
    struct Acc {
        curves: usize,
        targets: usize,
        sum_log2_n: f64,
        stern_v: usize,
        rho_v: usize,
        stern_ops: f64,
        stern_parts: f64,
        stern_ram: f64,
        stern_us: f64,
        rho_ops: f64,
        rho_us: f64,
        rho_restarts: usize,
    }
    let mut by_bit_map: BTreeMap<u32, Acc> = BTreeMap::new();
    let mut total_stern_verified = 0usize;
    let mut total_rho_verified = 0usize;

    for curve in &curves {
        let e = by_bit_map.entry(curve.bits).or_default();
        e.curves += 1;
        let log2n = (curve.order as f64).log2();
        for _ in 0..targets_per_curve {
            let k = sample_low_weight_scalar(curve.order, curve.bits, target_weight, rng_targets);
            let q = curve.scalar_mul(k, curve.gen);
            let st = stern_w4_ec_split_mitm(curve, q, max_stern_partitions, rng_parts);
            let t_rho = Instant::now();
            let rh = pollard_rho_w16(curve, q, rho_walk_width, rho_max_restarts, rng_rho);
            let rho_us = t_rho.elapsed().as_secs_f64() * 1e6;

            e.targets += 1;
            e.sum_log2_n += log2n;
            if st.verified {
                e.stern_v += 1;
                total_stern_verified += 1;
            }
            if rh.verified {
                e.rho_v += 1;
                total_rho_verified += 1;
            }
            e.stern_ops += st.group_ops as f64;
            e.stern_parts += st.partitions_tried as f64;
            e.stern_ram += st.peak_ram_entries as f64;
            e.stern_us += st.wall_us;
            e.rho_ops += rh.group_ops as f64;
            e.rho_us += rho_us;
            e.rho_restarts += rh.restarts;
        }
    }

    let mut by_bit = Vec::new();
    let mut xs = Vec::new();
    let mut ys_stern = Vec::new();
    let mut ys_rho = Vec::new();

    for (bits, a) in by_bit_map {
        let t = a.targets as f64;
        let mean_log2_n = a.sum_log2_n / t;
        let sm_ops = a.stern_ops / t;
        let rm_ops = a.rho_ops / t;
        let sm_us = a.stern_us / t;
        let rm_us = a.rho_us / t;
        xs.push(mean_log2_n);
        ys_stern.push(sm_ops.log2());
        ys_rho.push(rm_ops.log2());
        by_bit.push(Panel2BitRow {
            bits,
            curves: a.curves,
            targets: a.targets,
            mean_log2_n,
            stern_verified: a.stern_v,
            rho_verified: a.rho_v,
            stern_mean_ops: sm_ops,
            stern_mean_partitions: a.stern_parts / t,
            stern_mean_ram: a.stern_ram / t,
            stern_mean_wall_us: sm_us,
            rho_mean_ops: rm_ops,
            rho_mean_wall_us: rm_us,
            rho_total_restarts: a.rho_restarts,
            speedup_rho_over_stern_ops: rm_ops / sm_ops.max(1.0),
            speedup_rho_over_stern_wall: rm_us / sm_us.max(1e-6),
        });
    }

    let stern_ols = ols_log2(&xs, &ys_stern);
    let rho_ols = ols_log2(&xs, &ys_rho);
    let speedup_at_26b_ops = by_bit
        .iter()
        .find(|r| r.bits == 26)
        .map(|r| r.speedup_rho_over_stern_ops)
        .unwrap_or(0.0);
    let speedup_ops30 = rho_ols.ops30 / stern_ols.ops30.max(1.0);

    Panel2Report {
        total_curves: curves.len(),
        total_targets: curves.len() * targets_per_curve,
        total_stern_verified,
        total_rho_verified,
        stern_ols,
        rho_ols,
        speedup_at_26b_ops,
        speedup_ops30,
        by_bit,
    }
}
