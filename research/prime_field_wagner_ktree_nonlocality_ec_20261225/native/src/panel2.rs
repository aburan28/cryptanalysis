#![forbid(unsafe_code)]

use crate::ec::{generate_prime_order_curve, mod_add, Point};
use crate::panel1::wagner_4tree_modp_lists;
use crate::prng::{ols_slope_intercept_r2, SplitMix64};

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub list_size: u64,
    pub wagner_ops: u64,
    pub x_zero_sums_found: usize,
    pub x_zero_sums_verified: usize,
    pub ec_group_zero_sums: usize,
    pub ec_signed_zero_sums: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub rows: Vec<Panel2CurveRow>,
    pub total_curves: usize,
    pub curves_with_xsum: usize,
    pub total_xsums_found: usize,
    pub total_xsums_verified: usize,
    pub total_ec_group_zero_sums: usize,
    pub total_ec_signed_zero_sums: usize,
    pub ols_slope_ops: f64,
    pub r2_ops: f64,
}

pub fn run_panel2(
    bits_schedule: &[u32],
    target_xsums_per_curve: usize,
    seed_curve: u64,
    seed_lists: u64,
) -> Panel2Result {
    let mut curve_rng = SplitMix64::new(seed_curve);
    let mut list_rng = SplitMix64::new(seed_lists);

    let mut rows = Vec::with_capacity(bits_schedule.len());
    let mut xs = Vec::with_capacity(bits_schedule.len());
    let mut ys = Vec::with_capacity(bits_schedule.len());

    for (idx, &bits) in bits_schedule.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut curve_rng);
        let k_secret = 1 + list_rng.next_range(curve.n - 1);
        let q = curve.mul(curve.g, k_secret);

        let l = ((2.1 * (curve.p as f64).cbrt()).ceil() as usize).max(20);
        let cap = 3 * l;

        let mut pts: [Vec<Point>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
        let mut xcoords: [Vec<u64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
        let mut gen_ops = 0u64;

        // Precompute 4 random stride points [da]G + [db]Q for fast O(1) per-point generation
        let mut strides = [Point::Inf; 4];
        for s in &mut strides {
            let da = 1 + list_rng.next_range(curve.n - 1);
            let db = 1 + list_rng.next_range(curve.n - 1);
            *s = curve.add(curve.mul(curve.g, da), curve.mul(q, db));
        }

        for li in 0..4 {
            pts[li].reserve(l);
            xcoords[li].reserve(l);
            let a0 = 1 + list_rng.next_range(curve.n - 1);
            let b0 = 1 + list_rng.next_range(curve.n - 1);
            let mut cur = curve.add(curve.mul(curve.g, a0), curve.mul(q, b0));
            while pts[li].len() < l {
                if let Point::Affine(x, _) = cur {
                    pts[li].push(cur);
                    xcoords[li].push(x);
                }
                cur = curve.add(cur, strides[li]);
                gen_ops += 1;
            }
        }

        let (merge_ops, hits) =
            wagner_4tree_modp_lists(curve.p, &xcoords, cap, target_xsums_per_curve);
        let total_ops = gen_ops + merge_ops;

        let mut x_ver = 0usize;
        let mut ec_zero = 0usize;
        let mut ec_signed_zero = 0usize;

        for h in &hits {
            let xsum = mod_add(
                mod_add(xcoords[0][h[0]], xcoords[1][h[1]], curve.p),
                mod_add(xcoords[2][h[2]], xcoords[3][h[3]], curve.p),
                curve.p,
            );
            if xsum == 0 {
                x_ver += 1;
            }
            let p0 = pts[0][h[0]];
            let p1 = pts[1][h[1]];
            let p2 = pts[2][h[2]];
            let p3 = pts[3][h[3]];
            let gsum = curve.add(curve.add(p0, p1), curve.add(p2, p3));
            if gsum == Point::Inf {
                ec_zero += 1;
            }
            // Check all 8 sign choices (+p0 +/- p1 +/- p2 +/- p3 == O)
            let p1s = [p1, curve.neg(p1)];
            let p2s = [p2, curve.neg(p2)];
            let p3s = [p3, curve.neg(p3)];
            let mut any_signed = false;
            for &q1 in &p1s {
                let s01 = curve.add(p0, q1);
                for &q2 in &p2s {
                    let s012 = curve.add(s01, q2);
                    for &q3 in &p3s {
                        if curve.add(s012, q3) == Point::Inf {
                            any_signed = true;
                        }
                    }
                }
            }
            if any_signed {
                ec_signed_zero += 1;
            }
        }

        xs.push((curve.p as f64).log2());
        ys.push((total_ops as f64).log2());

        rows.push(Panel2CurveRow {
            curve_idx: idx,
            bits,
            p: curve.p,
            n: curve.n,
            list_size: l as u64,
            wagner_ops: total_ops,
            x_zero_sums_found: hits.len(),
            x_zero_sums_verified: x_ver,
            ec_group_zero_sums: ec_zero,
            ec_signed_zero_sums: ec_signed_zero,
        });
    }

    let (ols_slope_ops, _, r2_ops) = ols_slope_intercept_r2(&xs, &ys);

    Panel2Result {
        total_curves: rows.len(),
        curves_with_xsum: rows.iter().filter(|r| r.x_zero_sums_verified > 0).count(),
        total_xsums_found: rows.iter().map(|r| r.x_zero_sums_found).sum(),
        total_xsums_verified: rows.iter().map(|r| r.x_zero_sums_verified).sum(),
        total_ec_group_zero_sums: rows.iter().map(|r| r.ec_group_zero_sums).sum(),
        total_ec_signed_zero_sums: rows.iter().map(|r| r.ec_signed_zero_sums).sum(),
        ols_slope_ops,
        r2_ops,
        rows,
    }
}
