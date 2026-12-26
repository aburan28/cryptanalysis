//! Live m = 2 Semaev S_3 Index Calculus on cold ordinary prime-order E(F_p) (Omega(N^{2/3})).

use std::collections::HashMap;
use std::time::Instant;

use crate::curve::{EcFp, PtFp};
use crate::field::{add_mod, inv_mod, mul_mod, neg_mod, sqrt_mod, sub_mod, SplitMix64};

#[derive(Clone, Debug)]
pub struct SemaevIcMetrics {
    pub verified: bool,
    pub fb_size: usize,
    pub total_ops: u64,
    pub s3_relations_total: u64,
    pub s3_relations_verified: u64,
    pub wall_ns: u64,
}

#[derive(Clone)]
struct SparseRow {
    coeffs: Vec<(usize, u64)>, // sorted by col index, nonzero mod n
    u_rhs: u64,
    v_rhs: u64,
}

fn add_sparse_scaled(
    row: &mut SparseRow,
    pivot: &SparseRow,
    factor: u64,
    n: u64,
    la_muls: &mut u64,
) {
    // row <- row - factor * pivot (mod n)
    let mut out = Vec::with_capacity(row.coeffs.len() + pivot.coeffs.len());
    let mut i = 0usize;
    let mut j = 0usize;
    while i < row.coeffs.len() && j < pivot.coeffs.len() {
        let (ci, vi) = row.coeffs[i];
        let (cj, vj) = pivot.coeffs[j];
        if ci < cj {
            out.push((ci, vi));
            i += 1;
        } else if cj < ci {
            let nv = neg_mod(mul_mod(factor, vj, n), n);
            *la_muls += 1;
            if nv != 0 {
                out.push((cj, nv));
            }
            j += 1;
        } else {
            let nv = sub_mod(vi, mul_mod(factor, vj, n), n);
            *la_muls += 1;
            if nv != 0 {
                out.push((ci, nv));
            }
            i += 1;
            j += 1;
        }
    }
    while i < row.coeffs.len() {
        out.push(row.coeffs[i]);
        i += 1;
    }
    while j < pivot.coeffs.len() {
        let (cj, vj) = pivot.coeffs[j];
        let nv = neg_mod(mul_mod(factor, vj, n), n);
        *la_muls += 1;
        if nv != 0 {
            out.push((cj, nv));
        }
        j += 1;
    }
    row.coeffs = out;
    row.u_rhs = sub_mod(row.u_rhs, mul_mod(factor, pivot.u_rhs, n), n);
    row.v_rhs = sub_mod(row.v_rhs, mul_mod(factor, pivot.v_rhs, n), n);
    *la_muls += 2;
}

/// Incremental sparse Gaussian elimination mod N: inserts a relation row; if it reduces to an empty
/// FB vector with v_rhs != 0, returns Some(k) immediately!
fn insert_sparse_row(
    pivots: &mut HashMap<usize, SparseRow>,
    mut row: SparseRow,
    n: u64,
    la_muls: &mut u64,
) -> Option<u64> {
    while let Some(&(col, val)) = row.coeffs.first() {
        if let Some(piv) = pivots.get(&col) {
            add_sparse_scaled(&mut row, piv, val, n, la_muls);
        } else {
            let inv = inv_mod(val, n)?;
            for (_, v) in &mut row.coeffs {
                *v = mul_mod(*v, inv, n);
                *la_muls += 1;
            }
            row.u_rhs = mul_mod(row.u_rhs, inv, n);
            row.v_rhs = mul_mod(row.v_rhs, inv, n);
            *la_muls += 2;
            pivots.insert(col, row);
            return None;
        }
    }
    if row.v_rhs != 0 {
        let inv_v = inv_mod(row.v_rhs, n)?;
        let k = neg_mod(mul_mod(row.u_rhs, inv_v, n), n);
        return Some(k);
    }
    None
}

pub fn solve_ord_semaev_s3_ic(
    curve: &EcFp,
    n: u64,
    gen: PtFp,
    target_q: PtFp,
    k_true: u64,
    rng: &mut SplitMix64,
) -> SemaevIcMetrics {
    let t0 = Instant::now();
    let p = curve.p;
    let fb_size = (1.15 * ((2.0 * (n as f64)).cbrt())).ceil().max(8.0) as usize;

    // Build factor base of canonical points P_i = (x_i, y_i) with y_i <= p / 2
    let mut fb: Vec<(u64, u64)> = Vec::with_capacity(fb_size);
    let mut x = 1u64;
    while fb.len() < fb_size && x < p {
        let r = curve.rhs(x);
        if r != 0 {
            if let Some(y) = sqrt_mod(r, p) {
                let cy = y.min(p - y);
                fb.push((x, cy));
            }
        }
        x += 1;
    }
    let m = fb.len();

    // Precompute pairwise sums P_i + P_j and P_i - P_j keyed by x-coordinate
    let mut pair_table: HashMap<u64, (usize, usize, i8, u64)> = HashMap::with_capacity(m * m);
    let mut table_ec_ops = 0u64;
    let mut fmuls = 0u64;
    for (i, &(xi, yi)) in fb.iter().enumerate() {
        let pi = PtFp::Aff(xi, yi);
        for (j, &(xj, yj)) in fb.iter().enumerate().skip(i) {
            let pj = PtFp::Aff(xj, yj);
            let sum = curve.add_counted(pi, pj, &mut fmuls);
            table_ec_ops += 1;
            if let PtFp::Aff(sx, sy) = sum {
                pair_table.entry(sx).or_insert((i, j, 1, sy));
            }
            if i != j {
                let diff = curve.add_counted(pi, curve.neg(pj), &mut fmuls);
                table_ec_ops += 1;
                if let PtFp::Aff(dx, dy) = diff {
                    pair_table.entry(dx).or_insert((i, j, -1, dy));
                }
            }
        }
    }

    // Random walk collecting S_3 relations and incrementally eliminating mod N
    let step_a = 1 + rng.gen_range(n - 1);
    let step_b = 1 + rng.gen_range(n - 1);
    let step_pt = curve.add(curve.mul(gen, step_a), curve.mul(target_q, step_b));

    let mut cur_a = 1 + rng.gen_range(n - 1);
    let mut cur_b = 1 + rng.gen_range(n - 1);
    let mut cur_pt = curve.add(curve.mul(gen, cur_a), curve.mul(target_q, cur_b));

    let mut pivots: HashMap<usize, SparseRow> = HashMap::with_capacity(m);
    let mut rel_ec_ops = 0u64;
    let mut la_muls = 0u64;
    let mut s3_relations_total = 0u64;
    let mut s3_relations_verified = 0u64;

    let k_rec = loop {
        cur_pt = curve.add_counted(cur_pt, step_pt, &mut fmuls);
        rel_ec_ops += 1;
        cur_a = add_mod(cur_a, step_a, n);
        cur_b = add_mod(cur_b, step_b, n);

        if let PtFp::Aff(rx, ry) = cur_pt {
            if let Some(&(i, j, sj, sy)) = pair_table.get(&rx) {
                // Exact Semaev S_3(x_i, x_j, x_R) == 0 mod p verification
                s3_relations_total += 1;
                if curve.eval_s3(fb[i].0, fb[j].0, rx) == 0 {
                    s3_relations_verified += 1;
                }
                let sr: i8 = if ry == sy { 1 } else { -1 };
                // P_i + sj * P_j == sr * (cur_a * G + cur_b * Q)
                let mut coeffs: Vec<(usize, u64)> = Vec::with_capacity(2);
                if i == j {
                    let c = if sj > 0 { 2 % n } else { 0 };
                    if c != 0 {
                        coeffs.push((i, c));
                    }
                } else {
                    coeffs.push((i, 1));
                    let cj = if sj > 0 { 1 } else { n - 1 };
                    coeffs.push((j, cj));
                }
                let u_rhs = if sr > 0 { cur_a } else { neg_mod(cur_a, n) };
                let v_rhs = if sr > 0 { cur_b } else { neg_mod(cur_b, n) };
                let row = SparseRow {
                    coeffs,
                    u_rhs,
                    v_rhs,
                };
                if let Some(k) = insert_sparse_row(&mut pivots, row, n, &mut la_muls) {
                    if curve.mul(gen, k) == target_q {
                        break k;
                    }
                }
            }
        }
    };

    let verified = curve.mul(gen, k_rec) == target_q && k_rec == k_true;
    let total_ops = table_ec_ops + rel_ec_ops + (la_muls / 5);
    let wall_ns = t0.elapsed().as_nanos() as u64;

    SemaevIcMetrics {
        verified,
        fb_size: m,
        total_ops,
        s3_relations_total,
        s3_relations_verified,
        wall_ns,
    }
}
