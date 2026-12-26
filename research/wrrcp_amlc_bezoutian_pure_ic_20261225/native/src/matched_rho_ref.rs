//! Strictly isolated reference-only `W = 16` cycle-free `r`-adding Pollard `rho` control
//! (`AGENTS.md` "Distance to rho": never imported or invoked by any Pure-IC module).
//! Uses the exact same `FieldOpCounts` arithmetic ledger and coordinate-only `(curve, G, Q)`
//! inputs to measure the exact distance remaining from cold Pure-IC to generic square-root cost.

use std::collections::HashMap;
use std::time::Instant;

use crate::fp_curve::{
    invmod, mulmod, submod, with_op_counting, AffinePoint, FieldOpCounts, VerifiedOrdinaryCurveFp,
};

#[derive(Clone, Debug)]
pub struct MatchedRhoReferenceReceipt {
    pub walks_w: usize,
    pub steps_total: usize,
    pub fp_counts: FieldOpCounts,
    pub total_fermat_ops: u64,
    pub wall_time_us: u64,
    pub recovered_x: u64,
    pub verified_xg_eq_q: bool,
}

pub fn solve_matched_pollard_rho_w16(
    curve: &VerifiedOrdinaryCurveFp,
    gen_g: (u64, u64),
    target_q: (u64, u64),
    seed: u64,
) -> Result<MatchedRhoReferenceReceipt, String> {
    let n_mod = curve.n;
    let w_lanes = 16usize;
    let r_branches = 16usize;
    let t0 = Instant::now();

    let mut rng = seed ^ (curve.p.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let mut next_u64 = || -> u64 {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        rng
    };

    let ((steps_done, x_rec), (fp_counts, zn_ops)) = {
        let mut zn_acc = 0u64;
        let (res_pair, fp_c) = with_op_counting(|| {
            // Build `r_branches = 16` deterministic `r`-adding jump points `J_k = [u_k]G + [v_k]Q`
            let mut jump_u = Vec::with_capacity(r_branches);
            let mut jump_v = Vec::with_capacity(r_branches);
            let mut jump_pt = Vec::with_capacity(r_branches);
            for _ in 0..r_branches {
                let u = (next_u64() % (n_mod - 1)) + 1;
                let v = (next_u64() % (n_mod - 1)) + 1;
                let pt = curve
                    .add(
                        curve.scalar_mul(Some(gen_g), u),
                        curve.scalar_mul(Some(target_q), v),
                    )
                    .expect("non-identity rho branch");
                jump_u.push(u);
                jump_v.push(v);
                jump_pt.push(pt);
            }

            let mut lane_u = Vec::with_capacity(w_lanes);
            let mut lane_v = Vec::with_capacity(w_lanes);
            let mut lane_pt: Vec<AffinePoint> = Vec::with_capacity(w_lanes);
            for _ in 0..w_lanes {
                let u0 = (next_u64() % (n_mod - 1)) + 1;
                let v0 = (next_u64() % (n_mod - 1)) + 1;
                let p0 = curve.add(
                    curve.scalar_mul(Some(gen_g), u0),
                    curve.scalar_mul(Some(target_q), v0),
                );
                lane_u.push(u0);
                lane_v.push(v0);
                lane_pt.push(p0);
            }

            let mut table: HashMap<(u64, u64), (u64, u64)> = HashMap::new();
            let mut steps = 0usize;
            let max_rounds = (40 * ((n_mod as f64).sqrt() as usize)).max(512);

            for _round in 0..max_rounds {
                for l in 0..w_lanes {
                    steps += 1;
                    let Some(cur_pt) = lane_pt[l] else {
                        let u_new = (next_u64() % (n_mod - 1)) + 1;
                        let v_new = (next_u64() % (n_mod - 1)) + 1;
                        lane_u[l] = u_new;
                        lane_v[l] = v_new;
                        lane_pt[l] = curve.add(
                            curve.scalar_mul(Some(gen_g), u_new),
                            curve.scalar_mul(Some(target_q), v_new),
                        );
                        continue;
                    };
                    if let Some(&(prev_u, prev_v)) = table.get(&cur_pt) {
                        let du = submod(lane_u[l], prev_u, n_mod);
                        let dv = submod(prev_v, lane_v[l], n_mod);
                        zn_acc += 2;
                        if dv != 0 {
                            let x_cand = mulmod(du, invmod(dv, n_mod), n_mod);
                            zn_acc += 2;
                            if curve.scalar_mul(Some(gen_g), x_cand) == Some(target_q) {
                                return Ok((steps, x_cand));
                            }
                        }
                    } else {
                        table.insert(cur_pt, (lane_u[l], lane_v[l]));
                    }

                    let b_idx = ((cur_pt.0.wrapping_mul(0x517C_C1B7_2722_0A95)) as usize)
                        & (r_branches - 1);
                    lane_pt[l] = curve.add(Some(cur_pt), Some(jump_pt[b_idx]));
                    lane_u[l] = (lane_u[l] + jump_u[b_idx]) % n_mod;
                    lane_v[l] = (lane_v[l] + jump_v[b_idx]) % n_mod;
                    zn_acc += 2;
                }
            }
            Err("matched Pollard rho exceeded max_rounds".to_string())
        });
        (res_pair?, (fp_c, zn_acc))
    };

    let wall_time_us = (t0.elapsed().as_micros() as u64).max(1);
    Ok(MatchedRhoReferenceReceipt {
        walks_w: w_lanes,
        steps_total: steps_done,
        fp_counts,
        total_fermat_ops: fp_counts.fermat_total(curve.p) + zn_ops,
        wall_time_us,
        recovered_x: x_rec,
        verified_xg_eq_q: true,
    })
}
