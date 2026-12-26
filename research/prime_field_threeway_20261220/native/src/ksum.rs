#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::curve::Curve;
use crate::field::{FieldCtx, FieldOps};
use crate::split_graph::{build_pair_shifts, verify_m4_witness, DecompWitness, PairShift, SignedTerm};

#[derive(Clone, Debug)]
pub struct KSumTable {
    pub shifts: Vec<PairShift>,
    pub by_x: HashMap<u64, Vec<(u64, [SignedTerm; 2])>>,
    pub setup_ops: FieldOps,
}

/// Family 3 (Generic non-IC reference): build fully charged m = 4 MITM pair table on `fb`.
pub fn build_ksum_table(curve: &Curve, fb: &[(u64, u64)]) -> KSumTable {
    let mut ctx = FieldCtx::new(curve.p);
    let shifts = build_pair_shifts(&mut ctx, curve, fb);
    let mut by_x: HashMap<u64, Vec<(u64, [SignedTerm; 2])>> = HashMap::with_capacity(shifts.len());
    for ps in &shifts {
        by_x.entry(ps.point.0)
            .or_default()
            .push((ps.point.1, ps.terms));
    }
    let setup_ops = ctx.snapshot();
    KSumTable {
        shifts,
        by_x,
        setup_ops,
    }
}

/// Family 3 (Generic non-IC reference): MITM pair-table m = 4 decomposition.
pub fn family3_decompose_m4(
    ctx: &mut FieldCtx,
    curve: &Curve,
    fb: &[(u64, u64)],
    table: &KSumTable,
    g: (u64, u64),
    target_q: (u64, u64),
    max_trials: u64,
) -> Option<DecompWitness> {
    let before_q = ctx.snapshot();
    let mut r_t = Some(target_q);
    for t in 0..max_trials {
        if let Some(rt_pt) = r_t {
            for ps in &table.shifts {
                let r_prime = curve.sub(ctx, Some(rt_pt), Some(ps.point));
                let Some((rx, ry)) = r_prime else {
                    continue;
                };
                if let Some(entries) = table.by_x.get(&rx) {
                    for &(ey, eterms) in entries {
                        let matched = if ey == ry {
                            Some(eterms)
                        } else if ey == (ctx.p - ry) % ctx.p {
                            Some([(-eterms[0].0, eterms[0].1), (-eterms[1].0, eterms[1].1)])
                        } else {
                            None
                        };
                        if let Some(hit) = matched {
                            let query_ops = ctx.snapshot().delta_since(before_q);
                            let terms = [hit[0], hit[1], ps.terms[0], ps.terms[1]];
                            let before_v = ctx.snapshot();
                            let verified =
                                verify_m4_witness(ctx, curve, fb, g, target_q, t, &terms);
                            let verify_ops = ctx.snapshot().delta_since(before_v);
                            return Some(DecompWitness {
                                shift_t: t,
                                query_ops,
                                verify_ops,
                                verified,
                            });
                        }
                    }
                }
            }
        }
        r_t = curve.add(ctx, r_t, Some(g));
    }
    None
}
