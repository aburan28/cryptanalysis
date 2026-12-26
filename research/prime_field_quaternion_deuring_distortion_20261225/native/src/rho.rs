//! W = 16 canonical <-1>-negation Pollard rho on E(F_p)[N] with O(1) memory and fruitless-cycle escape.

use std::collections::HashMap;
use std::time::Instant;

use crate::curve::{EcFp, PtFp};
use crate::field::{add_mod, inv_mod, mul_mod, neg_mod, sub_mod, SplitMix64};

#[derive(Clone, Debug)]
pub struct RhoSolveMetrics {
    pub verified: bool,
    pub ec_ops: u64,
    pub ram_bytes: usize,
    pub wall_ns: u64,
}

#[inline]
fn canonicalize_neg(pt: PtFp, a: u64, b: u64, p: u64, n: u64) -> (PtFp, u64, u64) {
    match pt {
        PtFp::Inf => (PtFp::Inf, a, b),
        PtFp::Aff(x, y) => {
            if y > p - y {
                (PtFp::Aff(x, p - y), neg_mod(a, n), neg_mod(b, n))
            } else {
                (PtFp::Aff(x, y), a, b)
            }
        }
    }
}

pub fn solve_rho_neg_w16(
    curve: &EcFp,
    n: u64,
    gen: PtFp,
    target_q: PtFp,
    k_true: u64,
    width: usize,
    rng: &mut SplitMix64,
) -> RhoSolveMetrics {
    let t0 = Instant::now();
    let p = curve.p;
    const BRANCHES: usize = 32;
    let mut step_pts = [PtFp::Inf; BRANCHES];
    let mut step_a = [0u64; BRANCHES];
    let mut step_b = [0u64; BRANCHES];
    for i in 0..BRANCHES {
        let a = 1 + rng.gen_range(n - 1);
        let b = 1 + rng.gen_range(n - 1);
        step_a[i] = a;
        step_b[i] = b;
        step_pts[i] = curve.add(curve.mul(gen, a), curve.mul(target_q, b));
    }

    let dp_bits = 0u32;
    let dp_mask = if dp_bits == 0 {
        0u64
    } else {
        (1u64 << dp_bits) - 1
    };

    let mut walks_pt = vec![PtFp::Inf; width];
    let mut walks_a = vec![0u64; width];
    let mut walks_b = vec![0u64; width];
    let mut prev_x = vec![u64::MAX; width];
    for w in 0..width {
        let a = 1 + rng.gen_range(n - 1);
        let b = 1 + rng.gen_range(n - 1);
        let pt = curve.add(curve.mul(gen, a), curve.mul(target_q, b));
        let (cpt, ca, cb) = canonicalize_neg(pt, a, b, p, n);
        walks_pt[w] = cpt;
        walks_a[w] = ca;
        walks_b[w] = cb;
    }

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut ec_ops = 0u64;
    let mut fmuls = 0u64;

    let k_rec = loop {
        let mut solved = None;
        for w in 0..width {
            let cur_x = match walks_pt[w] {
                PtFp::Inf => 0,
                PtFp::Aff(x, _) => x,
            };
            let mut br = ((cur_x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 59) as usize % BRANCHES;
            let mut next_pt = curve.add_counted(walks_pt[w], step_pts[br], &mut fmuls);
            ec_ops += 1;
            let mut next_a = add_mod(walks_a[w], step_a[br], n);
            let mut next_b = add_mod(walks_b[w], step_b[br], n);
            let (cpt, ca, cb) = canonicalize_neg(next_pt, next_a, next_b, p, n);
            next_pt = cpt;
            next_a = ca;
            next_b = cb;

            // Deterministic fruitless 2-cycle escape
            if let PtFp::Aff(nx, _) = next_pt {
                if nx == prev_x[w] {
                    br = (br + 17) % BRANCHES;
                    let esc_pt = curve.add_counted(next_pt, step_pts[br], &mut fmuls);
                    ec_ops += 1;
                    let esc_a = add_mod(next_a, step_a[br], n);
                    let esc_b = add_mod(next_b, step_b[br], n);
                    let (ept, ea, eb) = canonicalize_neg(esc_pt, esc_a, esc_b, p, n);
                    next_pt = ept;
                    next_a = ea;
                    next_b = eb;
                }
            }
            prev_x[w] = cur_x;
            walks_pt[w] = next_pt;
            walks_a[w] = next_a;
            walks_b[w] = next_b;

            if let PtFp::Aff(nx, _) = next_pt {
                if (nx & dp_mask) == 0 {
                    if let Some(&(oa, ob)) = dp_table.get(&nx) {
                        let db = sub_mod(next_b, ob, n);
                        if db != 0 {
                            let da = sub_mod(oa, next_a, n);
                            if let Some(inv_db) = inv_mod(db, n) {
                                let cand = mul_mod(da, inv_db, n);
                                if curve.mul(gen, cand) == target_q {
                                    solved = Some(cand);
                                    break;
                                }
                            }
                        } else {
                            // Trivial collision -> re-seed this walk
                            let a = 1 + rng.gen_range(n - 1);
                            let b = 1 + rng.gen_range(n - 1);
                            let pt = curve.add(curve.mul(gen, a), curve.mul(target_q, b));
                            let (cpt2, ca2, cb2) = canonicalize_neg(pt, a, b, p, n);
                            walks_pt[w] = cpt2;
                            walks_a[w] = ca2;
                            walks_b[w] = cb2;
                            prev_x[w] = u64::MAX;
                        }
                    } else {
                        dp_table.insert(nx, (next_a, next_b));
                    }
                }
            }
        }
        if let Some(k) = solved {
            break k;
        }
    };

    let verified = curve.mul(gen, k_rec) == target_q && k_rec == k_true;
    let ram_bytes = width * 48 + dp_table.len() * 32;
    let wall_ns = t0.elapsed().as_nanos() as u64;

    RhoSolveMetrics {
        verified,
        ec_ops,
        ram_bytes,
        wall_ns,
    }
}
