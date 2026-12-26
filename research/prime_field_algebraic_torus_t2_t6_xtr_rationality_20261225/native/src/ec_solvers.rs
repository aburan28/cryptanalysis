#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

use crate::arith::{add_mod, inv_mod, mul_mod, sub_mod};
use crate::ec::{Curve, Point};
use crate::prng::SplitMix64;

#[derive(Clone, Debug)]
pub struct EcSolveResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub ops30: u64,
    pub wall_us: u64,
}

/// Cold `W = 16`-walk Montgomery-batched distinguished-point Pollard rho on prime-order `E(F_p)`
/// with a `32`-entry `r`-adding table.
pub fn solve_ec_rho_w16(
    curve: &Curve,
    q_pt: Point,
    rng: &mut SplitMix64,
) -> EcSolveResult {
    let t0 = Instant::now();
    const W: usize = 16;
    const R: usize = 32;
    let p = curve.p;
    let n = curve.order;
    let n_bits = 64 - n.leading_zeros();
    let dp_bits = (n_bits / 2).saturating_sub(5).clamp(1, 9);
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut total_group_ops = 0u64;
    let mut fp_muls = 0u64;
    let mut fp_invs = 0u64;

    let recovered_k = loop {
        let mut step_a = [0u64; R];
        let mut step_b = [0u64; R];
        let mut step_pt = [Point::infinity(); R];
        for i in 0..R {
            let a = rng.gen_in(1, n);
            let b = rng.gen_in(1, n);
            step_a[i] = a;
            step_b[i] = b;
            step_pt[i] = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q_pt));
        }

        let mut cur_a = [0u64; W];
        let mut cur_b = [0u64; W];
        let mut cur_pt = [Point::infinity(); W];
        for w in 0..W {
            let a = rng.gen_in(1, n);
            let b = rng.gen_in(1, n);
            cur_a[w] = a;
            cur_b[w] = b;
            cur_pt[w] = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q_pt));
        }

        let mut dps: HashMap<Point, (u64, u64)> = HashMap::new();
        let max_steps = ((n as f64).sqrt() * 24.0) as u64 + 10_000;
        let mut local_steps = 0u64;
        let mut found: Option<u64> = None;

        'walk: while local_steps < max_steps {
            // Prepare batch of W additions cur_pt[w] + step_pt[idx[w]].
            let mut idxs = [0usize; W];
            let mut dens = [0u64; W];
            let mut normal = [false; W];
            let mut prefix = [1u64; W];
            let mut acc = 1u64;

            for w in 0..W {
                let pt = cur_pt[w];
                let idx = if pt.inf { 0 } else { (pt.x as usize) & (R - 1) };
                idxs[w] = idx;
                let sp = step_pt[idx];
                if !pt.inf && !sp.inf && pt.x != sp.x {
                    let dx = sub_mod(sp.x, pt.x, p);
                    dens[w] = dx;
                    normal[w] = true;
                    prefix[w] = acc;
                    acc = mul_mod(acc, dx, p);
                    fp_muls += 1;
                }
            }

            let mut inv_acc = inv_mod(acc, p).unwrap_or(0);
            fp_invs += 1;
            let mut invs = [0u64; W];
            for w in (0..W).rev() {
                if normal[w] {
                    invs[w] = mul_mod(inv_acc, prefix[w], p);
                    inv_acc = mul_mod(inv_acc, dens[w], p);
                    fp_muls += 2;
                }
            }

            for w in 0..W {
                let idx = idxs[w];
                if normal[w] {
                    let p1 = cur_pt[w];
                    let p2 = step_pt[idx];
                    let dy = sub_mod(p2.y, p1.y, p);
                    let lam = mul_mod(dy, invs[w], p);
                    let lam2 = mul_mod(lam, lam, p);
                    let x3 = sub_mod(sub_mod(lam2, p1.x, p), p2.x, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
                    cur_pt[w] = Point::new(x3, y3);
                    fp_muls += 3;
                } else {
                    cur_pt[w] = curve.add(cur_pt[w], step_pt[idx]);
                    fp_invs += 1;
                    fp_muls += 3;
                }
                cur_a[w] = add_mod(cur_a[w], step_a[idx], n);
                cur_b[w] = add_mod(cur_b[w], step_b[idx], n);
                total_group_ops += 1;
                local_steps += 1;

                if !cur_pt[w].inf && (cur_pt[w].x & dp_mask) == 0 {
                    if let Some(&(a0, b0)) = dps.get(&cur_pt[w]) {
                        let db = sub_mod(cur_b[w], b0, n);
                        if db != 0 {
                            let da = sub_mod(a0, cur_a[w], n);
                            if let Some(db_inv) = inv_mod(db, n) {
                                found = Some(mul_mod(da, db_inv, n));
                                break 'walk;
                            }
                        }
                    } else {
                        dps.insert(cur_pt[w], (cur_a[w], cur_b[w]));
                    }
                }
            }
        }

        if let Some(k) = found {
            break k;
        }
    };

    let verified = curve.scalar_mul(recovered_k, curve.g) == q_pt;
    let ops30 = fp_muls + 30 * fp_invs;
    let wall_us = t0.elapsed().as_micros() as u64;

    EcSolveResult {
        recovered_k,
        verified,
        group_ops: total_group_ops,
        ops30,
        wall_us,
    }
}
