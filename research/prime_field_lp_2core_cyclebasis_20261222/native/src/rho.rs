//! Matched cycle-free distinguished-point Pollard rho on `(E, G, Q)`.

use std::collections::HashMap;

use crate::ec::{mod_add, mod_inv, mod_mul, mod_neg, mod_sub, Curve, OpCounters, Point, SplitMix64};

const NUM_BRANCHES: usize = 16;

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub steps: u64,
    pub counters: OpCounters,
    pub recovered_x: Option<u64>,
    pub dp_collisions: u64,
}

pub fn solve_pollard_rho(curve: &Curve, q: Point, seed: u64, max_steps: u64) -> RhoResult {
    let mut rng = SplitMix64::new(seed);
    let r = curve.r;
    let mask = (1u64 << curve.dp_mask_bits) - 1;
    let mut counters = OpCounters::default();

    // Build 16-branch Teske r-adding walk table.
    let mut step_a = [0u64; NUM_BRANCHES];
    let mut step_b = [0u64; NUM_BRANCHES];
    let mut step_pt = [Point::Infinity; NUM_BRANCHES];
    for i in 0..NUM_BRANCHES {
        let da = 1 + rng.next_range(r - 1);
        let db = 1 + rng.next_range(r - 1);
        step_a[i] = da;
        step_b[i] = db;
        let p1 = curve.mul(da, curve.g);
        let p2 = curve.mul(db, q);
        step_pt[i] = curve.add(p1, p2);
    }

    let mut table: HashMap<u64, (u64, u64, u64)> = HashMap::new(); // x -> (y, a, b)
    let mut a = 1 + rng.next_range(r - 1);
    let mut b = 1 + rng.next_range(r - 1);
    let mut pt = curve.add(curve.mul(a, curve.g), curve.mul(b, q));
    let mut steps = 0u64;
    let mut dp_collisions = 0u64;

    while steps < max_steps {
        let (x, y) = match pt {
            Point::Infinity => {
                // Re-seed walk on accidental identity hit.
                a = 1 + rng.next_range(r - 1);
                b = 1 + rng.next_range(r - 1);
                pt = curve.add(curve.mul(a, curve.g), curve.mul(b, q));
                steps += 1;
                continue;
            }
            Point::Affine { x, y } => (x, y),
        };

        if (x & mask) == 0 {
            counters.table_ops += 1;
            if let Some(&(py, pa, pb)) = table.get(&x) {
                dp_collisions += 1;
                let (a2, b2) = if py == y {
                    (pa, pb)
                } else {
                    (mod_neg(pa, r), mod_neg(pb, r))
                };
                let db = mod_sub(b2, b, r);
                let da = mod_sub(a, a2, r);
                counters.fr_ops += 2;
                if db != 0 {
                    if let Some(inv_db) = mod_inv(db, r) {
                        let cand = mod_mul(da, inv_db, r);
                        counters.fr_ops += 2;
                        if curve.mul(cand, curve.g) == q {
                            return RhoResult {
                                steps,
                                counters,
                                recovered_x: Some(cand),
                                dp_collisions,
                            };
                        }
                    }
                }
                // Non-informative collision (same walk branch): restart at fresh point.
                a = 1 + rng.next_range(r - 1);
                b = 1 + rng.next_range(r - 1);
                pt = curve.add(curve.mul(a, curve.g), curve.mul(b, q));
                steps += 1;
                continue;
            } else {
                table.insert(x, (y, a, b));
            }
        }

        let br = (x as usize) % NUM_BRANCHES;
        pt = curve.add_counted(pt, step_pt[br], &mut counters.fp_ops);
        a = mod_add(a, step_a[br], r);
        b = mod_add(b, step_b[br], r);
        counters.fr_ops += 2;
        steps += 1;
    }

    RhoResult {
        steps,
        counters,
        recovered_x: None,
        dp_collisions,
    }
}
