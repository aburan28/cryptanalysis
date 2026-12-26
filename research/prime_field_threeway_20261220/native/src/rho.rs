#![forbid(unsafe_code)]

use crate::curve::{Curve, Point};
use crate::field::{mod_inv_raw, FieldCtx, FieldOps, SplitMix64};

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub steps: u64,
    pub restarts: u64,
    pub total_ops: FieldOps,
    pub verified: bool,
}

/// Matched plain Teske-Brent Pollard rho (20-partition additive walk, no negation map).
pub fn solve_rho_plain_brent(
    curve: &Curve,
    g: (u64, u64),
    q: (u64, u64),
    n: u64,
    seed: u64,
) -> RhoResult {
    const NUM_PARTITIONS: usize = 20;
    let mut ctx = FieldCtx::new(curve.p);
    let mut rng = SplitMix64::new(seed);

    // Build 20 additive walk step points M_j = [a_j]G + [b_j]Q (charged!).
    let mut step_pts: [Point; NUM_PARTITIONS] = [None; NUM_PARTITIONS];
    let mut step_a = [0u64; NUM_PARTITIONS];
    let mut step_b = [0u64; NUM_PARTITIONS];
    for j in 0..NUM_PARTITIONS {
        let aj = 1 + rng.next_range(n - 1);
        let bj = 1 + rng.next_range(n - 1);
        let ag = curve.scalar_mul(&mut ctx, Some(g), aj);
        let bq = curve.scalar_mul(&mut ctx, Some(q), bj);
        step_pts[j] = curve.add(&mut ctx, ag, bq);
        step_a[j] = aj;
        step_b[j] = bj;
    }

    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    loop {
        let a0 = 1 + rng.next_range(n - 1);
        let b0 = 1 + rng.next_range(n - 1);
        let start_pt = {
            let ag = curve.scalar_mul(&mut ctx, Some(g), a0);
            let bq = curve.scalar_mul(&mut ctx, Some(q), b0);
            curve.add(&mut ctx, ag, bq)
        };

        let mut tort_pt = start_pt;
        let mut tort_a = a0;
        let mut tort_b = b0;

        let mut hare_pt = start_pt;
        let mut hare_a = a0;
        let mut hare_b = b0;

        let mut power = 1u64;
        let mut lam = 0u64;

        loop {
            if lam == power {
                tort_pt = hare_pt;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let part = match hare_pt {
                Some((x, _)) => (x as usize) % NUM_PARTITIONS,
                None => 0,
            };
            hare_pt = curve.add(&mut ctx, hare_pt, step_pts[part]);
            hare_a = (hare_a + step_a[part]) % n;
            hare_b = (hare_b + step_b[part]) % n;
            lam += 1;
            total_steps += 1;

            if hare_pt == tort_pt {
                let db = (tort_b + n - hare_b) % n;
                if db == 0 {
                    restarts += 1;
                    break;
                }
                let da = (hare_a + n - tort_a) % n;
                if let Some(inv_db) = mod_inv_raw(db, n) {
                    let k = ((da as u128 * inv_db as u128) % (n as u128)) as u64;
                    let check = curve.scalar_mul(&mut ctx, Some(g), k);
                    let verified = check == Some(q);
                    if verified {
                        return RhoResult {
                            recovered_k: k,
                            steps: total_steps,
                            restarts,
                            total_ops: ctx.snapshot(),
                            verified: true,
                        };
                    }
                }
                restarts += 1;
                break;
            }
        }
    }
}
