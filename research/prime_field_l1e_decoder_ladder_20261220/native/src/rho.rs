//! Matched plain Teske-Brent Pollard rho reference in the same crate and OpCounter.

use crate::arith::{mod_add, mod_inv, mod_mul, mod_sub, OpCounter, SplitMix64};
use crate::ec::{Curve, Point};

const TESKE_BRANCHES: usize = 32;

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub secret_k: u64,
    pub recovered_k: u64,
    pub verified: bool,
    pub restarts: u64,
    pub ops: OpCounter,
}

#[inline]
fn branch_idx(pt: Point) -> usize {
    match pt {
        Point::Inf => 0,
        Point::Affine(x, _) => (x as usize) % TESKE_BRANCHES,
    }
}

/// Solve Q = k * G on prime-order curve using 32-branch Teske r-adding walk with Brent cycle detection.
pub fn solve_teske_brent_rho(curve: &Curve, q: Point, secret_k: u64, seed: u64) -> RhoResult {
    let mut rng = SplitMix64::new(seed);
    let mut ops = OpCounter::default();
    let r = curve.r;

    // Precompute 32 Teske steps R_j = c_j * G + d_j * Q (counted in ops!)
    let mut steps = Vec::with_capacity(TESKE_BRANCHES);
    for _ in 0..TESKE_BRANCHES {
        let c = 1 + rng.gen_range(r - 1);
        let d = 1 + rng.gen_range(r - 1);
        let cg = curve.scalar_mul(c, curve.g, &mut ops);
        let dq = curve.scalar_mul(d, q, &mut ops);
        let step_pt = curve.add(cg, dq, &mut ops);
        steps.push((step_pt, c, d));
    }

    let step_fn = |pt: Point, a: u64, b: u64, ops: &mut OpCounter| -> (Point, u64, u64) {
        let j = branch_idx(pt);
        let (sp, cj, dj) = steps[j];
        let next_pt = curve.add(pt, sp, ops);
        let next_a = mod_add(a, cj, r);
        let next_b = mod_add(b, dj, r);
        (next_pt, next_a, next_b)
    };

    let mut restarts = 0u64;
    loop {
        let a0 = 1 + rng.gen_range(r - 1);
        let b0 = 1 + rng.gen_range(r - 1);
        let ag = curve.scalar_mul(a0, curve.g, &mut ops);
        let bq = curve.scalar_mul(b0, q, &mut ops);
        let start_pt = curve.add(ag, bq, &mut ops);

        // Brent's cycle finding algorithm
        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tort_pt, mut tort_a, mut tort_b) = (start_pt, a0, b0);
        let (mut hare_pt, mut hare_a, mut hare_b) = step_fn(start_pt, a0, b0, &mut ops);

        while tort_pt != hare_pt {
            if power == lam {
                tort_pt = hare_pt;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = step_fn(hare_pt, hare_a, hare_b, &mut ops);
            hare_pt = np;
            hare_a = na;
            hare_b = nb;
            lam += 1;
        }

        let db = mod_sub(hare_b, tort_b, r);
        if db != 0 {
            let da = mod_sub(tort_a, hare_a, r);
            let inv_db = mod_inv(db, r).expect("prime order r");
            let recovered_k = mod_mul(da, inv_db, r);
            let mut verify_ops = OpCounter::default();
            let check = curve.scalar_mul(recovered_k, curve.g, &mut verify_ops);
            let verified = check == q && recovered_k == secret_k;
            return RhoResult {
                secret_k,
                recovered_k,
                verified,
                restarts,
                ops,
            };
        }
        restarts += 1;
    }
}
