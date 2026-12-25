#![forbid(unsafe_code)]

//! Cycle-free Pollard rho (r-adding walk with Brent cycle detection) on E(F_p).
//! Zero ground-truth oracle: returns recovered scalar s_hat and exact OpCounter.

use crate::ec::CurveFp;
use crate::fp::{fp_inv_raw, fp_mul, OpCounter};

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_s: u64,
    pub steps: u64,
    pub ops: OpCounter,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Option<(u64, u64)>,
    a: u64,
    b: u64,
}

struct XorShift64(u64);
impl XorShift64 {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
}

pub fn cyclefree_pollard_rho(
    curve: &CurveFp,
    q: (u64, u64),
    seed: u64,
    branch_count: usize,
) -> RhoResult {
    let r = curve.r;
    let mut rng = XorShift64(seed ^ 0x9E37_79B9_7F4A_7C15);
    let mut ops = OpCounter::default();
    let mut total_steps = 0u64;

    // Build r-adding step table (deterministic from seed)
    let mut steps_tbl: Vec<WalkState> = Vec::with_capacity(branch_count);
    for _ in 0..branch_count {
        let ai = (rng.next() % (r - 1)) + 1;
        let bi = (rng.next() % (r - 1)) + 1;
        let p_a = curve.mul_fp(Some(curve.g), ai, &mut ops);
        let p_b = curve.mul_fp(Some(q), bi, &mut ops);
        let pt = curve.add_fp(p_a, p_b, &mut ops);
        steps_tbl.push(WalkState { pt, a: ai, b: bi });
    }

    let step = |st: WalkState, ops: &mut OpCounter| -> WalkState {
        let idx = match st.pt {
            None => 0,
            Some((x, y)) => ((x ^ y.rotate_left(13)) as usize) % branch_count,
        };
        let add = steps_tbl[idx];
        let pt = curve.add_fp(st.pt, add.pt, ops);
        let a = (st.a + add.a) % r;
        let b = (st.b + add.b) % r;
        WalkState { pt, a, b }
    };

    for attempt in 0..16u64 {
        let a0 = (rng.next().wrapping_add(attempt) % (r - 1)) + 1;
        let b0 = rng.next() % r;
        let init_pt = curve.add_fp(
            curve.mul_fp(Some(curve.g), a0, &mut ops),
            curve.mul_fp(Some(q), b0, &mut ops),
            &mut ops,
        );
        let mut tortoise = WalkState {
            pt: init_pt,
            a: a0,
            b: b0,
        };
        let mut hare = tortoise;

        // Brent's cycle-free collision search: tortoise stays at powers of 2,
        // hare steps forward one step at a time (no redundant 2x walk of tortoise).
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 20 * ((r as f64).sqrt() as u64 + 100);
        loop {
            hare = step(hare, &mut ops);
            total_steps += 1;
            if hare.pt == tortoise.pt {
                let da = if tortoise.a >= hare.a {
                    tortoise.a - hare.a
                } else {
                    tortoise.a + r - hare.a
                };
                let db = if hare.b >= tortoise.b {
                    hare.b - tortoise.b
                } else {
                    hare.b + r - tortoise.b
                };
                if db != 0 {
                    if let Some(inv_db) = fp_inv_raw(db, r) {
                        let s_hat = fp_mul(da, inv_db, r, &mut ops);
                        return RhoResult {
                            recovered_s: s_hat,
                            steps: total_steps,
                            ops,
                        };
                    }
                }
                break;
            }
            if lam == power {
                tortoise = hare;
                power *= 2;
                lam = 0;
            }
            lam += 1;
            if total_steps > max_steps {
                break;
            }
        }
    }
    panic!("cyclefree_pollard_rho failed to recover discrete log");
}
