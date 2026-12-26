#![forbid(unsafe_code)]

use crate::ec::{mod_add, mod_inv, mod_sub, Curve, Point};
use crate::prng::{mod_mul, ols_slope_intercept_r2, SplitMix64};

#[derive(Clone, Debug)]
pub struct RhoCurveRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub trials: usize,
    pub verified: usize,
    pub mean_steps: f64,
    pub mean_s_over_sqrt_n: f64,
    pub restarts: u64,
}

#[derive(Clone, Debug)]
pub struct Panel4Result {
    pub rho_rows: Vec<RhoCurveRow>,
    pub total_rho_trials: usize,
    pub total_rho_verified: usize,
    pub total_rho_restarts: u64,
    pub rho_ols_slope: f64,
    pub rho_r2: f64,
    pub rho_mean_s: f64,
    pub rho_ram_bytes: u64,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

/// Canonical negation map: if y > p/2, negate (pt, a, b) -> (-pt, -a, -b).
#[inline]
fn canonicalize_neg(curve: &Curve, st: WalkState) -> WalkState {
    match st.pt {
        Point::Inf => st,
        Point::Affine(x, y) => {
            if y > (curve.p >> 1) {
                WalkState {
                    pt: Point::Affine(x, curve.p - y),
                    a: if st.a == 0 { 0 } else { curve.n - st.a },
                    b: if st.b == 0 { 0 } else { curve.n - st.b },
                }
            } else {
                st
            }
        }
    }
}

/// W=16 cycle-free negation Pollard rho using Brent cycle detection in O(1) RAM.
/// Returns (k_recovered, steps, restarts).
pub fn pollard_rho_w16_neg(
    curve: &Curve,
    q: Point,
    seed: u64,
) -> Option<(u64, u64, u64)> {
    const W: usize = 16;
    let mut total_steps = 0u64;
    let max_steps_per_attempt = 25 * ((curve.n as f64).sqrt().ceil() as u64).max(32);

    for attempt in 0u64..16 {
        let restarts = attempt;
        let mut rng = SplitMix64::new(seed ^ (attempt.wrapping_mul(0x9e37_79b9_7f4a_7c15)));
        let mut steps_pt = [Point::Inf; W];
        let mut steps_a = [0u64; W];
        let mut steps_b = [0u64; W];
        for i in 0..W {
            let da = 1 + rng.next_range(curve.n - 1);
            let db = 1 + rng.next_range(curve.n - 1);
            steps_a[i] = da;
            steps_b[i] = db;
            steps_pt[i] = curve.add(curve.mul(curve.g, da), curve.mul(q, db));
        }

        let raw_step = |st: WalkState| -> WalkState {
            let idx = match st.pt {
                Point::Inf => 0usize,
                Point::Affine(x, _) => (x as usize) & (W - 1),
            };
            let next = WalkState {
                pt: curve.add(st.pt, steps_pt[idx]),
                a: mod_add(st.a, steps_a[idx], curve.n),
                b: mod_add(st.b, steps_b[idx], curve.n),
            };
            canonicalize_neg(curve, next)
        };

        // Cycle-free negation transition: escape fruitless 1-cycles & 2-cycles via canonical doubling
        let step_fn = |st: WalkState| -> WalkState {
            let c1 = raw_step(st);
            let c2 = raw_step(c1);
            if c1.pt == st.pt || c2.pt == st.pt {
                let dbl = WalkState {
                    pt: curve.double(st.pt),
                    a: mod_add(st.a, st.a, curve.n),
                    b: mod_add(st.b, st.b, curve.n),
                };
                canonicalize_neg(curve, dbl)
            } else {
                c1
            }
        };

        let a0 = 1 + rng.next_range(curve.n - 1);
        let b0 = 1 + rng.next_range(curve.n - 1);
        let start = canonicalize_neg(
            curve,
            WalkState {
                pt: curve.add(curve.mul(curve.g, a0), curve.mul(q, b0)),
                a: a0,
                b: b0,
            },
        );

        // Brent's cycle finding: O(1) memory, avoids pointless extra steps
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tortoise = start;
        let mut hare = step_fn(start);
        let mut attempt_steps = 1u64;
        total_steps += 1;

        let mut solved = None;
        while attempt_steps < max_steps_per_attempt {
            if tortoise.pt == hare.pt {
                let da = mod_sub(tortoise.a, hare.a, curve.n);
                let db = mod_sub(hare.b, tortoise.b, curve.n);
                if db != 0 {
                    if let Some(inv_db) = mod_inv(db, curve.n) {
                        let k = mod_mul(da, inv_db, curve.n);
                        if curve.mul(curve.g, k) == q {
                            solved = Some(k);
                            break;
                        }
                    }
                }
                // Check negated relation in case of Fruitless 2-cycle under negation map
                let da2 = mod_add(tortoise.a, hare.a, curve.n);
                let db2 = mod_add(tortoise.b, hare.b, curve.n);
                if db2 != 0 {
                    if let Some(inv_db2) = mod_inv(db2, curve.n) {
                        let k = mod_mul(curve.n - (da2 % curve.n), inv_db2, curve.n);
                        if curve.mul(curve.g, k) == q {
                            solved = Some(k);
                            break;
                        }
                    }
                }
                break;
            }
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare);
            lam += 1;
            attempt_steps += 1;
            total_steps += 1;
        }

        if let Some(k) = solved {
            return Some((k, total_steps, restarts));
        }
    }
    None
}

pub fn run_panel4(
    cold_curves: &[Curve],
    targets_per_curve: usize,
    seed_rho: u64,
) -> Panel4Result {
    let mut rng = SplitMix64::new(seed_rho);
    let mut rho_rows = Vec::with_capacity(cold_curves.len());
    let mut xs = Vec::with_capacity(cold_curves.len());
    let mut ys = Vec::with_capacity(cold_curves.len());
    let mut total_trials = 0usize;
    let mut total_verified = 0usize;
    let mut total_restarts = 0u64;

    for (idx, curve) in cold_curves.iter().enumerate() {
        let mut sum_steps = 0.0;
        let mut ver = 0usize;
        let mut rest = 0u64;
        for t in 0..targets_per_curve {
            total_trials += 1;
            let k_true = 1 + rng.next_range(curve.n - 1);
            let q = curve.mul(curve.g, k_true);
            let run_seed = seed_rho ^ (((idx as u64) << 16) | (t as u64)).wrapping_mul(0x94d0_49bb_1331_11eb);
            if let Some((k_rec, steps, r)) = pollard_rho_w16_neg(curve, q, run_seed) {
                if k_rec == k_true && curve.mul(curve.g, k_rec) == q {
                    ver += 1;
                    total_verified += 1;
                }
                sum_steps += steps as f64;
                rest += r;
                total_restarts += r;
            }
        }
        let mean_steps = sum_steps / (targets_per_curve as f64);
        let mean_s = mean_steps / (curve.n as f64).sqrt();
        xs.push((curve.n as f64).log2());
        ys.push(mean_steps.log2());

        rho_rows.push(RhoCurveRow {
            curve_idx: idx,
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            trials: targets_per_curve,
            verified: ver,
            mean_steps,
            mean_s_over_sqrt_n: mean_s,
            restarts: rest,
        });
    }

    let (rho_ols_slope, _, rho_r2) = ols_slope_intercept_r2(&xs, &ys);
    let rho_mean_s =
        rho_rows.iter().map(|r| r.mean_s_over_sqrt_n).sum::<f64>() / (rho_rows.len() as f64);

    // O(1) RAM: 16 branch steps * (Point + 2*u64) + 2 walk states = 16*32 + 2*32 = 576 B
    let rho_ram_bytes = 576u64;

    Panel4Result {
        rho_rows,
        total_rho_trials: total_trials,
        total_rho_verified: total_verified,
        total_rho_restarts: total_restarts,
        rho_ols_slope,
        rho_r2,
        rho_mean_s,
        rho_ram_bytes,
    }
}
