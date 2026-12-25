//! Cycle-free Montgomery-batched distinguished-point Pollard rho solvers (`W = 16`, `r_steps = 32`):
//! - `solve_plain_dp_w16`: standard batched affine `r`-adding DP rho.
//! - `solve_bestof2_shared_pm_w16`: PR #3290/#3293 shared-inversion `(P + R, P - R)` DP rho.

use std::collections::HashMap;

use crate::ec::{
    batch_inv_fp, fp_mul_c, fp_sqr_c, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, Curve,
    OpCounters, Point, SplitMix64,
};

pub const R_STEPS: usize = 32;

#[derive(Clone, Copy, Debug)]
struct StepEntry {
    x: u64,
    y: u64,
    u: u64,
    v: u64,
}

#[derive(Clone, Debug, Default)]
pub struct RhoOutcome {
    pub recovered_x: Option<u64>,
    pub steps: u64,
    pub reseeds: u64,
    pub counters: OpCounters,
}

#[inline]
fn branch_hash(x: u64) -> usize {
    let mut z = x.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z ^= z >> 30;
    (z as usize) & (R_STEPS - 1)
}

#[inline]
fn is_dp(x: u64, dp_mask: u64) -> bool {
    (x & dp_mask) == 0
}

fn build_step_table(curve: &Curve, q: Point, rng: &mut SplitMix64) -> Vec<StepEntry> {
    let mut table = Vec::with_capacity(R_STEPS);
    while table.len() < R_STEPS {
        let u = rng.next_range(curve.r - 1) + 1;
        let v = rng.next_range(curve.r - 1) + 1;
        let pt = curve.add_raw(curve.scalar_mul_raw(u, curve.g), curve.scalar_mul_raw(v, q));
        if let Point::Affine { x, y } = pt {
            table.push(StepEntry { x, y, u, v });
        }
    }
    table
}

fn spawn_walker(curve: &Curve, q: Point, rng: &mut SplitMix64) -> (u64, u64, u64, u64) {
    loop {
        let a = rng.next_range(curve.r - 1) + 1;
        let b = rng.next_range(curve.r - 1) + 1;
        let pt = curve.add_raw(curve.scalar_mul_raw(a, curve.g), curve.scalar_mul_raw(b, q));
        if let Point::Affine { x, y } = pt {
            return (x, y, a, b);
        }
    }
}

enum DpInsert {
    Inserted,
    FruitlessCycle,
    Recovered(u64),
}

fn record_dp(
    dp_table: &mut HashMap<u64, (u64, u64, u64)>,
    curve: &Curve,
    x: u64,
    y: u64,
    a: u64,
    b: u64,
    counters: &mut OpCounters,
) -> DpInsert {
    counters.table_ops += 1;
    if let Some(&(y0, a0, b0)) = dp_table.get(&x) {
        let (a_eff, b_eff) = if y == y0 {
            (a, b)
        } else {
            (mod_neg(a, curve.r), mod_neg(b, curve.r))
        };
        let db = mod_sub(b0, b_eff, curve.r);
        if db == 0 {
            return DpInsert::FruitlessCycle;
        }
        let da = mod_sub(a_eff, a0, curve.r);
        counters.fr_inv += 1;
        counters.fr_mul += 1;
        let k = mod_mul(da, mod_inv(db, curve.r), curve.r);
        DpInsert::Recovered(k)
    } else {
        dp_table.insert(x, (y, a, b));
        DpInsert::Inserted
    }
}

pub fn solve_plain_dp(curve: &Curve, q: Point, w: usize, seed: u64) -> RhoOutcome {
    let mut rng = SplitMix64::new(seed);
    let steps = build_step_table(curve, q, &mut rng);
    let dp_mask = (1u64 << curve.dp_bits) - 1;
    let max_trail = 20u64 * (1u64 << curve.dp_bits);
    let p = curve.p;

    let mut xs = vec![0u64; w];
    let mut ys = vec![0u64; w];
    let mut a_s = vec![0u64; w];
    let mut b_s = vec![0u64; w];
    let mut trails = vec![0u64; w];
    for j in 0..w {
        let (x, y, a, b) = spawn_walker(curve, q, &mut rng);
        xs[j] = x;
        ys[j] = y;
        a_s[j] = a;
        b_s[j] = b;
    }

    let mut chosen = vec![0usize; w];
    let mut dens = vec![0u64; w];
    let mut prefix = vec![0u64; w];
    let mut invs = vec![0u64; w];
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();
    let mut out = RhoOutcome::default();

    let max_rounds = 500_000u64;
    for _ in 0..max_rounds {
        for j in 0..w {
            let idx = branch_hash(xs[j]);
            chosen[j] = idx;
            dens[j] = mod_sub(steps[idx].x, xs[j], p);
        }
        batch_inv_fp(&dens, &mut prefix, &mut invs, p, &mut out.counters);

        for j in 0..w {
            out.steps += 1;
            let st = steps[chosen[j]];
            if dens[j] == 0 {
                let np = curve.add_counted(
                    Point::Affine { x: xs[j], y: ys[j] },
                    Point::Affine { x: st.x, y: st.y },
                    &mut out.counters,
                );
                if let Point::Affine { x: nx, y: ny } = np {
                    xs[j] = nx;
                    ys[j] = ny;
                    a_s[j] = mod_add(a_s[j], st.u, curve.r);
                    b_s[j] = mod_add(b_s[j], st.v, curve.r);
                } else {
                    let (nx, ny, na, nb) = spawn_walker(curve, q, &mut rng);
                    xs[j] = nx;
                    ys[j] = ny;
                    a_s[j] = na;
                    b_s[j] = nb;
                    trails[j] = 0;
                    out.reseeds += 1;
                    continue;
                }
            } else {
                let num = mod_sub(st.y, ys[j], p);
                let lam = fp_mul_c(num, invs[j], p, &mut out.counters);
                let nx = mod_sub(
                    mod_sub(fp_sqr_c(lam, p, &mut out.counters), xs[j], p),
                    st.x,
                    p,
                );
                let ny = mod_sub(
                    fp_mul_c(lam, mod_sub(xs[j], nx, p), p, &mut out.counters),
                    ys[j],
                    p,
                );
                xs[j] = nx;
                ys[j] = ny;
                a_s[j] = mod_add(a_s[j], st.u, curve.r);
                b_s[j] = mod_add(b_s[j], st.v, curve.r);
            }

            trails[j] += 1;
            if is_dp(xs[j], dp_mask) {
                match record_dp(
                    &mut dp_table,
                    curve,
                    xs[j],
                    ys[j],
                    a_s[j],
                    b_s[j],
                    &mut out.counters,
                ) {
                    DpInsert::Recovered(k) => {
                        out.recovered_x = Some(k);
                        return out;
                    }
                    DpInsert::FruitlessCycle => {
                        let (nx, ny, na, nb) = spawn_walker(curve, q, &mut rng);
                        xs[j] = nx;
                        ys[j] = ny;
                        a_s[j] = na;
                        b_s[j] = nb;
                        trails[j] = 0;
                        out.reseeds += 1;
                    }
                    DpInsert::Inserted => {
                        trails[j] = 0;
                    }
                }
            } else if trails[j] >= max_trail {
                let (nx, ny, na, nb) = spawn_walker(curve, q, &mut rng);
                xs[j] = nx;
                ys[j] = ny;
                a_s[j] = na;
                b_s[j] = nb;
                trails[j] = 0;
                out.reseeds += 1;
            }
        }
    }
    out
}

pub fn solve_best_of_2_shared_pm(curve: &Curve, q: Point, w: usize, seed: u64) -> RhoOutcome {
    let mut rng = SplitMix64::new(seed);
    let steps = build_step_table(curve, q, &mut rng);
    let dp_mask = (1u64 << curve.dp_bits) - 1;
    let max_trail = 20u64 * (1u64 << curve.dp_bits);
    let p = curve.p;

    let mut xs = vec![0u64; w];
    let mut ys = vec![0u64; w];
    let mut prev_xs = vec![u64::MAX; w];
    let mut a_s = vec![0u64; w];
    let mut b_s = vec![0u64; w];
    let mut trails = vec![0u64; w];
    for j in 0..w {
        let (x, y, a, b) = spawn_walker(curve, q, &mut rng);
        xs[j] = x;
        ys[j] = y;
        a_s[j] = a;
        b_s[j] = b;
    }

    let mut chosen = vec![0usize; w];
    let mut dens = vec![0u64; w];
    let mut prefix = vec![0u64; w];
    let mut invs = vec![0u64; w];
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();
    let mut out = RhoOutcome::default();

    let max_rounds = 500_000u64;
    for _ in 0..max_rounds {
        for j in 0..w {
            let idx = branch_hash(xs[j]);
            chosen[j] = idx;
            dens[j] = mod_sub(steps[idx].x, xs[j], p);
        }
        batch_inv_fp(&dens, &mut prefix, &mut invs, p, &mut out.counters);

        for j in 0..w {
            out.steps += 1;
            let st = steps[chosen[j]];
            if dens[j] == 0 {
                let np = curve.add_counted(
                    Point::Affine { x: xs[j], y: ys[j] },
                    Point::Affine { x: st.x, y: st.y },
                    &mut out.counters,
                );
                if let Point::Affine { x: nx, y: ny } = np {
                    prev_xs[j] = xs[j];
                    xs[j] = nx;
                    ys[j] = ny;
                    a_s[j] = mod_add(a_s[j], st.u, curve.r);
                    b_s[j] = mod_add(b_s[j], st.v, curve.r);
                } else {
                    let (nx, ny, na, nb) = spawn_walker(curve, q, &mut rng);
                    xs[j] = nx;
                    ys[j] = ny;
                    prev_xs[j] = u64::MAX;
                    a_s[j] = na;
                    b_s[j] = nb;
                    trails[j] = 0;
                    out.reseeds += 1;
                    continue;
                }
            } else {
                let inv_d = invs[j];
                let lam_p = fp_mul_c(mod_sub(st.y, ys[j], p), inv_d, p, &mut out.counters);
                let x_p = mod_sub(
                    mod_sub(fp_sqr_c(lam_p, p, &mut out.counters), xs[j], p),
                    st.x,
                    p,
                );
                let neg_ry = mod_neg(st.y, p);
                let lam_m = fp_mul_c(mod_sub(neg_ry, ys[j], p), inv_d, p, &mut out.counters);
                let x_m = mod_sub(
                    mod_sub(fp_sqr_c(lam_m, p, &mut out.counters), xs[j], p),
                    st.x,
                    p,
                );

                // Non-backtracking via prev_x + best-of-2 selection (prefer DP, else smaller x)
                let choose_plus = if x_p == prev_xs[j] {
                    false
                } else if x_m == prev_xs[j] {
                    true
                } else {
                    let dp_p = is_dp(x_p, dp_mask);
                    let dp_m = is_dp(x_m, dp_mask);
                    if dp_p && !dp_m {
                        true
                    } else if dp_m && !dp_p {
                        false
                    } else {
                        x_p <= x_m
                    }
                };

                let (lam_c, x_c) = if choose_plus {
                    (lam_p, x_p)
                } else {
                    (lam_m, x_m)
                };
                let y_c = mod_sub(
                    fp_mul_c(lam_c, mod_sub(xs[j], x_c, p), p, &mut out.counters),
                    ys[j],
                    p,
                );
                prev_xs[j] = xs[j];
                xs[j] = x_c;
                ys[j] = y_c;
                if choose_plus {
                    a_s[j] = mod_add(a_s[j], st.u, curve.r);
                    b_s[j] = mod_add(b_s[j], st.v, curve.r);
                } else {
                    a_s[j] = mod_sub(a_s[j], st.u, curve.r);
                    b_s[j] = mod_sub(b_s[j], st.v, curve.r);
                }
            }

            trails[j] += 1;
            if is_dp(xs[j], dp_mask) {
                match record_dp(
                    &mut dp_table,
                    curve,
                    xs[j],
                    ys[j],
                    a_s[j],
                    b_s[j],
                    &mut out.counters,
                ) {
                    DpInsert::Recovered(k) => {
                        out.recovered_x = Some(k);
                        return out;
                    }
                    DpInsert::FruitlessCycle => {
                        let (nx, ny, na, nb) = spawn_walker(curve, q, &mut rng);
                        xs[j] = nx;
                        ys[j] = ny;
                        prev_xs[j] = u64::MAX;
                        a_s[j] = na;
                        b_s[j] = nb;
                        trails[j] = 0;
                        out.reseeds += 1;
                    }
                    DpInsert::Inserted => {
                        trails[j] = 0;
                    }
                }
            } else if trails[j] >= max_trail {
                let (nx, ny, na, nb) = spawn_walker(curve, q, &mut rng);
                xs[j] = nx;
                ys[j] = ny;
                prev_xs[j] = u64::MAX;
                a_s[j] = na;
                b_s[j] = nb;
                trails[j] = 0;
                out.reseeds += 1;
            }
        }
    }
    out
}
