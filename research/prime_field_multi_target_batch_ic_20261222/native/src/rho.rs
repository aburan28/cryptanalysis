//! Cold blind cycle-free Montgomery-batched distinguished-point Pollard rho:
//! 1. `solve_cyclefree_dp_rho`: independent single-target solver (`O(sqrt(n))` per target,
//!    `O(K * sqrt(n))` across `K` independent targets).
//! 2. `solve_multitarget_shared_rho`: true Kuhn-Struik two-phase shared-DP multi-target
//!    Pollard rho (`T = ceil(sqrt(K * r))` pure-`G` walk steps followed by `K` online
//!    target walks from `Q_j + c*G`, `O(sqrt(K * n))` total work).

use std::collections::HashMap;
use std::mem::size_of;
use std::time::Instant;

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

#[derive(Clone, Debug, Default)]
pub struct MultiTargetRhoOutcome {
    pub recovered: Vec<Option<u64>>,
    pub setup_steps: u64,
    pub query_steps: u64,
    pub dp_entries: usize,
    pub dp_bits_used: u32,
    pub table_bytes_est: usize,
    pub setup_counters: OpCounters,
    pub query_counters: OpCounters,
    pub setup_wall_ns: u64,
    pub query_wall_ns: u64,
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

fn build_pure_g_step_table(curve: &Curve, rng: &mut SplitMix64) -> Vec<StepEntry> {
    let mut table = Vec::with_capacity(R_STEPS);
    while table.len() < R_STEPS {
        let u = rng.next_range(curve.r - 1) + 1;
        let pt = curve.scalar_mul_raw(u, curve.g);
        if let Point::Affine { x, y } = pt {
            table.push(StepEntry { x, y, u, v: 0 });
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

fn spawn_g_walker(curve: &Curve, rng: &mut SplitMix64) -> (u64, u64, u64) {
    loop {
        let a = rng.next_range(curve.r - 1) + 1;
        let pt = curve.scalar_mul_raw(a, curve.g);
        if let Point::Affine { x, y } = pt {
            return (x, y, a);
        }
    }
}

fn spawn_target_offset_walker(curve: &Curve, q: Point, rng: &mut SplitMix64) -> (u64, u64, u64) {
    loop {
        let a = rng.next_range(curve.r - 1) + 1;
        let pt = curve.add_raw(curve.scalar_mul_raw(a, curve.g), q);
        if let Point::Affine { x, y } = pt {
            return (x, y, a);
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

pub fn solve_cyclefree_dp_rho(curve: &Curve, q: Point, w: usize, seed: u64) -> RhoOutcome {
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
                let lam = fp_mul_c(mod_sub(st.y, ys[j], p), invs[j], p, &mut out.counters);
                let mut nx = mod_sub(
                    mod_sub(fp_sqr_c(lam, p, &mut out.counters), xs[j], p),
                    st.x,
                    p,
                );
                let mut ny = mod_sub(
                    fp_mul_c(lam, mod_sub(xs[j], nx, p), p, &mut out.counters),
                    ys[j],
                    p,
                );
                let mut na = mod_add(a_s[j], st.u, curve.r);
                let mut nb = mod_add(b_s[j], st.v, curve.r);

                if nx == prev_xs[j] {
                    let neg_ry = mod_neg(st.y, p);
                    let lam_m = fp_mul_c(mod_sub(neg_ry, ys[j], p), invs[j], p, &mut out.counters);
                    nx = mod_sub(
                        mod_sub(fp_sqr_c(lam_m, p, &mut out.counters), xs[j], p),
                        st.x,
                        p,
                    );
                    ny = mod_sub(
                        fp_mul_c(lam_m, mod_sub(xs[j], nx, p), p, &mut out.counters),
                        ys[j],
                        p,
                    );
                    na = mod_sub(a_s[j], st.u, curve.r);
                    nb = mod_sub(b_s[j], st.v, curve.r);
                }

                prev_xs[j] = xs[j];
                xs[j] = nx;
                ys[j] = ny;
                a_s[j] = na;
                b_s[j] = nb;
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

/// Choose DP bits for Kuhn-Struik multi-target Pollard rho so trail length overhead
/// `2^{dp_bits}` remains small relative to the per-target walk length `sqrt(r / K)`.
pub fn choose_mt_dp_bits(curve: &Curve, k: usize) -> u32 {
    let ratio = (curve.r as f64) / (k.max(1) as f64);
    let per_target = ratio.sqrt();
    let log2_pt = per_target.log2().floor() as i32;
    let candidate = (log2_pt - 2).max(2) as u32;
    candidate.min(curve.dp_bits)
}

/// True Kuhn-Struik two-phase shared-DP multi-target Pollard rho (`O(sqrt(K * n))`):
/// - Phase 1: walk `W` Montgomery-batched pure-`G` walkers until `T = ceil(sqrt(K * r))`
///   total steps are completed, storing DPs `(x -> (y, a))` in a shared `HashMap`.
/// - Phase 2: for each blind target `Q_j`, walk `W` Montgomery-batched walkers starting
///   from `Q_j + c_w * G` (`b = 1` invariant) until hitting any `G`-DP, recovering
///   `x_j = (±a_g - a_q) mod r`.
pub fn solve_multitarget_shared_rho(
    curve: &Curve,
    targets: &[Point],
    w: usize,
    seed: u64,
) -> MultiTargetRhoOutcome {
    let k = targets.len();
    let p = curve.p;
    let r = curve.r;
    let mut rng = SplitMix64::new(seed);
    let dp_bits = choose_mt_dp_bits(curve, k);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = 20u64 * (1u64 << dp_bits);
    let target_g_steps = ((k as f64) * (r as f64)).sqrt().ceil() as u64;

    let mut out = MultiTargetRhoOutcome {
        recovered: vec![None; k],
        dp_bits_used: dp_bits,
        ..Default::default()
    };

    // Phase 1: build shared pure-G DP table with T = ceil(sqrt(K * r)) steps.
    let t_s0 = Instant::now();
    let steps = build_pure_g_step_table(curve, &mut rng);
    let mut xs = vec![0u64; w];
    let mut ys = vec![0u64; w];
    let mut prev_xs = vec![u64::MAX; w];
    let mut a_s = vec![0u64; w];
    let mut trails = vec![0u64; w];
    for j in 0..w {
        let (x, y, a) = spawn_g_walker(curve, &mut rng);
        xs[j] = x;
        ys[j] = y;
        a_s[j] = a;
    }

    let mut chosen = vec![0usize; w];
    let mut dens = vec![0u64; w];
    let mut prefix = vec![0u64; w];
    let mut invs = vec![0u64; w];
    let mut dp_table: HashMap<u64, (u64, u64)> =
        HashMap::with_capacity(((target_g_steps >> dp_bits) as usize).max(16) * 2);

    while out.setup_steps < target_g_steps {
        for j in 0..w {
            let idx = branch_hash(xs[j]);
            chosen[j] = idx;
            dens[j] = mod_sub(steps[idx].x, xs[j], p);
        }
        batch_inv_fp(&dens, &mut prefix, &mut invs, p, &mut out.setup_counters);

        for j in 0..w {
            out.setup_steps += 1;
            let st = steps[chosen[j]];
            if dens[j] == 0 {
                let np = curve.add_counted(
                    Point::Affine { x: xs[j], y: ys[j] },
                    Point::Affine { x: st.x, y: st.y },
                    &mut out.setup_counters,
                );
                if let Point::Affine { x: nx, y: ny } = np {
                    prev_xs[j] = xs[j];
                    xs[j] = nx;
                    ys[j] = ny;
                    a_s[j] = mod_add(a_s[j], st.u, r);
                } else {
                    let (nx, ny, na) = spawn_g_walker(curve, &mut rng);
                    xs[j] = nx;
                    ys[j] = ny;
                    prev_xs[j] = u64::MAX;
                    a_s[j] = na;
                    trails[j] = 0;
                    continue;
                }
            } else {
                let lam = fp_mul_c(
                    mod_sub(st.y, ys[j], p),
                    invs[j],
                    p,
                    &mut out.setup_counters,
                );
                let mut nx = mod_sub(
                    mod_sub(fp_sqr_c(lam, p, &mut out.setup_counters), xs[j], p),
                    st.x,
                    p,
                );
                let mut ny = mod_sub(
                    fp_mul_c(lam, mod_sub(xs[j], nx, p), p, &mut out.setup_counters),
                    ys[j],
                    p,
                );
                let mut na = mod_add(a_s[j], st.u, r);

                if nx == prev_xs[j] {
                    let neg_ry = mod_neg(st.y, p);
                    let lam_m = fp_mul_c(
                        mod_sub(neg_ry, ys[j], p),
                        invs[j],
                        p,
                        &mut out.setup_counters,
                    );
                    nx = mod_sub(
                        mod_sub(fp_sqr_c(lam_m, p, &mut out.setup_counters), xs[j], p),
                        st.x,
                        p,
                    );
                    ny = mod_sub(
                        fp_mul_c(lam_m, mod_sub(xs[j], nx, p), p, &mut out.setup_counters),
                        ys[j],
                        p,
                    );
                    na = mod_sub(a_s[j], st.u, r);
                }

                prev_xs[j] = xs[j];
                xs[j] = nx;
                ys[j] = ny;
                a_s[j] = na;
            }

            trails[j] += 1;
            if is_dp(xs[j], dp_mask) {
                out.setup_counters.table_ops += 1;
                dp_table.entry(xs[j]).or_insert((ys[j], a_s[j]));
                trails[j] = 0;
            } else if trails[j] >= max_trail {
                let (nx, ny, na) = spawn_g_walker(curve, &mut rng);
                xs[j] = nx;
                ys[j] = ny;
                prev_xs[j] = u64::MAX;
                a_s[j] = na;
                trails[j] = 0;
            }
        }
    }
    out.setup_wall_ns = t_s0.elapsed().as_nanos() as u64;
    out.dp_entries = dp_table.len();
    out.table_bytes_est = dp_table.capacity() * (size_of::<u64>() * 3 + 8);

    // Phase 2: solve each target Q_j by walking Q_j + c*G into the shared G-DP table.
    let t_q0 = Instant::now();
    let max_rounds_per_target = 500_000u64;
    for (ti, &q) in targets.iter().enumerate() {
        for j in 0..w {
            let (x, y, a) = spawn_target_offset_walker(curve, q, &mut rng);
            xs[j] = x;
            ys[j] = y;
            prev_xs[j] = u64::MAX;
            a_s[j] = a;
            trails[j] = 0;
        }

        let mut solved = false;
        for _ in 0..max_rounds_per_target {
            if solved {
                break;
            }
            for j in 0..w {
                let idx = branch_hash(xs[j]);
                chosen[j] = idx;
                dens[j] = mod_sub(steps[idx].x, xs[j], p);
            }
            batch_inv_fp(&dens, &mut prefix, &mut invs, p, &mut out.query_counters);

            for j in 0..w {
                out.query_steps += 1;
                let st = steps[chosen[j]];
                if dens[j] == 0 {
                    let np = curve.add_counted(
                        Point::Affine { x: xs[j], y: ys[j] },
                        Point::Affine { x: st.x, y: st.y },
                        &mut out.query_counters,
                    );
                    if let Point::Affine { x: nx, y: ny } = np {
                        prev_xs[j] = xs[j];
                        xs[j] = nx;
                        ys[j] = ny;
                        a_s[j] = mod_add(a_s[j], st.u, r);
                    } else {
                        let (nx, ny, na) = spawn_target_offset_walker(curve, q, &mut rng);
                        xs[j] = nx;
                        ys[j] = ny;
                        prev_xs[j] = u64::MAX;
                        a_s[j] = na;
                        trails[j] = 0;
                        continue;
                    }
                } else {
                    let lam = fp_mul_c(
                        mod_sub(st.y, ys[j], p),
                        invs[j],
                        p,
                        &mut out.query_counters,
                    );
                    let mut nx = mod_sub(
                        mod_sub(fp_sqr_c(lam, p, &mut out.query_counters), xs[j], p),
                        st.x,
                        p,
                    );
                    let mut ny = mod_sub(
                        fp_mul_c(lam, mod_sub(xs[j], nx, p), p, &mut out.query_counters),
                        ys[j],
                        p,
                    );
                    let mut na = mod_add(a_s[j], st.u, r);

                    if nx == prev_xs[j] {
                        let neg_ry = mod_neg(st.y, p);
                        let lam_m = fp_mul_c(
                            mod_sub(neg_ry, ys[j], p),
                            invs[j],
                            p,
                            &mut out.query_counters,
                        );
                        nx = mod_sub(
                            mod_sub(fp_sqr_c(lam_m, p, &mut out.query_counters), xs[j], p),
                            st.x,
                            p,
                        );
                        ny = mod_sub(
                            fp_mul_c(lam_m, mod_sub(xs[j], nx, p), p, &mut out.query_counters),
                            ys[j],
                            p,
                        );
                        na = mod_sub(a_s[j], st.u, r);
                    }

                    prev_xs[j] = xs[j];
                    xs[j] = nx;
                    ys[j] = ny;
                    a_s[j] = na;
                }

                trails[j] += 1;
                if is_dp(xs[j], dp_mask) {
                    out.query_counters.table_ops += 1;
                    if let Some(&(yg, ag)) = dp_table.get(&xs[j]) {
                        // a_q * G + Q = ± a_g * G  =>  x_j = (±a_g - a_q) mod r
                        let cand = if ys[j] == yg {
                            mod_sub(ag, a_s[j], r)
                        } else {
                            mod_sub(mod_neg(ag, r), a_s[j], r)
                        };
                        out.recovered[ti] = Some(cand);
                        solved = true;
                        break;
                    }
                    trails[j] = 0;
                } else if trails[j] >= max_trail {
                    let (nx, ny, na) = spawn_target_offset_walker(curve, q, &mut rng);
                    xs[j] = nx;
                    ys[j] = ny;
                    prev_xs[j] = u64::MAX;
                    a_s[j] = na;
                    trails[j] = 0;
                }
            }
        }
    }
    out.query_wall_ns = t_q0.elapsed().as_nanos() as u64;
    out
}
