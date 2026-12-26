//! Cold blind cycle-free Montgomery-batched distinguished-point Pollard rho (`W = 16`,
//! `r_steps = 32`), volcano-crater endomorphism twin-DP rho (`{+-P, +-phi_D(P)}`), and
//! Gauss-reduced 2D `Z[lambda]` lattice Gaudry-Schost GLV Kangaroo on `j != 0, 1728` curves.

use std::collections::HashMap;

use crate::ec::{
    batch_inv_fp, fp_mul_c, fp_sqr_c, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, Curve,
    Glv2dBasis, OpCounters, Point, SplitMix64, VolcanoCurve,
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
    pub dp_inserts: usize,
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

    for _ in 0..500_000u64 {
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
                        out.dp_inserts = dp_table.len();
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
    out.dp_inserts = dp_table.len();
    out
}

/// Volcano-crater twin-DP Pollard rho evaluating `{+-P_j, +-phi_D(P_j)}` in Montgomery batch.
pub fn solve_volcano_orbit_dp_rho(
    vc: &VolcanoCurve,
    q: Point,
    w: usize,
    seed: u64,
) -> RhoOutcome {
    let curve = &vc.curve;
    let mut rng = SplitMix64::new(seed);
    let steps = build_step_table(curve, q, &mut rng);
    let dp_mask = (1u64 << curve.dp_bits) - 1;
    let max_trail = 20u64 * (1u64 << curve.dp_bits);
    let p = curve.p;
    let r = curve.r;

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
    let mut x2_buf = vec![0u64; w];
    let mut phi_pts = vec![Point::Infinity; w];
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();
    let mut out = RhoOutcome::default();

    for _ in 0..500_000u64 {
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
                    a_s[j] = mod_add(a_s[j], st.u, r);
                    b_s[j] = mod_add(b_s[j], st.v, r);
                } else {
                    let (nx, ny, na, nb) = spawn_walker(curve, q, &mut rng);
                    xs[j] = nx;
                    ys[j] = ny;
                    prev_xs[j] = u64::MAX;
                    a_s[j] = na;
                    b_s[j] = nb;
                    trails[j] = 0;
                    out.reseeds += 1;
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
                let mut na = mod_add(a_s[j], st.u, r);
                let mut nb = mod_add(b_s[j], st.v, r);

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
                    na = mod_sub(a_s[j], st.u, r);
                    nb = mod_sub(b_s[j], st.v, r);
                }
                prev_xs[j] = xs[j];
                xs[j] = nx;
                ys[j] = ny;
                a_s[j] = na;
                b_s[j] = nb;
            }
        }

        // Batched evaluation of volcano endomorphism `phi_D(P_j)` across all `w` walkers.
        vc.eval_phi_batch(
            &xs,
            &ys,
            &mut phi_pts,
            &mut dens,
            &mut prefix,
            &mut invs,
            &mut x2_buf,
            &mut out.counters,
        );

        for j in 0..w {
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
                        out.dp_inserts = dp_table.len();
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
                        continue;
                    }
                    DpInsert::Inserted => {
                        trails[j] = 0;
                    }
                }
            }

            if let Point::Affine { x: px, y: py } = phi_pts[j] {
                if is_dp(px, dp_mask) {
                    out.counters.fr_mul += 2;
                    let lam_a = mod_mul(vc.lambda, a_s[j], r);
                    let lam_b = mod_mul(vc.lambda, b_s[j], r);
                    if let DpInsert::Recovered(k) =
                        record_dp(&mut dp_table, curve, px, py, lam_a, lam_b, &mut out.counters)
                    {
                        out.recovered_x = Some(k);
                        out.dp_inserts = dp_table.len();
                        return out;
                    }
                }
            }

            if trails[j] >= max_trail {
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
    out.dp_inserts = dp_table.len();
    out
}

#[derive(Clone, Copy)]
struct KangJump {
    x: u64,
    y: u64,
    du0: i64,
    du1: i64,
}

#[inline]
fn signed_point_combo(
    curve: &Curve,
    g: Point,
    phi_g: Point,
    u0: i64,
    u1: i64,
    c: &mut OpCounters,
) -> Point {
    let p0 = if u0 >= 0 {
        curve.scalar_mul_counted(u0 as u64, g, c)
    } else {
        let pt = curve.scalar_mul_counted((-u0) as u64, g, c);
        curve.neg(pt)
    };
    let p1 = if u1 >= 0 {
        curve.scalar_mul_counted(u1 as u64, phi_g, c)
    } else {
        let pt = curve.scalar_mul_counted((-u1) as u64, phi_g, c);
        curve.neg(pt)
    };
    curve.add_counted(p0, p1, c)
}

/// 2D `Z[lambda]` short-lattice Gaudry-Schost GLV Kangaroo on `j != 0, 1728` CM volcano curves:
/// represents every secret `x in [0, r)` in `[-B0, B0] x [-B1, B1]` via `Q = [u0]G + [u1]phi_D(G)`
/// and runs `w/2` tame + `w/2` wild Montgomery-batched walkers with 2D lattice jumps.
pub fn solve_volcano_glv2d_kangaroo(
    vc: &VolcanoCurve,
    q: Point,
    w: usize,
    seed: u64,
) -> RhoOutcome {
    let curve = &vc.curve;
    let p = curve.p;
    let mut out = RhoOutcome::default();
    let mut rng = SplitMix64::new(seed);
    let basis = Glv2dBasis::new(curve.r, vc.lambda);
    let phi_g = vc.eval_phi(curve.g, &mut out.counters);

    // Calibrate 2D jump steps around `0.5 * sqrt(2 * B_i)` along both `G` and `phi_D(G)` axes.
    let mean_step0 = (((2 * basis.bound_u0) as f64).sqrt() * 0.5).round().max(1.0) as i64;
    let mean_step1 = (((2 * basis.bound_u1) as f64).sqrt() * 0.5).round().max(1.0) as i64;

    let mut jumps = Vec::with_capacity(R_STEPS);
    while jumps.len() < R_STEPS {
        let idx = jumps.len();
        let scale = 1i64 + ((idx % 8) as i64) / 2;
        let sgn0 = if (idx & 1) == 0 { 1 } else { -1 };
        let sgn1 = if (idx & 2) == 0 { 1 } else { -1 };
        let du0 = sgn0 * ((rng.next_range(mean_step0 as u64) as i64) + scale).max(1);
        let du1 = sgn1 * ((rng.next_range(mean_step1 as u64) as i64) + scale).max(1);
        let pt = signed_point_combo(curve, curve.g, phi_g, du0, du1, &mut out.counters);
        if let Point::Affine { x, y } = pt {
            if y != 0 {
                jumps.push(KangJump { x, y, du0, du1 });
            }
        }
    }

    let dp_bits = curve.dp_bits.saturating_sub(1).max(2);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = 32u64 * (1u64 << dp_bits);

    let mut xs = vec![0u64; w];
    let mut ys = vec![0u64; w];
    let mut u0_s = vec![0i64; w];
    let mut u1_s = vec![0i64; w];
    let mut is_wild = vec![false; w];
    let mut trails = vec![0u64; w];

    let spawn_kang = |wild: bool, rng: &mut SplitMix64, c: &mut OpCounters| -> (u64, u64, i64, i64) {
        loop {
            let off0 = (rng.next_range((2 * basis.bound_u0 + 1) as u64) as i64) - basis.bound_u0;
            let off1 = (rng.next_range((2 * basis.bound_u1 + 1) as u64) as i64) - basis.bound_u1;
            let offset_pt = signed_point_combo(curve, curve.g, phi_g, off0, off1, c);
            let pt = if wild {
                curve.add_counted(q, offset_pt, c)
            } else {
                offset_pt
            };
            if let Point::Affine { x, y } = pt {
                return (x, y, off0, off1);
            }
        }
    };

    for j in 0..w {
        let wild = j >= w / 2;
        let (x, y, u0, u1) = spawn_kang(wild, &mut rng, &mut out.counters);
        xs[j] = x;
        ys[j] = y;
        u0_s[j] = u0;
        u1_s[j] = u1;
        is_wild[j] = wild;
    }

    // Key: full `(x, y)` (directed walk!) -> `(wild_flag, u0, u1)`.
    let mut dp_table: HashMap<(u64, u64), (bool, i64, i64)> = HashMap::new();
    let mut chosen = vec![0usize; w];
    let mut dens = vec![0u64; w];
    let mut prefix = vec![0u64; w];
    let mut invs = vec![0u64; w];

    for _ in 0..500_000u64 {
        for j in 0..w {
            let idx = branch_hash(xs[j] ^ (ys[j].wrapping_mul(0x517C_C1B7_2722_0A95)));
            chosen[j] = idx;
            dens[j] = mod_sub(jumps[idx].x, xs[j], p);
        }
        batch_inv_fp(&dens, &mut prefix, &mut invs, p, &mut out.counters);

        for j in 0..w {
            out.steps += 1;
            let jmp = jumps[chosen[j]];
            if dens[j] == 0 {
                let np = curve.add_counted(
                    Point::Affine { x: xs[j], y: ys[j] },
                    Point::Affine { x: jmp.x, y: jmp.y },
                    &mut out.counters,
                );
                if let Point::Affine { x: nx, y: ny } = np {
                    xs[j] = nx;
                    ys[j] = ny;
                    u0_s[j] += jmp.du0;
                    u1_s[j] += jmp.du1;
                } else {
                    let (nx, ny, nu0, nu1) = spawn_kang(is_wild[j], &mut rng, &mut out.counters);
                    xs[j] = nx;
                    ys[j] = ny;
                    u0_s[j] = nu0;
                    u1_s[j] = nu1;
                    trails[j] = 0;
                    out.reseeds += 1;
                    continue;
                }
            } else {
                let lam = fp_mul_c(mod_sub(jmp.y, ys[j], p), invs[j], p, &mut out.counters);
                let nx = mod_sub(
                    mod_sub(fp_sqr_c(lam, p, &mut out.counters), xs[j], p),
                    jmp.x,
                    p,
                );
                let ny = mod_sub(
                    fp_mul_c(lam, mod_sub(xs[j], nx, p), p, &mut out.counters),
                    ys[j],
                    p,
                );
                xs[j] = nx;
                ys[j] = ny;
                u0_s[j] += jmp.du0;
                u1_s[j] += jmp.du1;
            }

            trails[j] += 1;
            if is_dp(xs[j], dp_mask) {
                out.counters.table_ops += 1;
                let key = (xs[j], ys[j]);
                if let Some(&(prev_wild, pu0, pu1)) = dp_table.get(&key) {
                    if prev_wild != is_wild[j] {
                        // Tame: [t0]G + [t1]phi(G) == Q + [w0]G + [w1]phi(G)
                        // => Q == [t0 - w0]G + [t1 - w1]phi(G)!
                        let (t0, t1, w0, w1) = if is_wild[j] {
                            (pu0, pu1, u0_s[j], u1_s[j])
                        } else {
                            (u0_s[j], u1_s[j], pu0, pu1)
                        };
                        out.counters.fr_mul += 1;
                        let x_rec = basis.recompose_mod_r(t0 - w0, t1 - w1);
                        out.recovered_x = Some(x_rec);
                        out.dp_inserts = dp_table.len();
                        return out;
                    } else {
                        let (nx, ny, nu0, nu1) =
                            spawn_kang(is_wild[j], &mut rng, &mut out.counters);
                        xs[j] = nx;
                        ys[j] = ny;
                        u0_s[j] = nu0;
                        u1_s[j] = nu1;
                        trails[j] = 0;
                        out.reseeds += 1;
                    }
                } else {
                    dp_table.insert(key, (is_wild[j], u0_s[j], u1_s[j]));
                    trails[j] = 0;
                }
            } else if trails[j] >= max_trail {
                let (nx, ny, nu0, nu1) = spawn_kang(is_wild[j], &mut rng, &mut out.counters);
                xs[j] = nx;
                ys[j] = ny;
                u0_s[j] = nu0;
                u1_s[j] = nu1;
                trails[j] = 0;
                out.reseeds += 1;
            }
        }
    }
    out.dp_inserts = dp_table.len();
    out
}
