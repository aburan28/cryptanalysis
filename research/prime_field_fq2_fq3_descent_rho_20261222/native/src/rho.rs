//! Cycle-free distinguished-point Pollard rho (`stateless 1-step doubling escape`)
//! over `E(F_{q^2})` and `E(F_{q^3})`, counting exact cold base-field `F_q` multiplications (`FPM`).

use crate::ec::{CurveFq2, CurveFq3, Pt2, Pt3};
use crate::fp::{mod_inv_unc, FpmCounter, Rng};
use std::collections::HashMap;

const BRANCHES: usize = 16;

type Pt3Key = (u64, u64, u64, u64, u64, u64);

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub x_recovered: u64,
    pub total_fpm: u64,
    pub steps: u64,
    pub escape_doublings: u64,
}

#[inline]
fn add_r(a: u64, b: u64, r: u64) -> u64 {
    ((a as u128 + b as u128) % r as u128) as u64
}

#[inline]
fn sub_r(a: u64, b: u64, r: u64) -> u64 {
    if a >= b { a - b } else { a + r - b }
}

#[inline]
fn mul_r(a: u64, b: u64, r: u64) -> u64 {
    ((a as u128 * b as u128) % r as u128) as u64
}

#[inline]
fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

pub fn cyclefree_pollard_rho_fq2(
    curve: &CurveFq2,
    g: Pt2,
    q_pt: Pt2,
    r: u64,
    seed: u64,
) -> RhoResult {
    let mut c = FpmCounter::new();
    let mut rng = Rng::new(seed);
    let mut step_pts = [Pt2::Inf; BRANCHES];
    let mut step_a = [0u64; BRANCHES];
    let mut step_b = [0u64; BRANCHES];
    for i in 0..BRANCHES {
        let a = rng.next_mod(r - 1) + 1;
        let b = rng.next_mod(r - 1) + 1;
        step_a[i] = a;
        step_b[i] = b;
        let pa = curve.scalar_mul(g, a, &mut c);
        let pb = curve.scalar_mul(q_pt, b, &mut c);
        step_pts[i] = curve.add(pa, pb, &mut c);
    }

    let dp_bits: u32 = if r < 4096 { 2 } else { 3 };
    let dp_mask = (1u64 << dp_bits) - 1;
    let mut table: HashMap<(u64, u64, u64, u64), (u64, u64)> = HashMap::new();
    let mut steps = 0u64;
    let mut escape_doublings = 0u64;
    let mut walk_idx = 0u64;

    loop {
        let mut a = rng.next_mod(r - 1) + 1;
        let mut b = rng.next_mod(r - 1) + 1;
        let pa = curve.scalar_mul(g, a, &mut c);
        let pb = curve.scalar_mul(q_pt, b, &mut c);
        let mut p = curve.add(pa, pb, &mut c);
        let max_walk_steps = 8 * (1u64 << dp_bits) * ((r as f64).sqrt().ceil() as u64 + 16);
        let mut local_steps = 0u64;
        walk_idx += 1;

        while local_steps < max_walk_steps {
            steps += 1;
            local_steps += 1;
            match p {
                Pt2::Inf => {
                    // Stateless 1-step escape from identity
                    escape_doublings += 1;
                    let na = rng.next_mod(r - 1) + 1;
                    let nb = rng.next_mod(r - 1) + 1;
                    p = curve.add(
                        curve.scalar_mul(g, na, &mut c),
                        curve.scalar_mul(q_pt, nb, &mut c),
                        &mut c,
                    );
                    a = na;
                    b = nb;
                }
                Pt2::Aff { x, y } => {
                    let h = mix64(x.c0 ^ x.c1.rotate_left(17) ^ walk_idx.wrapping_mul(0x9e37));
                    let _ = walk_idx;
                    let h_pt = mix64(x.c0.wrapping_mul(0x517c_c1b7_2722_0a95) ^ x.c1);
                    let _ = h;
                    if (h_pt & dp_mask) == 0 {
                        let key = (x.c0, x.c1, y.c0, y.c1);
                        if let Some(&(oa, ob)) = table.get(&key) {
                            let db = sub_r(ob, b, r);
                            if db != 0 {
                                let da = sub_r(a, oa, r);
                                if let Some(inv_db) = mod_inv_unc(db, r) {
                                    let x_rec = mul_r(da, inv_db, r);
                                    return RhoResult {
                                        x_recovered: x_rec,
                                        total_fpm: c.muls,
                                        steps,
                                        escape_doublings,
                                    };
                                }
                            }
                            break; // unlucky trivial collision; restart walk
                        }
                        table.insert(key, (a, b));
                    }
                    let branch = (h_pt as usize) % BRANCHES;
                    let step = step_pts[branch];
                    // Stateless 1-step doubling escape on degenerate x-collision
                    if let Pt2::Aff { x: sx, .. } = step {
                        if sx == x {
                            escape_doublings += 1;
                            p = curve.add(p, p, &mut c);
                            a = add_r(a, a, r);
                            b = add_r(b, b, r);
                            continue;
                        }
                    }
                    p = curve.add(p, step, &mut c);
                    a = add_r(a, step_a[branch], r);
                    b = add_r(b, step_b[branch], r);
                }
            }
        }
    }
}

pub fn cyclefree_pollard_rho_fq3(
    curve: &CurveFq3,
    g: Pt3,
    q_pt: Pt3,
    r: u64,
    seed: u64,
) -> RhoResult {
    let mut c = FpmCounter::new();
    let mut rng = Rng::new(seed);
    let mut step_pts = [Pt3::Inf; BRANCHES];
    let mut step_a = [0u64; BRANCHES];
    let mut step_b = [0u64; BRANCHES];
    for i in 0..BRANCHES {
        let a = rng.next_mod(r - 1) + 1;
        let b = rng.next_mod(r - 1) + 1;
        step_a[i] = a;
        step_b[i] = b;
        let pa = curve.scalar_mul(g, a, &mut c);
        let pb = curve.scalar_mul(q_pt, b, &mut c);
        step_pts[i] = curve.add(pa, pb, &mut c);
    }

    let dp_bits: u32 = if r < 4096 { 2 } else { 3 };
    let dp_mask = (1u64 << dp_bits) - 1;
    let mut table: HashMap<Pt3Key, (u64, u64)> = HashMap::new();
    let mut steps = 0u64;
    let mut escape_doublings = 0u64;

    loop {
        let mut a = rng.next_mod(r - 1) + 1;
        let mut b = rng.next_mod(r - 1) + 1;
        let pa = curve.scalar_mul(g, a, &mut c);
        let pb = curve.scalar_mul(q_pt, b, &mut c);
        let mut p = curve.add(pa, pb, &mut c);
        let max_walk_steps = 8 * (1u64 << dp_bits) * ((r as f64).sqrt().ceil() as u64 + 16);
        let mut local_steps = 0u64;

        while local_steps < max_walk_steps {
            steps += 1;
            local_steps += 1;
            match p {
                Pt3::Inf => {
                    escape_doublings += 1;
                    let na = rng.next_mod(r - 1) + 1;
                    let nb = rng.next_mod(r - 1) + 1;
                    p = curve.add(
                        curve.scalar_mul(g, na, &mut c),
                        curve.scalar_mul(q_pt, nb, &mut c),
                        &mut c,
                    );
                    a = na;
                    b = nb;
                }
                Pt3::Aff { x, y } => {
                    let h_pt = mix64(
                        x.a0.wrapping_mul(0x517c_c1b7_2722_0a95)
                            ^ x.a1.rotate_left(19)
                            ^ x.a2.rotate_left(37),
                    );
                    if (h_pt & dp_mask) == 0 {
                        let key = (x.a0, x.a1, x.a2, y.a0, y.a1, y.a2);
                        if let Some(&(oa, ob)) = table.get(&key) {
                            let db = sub_r(ob, b, r);
                            if db != 0 {
                                let da = sub_r(a, oa, r);
                                if let Some(inv_db) = mod_inv_unc(db, r) {
                                    let x_rec = mul_r(da, inv_db, r);
                                    return RhoResult {
                                        x_recovered: x_rec,
                                        total_fpm: c.muls,
                                        steps,
                                        escape_doublings,
                                    };
                                }
                            }
                            break;
                        }
                        table.insert(key, (a, b));
                    }
                    let branch = (h_pt as usize) % BRANCHES;
                    let step = step_pts[branch];
                    if let Pt3::Aff { x: sx, .. } = step {
                        if sx == x {
                            escape_doublings += 1;
                            p = curve.add(p, p, &mut c);
                            a = add_r(a, a, r);
                            b = add_r(b, b, r);
                            continue;
                        }
                    }
                    p = curve.add(p, step, &mut c);
                    a = add_r(a, step_a[branch], r);
                    b = add_r(b, step_b[branch], r);
                }
            }
        }
    }
}
