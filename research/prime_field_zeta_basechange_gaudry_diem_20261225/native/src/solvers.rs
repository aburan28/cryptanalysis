//! Matched W = 16 <-1>-Pollard rho over E(F_p), E(F_{p^2}), E(F_{p^3}) with exact group-op
//! parity on base-changed curves, plus native E(F_p) m = 2 S_3 index calculus.

use std::collections::HashMap;
use std::time::Instant;

use crate::curve::{CurveFp, CurveFp2, CurveFp3, PtFp, PtFp2, PtFp3};
use crate::field::{add_mod, inv_mod, mul_mod, neg_mod, sqrt_mod, sub_mod, Fp2, Fp3, SplitMix64};
use crate::gaudry_s4::solve_relation_matrix_mod_n;

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub group_ops: u64,
    pub fp_muls: u64,
    pub restarts: u64,
    pub wall_us: u64,
}

#[derive(Clone, Copy)]
struct StepSpec {
    u: u64,
    v: u64,
}

fn make_step_specs(order: u64, rng: &mut SplitMix64) -> [StepSpec; 16] {
    let mut specs = [StepSpec { u: 0, v: 0 }; 16];
    for s in &mut specs {
        s.u = rng.gen_range(order - 1) + 1;
        s.v = rng.gen_range(order - 1) + 1;
    }
    specs
}

fn recover_k_from_collision(
    a1: u64,
    b1: u64,
    a2: u64,
    b2: u64,
    order: u64,
) -> Option<u64> {
    // a1*G + b1*Q = a2*G + b2*Q => (a1 - a2)*G = (b2 - b1)*Q => k = (a1 - a2) / (b2 - b1) mod N
    let da = sub_mod(a1, a2, order);
    let db = sub_mod(b2, b1, order);
    if db == 0 {
        return None;
    }
    let inv_db = inv_mod(db, order)?;
    Some(mul_mod(da, inv_db, order))
}

/// W = 16 <-1>-Pollard rho on E(F_p) using canonicalized x-coordinates and immediate 2-cycle escape.
pub fn pollard_rho_w16_fp(
    curve: &CurveFp,
    g_pt: PtFp,
    q_pt: PtFp,
    seed: u64,
) -> RhoResult {
    let t0 = Instant::now();
    let order = curve.order;
    let p = curve.p;
    let mut rng = SplitMix64::new(seed);
    let specs = make_step_specs(order, &mut rng);

    let mut step_pts = [PtFp::Inf; 16];
    for (i, sp) in specs.iter().enumerate() {
        let p1 = curve.scalar_mul(g_pt, sp.u as u128);
        let p2 = curve.scalar_mul(q_pt, sp.v as u128);
        step_pts[i] = curve.add(p1, p2);
    }

    let mut gops = 0u64;
    let mut fp_muls = 0u64;
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    let mut seen: HashMap<u64, (u64, u64)> = HashMap::new();

    loop {
        let mut a = rng.gen_range(order - 1) + 1;
        let mut b = rng.gen_range(order - 1) + 1;
        let mut cur = curve.add(
            curve.scalar_mul(g_pt, a as u128),
            curve.scalar_mul(q_pt, b as u128),
        );
        // Canonicalize initial point under <-1>
        if let PtFp::Aff(x, y) = cur {
            let ny = neg_mod(y, p);
            if ny < y {
                cur = PtFp::Aff(x, ny);
                a = neg_mod(a, order);
                b = neg_mod(b, order);
            }
        }
        let mut prev_x: Option<u64> = None;

        for _ in 0..(12 * ((order as f64).sqrt().ceil() as u64 + 16)) {
            let (cur_x, _) = match cur {
                PtFp::Inf => break,
                PtFp::Aff(x, y) => (x, y),
            };
            if let Some(&(oa, ob)) = seen.get(&cur_x) {
                if let Some(k) = recover_k_from_collision(a, b, oa, ob, order) {
                    if curve.scalar_mul(g_pt, k as u128) == q_pt {
                        return RhoResult {
                            k_rec: k,
                            verified: true,
                            steps: total_steps,
                            group_ops: gops,
                            fp_muls,
                            restarts,
                            wall_us: t0.elapsed().as_micros() as u64,
                        };
                    }
                }
                break;
            }
            seen.insert(cur_x, (a, b));

            let mut idx = (cur_x as usize) & 15;
            let mut next = curve.add_c(cur, step_pts[idx], &mut gops, &mut fp_muls);
            total_steps += 1;
            let mut na = add_mod(a, specs[idx].u, order);
            let mut nb = add_mod(b, specs[idx].v, order);

            // Escape immediate negation 2-cycle back to prev_x.
            if let PtFp::Aff(nx, _) = next {
                if prev_x == Some(nx) || nx == cur_x {
                    idx = (idx + 1) & 15;
                    next = curve.add_c(cur, step_pts[idx], &mut gops, &mut fp_muls);
                    total_steps += 1;
                    na = add_mod(a, specs[idx].u, order);
                    nb = add_mod(b, specs[idx].v, order);
                }
            }

            if let PtFp::Aff(nx, ny) = next {
                let neg_y = neg_mod(ny, p);
                if neg_y < ny {
                    next = PtFp::Aff(nx, neg_y);
                    na = neg_mod(na, order);
                    nb = neg_mod(nb, order);
                }
            }
            prev_x = Some(cur_x);
            cur = next;
            a = na;
            b = nb;
        }
        restarts += 1;
    }
}

/// W = 16 <-1>-Pollard rho on base-changed E(F_{p^2}) with IDENTICAL walk schedule to E(F_p).
pub fn pollard_rho_w16_fp2(
    curve: &CurveFp2,
    order: u64,
    g_pt: PtFp2,
    q_pt: PtFp2,
    seed: u64,
) -> RhoResult {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let specs = make_step_specs(order, &mut rng);

    let mut step_pts = [PtFp2::Inf; 16];
    for (i, sp) in specs.iter().enumerate() {
        let p1 = curve.scalar_mul(g_pt, sp.u as u128);
        let p2 = curve.scalar_mul(q_pt, sp.v as u128);
        step_pts[i] = curve.add(p1, p2);
    }

    let mut gops = 0u64;
    let mut fp_muls = 0u64;
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    let mut seen: HashMap<Fp2, (u64, u64)> = HashMap::new();

    let canon_lt = |y: Fp2, ny: Fp2| -> bool { (ny.c0, ny.c1) < (y.c0, y.c1) };

    loop {
        let mut a = rng.gen_range(order - 1) + 1;
        let mut b = rng.gen_range(order - 1) + 1;
        let mut cur = curve.add(
            curve.scalar_mul(g_pt, a as u128),
            curve.scalar_mul(q_pt, b as u128),
        );
        if let PtFp2::Aff(x, y) = cur {
            let ny = curve.ctx.neg(y);
            if canon_lt(y, ny) {
                cur = PtFp2::Aff(x, ny);
                a = neg_mod(a, order);
                b = neg_mod(b, order);
            }
        }
        let mut prev_x: Option<Fp2> = None;

        for _ in 0..(12 * ((order as f64).sqrt().ceil() as u64 + 16)) {
            let (cur_x, _) = match cur {
                PtFp2::Inf => break,
                PtFp2::Aff(x, y) => (x, y),
            };
            if let Some(&(oa, ob)) = seen.get(&cur_x) {
                if let Some(k) = recover_k_from_collision(a, b, oa, ob, order) {
                    if curve.scalar_mul(g_pt, k as u128) == q_pt {
                        return RhoResult {
                            k_rec: k,
                            verified: true,
                            steps: total_steps,
                            group_ops: gops,
                            fp_muls,
                            restarts,
                            wall_us: t0.elapsed().as_micros() as u64,
                        };
                    }
                }
                break;
            }
            seen.insert(cur_x, (a, b));

            let mut idx = (cur_x.c0 as usize) & 15;
            let mut next = curve.add_c(cur, step_pts[idx], &mut gops, &mut fp_muls);
            total_steps += 1;
            let mut na = add_mod(a, specs[idx].u, order);
            let mut nb = add_mod(b, specs[idx].v, order);

            if let PtFp2::Aff(nx, _) = next {
                if prev_x == Some(nx) || nx == cur_x {
                    idx = (idx + 1) & 15;
                    next = curve.add_c(cur, step_pts[idx], &mut gops, &mut fp_muls);
                    total_steps += 1;
                    na = add_mod(a, specs[idx].u, order);
                    nb = add_mod(b, specs[idx].v, order);
                }
            }

            if let PtFp2::Aff(nx, ny) = next {
                let neg_y = curve.ctx.neg(ny);
                if canon_lt(ny, neg_y) {
                    next = PtFp2::Aff(nx, neg_y);
                    na = neg_mod(na, order);
                    nb = neg_mod(nb, order);
                }
            }
            prev_x = Some(cur_x);
            cur = next;
            a = na;
            b = nb;
        }
        restarts += 1;
    }
}

/// W = 16 <-1>-Pollard rho on E(F_{p^3}) (used for both native non-subfield E(F_{p^3}) and base-changed E(F_{p^3})).
pub fn pollard_rho_w16_fp3(
    curve: &CurveFp3,
    order: u64,
    g_pt: PtFp3,
    q_pt: PtFp3,
    seed: u64,
) -> RhoResult {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let specs = make_step_specs(order, &mut rng);

    let mut step_pts = [PtFp3::Inf; 16];
    for (i, sp) in specs.iter().enumerate() {
        let p1 = curve.scalar_mul(g_pt, sp.u as u128);
        let p2 = curve.scalar_mul(q_pt, sp.v as u128);
        step_pts[i] = curve.add(p1, p2);
    }

    let mut gops = 0u64;
    let mut fp_muls = 0u64;
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    let mut seen: HashMap<Fp3, (u64, u64)> = HashMap::new();

    // Notice: for base-changed points c[1]==c[2]==0, so comparing (c[0], c[1], c[2]) is bit-identical to E(F_p)!
    let canon_lt = |y: Fp3, ny: Fp3| -> bool { ny.c < y.c };

    loop {
        let mut a = rng.gen_range(order - 1) + 1;
        let mut b = rng.gen_range(order - 1) + 1;
        let mut cur = curve.add(
            curve.scalar_mul(g_pt, a as u128),
            curve.scalar_mul(q_pt, b as u128),
        );
        if let PtFp3::Aff(x, y) = cur {
            let ny = curve.ctx.neg(y);
            if canon_lt(y, ny) {
                cur = PtFp3::Aff(x, ny);
                a = neg_mod(a, order);
                b = neg_mod(b, order);
            }
        }
        let mut prev_x: Option<Fp3> = None;

        for _ in 0..(12 * ((order as f64).sqrt().ceil() as u64 + 16)) {
            let (cur_x, _) = match cur {
                PtFp3::Inf => break,
                PtFp3::Aff(x, y) => (x, y),
            };
            if let Some(&(oa, ob)) = seen.get(&cur_x) {
                if let Some(k) = recover_k_from_collision(a, b, oa, ob, order) {
                    if curve.scalar_mul(g_pt, k as u128) == q_pt {
                        return RhoResult {
                            k_rec: k,
                            verified: true,
                            steps: total_steps,
                            group_ops: gops,
                            fp_muls,
                            restarts,
                            wall_us: t0.elapsed().as_micros() as u64,
                        };
                    }
                }
                break;
            }
            seen.insert(cur_x, (a, b));

            let mut idx = (cur_x.c[0] ^ cur_x.c[1].rotate_left(3) ^ cur_x.c[2].rotate_left(5)) as usize & 15;
            let mut next = curve.add_c(cur, step_pts[idx], &mut gops, &mut fp_muls);
            total_steps += 1;
            let mut na = add_mod(a, specs[idx].u, order);
            let mut nb = add_mod(b, specs[idx].v, order);

            if let PtFp3::Aff(nx, _) = next {
                if prev_x == Some(nx) || nx == cur_x {
                    idx = (idx + 1) & 15;
                    next = curve.add_c(cur, step_pts[idx], &mut gops, &mut fp_muls);
                    total_steps += 1;
                    na = add_mod(a, specs[idx].u, order);
                    nb = add_mod(b, specs[idx].v, order);
                }
            }

            if let PtFp3::Aff(nx, ny) = next {
                let neg_y = curve.ctx.neg(ny);
                if canon_lt(ny, neg_y) {
                    next = PtFp3::Aff(nx, neg_y);
                    na = neg_mod(na, order);
                    nb = neg_mod(nb, order);
                }
            }
            prev_x = Some(cur_x);
            cur = next;
            a = na;
            b = nb;
        }
        restarts += 1;
    }
}

/// Evaluate exact Semaev S_3(x1, x2, x3) mod p for curve y^2 = x^3 + a*x + b.
pub fn eval_s3_fp(curve: &CurveFp, x1: u64, x2: u64, x3: u64) -> u64 {
    let p = curve.p;
    let diff = sub_mod(x1, x2, p);
    let diff2 = mul_mod(diff, diff, p);
    let x3_2 = mul_mod(x3, x3, p);
    let term2 = mul_mod(diff2, x3_2, p);

    let s1 = add_mod(x1, x2, p);
    let p12 = mul_mod(x1, x2, p);
    let inner = add_mod(mul_mod(s1, add_mod(p12, curve.a, p), p), mul_mod(2, curve.b, p), p);
    let term1 = mul_mod(mul_mod(2, inner, p), x3, p);

    let d12 = sub_mod(p12, curve.a, p);
    let term0 = sub_mod(mul_mod(d12, d12, p), mul_mod(mul_mod(4, curve.b, p), s1, p), p);

    add_mod(sub_mod(term2, term1, p), term0, p)
}

#[derive(Clone, Debug)]
pub struct S3IcResult {
    pub k_rec: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub relations: usize,
    pub s3_zero_verified: usize,
    pub group_ops: u64,
    pub fp_muls: u64,
    pub wall_us: u64,
}

/// Native E(F_p) m = 2 S_3 index calculus with factor base size B = ceil(N^{1/3}).
pub fn solve_s3_ic_fp(
    curve: &CurveFp,
    g_pt: PtFp,
    q_pt: PtFp,
    seed: u64,
) -> S3IcResult {
    let t0 = Instant::now();
    let order = curve.order;
    let p = curve.p;
    let mut rng = SplitMix64::new(seed);
    let fb_target = ((order as f64).cbrt().ceil() as usize).max(6);

    let mut fb_pts: Vec<PtFp> = Vec::with_capacity(fb_target);
    let mut x_to_fb: HashMap<u64, usize> = HashMap::with_capacity(fb_target * 2);
    for x in 0..p {
        if fb_pts.len() >= fb_target {
            break;
        }
        let r = curve.rhs(x);
        if r == 0 {
            continue;
        }
        if let Some(y_raw) = sqrt_mod(r, p) {
            let y = y_raw.min(neg_mod(y_raw, p));
            let idx = fb_pts.len();
            fb_pts.push(PtFp::Aff(x, y));
            x_to_fb.insert(x, idx);
        }
    }
    let fb_len = fb_pts.len();
    let target_rels = fb_len + 4;

    let mut gops = 0u64;
    let mut fp_muls = 0u64;
    let mut rel_rows: Vec<Vec<u64>> = Vec::with_capacity(target_rels + 4);
    let mut s3_zero_verified = 0usize;

    loop {
        while rel_rows.len() < target_rels {
            let a = rng.gen_range(order - 1) + 1;
            let b = rng.gen_range(order - 1) + 1;
            let r_pt = curve.add(
                curve.scalar_mul(g_pt, a as u128),
                curve.scalar_mul(q_pt, b as u128),
            );
            let x_r = match r_pt {
                PtFp::Inf => continue,
                PtFp::Aff(x, _) => x,
            };
            // Scan P_i in FB and test whether R - P_i or R + P_i lands in FB.
            for (i1, &p1) in fb_pts.iter().enumerate() {
                let x1 = match p1 {
                    PtFp::Aff(x, _) => x,
                    PtFp::Inf => continue,
                };
                let diff = curve.add_c(r_pt, curve.neg(p1), &mut gops, &mut fp_muls);
                if let PtFp::Aff(x2, y2) = diff {
                    if let Some(&i2) = x_to_fb.get(&x2) {
                        if eval_s3_fp(curve, x1, x2, x_r) == 0 {
                            s3_zero_verified += 1;
                        }
                        let s2 = match fb_pts[i2] {
                            PtFp::Aff(_, fy2) if fy2 == y2 => 1i8,
                            _ => -1i8,
                        };
                        // P_i1 + s2*P_i2 == a*G + b*Q
                        let mut row = vec![0u64; fb_len + 2];
                        row[i1] = add_mod(row[i1], 1, order);
                        if s2 > 0 {
                            row[i2] = add_mod(row[i2], 1, order);
                        } else {
                            row[i2] = sub_mod(row[i2], 1, order);
                        }
                        row[fb_len] = neg_mod(a, order);
                        row[fb_len + 1] = neg_mod(b, order);
                        rel_rows.push(row);
                        break;
                    }
                }
            }
        }
        let mut la_muls = 0u64;
        if let Some(k_rec) = solve_relation_matrix_mod_n(&rel_rows, fb_len, order, &mut la_muls) {
            fp_muls += la_muls;
            let verified = curve.scalar_mul(g_pt, k_rec as u128) == q_pt;
            return S3IcResult {
                k_rec,
                verified,
                fb_size: fb_len,
                relations: rel_rows.len(),
                s3_zero_verified,
                group_ops: gops,
                fp_muls,
                wall_us: t0.elapsed().as_micros() as u64,
            };
        }
        // Add 2 more relations if rank was short.
        let need = rel_rows.len() + 2;
        while rel_rows.len() < need {
            let a = rng.gen_range(order - 1) + 1;
            let b = rng.gen_range(order - 1) + 1;
            let r_pt = curve.add(
                curve.scalar_mul(g_pt, a as u128),
                curve.scalar_mul(q_pt, b as u128),
            );
            let x_r = match r_pt {
                PtFp::Inf => continue,
                PtFp::Aff(x, _) => x,
            };
            for (i1, &p1) in fb_pts.iter().enumerate() {
                let x1 = match p1 {
                    PtFp::Aff(x, _) => x,
                    PtFp::Inf => continue,
                };
                let diff = curve.add_c(r_pt, curve.neg(p1), &mut gops, &mut fp_muls);
                if let PtFp::Aff(x2, y2) = diff {
                    if let Some(&i2) = x_to_fb.get(&x2) {
                        if eval_s3_fp(curve, x1, x2, x_r) == 0 {
                            s3_zero_verified += 1;
                        }
                        let s2 = match fb_pts[i2] {
                            PtFp::Aff(_, fy2) if fy2 == y2 => 1i8,
                            _ => -1i8,
                        };
                        let mut row = vec![0u64; fb_len + 2];
                        row[i1] = add_mod(row[i1], 1, order);
                        if s2 > 0 {
                            row[i2] = add_mod(row[i2], 1, order);
                        } else {
                            row[i2] = sub_mod(row[i2], 1, order);
                        }
                        row[fb_len] = neg_mod(a, order);
                        row[fb_len + 1] = neg_mod(b, order);
                        rel_rows.push(row);
                        break;
                    }
                }
            }
        }
    }
}
