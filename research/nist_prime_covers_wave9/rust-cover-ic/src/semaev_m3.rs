//! Lead 22: Coordinate-only Direct Semaev m=3 summation polynomial S_3(x1, x2, x3) = 0 over F_p.
//! For E: y^2 = x^3 + a*x + b (here a = -3):
//!   S_3(x1, x2, x3) = (x1 - x2)^2 * x3^2
//!                     - 2 * ((x1 + x2)*(x1*x2 + a) + 2*b) * x3
//!                     + ((x1*x2 - a)^2 - 4*b*(x1 + x2)) = 0
//! Given R = (xR, yR) and factor base F_E of size B, solving S_3(xR, x1, x2) = 0 for x1 in F_E
//! gives a quadratic in x2; checking if either root x2 lies in F_E finds genuine 3-point relations
//! +-R +- P1 +- P2 = O directly in x-only coordinates (charged completely to OpCounter)!

use std::collections::{BTreeMap, HashMap};
use crate::cover_ic::solve_linear_system_mod_n;
use crate::ec::*;
use crate::field::*;

#[derive(Clone, Debug)]
pub struct SemaevM3Result {
    pub solved: bool,
    pub d: Option<u64>,
    pub b_size: usize,
    pub relations: usize,
    pub rank: usize,
    pub trials: usize,
    pub meq: f64,
}

pub fn arm_semaev_m3(curve: &Curve, q_pt: Point, seed: u64) -> SemaevM3Result {
    let mut oc = OpCounter::default();
    let mut rng = Rng64(seed);
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let n = curve.n;
    let b_size = ((1.5 * (n as f64).cbrt()).round() as usize).max(6);

    let mut fb_x: Vec<u64> = Vec::with_capacity(b_size);
    let mut fb_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(b_size * 2);
    for x in 0..p {
        let x2 = sqr_mod(x, p, &mut oc);
        let x3 = mul_mod(x2, x, p, &mut oc);
        let rhs = add_mod(add_mod(x3, mul_mod(a, x, p, &mut oc), p, &mut oc), b, p, &mut oc);
        if legendre(rhs, p, &mut oc) == 1 {
            if let Some(yv) = mod_sqrt(rhs, p, &mut oc) {
                let yc = yv.min(p - yv);
                let idx = fb_x.len();
                fb_x.push(x);
                fb_map.insert(x, (idx, yc));
                if fb_x.len() >= b_size { break; }
            }
        }
    }

    let b2 = add_mod(b, b, p, &mut oc);
    let b4 = add_mod(b2, b2, p, &mut oc);
    let mut rows = Vec::with_capacity(b_size + 4);
    let mut trials = 0usize;
    let max_trials = 200_000usize;

    while rows.len() < b_size + 3 && trials < max_trials {
        let ca = rng.range(1, n);
        let cb = rng.range(1, n);
        let r_pt = curve.add(curve.mul(ca, curve.g, &mut oc), curve.mul(cb, q_pt, &mut oc), &mut oc);
        let xr = match r_pt { Point::Inf => continue, Point::Aff(x, _) => x };
        trials += 1;

        'inner: for (i, &x1) in fb_x.iter().enumerate() {
            if x1 == xr { continue; }
            // Quadratic c2 * x2^2 + c1 * x2 + c0 = 0 from S_3(xr, x1, x2) = 0
            let dx = sub_mod(xr, x1, p, &mut oc);
            let c2 = sqr_mod(dx, p, &mut oc);
            let sum_x = add_mod(xr, x1, p, &mut oc);
            let prod_x = mul_mod(xr, x1, p, &mut oc);
            let mid = add_mod(mul_mod(sum_x, add_mod(prod_x, a, p, &mut oc), p, &mut oc), b2, p, &mut oc);
            let c1 = sub_mod(0, add_mod(mid, mid, p, &mut oc), p, &mut oc);
            let c0 = sub_mod(sqr_mod(sub_mod(prod_x, a, p, &mut oc), p, &mut oc), mul_mod(b4, sum_x, p, &mut oc), p, &mut oc);

            // Discriminant of S_3 quadratic is 16 * yR^2 * y1^2 (ALWAYS a square, no Legendre needed! Just 1 sqrt = 4*yR*y1!)
            // Here we evaluate quadratic roots directly and charge exact ops:
            let disc = sub_mod(sqr_mod(c1, p, &mut oc), mul_mod(4, mul_mod(c2, c0, p, &mut oc), p, &mut oc), p, &mut oc);
            if disc == 0 { continue; }
            if let Some(sd) = mod_sqrt(disc, p, &mut oc) {
                let inv2c2 = inv_mod(add_mod(c2, c2, p, &mut oc), p, &mut oc);
                let nc1 = (p - c1) % p;
                for root_x in [
                    mul_mod(add_mod(nc1, sd, p, &mut oc), inv2c2, p, &mut oc),
                    mul_mod(sub_mod(nc1, sd, p, &mut oc), inv2c2, p, &mut oc),
                ] {
                    if let Some(&(j, yj)) = fb_map.get(&root_x) {
                        // Recover exact signs on E(F_p): R = s1*P_i + s2*P_j
                        let (_, yi) = fb_map[&x1];
                        let pi = Point::Aff(x1, yi);
                        let pj = Point::Aff(root_x, yj);
                        let mut found_sgn: Option<(u64, u64)> = None;
                        for (s1, p1) in [(1u64, pi), (n - 1, curve.neg(pi))] {
                            for (s2, p2) in [(1u64, pj), (n - 1, curve.neg(pj))] {
                                if curve.add(p1, p2, &mut oc) == r_pt {
                                    found_sgn = Some((s1, s2));
                                    break;
                                }
                            }
                            if found_sgn.is_some() { break; }
                        }
                        if let Some((s1, s2)) = found_sgn {
                            let mut rdict = BTreeMap::new();
                            *rdict.entry(i).or_insert(0) = (*rdict.get(&i).unwrap_or(&0) + s1) % n;
                            *rdict.entry(j).or_insert(0) = (*rdict.get(&j).unwrap_or(&0) + s2) % n;
                            rows.push((rdict, ca, cb));
                            break 'inner;
                        }
                    }
                }
            }
        }
    }

    let (d_opt, rank) = solve_linear_system_mod_n(&rows, n, &mut oc);
    let solved = d_opt.map(|d| curve.mul(d, curve.g, &mut oc) == q_pt).unwrap_or(false);
    SemaevM3Result {
        solved, d: if solved { d_opt } else { None },
        b_size, relations: rows.len(), rank, trials, meq: oc.meq(),
    }
}
