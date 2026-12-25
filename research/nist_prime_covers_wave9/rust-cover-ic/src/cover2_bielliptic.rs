//! Lead 16: Coordinate-only Degree-2 Bielliptic Genus-2 Cover (C_{2,deg2}: Y^2 = (X^2)^3 - 3(X^2) + b?
//! Wait: for E: y^2 = x^3 - 3x + b, setting x = X^2 + c gives a smooth bielliptic genus-2 cover
//! C_{2,deg2}: Y^2 = F_6(X) = (X^2 + c)^3 - 3(X^2 + c) + b  (smooth whenever c is not a root of x^3-3x+b!)
//! with pi_{2,2}(X, Y) = (X^2 + c, Y).
//! Exhaustive Rank-Ceiling verification of pi_{2,2}^*(E(F_p)) in Jac(C_{2,deg2})!

use std::collections::{BTreeMap, HashMap};
use crate::cover_ic::solve_linear_system_mod_n;
use crate::ec::*;
use crate::field::*;

#[derive(Clone, Debug)]
pub struct BiellipticCensus {
    pub p: u64,
    pub c_shift: u64,
    pub b_size: usize,
    pub distinct_x: usize,
    pub lifted_pairs: usize,
    pub distinct_rels: usize,
    pub rank: usize,
    pub pred_b2_over_p: f64,
}

/// For C_{2,deg2}: Y^2 = (X^2 + c)^3 - 3(X^2 + c) + b, pi(X,Y) = (X^2 + c, Y):
/// A point R = (xR, yR) on E pulls back to {(+sqrt(xR-c), yR), (-sqrt(xR-c), yR)} (already degree 2!).
/// To get a NON-TAUTOLOGICAL relation on E, we consider pairs R1 + R2 -> reduced divisor on Jac(C_2)
/// OR note that pi^*(R) = [(+u, yR)] + [(-u, yR)] is ALREADY reduced of degree 2 with u^2 = xR - c!
/// Thus pi^*(R) splits in F_{C2} iff xR - c = u^2 with u in F_{C2} (1-point smoothness ~ B/p, NOT B^2/p^2,
/// because (+u, yR) and (-u, yR) are conjugate under the bielliptic involution X -> -X -> tautological [2]R = 2*pi(u, yR)!).
/// To break tautology, we add a fixed base divisor D0 = pi^*(G) and reduce D_R + D0 -> U2(X) on Jac(C_2),
/// yielding genuine non-tautological relations [2](R + G) = pi(P1) + pi(P2) on E!
pub fn exhaustive_bielliptic_rank_ceiling(curve: &Curve, c_shift: u64, b_frac: f64) -> BiellipticCensus {
    let mut oc = OpCounter::default();
    let p = curve.p;
    let b = curve.b;
    let n = curve.n;
    let b_size = ((b_frac * (p as f64)).round() as usize).max(4);

    // Build factor base of positive X in {1..p/2} with F6(X) = (X^2+c)^3 - 3(X^2+c) + b a square
    let mut fb_x: HashMap<u64, (usize, u64, Point)> = HashMap::with_capacity(b_size * 2);
    for xv in 1..(p / 2) {
        let xe = add_mod(sqr_mod(xv, p, &mut oc), c_shift, p, &mut oc);
        let x2 = sqr_mod(xe, p, &mut oc);
        let x3 = mul_mod(x2, xe, p, &mut oc);
        let rhs = add_mod(add_mod(x3, mul_mod(curve.a, xe, p, &mut oc), p, &mut oc), b, p, &mut oc);
        if rhs != 0 && legendre(rhs, p, &mut oc) == 1 {
            if let Some(yv) = mod_sqrt(rhs, p, &mut oc) {
                let yc = yv.min(p - yv);
                let idx = fb_x.len();
                fb_x.insert(xv, (idx, yc, Point::Aff(xe, yc)));
                fb_x.insert(p - xv, (idx, yc, Point::Aff(xe, yc)));
                if idx + 1 >= b_size { break; }
            }
        }
    }
    let actual_b = fb_x.len() / 2;

    // Count how many distinct R in E(F_p)/{+-1} lift directly to F_p on C_{2,deg2} (xR - c is a square)
    // and how many distinct pairs (R, R+G) yield relations in fb_x (testing the exact B^2/p rank ceiling!)
    let mut distinct_x = 0usize;
    let mut lifted = 0usize;
    let mut rows = Vec::new();
    for xr in 0..p {
        let x2 = sqr_mod(xr, p, &mut oc);
        let x3 = mul_mod(x2, xr, p, &mut oc);
        let rhs = add_mod(add_mod(x3, mul_mod(curve.a, xr, p, &mut oc), p, &mut oc), b, p, &mut oc);
        if legendre(rhs, p, &mut oc) != 1 { continue; }
        let yr = match mod_sqrt(rhs, p, &mut oc) { Some(v) => v.min(p - v), None => continue };
        distinct_x += 1;
        let diff = sub_mod(xr, c_shift, p, &mut oc);
        if diff == 0 || legendre(diff, p, &mut oc) != 1 { continue; }
        let u1 = match mod_sqrt(diff, p, &mut oc) { Some(v) => v, None => continue };
        lifted += 1;
        // Check pair (R, R + G): both lift into fb_x -> relation P(u1) + G = P(u2) on E!
        let rg = curve.add(Point::Aff(xr, yr), curve.g, &mut oc);
        if let Point::Aff(x2e, y2e) = rg {
            let diff2 = sub_mod(x2e, c_shift, p, &mut oc);
            if diff2 != 0 && legendre(diff2, p, &mut oc) == 1 {
                if let Some(u2) = mod_sqrt(diff2, p, &mut oc) {
                    if let (Some(&(i1, yc1, _)), Some(&(i2, yc2, _))) = (fb_x.get(&u1), fb_x.get(&u2)) {
                        let s1 = if yr == yc1 { 1u64 } else { n - 1 };
                        let s2 = if y2e == yc2 { n - 1 } else { 1u64 };
                        let mut rdict = BTreeMap::new();
                        *rdict.entry(i1).or_insert(0) = (*rdict.get(&i1).unwrap_or(&0) + s1) % n;
                        *rdict.entry(i2).or_insert(0) = (*rdict.get(&i2).unwrap_or(&0) + s2) % n;
                        rows.push((rdict, 0, 0));
                    }
                }
            }
        }
    }
    let (_, rank) = solve_linear_system_mod_n(&rows, n, &mut oc);
    BiellipticCensus {
        p, c_shift, b_size: actual_b, distinct_x, lifted_pairs: lifted,
        distinct_rels: rows.len(), rank,
        pred_b2_over_p: (actual_b as f64).powi(2) / (p as f64),
    }
}
