//! Native Rust Theorem 2.1 (4,4)-split degree-4 genus-2 cover verification & Rank-Ceiling census.

use std::collections::{BTreeMap, HashMap};
use crate::cover_ic::solve_linear_system_mod_n;
use crate::ec::*;
use crate::field::*;
use crate::poly::*;

#[derive(Clone, Debug)]
pub struct Deg4Cover {
    pub p: u64,
    pub b: u64,
    pub s: u64,
    pub p4: [u64; 5],
    pub h3: [u64; 4],
    pub f6: [u64; 7],
}

impl Deg4Cover {
    pub fn verify_identity(&self) -> bool {
        let p = self.p;
        let mut oc = OpCounter::default();
        let q4 = [1u64, 0, p - 2, 0, 1];
        let q4_2 = poly_mul(&q4, &q4, p, &mut oc);
        let q4_3 = poly_mul(&q4_2, &q4, p, &mut oc);
        let p4_2 = poly_mul(&self.p4, &self.p4, p, &mut oc);
        let p4_3 = poly_mul(&p4_2, &self.p4, p, &mut oc);
        let p4_q4_2 = poly_mul(&self.p4, &q4_2, p, &mut oc);

        let mut lhs = vec![0u64; 13];
        for i in 0..13 {
            let t1 = if i < p4_3.len() { p4_3[i] } else { 0 };
            let t2 = if i < p4_q4_2.len() { mul_mod(3, p4_q4_2[i], p, &mut oc) } else { 0 };
            let t3 = if i < q4_3.len() { mul_mod(self.b, q4_3[i], p, &mut oc) } else { 0 };
            lhs[i] = add_mod(sub_mod(t1, t2, p, &mut oc), t3, p, &mut oc);
        }
        let h3_2 = poly_mul(&self.h3, &self.h3, p, &mut oc);
        let rhs = poly_mul(&h3_2, &self.f6, p, &mut oc);
        while lhs.len() > 1 && *lhs.last().unwrap() == 0 { lhs.pop(); }
        lhs == rhs
    }

    pub fn pushforward(&self, xv: u64, yv: u64, oc: &mut OpCounter) -> Option<Point> {
        let p = self.p;
        let xm1 = sub_mod(sqr_mod(xv, p, oc), 1, p, oc);
        if xm1 == 0 { return None; }
        let inv1 = inv_mod(xm1, p, oc);
        let inv2 = sqr_mod(inv1, p, oc);
        let inv3 = mul_mod(inv2, inv1, p, oc);
        let xe = mul_mod(poly_eval(&self.p4, xv, p, oc), inv2, p, oc);
        let ye = mul_mod(mul_mod(poly_eval(&self.h3, xv, p, oc), yv, p, oc), inv3, p, oc);
        Some(Point::Aff(xe, ye))
    }
}

#[derive(Clone, Debug)]
pub struct Deg4Census {
    pub p: u64,
    pub b_size: usize,
    pub distinct_x: usize,
    pub distinct_rels: usize,
    pub verified_pushforward: usize,
    pub rank: usize,
    pub predicted_b2_over_p: f64,
}

pub fn exhaustive_cover4_rank_ceiling(curve: &Curve, cov: &Deg4Cover, b_frac: f64) -> Deg4Census {
    let mut oc = OpCounter::default();
    let p = curve.p;
    let n = curve.n;
    let b_size = ((b_frac * (p as f64)).round() as usize).max(4);

    let mut fb_x: HashMap<u64, (usize, u64, Point)> = HashMap::with_capacity(b_size * 2);
    for xv in 2..(p - 1) {
        let val = poly_eval(&cov.f6, xv, p, &mut oc);
        if val != 0 && legendre(val, p, &mut oc) == 1 {
            if let Some(yv) = mod_sqrt(val, p, &mut oc) {
                let yc = yv.min(p - yv);
                if let Some(pt) = cov.pushforward(xv, yc, &mut oc) {
                    let idx = fb_x.len();
                    fb_x.insert(xv, (idx, yc, pt));
                    if fb_x.len() >= b_size { break; }
                }
            }
        }
    }

    let q4 = [1u64, 0, p - 2, 0, 1];
    let q_cube = [p - 1, 0, 3 % p, 0, p - 3, 0, 1];
    let mut rows = Vec::new();
    let mut distinct_x = 0usize;
    let mut verified = 0usize;

    for xr in 0..p {
        let x2 = sqr_mod(xr, p, &mut oc);
        let x3 = mul_mod(x2, xr, p, &mut oc);
        let rhs_e = add_mod(add_mod(x3, mul_mod(curve.a, xr, p, &mut oc), p, &mut oc), curve.b, p, &mut oc);
        if legendre(rhs_e, p, &mut oc) != 1 { continue; }
        let yr = match mod_sqrt(rhs_e, p, &mut oc) { Some(v) => v.min(p - v), None => continue };
        let r_pt = Point::Aff(xr, yr);
        distinct_x += 1;

        let mut u4: Vec<u64> = (0..5)
            .map(|i| sub_mod(cov.p4[i], mul_mod(xr, q4[i], p, &mut oc), p, &mut oc))
            .collect();
        while u4.len() > 1 && *u4.last().unwrap() == 0 { u4.pop(); }
        if u4.len() != 5 { continue; }
        let inv_lc = inv_mod(u4[4], p, &mut oc);
        for c in &mut u4 { *c = mul_mod(*c, inv_lc, p, &mut oc); }

        let (g_pol, s_pol) = poly_extgcd(&cov.h3, &u4, p, &mut oc);
        if g_pol.len() > 1 { continue; }
        let rhs: Vec<u64> = q_cube.iter().map(|&c| mul_mod(yr, c, p, &mut oc)).collect();
        let prod = poly_mul(&s_pol, &rhs, p, &mut oc);
        let (_, v4) = poly_divmod(&prod, &u4, p, &mut oc);

        let v4_sq = poly_mul(&v4, &v4, p, &mut oc);
        let mx = cov.f6.len().max(v4_sq.len());
        let mut diff = vec![0u64; mx];
        for i in 0..mx {
            let fv = if i < cov.f6.len() { cov.f6[i] } else { 0 };
            let vv = if i < v4_sq.len() { v4_sq[i] } else { 0 };
            diff[i] = sub_mod(fv, vv, p, &mut oc);
        }
        let (u2, rem) = poly_divmod(&diff, &u4, p, &mut oc);
        if !(rem.len() == 1 && rem[0] == 0) || u2.len() != 3 { continue; }

        let (c0, c1, c2) = (u2[0], u2[1], u2[2]);
        let disc = sub_mod(sqr_mod(c1, p, &mut oc), mul_mod(4, mul_mod(c2, c0, p, &mut oc), p, &mut oc), p, &mut oc);
        if disc == 0 || legendre(disc, p, &mut oc) != 1 { continue; }
        let sd = match mod_sqrt(disc, p, &mut oc) { Some(v) => v, None => continue };
        let inv2c2 = inv_mod(add_mod(c2, c2, p, &mut oc), p, &mut oc);
        let neg_c1 = (p - c1) % p;
        let x1 = mul_mod(add_mod(neg_c1, sd, p, &mut oc), inv2c2, p, &mut oc);
        let x2 = mul_mod(sub_mod(neg_c1, sd, p, &mut oc), inv2c2, p, &mut oc);

        if let (Some(&(idx1, yc1, p1)), Some(&(idx2, yc2, p2))) = (fb_x.get(&x1), fb_x.get(&x2)) {
            let y1 = (p - poly_eval(&v4, x1, p, &mut oc)) % p;
            let y2 = (p - poly_eval(&v4, x2, p, &mut oc)) % p;
            let s1: i64 = if y1 == yc1 { 1 } else { -1 };
            let s2: i64 = if y2 == yc2 { 1 } else { -1 };
            let p1s = if s1 == 1 { p1 } else { curve.neg(p1) };
            let p2s = if s2 == 1 { p2 } else { curve.neg(p2) };
            let lhs4r = curve.mul(4, r_pt, &mut oc);
            let rhs12 = curve.add(p1s, p2s, &mut oc);
            let mult = if lhs4r == rhs12 { 1i64 } else if lhs4r == curve.neg(rhs12) { -1i64 } else { 0i64 };
            if mult != 0 {
                verified += 1;
                let mut rdict = BTreeMap::new();
                let c1_n = if s1 * mult > 0 { 1u64 } else { n - 1 };
                let c2_n = if s2 * mult > 0 { 1u64 } else { n - 1 };
                *rdict.entry(idx1).or_insert(0) = (*rdict.get(&idx1).unwrap_or(&0) + c1_n) % n;
                *rdict.entry(idx2).or_insert(0) = (*rdict.get(&idx2).unwrap_or(&0) + c2_n) % n;
                rows.push((rdict, 0, 0));
            }
        }
    }
    let (_, rank) = solve_linear_system_mod_n(&rows, n, &mut oc);
    Deg4Census {
        p, b_size: fb_x.len(), distinct_x, distinct_rels: rows.len(),
        verified_pushforward: verified, rank,
        predicted_b2_over_p: (fb_x.len() as f64).powi(2) / (p as f64),
    }
}
