//! Lead 14: Multi-Cover Shared-Factor-Base Union Conservation Test (Theorem 2.5).

use std::collections::{BTreeMap, HashMap};
use crate::cover4::Deg4Cover;
use crate::cover_ic::solve_linear_system_mod_n;
use crate::ec::*;
use crate::field::*;
use crate::poly::*;

#[derive(Clone, Debug)]
pub struct UnionResult {
    pub p: u64,
    pub b_e: usize,
    pub rels_deg3: usize,
    pub rels_deg4: usize,
    pub rank_deg3: usize,
    pub rank_deg4: usize,
    pub rank_union: usize,
    pub predicted_single_b2_over_p: f64,
}

pub fn test_multi_cover_union(curve: &Curve, cov4: &Deg4Cover, b_frac: f64) -> UnionResult {
    let mut oc = OpCounter::default();
    let p = curve.p;
    let b = curve.b;
    let n = curve.n;
    let b_e_target = ((b_frac * (p as f64)).round() as usize).max(8);

    let mut fe_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(b_e_target * 2);
    for xe in 0..p {
        let x2 = sqr_mod(xe, p, &mut oc);
        let x3 = mul_mod(x2, xe, p, &mut oc);
        let rhs = add_mod(add_mod(x3, mul_mod(curve.a, xe, p, &mut oc), p, &mut oc), b, p, &mut oc);
        if legendre(rhs, p, &mut oc) == 1 {
            if let Some(ye) = mod_sqrt(rhs, p, &mut oc) {
                let idx = fe_map.len();
                fe_map.insert(xe, (idx, ye.min(p - ye)));
                if fe_map.len() >= b_e_target { break; }
            }
        }
    }
    let b_e = fe_map.len();

    let f5 = [(3 * b) % p, 18 % p, (p - (3 * b) % p) % p, (p - 42 % p) % p, 0, 24 % p];
    let mut fb3: HashMap<u64, (usize, u64, i64)> = HashMap::new();
    for xv in 2..(p - 1) {
        let val = poly_eval(&f5, xv, p, &mut oc);
        if val != 0 && legendre(val, p, &mut oc) == 1 {
            if let Some(yv) = mod_sqrt(val, p, &mut oc) {
                let yc = yv.min(p - yv);
                let x2 = sqr_mod(xv, p, &mut oc);
                let x3 = mul_mod(x2, xv, p, &mut oc);
                let denom = mul_mod(3, sub_mod(x2, 1, p, &mut oc), p, &mut oc);
                let inv_d = inv_mod(denom, p, &mut oc);
                let xe = mul_mod(sub_mod(mul_mod(2, x3, p, &mut oc), b, p, &mut oc), inv_d, p, &mut oc);
                if let Some(&(fe_idx, fe_yc)) = fe_map.get(&xe) {
                    let num_y = add_mod(sub_mod(x3, mul_mod(3, xv, p, &mut oc), p, &mut oc), b, p, &mut oc);
                    let ye = mul_mod(mul_mod(num_y, yc, p, &mut oc), sqr_mod(inv_d, p, &mut oc), p, &mut oc);
                    fb3.insert(xv, (fe_idx, yc, if ye == fe_yc { 1 } else { -1 }));
                }
            }
        }
    }

    let mut fb4: HashMap<u64, (usize, u64, i64)> = HashMap::new();
    for xv in 2..(p - 1) {
        let val = poly_eval(&cov4.f6, xv, p, &mut oc);
        if val != 0 && legendre(val, p, &mut oc) == 1 {
            if let Some(yv) = mod_sqrt(val, p, &mut oc) {
                let yc = yv.min(p - yv);
                if let Some(Point::Aff(xe, ye)) = cov4.pushforward(xv, yc, &mut oc) {
                    if let Some(&(fe_idx, fe_yc)) = fe_map.get(&xe) {
                        fb4.insert(xv, (fe_idx, yc, if ye == fe_yc { 1 } else { -1 }));
                    }
                }
            }
        }
    }

    let a_pol = [b % p, p - 3, 0, 1];
    let inv2 = inv_mod_raw(2, p);
    let q4 = [1u64, 0, p - 2, 0, 1];
    let q_cube = [p - 1, 0, 3 % p, 0, p - 3, 0, 1];
    let mut rows3 = Vec::new();
    let mut rows4 = Vec::new();

    for xr in 0..p {
        let x2 = sqr_mod(xr, p, &mut oc);
        let x3 = mul_mod(x2, xr, p, &mut oc);
        let rhs_e = add_mod(add_mod(x3, mul_mod(curve.a, xr, p, &mut oc), p, &mut oc), b, p, &mut oc);
        if legendre(rhs_e, p, &mut oc) != 1 { continue; }
        let yr = match mod_sqrt(rhs_e, p, &mut oc) { Some(v) => v.min(p - v), None => continue };

        let c3x = mul_mod(3, xr, p, &mut oc);
        let u3 = [mul_mod(sub_mod(c3x, b, p, &mut oc), inv2, p, &mut oc), 0, mul_mod((p - c3x) % p, inv2, p, &mut oc), 1];
        let (g3, s3) = poly_extgcd(&a_pol, &u3, p, &mut oc);
        if g3.len() == 1 {
            let c9y = mul_mod(9, yr, p, &mut oc);
            let m2 = (p - (2 * c9y) % p) % p;
            let prod = poly_mul(&s3, &[c9y, 0, m2, 0, c9y], p, &mut oc);
            let (_, v3) = poly_divmod(&prod, &u3, p, &mut oc);
            let v3_sq = poly_mul(&v3, &v3, p, &mut oc);
            let mx = f5.len().max(v3_sq.len());
            let mut diff = vec![0u64; mx];
            for i in 0..mx { diff[i] = sub_mod(if i < f5.len() { f5[i] } else { 0 }, if i < v3_sq.len() { v3_sq[i] } else { 0 }, p, &mut oc); }
            let (u2, rem) = poly_divmod(&diff, &u3, p, &mut oc);
            if rem.len() == 1 && rem[0] == 0 && u2.len() == 3 {
                let (c0, c1, c2) = (u2[0], u2[1], u2[2]);
                let disc = sub_mod(sqr_mod(c1, p, &mut oc), mul_mod(4, mul_mod(c2, c0, p, &mut oc), p, &mut oc), p, &mut oc);
                if disc != 0 && legendre(disc, p, &mut oc) == 1 {
                    if let Some(sd) = mod_sqrt(disc, p, &mut oc) {
                        let inv2c2 = inv_mod(add_mod(c2, c2, p, &mut oc), p, &mut oc);
                        let nc1 = (p - c1) % p;
                        let x1 = mul_mod(add_mod(nc1, sd, p, &mut oc), inv2c2, p, &mut oc);
                        let x2 = mul_mod(sub_mod(nc1, sd, p, &mut oc), inv2c2, p, &mut oc);
                        if let (Some(&(i1, yc1, fs1)), Some(&(i2, yc2, fs2))) = (fb3.get(&x1), fb3.get(&x2)) {
                            let y1 = (p - poly_eval(&v3, x1, p, &mut oc)) % p;
                            let y2 = (p - poly_eval(&v3, x2, p, &mut oc)) % p;
                            let s1 = fs1 * if y1 == yc1 { 1 } else { -1 };
                            let s2 = fs2 * if y2 == yc2 { 1 } else { -1 };
                            let mut rdict = BTreeMap::new();
                            *rdict.entry(i1).or_insert(0) = (*rdict.get(&i1).unwrap_or(&0) + if s1 > 0 { 1 } else { n - 1 }) % n;
                            *rdict.entry(i2).or_insert(0) = (*rdict.get(&i2).unwrap_or(&0) + if s2 > 0 { 1 } else { n - 1 }) % n;
                            rows3.push((rdict, 0, 0));
                        }
                    }
                }
            }
        }

        let mut u4: Vec<u64> = (0..5).map(|i| sub_mod(cov4.p4[i], mul_mod(xr, q4[i], p, &mut oc), p, &mut oc)).collect();
        while u4.len() > 1 && *u4.last().unwrap() == 0 { u4.pop(); }
        if u4.len() == 5 {
            let inv_lc = inv_mod(u4[4], p, &mut oc);
            for c in &mut u4 { *c = mul_mod(*c, inv_lc, p, &mut oc); }
            let (g4, s4) = poly_extgcd(&cov4.h3, &u4, p, &mut oc);
            if g4.len() == 1 {
                let rhs: Vec<u64> = q_cube.iter().map(|&c| mul_mod(yr, c, p, &mut oc)).collect();
                let prod = poly_mul(&s4, &rhs, p, &mut oc);
                let (_, v4) = poly_divmod(&prod, &u4, p, &mut oc);
                let v4_sq = poly_mul(&v4, &v4, p, &mut oc);
                let mx = cov4.f6.len().max(v4_sq.len());
                let mut diff = vec![0u64; mx];
                for i in 0..mx { diff[i] = sub_mod(if i < cov4.f6.len() { cov4.f6[i] } else { 0 }, if i < v4_sq.len() { v4_sq[i] } else { 0 }, p, &mut oc); }
                let (u2, rem) = poly_divmod(&diff, &u4, p, &mut oc);
                if rem.len() == 1 && rem[0] == 0 && u2.len() == 3 {
                    let (c0, c1, c2) = (u2[0], u2[1], u2[2]);
                    let disc = sub_mod(sqr_mod(c1, p, &mut oc), mul_mod(4, mul_mod(c2, c0, p, &mut oc), p, &mut oc), p, &mut oc);
                    if disc != 0 && legendre(disc, p, &mut oc) == 1 {
                        if let Some(sd) = mod_sqrt(disc, p, &mut oc) {
                            let inv2c2 = inv_mod(add_mod(c2, c2, p, &mut oc), p, &mut oc);
                            let nc1 = (p - c1) % p;
                            let x1 = mul_mod(add_mod(nc1, sd, p, &mut oc), inv2c2, p, &mut oc);
                            let x2 = mul_mod(sub_mod(nc1, sd, p, &mut oc), inv2c2, p, &mut oc);
                            if let (Some(&(i1, yc1, fs1)), Some(&(i2, yc2, fs2))) = (fb4.get(&x1), fb4.get(&x2)) {
                                let y1 = (p - poly_eval(&v4, x1, p, &mut oc)) % p;
                                let y2 = (p - poly_eval(&v4, x2, p, &mut oc)) % p;
                                let s1 = fs1 * if y1 == yc1 { 1 } else { -1 };
                                let s2 = fs2 * if y2 == yc2 { 1 } else { -1 };
                                let mut rdict = BTreeMap::new();
                                *rdict.entry(i1).or_insert(0) = (*rdict.get(&i1).unwrap_or(&0) + if s1 > 0 { 1 } else { n - 1 }) % n;
                                *rdict.entry(i2).or_insert(0) = (*rdict.get(&i2).unwrap_or(&0) + if s2 > 0 { 1 } else { n - 1 }) % n;
                                rows4.push((rdict, 0, 0));
                            }
                        }
                    }
                }
            }
        }
    }

    let (_, rank3) = solve_linear_system_mod_n(&rows3, n, &mut oc);
    let (_, rank4) = solve_linear_system_mod_n(&rows4, n, &mut oc);
    let mut union_rows = rows3.clone();
    union_rows.extend(rows4.iter().cloned());
    let (_, rank_u) = solve_linear_system_mod_n(&union_rows, n, &mut oc);

    UnionResult {
        p, b_e, rels_deg3: rows3.len(), rels_deg4: rows4.len(),
        rank_deg3: rank3, rank_deg4: rank4, rank_union: rank_u,
        predicted_single_b2_over_p: (b_e as f64).powi(2) / (p as f64),
    }
}
