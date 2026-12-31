#![allow(dead_code)]
//! Coordinate-only Pure-IC engines:
//!   - Arm B: Direct Semaev m=2 on E(F_p)
//!   - Arm C: Degree-3 Kuhn-Frey-Kani Cover-Transfer Cantor IC (C_{2,deg3} -> E)

use std::collections::{BTreeMap, HashMap};
use crate::ec::*;
use crate::field::*;
use crate::poly::*;

#[derive(Clone, Debug)]
pub struct IcResult {
    pub solved: bool,
    pub d: Option<u64>,
    pub b_size: usize,
    pub relations: usize,
    pub rank: usize,
    pub trials: usize,
    pub smooth_rate: f64,
    pub expected_generic_2b2_p2: f64,
    pub ops: OpCounter,
}

/// Exact pivoted Gaussian elimination mod prime n (fully charged to OpCounter).
pub fn solve_linear_system_mod_n(
    rows: &[(BTreeMap<usize, u64>, u64, u64)],
    n: u64,
    oc: &mut OpCounter,
) -> (Option<u64>, usize) {
    let mut pivots: HashMap<usize, (BTreeMap<usize, u64>, u64, u64)> = HashMap::new();
    let mut rank = 0usize;

    for (rdict, ac, bc) in rows {
        let mut cur: BTreeMap<usize, u64> = rdict
            .iter()
            .filter_map(|(&k, &v)| {
                let vm = v % n;
                if vm != 0 { Some((k, vm)) } else { None }
            })
            .collect();
        let mut a_c = ac % n;
        let mut b_c = bc % n;

        let mut inserted = false;
        while let Some((&col, &val)) = cur.iter().next() {
            if let Some((pdict, pa, pb)) = pivots.get(&col) {
                for (&k, &pv) in pdict {
                    let old = *cur.get(&k).unwrap_or(&0);
                    let prod = ((val as u128 * pv as u128) % n as u128) as u64;
                    oc.m += 1;
                    oc.a += 1;
                    let nv = if old >= prod { old - prod } else { old + n - prod };
                    if nv == 0 { cur.remove(&k); } else { cur.insert(k, nv); }
                }
                let pa_v = ((val as u128 * *pa as u128) % n as u128) as u64;
                let pb_v = ((val as u128 * *pb as u128) % n as u128) as u64;
                a_c = if a_c >= pa_v { a_c - pa_v } else { a_c + n - pa_v };
                b_c = if b_c >= pb_v { b_c - pb_v } else { b_c + n - pb_v };
                oc.m += 2;
                oc.a += 2;
            } else {
                let inv = inv_mod(val, n, oc);
                let mut ndict = BTreeMap::new();
                for (&k, &v) in &cur {
                    ndict.insert(k, ((v as u128 * inv as u128) % n as u128) as u64);
                    oc.m += 1;
                }
                let na = ((a_c as u128 * inv as u128) % n as u128) as u64;
                let nb = ((b_c as u128 * inv as u128) % n as u128) as u64;
                oc.m += 2;
                pivots.insert(col, (ndict, na, nb));
                rank += 1;
                inserted = true;
                break;
            }
        }
        if !inserted && cur.is_empty() && b_c != 0 {
            let neg_a = (n - a_c) % n;
            let inv_b = inv_mod(b_c, n, oc);
            let d = ((neg_a as u128 * inv_b as u128) % n as u128) as u64;
            oc.m += 1;
            return (Some(d), rank);
        }
    }
    (None, rank)
}

/// Arm B: Direct Semaev m=2 Pure-IC on E(F_p).
pub fn arm_direct_ic_e(curve: &Curve, q_pt: Point, seed: u64) -> IcResult {
    let mut oc = OpCounter::default();
    let mut rng = Rng64(seed);
    let p = curve.p;
    let n = curve.n;
    let b_size = ((1.5 * (n as f64).cbrt()).round() as usize).max(6);

    let mut fb_pts: Vec<(u64, u64)> = Vec::with_capacity(b_size);
    let mut fb_x_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(b_size * 2);
    for x in 0..p {
        let x2 = sqr_mod(x, p, &mut oc);
        let x3 = mul_mod(x2, x, p, &mut oc);
        let rhs = add_mod(add_mod(x3, mul_mod(curve.a, x, p, &mut oc), p, &mut oc), curve.b, p, &mut oc);
        if legendre(rhs, p, &mut oc) == 1 {
            if let Some(yv) = mod_sqrt(rhs, p, &mut oc) {
                let yc = yv.min(p - yv);
                let idx = fb_pts.len();
                fb_pts.push((x, yc));
                fb_x_map.insert(x, (idx, yc));
                if fb_pts.len() >= b_size { break; }
            }
        }
    }

    let mut rows = Vec::with_capacity(b_size + 4);
    let mut trials = 0usize;
    let max_trials = 200_000usize;
    while rows.len() < b_size + 3 && trials < max_trials {
        let ca = rng.range(1, n);
        let cb = rng.range(1, n);
        let r1 = curve.mul(ca, curve.g, &mut oc);
        let r2 = curve.mul(cb, q_pt, &mut oc);
        let r_pt = curve.add(r1, r2, &mut oc);
        if r_pt == Point::Inf { continue; }
        trials += 1;
        for (i, &(xi, yi)) in fb_pts.iter().enumerate() {
            let neg_pi = Point::Aff(xi, (p - yi) % p);
            if let Point::Aff(dx, dy) = curve.add(r_pt, neg_pi, &mut oc) {
                if let Some(&(j, yj)) = fb_x_map.get(&dx) {
                    let sgn_j = if dy == yj { 1u64 } else { n - 1 };
                    let mut rdict = BTreeMap::new();
                    *rdict.entry(i).or_insert(0) = (*rdict.get(&i).unwrap_or(&0) + 1) % n;
                    *rdict.entry(j).or_insert(0) = (*rdict.get(&j).unwrap_or(&0) + sgn_j) % n;
                    rows.push((rdict, ca, cb));
                    break;
                }
            }
        }
    }
    let (d_opt, rank) = solve_linear_system_mod_n(&rows, n, &mut oc);
    let solved = d_opt.map(|d| curve.mul(d, curve.g, &mut oc) == q_pt).unwrap_or(false);
    IcResult {
        solved,
        d: if solved { d_opt } else { None },
        b_size,
        relations: rows.len(),
        rank,
        trials,
        smooth_rate: rows.len() as f64 / trials.max(1) as f64,
        expected_generic_2b2_p2: 0.0,
        ops: oc,
    }
}

/// Arm C: Coordinate-only Degree-3 Kuhn-Frey-Kani Cover-Transfer Cantor IC.
pub fn arm_cover_transfer_deg3(curve: &Curve, q_pt: Point, seed: u64) -> IcResult {
    let mut oc = OpCounter::default();
    let mut rng = Rng64(seed);
    let p = curve.p;
    let b = curve.b;
    let n = curve.n;
    let b_size = ((1.5 * (p as f64).sqrt()).round() as usize).max(8);

    // F5(X) = 3(X^2 - 1)(8X^3 - 6X - b) = 24X^5 - 42X^3 - 3bX^2 + 18X + 3b
    let f5 = [
        (3 * b) % p,
        18 % p,
        (p - (3 * b) % p) % p,
        (p - 42 % p) % p,
        0,
        24 % p,
    ];
    let a_pol = [b % p, p - 3, 0, 1];

    let mut fb_x: HashMap<u64, (usize, u64, Point)> = HashMap::with_capacity(b_size * 2);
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
                let num_y = add_mod(sub_mod(x3, mul_mod(3, xv, p, &mut oc), p, &mut oc), b, p, &mut oc);
                let ye = mul_mod(mul_mod(num_y, yc, p, &mut oc), sqr_mod(inv_d, p, &mut oc), p, &mut oc);
                let idx = fb_x.len();
                fb_x.insert(xv, (idx, yc, Point::Aff(xe, ye)));
                if fb_x.len() >= b_size { break; }
            }
        }
    }

    let inv2 = inv_mod_raw(2, p);
    let mut rows = Vec::with_capacity(b_size + 4);
    let mut trials = 0usize;
    let max_trials = (20 * b_size * b_size).max(100_000);

    while rows.len() < b_size + 3 && trials < max_trials {
        let ca = rng.range(1, n);
        let cb = rng.range(1, n);
        let r1 = curve.mul(ca, curve.g, &mut oc);
        let r2 = curve.mul(cb, q_pt, &mut oc);
        let r_pt = curve.add(r1, r2, &mut oc);
        let (xr, yr) = match r_pt {
            Point::Inf => continue,
            Point::Aff(x, y) => (x, y),
        };
        trials += 1;

        let c3x = mul_mod(3, xr, p, &mut oc);
        let u3 = [
            mul_mod(sub_mod(c3x, b, p, &mut oc), inv2, p, &mut oc),
            0,
            mul_mod((p - c3x) % p, inv2, p, &mut oc),
            1,
        ];
        let (g_pol, s_pol) = poly_extgcd(&a_pol, &u3, p, &mut oc);
        if g_pol.len() > 1 { continue; }

        let c9y = mul_mod(9, yr, p, &mut oc);
        let m2_c9y = (p - (2 * c9y) % p) % p;
        let rhs = [c9y, 0, m2_c9y, 0, c9y];
        let prod = poly_mul(&s_pol, &rhs, p, &mut oc);
        let (_, v3) = poly_divmod(&prod, &u3, p, &mut oc);

        let v3_sq = poly_mul(&v3, &v3, p, &mut oc);
        let mx = f5.len().max(v3_sq.len());
        let mut diff = vec![0u64; mx];
        for i in 0..mx {
            let fv = if i < f5.len() { f5[i] } else { 0 };
            let vv = if i < v3_sq.len() { v3_sq[i] } else { 0 };
            diff[i] = sub_mod(fv, vv, p, &mut oc);
        }
        let (u2, rem) = poly_divmod(&diff, &u3, p, &mut oc);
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
            let y1 = (p - poly_eval(&v3, x1, p, &mut oc)) % p;
            let y2 = (p - poly_eval(&v3, x2, p, &mut oc)) % p;
            let s1: i64 = if y1 == yc1 { 1 } else { -1 };
            let s2: i64 = if y2 == yc2 { 1 } else { -1 };
            let p1s = if s1 == 1 { p1 } else { curve.neg(p1) };
            let p2s = if s2 == 1 { p2 } else { curve.neg(p2) };
            let lhs3r = curve.mul(3, r_pt, &mut oc);
            let rhs12 = curve.add(p1s, p2s, &mut oc);
            let mult = if lhs3r == rhs12 {
                1i64
            } else if lhs3r == curve.neg(rhs12) {
                -1i64
            } else {
                0i64
            };
            if mult != 0 {
                let mut rdict = BTreeMap::new();
                let c1_n = if s1 * mult > 0 { 1u64 } else { n - 1 };
                let c2_n = if s2 * mult > 0 { 1u64 } else { n - 1 };
                *rdict.entry(idx1).or_insert(0) = (*rdict.get(&idx1).unwrap_or(&0) + c1_n) % n;
                *rdict.entry(idx2).or_insert(0) = (*rdict.get(&idx2).unwrap_or(&0) + c2_n) % n;
                rows.push((rdict, (3 * ca) % n, (3 * cb) % n));
            }
        }
    }

    let (d_opt, rank) = solve_linear_system_mod_n(&rows, n, &mut oc);
    let solved = d_opt.map(|d| curve.mul(d, curve.g, &mut oc) == q_pt).unwrap_or(false);
    IcResult {
        solved,
        d: if solved { d_opt } else { None },
        b_size,
        relations: rows.len(),
        rank,
        trials,
        smooth_rate: rows.len() as f64 / trials.max(1) as f64,
        expected_generic_2b2_p2: (2.0 * (b_size as f64).powi(2)) / (p as f64).powi(2),
        ops: oc,
    }
}

/// Exact exhaustive census over all distinct points R in E(F_p)/{+-1} of the image pi_{2,3}^*(E(F_p))
/// in Jac(C_{2,deg3}), measuring exact distinct smooth relations N_distinct(B) and matrix rank vs B.
/// Empirically verifies the Rank-Ceiling Theorem: N_distinct(B) ~ B^2 / p < B for all B < p.
#[derive(Clone, Debug)]
pub struct RankCeilingCensus {
    pub p: u64,
    pub n: u64,
    pub b_size: usize,
    pub total_distinct_x: usize,
    pub distinct_smooth_relations: usize,
    pub verified_pushforward_ok: usize,
    pub matrix_rank: usize,
    pub predicted_b2_over_p: f64,
    pub ops: OpCounter,
}

pub fn exhaustive_cover3_rank_ceiling(curve: &Curve, b_frac: f64) -> RankCeilingCensus {
    let mut oc = OpCounter::default();
    let p = curve.p;
    let b = curve.b;
    let n = curve.n;
    let b_size = ((b_frac * (p as f64)).round() as usize).max(4);

    let f5 = [
        (3 * b) % p,
        18 % p,
        (p - (3 * b) % p) % p,
        (p - 42 % p) % p,
        0,
        24 % p,
    ];
    let a_pol = [b % p, p - 3, 0, 1];

    let mut fb_x: HashMap<u64, (usize, u64, Point)> = HashMap::with_capacity(b_size * 2);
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
                let num_y = add_mod(sub_mod(x3, mul_mod(3, xv, p, &mut oc), p, &mut oc), b, p, &mut oc);
                let ye = mul_mod(mul_mod(num_y, yc, p, &mut oc), sqr_mod(inv_d, p, &mut oc), p, &mut oc);
                let idx = fb_x.len();
                fb_x.insert(xv, (idx, yc, Point::Aff(xe, ye)));
                if fb_x.len() >= b_size { break; }
            }
        }
    }

    let inv2 = inv_mod_raw(2, p);
    let mut rows = Vec::new();
    let mut total_distinct_x = 0usize;
    let mut verified_ok = 0usize;

    // Enumerate EVERY distinct abscissa xR of E(F_p) (exact entire subgroup pi*(E(F_p))/{+-1}!)
    for xr in 0..p {
        let x2 = sqr_mod(xr, p, &mut oc);
        let x3 = mul_mod(x2, xr, p, &mut oc);
        let rhs_e = add_mod(add_mod(x3, mul_mod(curve.a, xr, p, &mut oc), p, &mut oc), b, p, &mut oc);
        if legendre(rhs_e, p, &mut oc) != 1 { continue; }
        let yr = match mod_sqrt(rhs_e, p, &mut oc) { Some(v) => v.min(p - v), None => continue };
        let r_pt = Point::Aff(xr, yr);
        total_distinct_x += 1;

        let c3x = mul_mod(3, xr, p, &mut oc);
        let u3 = [
            mul_mod(sub_mod(c3x, b, p, &mut oc), inv2, p, &mut oc),
            0,
            mul_mod((p - c3x) % p, inv2, p, &mut oc),
            1,
        ];
        let (g_pol, s_pol) = poly_extgcd(&a_pol, &u3, p, &mut oc);
        if g_pol.len() > 1 { continue; }

        let c9y = mul_mod(9, yr, p, &mut oc);
        let m2_c9y = (p - (2 * c9y) % p) % p;
        let rhs = [c9y, 0, m2_c9y, 0, c9y];
        let prod = poly_mul(&s_pol, &rhs, p, &mut oc);
        let (_, v3) = poly_divmod(&prod, &u3, p, &mut oc);

        let v3_sq = poly_mul(&v3, &v3, p, &mut oc);
        let mx = f5.len().max(v3_sq.len());
        let mut diff = vec![0u64; mx];
        for i in 0..mx {
            let fv = if i < f5.len() { f5[i] } else { 0 };
            let vv = if i < v3_sq.len() { v3_sq[i] } else { 0 };
            diff[i] = sub_mod(fv, vv, p, &mut oc);
        }
        let (u2, rem) = poly_divmod(&diff, &u3, p, &mut oc);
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
            let y1 = (p - poly_eval(&v3, x1, p, &mut oc)) % p;
            let y2 = (p - poly_eval(&v3, x2, p, &mut oc)) % p;
            let s1: i64 = if y1 == yc1 { 1 } else { -1 };
            let s2: i64 = if y2 == yc2 { 1 } else { -1 };
            let p1s = if s1 == 1 { p1 } else { curve.neg(p1) };
            let p2s = if s2 == 1 { p2 } else { curve.neg(p2) };
            let lhs3r = curve.mul(3, r_pt, &mut oc);
            let rhs12 = curve.add(p1s, p2s, &mut oc);
            let mult = if lhs3r == rhs12 { 1i64 } else if lhs3r == curve.neg(rhs12) { -1i64 } else { 0i64 };
            if mult != 0 {
                verified_ok += 1;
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
    RankCeilingCensus {
        p,
        n,
        b_size: fb_x.len(),
        total_distinct_x,
        distinct_smooth_relations: rows.len(),
        verified_pushforward_ok: verified_ok,
        matrix_rank: rank,
        predicted_b2_over_p: (fb_x.len() as f64).powi(2) / (p as f64),
        ops: oc,
    }
}
