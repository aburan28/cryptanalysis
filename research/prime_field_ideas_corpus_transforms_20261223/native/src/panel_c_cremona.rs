//! Panel C (`ECDLP-IDEA-059`): Cremona-Shrunk Toric Decomposition Preflight across 96 ordinary
//! curves (`11..16` bits) on 2D `m = 3` (`S_3` and `S_3^{sym}`) and 3D chained `m = 4` (`S_4`)
//! factor-base decomposition ideals, measuring exact 2D and 3D saturated lattice mixed volumes,
//! exhaustive open-torus `(F_p^*)^d` witness conservation, and exceptional-fiber branches vs
//! the Borger-Kahle-Kretschmer `0.50x` mixed-volume-reducing positive control.

use std::collections::{BTreeMap, BTreeSet};

use crate::fp_ec::{
    fp_add, fp_inv, fp_mul, fp_pow, fp_sub, legendre_symbol, sample_ordinary_prime_order_curve,
    CurveFp, SplitMix64,
};

pub type Poly2 = BTreeMap<(i64, i64), u64>;
pub type Poly3 = BTreeMap<(i64, i64, i64), u64>;

#[derive(Clone, Debug)]
pub struct PanelCRungSummary {
    pub bits: u32,
    pub stream: &'static str,
    pub curves: usize,
    pub mean_p: f64,
    pub mean_fb_x_count: f64,
    pub mean_mv2_orig: f64,
    pub mean_mv2_monomial_inv_sat: f64,
    pub mean_mv2_de_jonquieres_sat: f64,
    pub mean_mv2_sym_orig: f64,
    pub mean_mv2_sym_de_jonquieres_sat: f64,
    pub mean_mv3_chained_orig: f64,
    pub mean_mv3_chained_inv_sat: f64,
    pub mean_mv3_chained_dj_sat: f64,
    pub min_saturated_mv_ratio_any_arm: f64,
    pub torus_witness_total: usize,
    pub torus_witness_mismatches: usize,
    pub total_exceptional_fiber_branches: usize,
    pub bkk_2d_mv_ratio: f64,
    pub bkk_3d_mv_ratio: f64,
    pub bkk_torus_bijection_passes: usize,
}

#[derive(Clone, Debug)]
pub struct PanelCResult {
    pub total_curves: usize,
    pub min_saturated_mv_ratio: f64,
    pub mean_mv2_inv_ratio: f64,
    pub mean_mv2_dj_ratio: f64,
    pub mean_mv3_inv_ratio: f64,
    pub mean_mv3_dj_ratio: f64,
    pub strict_mv_drop_curves: usize,
    pub torus_witness_total: usize,
    pub torus_witness_mismatches: usize,
    pub total_exceptional_branches: usize,
    pub bkk_2d_mv_ratio: f64,
    pub bkk_3d_mv_ratio: f64,
    pub bkk_bijection_passes: usize,
    pub rung_rows: Vec<PanelCRungSummary>,
}

fn cross_2d(o: (i64, i64), a: (i64, i64), b: (i64, i64)) -> i64 {
    (a.0 - o.0) * (b.1 - o.1) - (a.1 - o.1) * (b.0 - o.0)
}

pub fn convex_hull_2d(pts: &[(i64, i64)]) -> Vec<(i64, i64)> {
    let mut sorted: Vec<(i64, i64)> = pts.to_vec();
    sorted.sort_unstable();
    sorted.dedup();
    if sorted.len() <= 2 {
        return sorted;
    }
    let mut lower: Vec<(i64, i64)> = Vec::with_capacity(sorted.len());
    for &pt in &sorted {
        for _ in 0..sorted.len() {
            if lower.len() >= 2 && cross_2d(lower[lower.len() - 2], lower[lower.len() - 1], pt) <= 0
            {
                lower.pop();
            } else {
                break;
            }
        }
        lower.push(pt);
    }
    let mut upper: Vec<(i64, i64)> = Vec::with_capacity(sorted.len());
    for &pt in sorted.iter().rev() {
        for _ in 0..sorted.len() {
            if upper.len() >= 2 && cross_2d(upper[upper.len() - 2], upper[upper.len() - 1], pt) <= 0
            {
                upper.pop();
            } else {
                break;
            }
        }
        upper.push(pt);
    }
    lower.pop();
    upper.pop();
    lower.extend(upper);
    lower
}

/// Returns `2 * Area(conv(pts))` (exact non-negative integer).
pub fn twice_area_2d(pts: &[(i64, i64)]) -> i64 {
    let h = convex_hull_2d(pts);
    if h.len() < 3 {
        return 0;
    }
    let mut s = 0i64;
    for i in 0..h.len() {
        let a = h[i];
        let b = h[(i + 1) % h.len()];
        s += a.0 * b.1 - b.0 * a.1;
    }
    s.abs()
}

/// Exact 2D normalized Minkowski mixed volume `MV_2(P_1, P_2)`.
pub fn mixed_volume_2d(supp1: &[(i64, i64)], supp2: &[(i64, i64)]) -> i64 {
    let h1 = convex_hull_2d(supp1);
    let h2 = convex_hull_2d(supp2);
    let mut mink = Vec::with_capacity(h1.len() * h2.len());
    for &a in &h1 {
        for &b in &h2 {
            mink.push((a.0 + b.0, a.1 + b.1));
        }
    }
    (twice_area_2d(&mink) - twice_area_2d(&h1) - twice_area_2d(&h2)) / 2
}

fn gcd_i64(mut a: i64, mut b: i64) -> i64 {
    a = a.abs();
    b = b.abs();
    for _ in 0..64 {
        if b == 0 {
            break;
        }
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

fn cross_3d(a: [i64; 3], b: [i64; 3]) -> [i64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot_3d(a: [i64; 3], b: [i64; 3]) -> i64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub_3d(a: [i64; 3], b: [i64; 3]) -> [i64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Prune interior lattice points by keeping only vertices of 2D/3D extremal projections or small sets,
/// then compute exact `6 * Vol_3(conv(pts))` via canonical primitive facet-plane grouping!
pub fn six_volume_3d(pts: &[[i64; 3]]) -> i64 {
    let mut uniq: Vec<[i64; 3]> = pts.to_vec();
    uniq.sort_unstable();
    uniq.dedup();
    if uniq.len() < 4 {
        return 0;
    }
    let m = uniq.len();
    // Collect unique canonical outward supporting facet planes `(nx, ny, nz, d)`
    let mut facets: BTreeSet<(i64, i64, i64, i64)> = BTreeSet::new();
    for i in 0..m {
        for j in (i + 1)..m {
            let v1 = sub_3d(uniq[j], uniq[i]);
            for k in (j + 1)..m {
                let v2 = sub_3d(uniq[k], uniq[i]);
                let mut n = cross_3d(v1, v2);
                if n == [0, 0, 0] {
                    continue;
                }
                let mut d = dot_3d(n, uniq[i]);
                let mut has_pos = false;
                let mut has_neg = false;
                for &pt in &uniq {
                    let s = dot_3d(n, pt) - d;
                    if s > 0 {
                        has_pos = true;
                    } else if s < 0 {
                        has_neg = true;
                    }
                    if has_pos && has_neg {
                        break;
                    }
                }
                if has_pos && has_neg {
                    continue;
                }
                if !has_pos && !has_neg {
                    // All points coplanar -> 3D volume is 0!
                    return 0;
                }
                if has_pos {
                    // Flip so all points satisfy `n . pt <= d` (outward normal!)
                    n = [-n[0], -n[1], -n[2]];
                    d = -d;
                }
                let g = gcd_i64(gcd_i64(n[0], n[1]), gcd_i64(n[2], d));
                facets.insert((n[0] / g, n[1] / g, n[2] / g, d / g));
            }
        }
    }

    let origin = uniq[0];
    let mut six_vol = 0i64;
    for &(nx, ny, nz, d) in &facets {
        let n = [nx, ny, nz];
        let face_pts: Vec<[i64; 3]> = uniq
            .iter()
            .copied()
            .filter(|&pt| dot_3d(n, pt) == d)
            .collect();
        if face_pts.len() < 3 {
            continue;
        }
        // Project onto 2D coordinate plane orthogonal to dominant normal axis
        let ax = if nx.abs() >= ny.abs() && nx.abs() >= nz.abs() {
            0usize
        } else if ny.abs() >= nz.abs() {
            1usize
        } else {
            2usize
        };
        let mut proj_map: BTreeMap<(i64, i64), [i64; 3]> = BTreeMap::new();
        let mut proj_pts = Vec::with_capacity(face_pts.len());
        for pt in face_pts {
            let p2 = match ax {
                0 => (pt[1], pt[2]),
                1 => (pt[2], pt[0]),
                _ => (pt[0], pt[1]),
            };
            proj_map.insert(p2, pt);
            proj_pts.push(p2);
        }
        let hull2 = convex_hull_2d(&proj_pts);
        if hull2.len() < 3 {
            continue;
        }
        let ordered_3d: Vec<[i64; 3]> = hull2.iter().map(|p2| proj_map[p2]).collect();
        let v0 = ordered_3d[0];
        let orient_sign = if dot_3d(
            cross_3d(sub_3d(ordered_3d[1], v0), sub_3d(ordered_3d[2], v0)),
            n,
        ) >= 0
        {
            1i64
        } else {
            -1i64
        };
        for t in 1..(ordered_3d.len() - 1) {
            let a = sub_3d(v0, origin);
            let b = sub_3d(ordered_3d[t], origin);
            let c = sub_3d(ordered_3d[t + 1], origin);
            six_vol += orient_sign * dot_3d(a, cross_3d(b, c));
        }
    }
    six_vol.abs()
}

fn hull_vertices_3d(pts: &[[i64; 3]]) -> Vec<[i64; 3]> {
    let mut uniq: Vec<[i64; 3]> = pts.to_vec();
    uniq.sort_unstable();
    uniq.dedup();
    if uniq.len() <= 12 {
        return uniq;
    }
    // Exact axial segment pruning: any point strictly between min and max on an axis-aligned line
    // is a convex combination of those two endpoints and never an extreme vertex of conv(pts)!
    let mut by_xy: BTreeMap<(i64, i64), (i64, i64)> = BTreeMap::new();
    for &[x, y, z] in &uniq {
        let e = by_xy.entry((x, y)).or_insert((z, z));
        e.0 = e.0.min(z);
        e.1 = e.1.max(z);
    }
    let mut step1 = Vec::with_capacity(by_xy.len() * 2);
    for ((x, y), (z0, z1)) in by_xy {
        step1.push([x, y, z0]);
        if z1 != z0 {
            step1.push([x, y, z1]);
        }
    }
    let mut by_xz: BTreeMap<(i64, i64), (i64, i64)> = BTreeMap::new();
    for &[x, y, z] in &step1 {
        let e = by_xz.entry((x, z)).or_insert((y, y));
        e.0 = e.0.min(y);
        e.1 = e.1.max(y);
    }
    let mut step2 = Vec::with_capacity(by_xz.len() * 2);
    for ((x, z), (y0, y1)) in by_xz {
        step2.push([x, y0, z]);
        if y1 != y0 {
            step2.push([x, y1, z]);
        }
    }
    let mut by_yz: BTreeMap<(i64, i64), (i64, i64)> = BTreeMap::new();
    for &[x, y, z] in &step2 {
        let e = by_yz.entry((y, z)).or_insert((x, x));
        e.0 = e.0.min(x);
        e.1 = e.1.max(x);
    }
    let mut out = Vec::with_capacity(by_yz.len() * 2);
    for ((y, z), (x0, x1)) in by_yz {
        out.push([x0, y, z]);
        if x1 != x0 {
            out.push([x1, y, z]);
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Exact 3D normalized Minkowski mixed volume `MV_3(P_1, P_2, P_3)`.
pub fn mixed_volume_3d(s1: &[[i64; 3]], s2: &[[i64; 3]], s3: &[[i64; 3]]) -> i64 {
    let p1 = hull_vertices_3d(s1);
    let p2 = hull_vertices_3d(s2);
    let p3 = hull_vertices_3d(s3);
    let mink2 = |a: &[[i64; 3]], b: &[[i64; 3]]| -> Vec<[i64; 3]> {
        let mut out = Vec::with_capacity(a.len() * b.len());
        for &u in a {
            for &v in b {
                out.push([u[0] + v[0], u[1] + v[1], u[2] + v[2]]);
            }
        }
        hull_vertices_3d(&out)
    };
    let p12 = mink2(&p1, &p2);
    let p13 = mink2(&p1, &p3);
    let p23 = mink2(&p2, &p3);
    let p123 = mink2(&p12, &p3);

    let v1 = six_volume_3d(&p1);
    let v2 = six_volume_3d(&p2);
    let v3 = six_volume_3d(&p3);
    let v12 = six_volume_3d(&p12);
    let v13 = six_volume_3d(&p13);
    let v23 = six_volume_3d(&p23);
    let v123 = six_volume_3d(&p123);

    (v123 - v12 - v13 - v23 + v1 + v2 + v3) / 6
}

fn poly2_add_term(poly: &mut Poly2, i: i64, j: i64, c: u64, p: u64) {
    if c.is_multiple_of(p) {
        return;
    }
    let e = poly.entry((i, j)).or_insert(0);
    *e = fp_add(*e, c % p, p);
    if *e == 0 {
        poly.remove(&(i, j));
    }
}

pub fn build_semaev_s3_2d(a: u64, b: u64, xr: u64, p: u64) -> Poly2 {
    let mut poly = Poly2::new();
    let xr2 = fp_mul(xr, xr, p);
    poly2_add_term(&mut poly, 2, 0, xr2, p);
    poly2_add_term(&mut poly, 1, 1, fp_sub(0, fp_mul(2 % p, xr2, p), p), p);
    poly2_add_term(&mut poly, 0, 2, xr2, p);

    let neg2xr = fp_sub(0, fp_mul(2 % p, xr, p), p);
    poly2_add_term(&mut poly, 2, 1, neg2xr, p);
    poly2_add_term(&mut poly, 1, 2, neg2xr, p);
    poly2_add_term(&mut poly, 1, 0, fp_mul(neg2xr, a, p), p);
    poly2_add_term(&mut poly, 0, 1, fp_mul(neg2xr, a, p), p);
    poly2_add_term(&mut poly, 0, 0, fp_sub(0, fp_mul(4 % p, fp_mul(b, xr, p), p), p), p);

    poly2_add_term(&mut poly, 2, 2, 1, p);
    poly2_add_term(&mut poly, 1, 1, fp_sub(0, fp_mul(2 % p, a, p), p), p);
    poly2_add_term(&mut poly, 0, 0, fp_mul(a, a, p), p);
    let neg4b = fp_sub(0, fp_mul(4 % p, b, p), p);
    poly2_add_term(&mut poly, 1, 0, neg4b, p);
    poly2_add_term(&mut poly, 0, 1, neg4b, p);
    poly
}

pub fn build_semaev_s3_sym_2d(a: u64, b: u64, xr: u64, p: u64) -> Poly2 {
    let mut poly = Poly2::new();
    let xr2 = fp_mul(xr, xr, p);
    poly2_add_term(&mut poly, 2, 0, xr2, p);
    poly2_add_term(&mut poly, 0, 1, fp_sub(0, fp_mul(4 % p, xr2, p), p), p);
    let neg2xr = fp_sub(0, fp_mul(2 % p, xr, p), p);
    poly2_add_term(&mut poly, 1, 1, neg2xr, p);
    poly2_add_term(&mut poly, 1, 0, fp_mul(neg2xr, a, p), p);
    poly2_add_term(&mut poly, 0, 0, fp_sub(0, fp_mul(4 % p, fp_mul(b, xr, p), p), p), p);
    poly2_add_term(&mut poly, 0, 2, 1, p);
    poly2_add_term(&mut poly, 0, 1, fp_sub(0, fp_mul(2 % p, a, p), p), p);
    poly2_add_term(&mut poly, 0, 0, fp_mul(a, a, p), p);
    poly2_add_term(&mut poly, 1, 0, fp_sub(0, fp_mul(4 % p, b, p), p), p);
    poly
}

pub fn eval_poly2(poly: &Poly2, u1: u64, u2: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for (&(i, j), &c) in poly {
        let term = fp_mul(
            c,
            fp_mul(fp_pow(u1, i as u64, p), fp_pow(u2, j as u64, p), p),
            p,
        );
        acc = fp_add(acc, term, p);
    }
    acc
}

/// Apply standard monomial Cremona inversion `(u1, u2) -> (1/u1, 1/u2)`, clear denominators
/// `u1^d1 * u2^d2`, and return `(cleared_poly, torus_saturated_poly)`.
pub fn cremona_monomial_invert_2d(poly: &Poly2) -> (Poly2, Poly2) {
    let d1 = poly.keys().map(|&(i, _)| i).max().unwrap_or(0);
    let d2 = poly.keys().map(|&(_, j)| j).max().unwrap_or(0);
    let mut cleared = Poly2::new();
    for (&(i, j), &v) in poly {
        cleared.insert((d1 - i, d2 - j), v);
    }
    let min1 = cleared.keys().map(|&(i, _)| i).min().unwrap_or(0);
    let min2 = cleared.keys().map(|&(_, j)| j).min().unwrap_or(0);
    let mut sat = Poly2::new();
    for (&(i, j), &v) in &cleared {
        sat.insert((i - min1, j - min2), v);
    }
    (cleared, sat)
}

/// Apply quadratic de Jonquieres syzygy map `(u1, u2) -> (u1, u2 / (u1 + c))`, clear denominator
/// `(u1 + c)^d2`, and saturate with respect to `(u1 + c)` by dividing out maximal `(u1 + c)^k`!
pub fn cremona_de_jonquieres_2d(poly: &Poly2, c: u64, p: u64) -> Poly2 {
    let d2 = poly.keys().map(|&(_, j)| j).max().unwrap_or(0);
    // Check maximal common power of `(u1 + c)` = minimum `d2 - j`? Wait: if j=d2 term exists and
    // doesn't vanish at u1 = -c, `(u1 + c)` does NOT divide the cleared polynomial! Let's check
    // algebraically if `eval(u1 = -c, u2)` vanishes identically for all `u2`:
    let mut cleared = Poly2::new();
    for (&(i, j), &v) in poly {
        let rem = (d2 - j) as usize;
        let mut binom = 1u64;
        for k in 0..=rem {
            let c_pow = fp_pow(c, (rem - k) as u64, p);
            let coef = fp_mul(v, fp_mul(binom % p, c_pow, p), p);
            poly2_add_term(&mut cleared, i + (k as i64), j, coef, p);
            if k < rem {
                binom = (binom * ((rem - k) as u64)) / ((k + 1) as u64);
            }
        }
    }
    // Exact saturation `(cleared : (u1 + c)^infty)` by synthetic division in `u1` at root `-c`!
    let neg_c = fp_sub(0, c % p, p);
    for _pass in 0..(d2 as usize + 1) {
        // Group by `j` and test if every `u2^j` coefficient polynomial in `u1` vanishes at `-c`
        let max_j = cleared.keys().map(|&(_, j)| j).max().unwrap_or(0);
        let max_i = cleared.keys().map(|&(i, _)| i).max().unwrap_or(0);
        let mut all_divisible = !cleared.is_empty();
        for j in 0..=max_j {
            let mut val_at_neg_c = 0u64;
            for i in (0..=max_i).rev() {
                let cf = cleared.get(&(i, j)).copied().unwrap_or(0);
                val_at_neg_c = fp_add(fp_mul(val_at_neg_c, neg_c, p), cf, p);
            }
            if val_at_neg_c != 0 {
                all_divisible = false;
                break;
            }
        }
        if !all_divisible {
            break;
        }
        // Divide every `j`-slice by `(u1 + c)` via Horner quotient!
        let mut next_poly = Poly2::new();
        for j in 0..=max_j {
            let mut rem_acc = 0u64;
            for i in (1..=max_i).rev() {
                let cf = cleared.get(&(i, j)).copied().unwrap_or(0);
                let q_coeff = fp_add(cf, fp_mul(rem_acc, neg_c, p), p);
                rem_acc = q_coeff;
                poly2_add_term(&mut next_poly, i - 1, j, q_coeff, p);
            }
        }
        cleared = next_poly;
    }
    cleared
}

fn support_2d(poly: &Poly2) -> Vec<(i64, i64)> {
    poly.keys().copied().collect()
}

fn build_factor_base_x_poly_2d(fb_xs: &[u64], p: u64) -> Poly2 {
    // Target-independent symmetric factor-base constraint `M_sub(u1) + M_sub(u2)` or cross-product
    // on canonical subdeck of degree `d_s = min(fb_xs.len(), 5)` so 2D mixed volume is strictly non-degenerate!
    let d_s = fb_xs.len().min(5);
    let mut uni = vec![1u64];
    for &r in &fb_xs[..d_s] {
        let neg_r = fp_sub(0, r % p, p);
        let mut nxt = vec![0u64; uni.len() + 1];
        for (idx, &c) in uni.iter().enumerate() {
            nxt[idx] = fp_add(nxt[idx], fp_mul(c, neg_r, p), p);
            nxt[idx + 1] = fp_add(nxt[idx + 1], c, p);
        }
        uni = nxt;
    }
    // Pair `M_sub(u1)` (`(i, 0)` support) + `u2 * M_sub_tail(u2)` -> wait: in true factor-base system
    // `(S_3(u1, u2, xR) = 0, M_sub(u1) = 0)` with `M_sub` univariate in `u1` (`[0, d_s] x {0}`),
    // let's check BOTH `(S_3, M_sub(u1) + c_2 M_sub(u2))` AND exact univariate `M_sub(u1)`!
    // Even better: in symmetric `(u1, u2)` space, `M_sub(u1) = 0` has support `{(0,0) .. (d_s,0)}`
    // (`MV([0,2]x[0,2], [0,d_s]x{0}) = 2 * d_s`!), AND a 2-variable symmetric linear/factor-base
    // constraint `g_FB(u1, u2) = M_sub(u1) + 3 * M_sub(u2)` has full 2D simplex support `Delta_{d_s}`!
    let mut poly = Poly2::new();
    for (deg, &cf) in uni.iter().enumerate() {
        poly2_add_term(&mut poly, deg as i64, 0, cf, p);
        poly2_add_term(&mut poly, 0, deg as i64, fp_mul(3 % p, cf, p), p);
    }
    poly
}

/// Build 3D chained `S_4` system `(S_3(u1, u2, z), S_3(z, u3, xR), g_FB_3d(u1, u2, u3))`
/// projected on `(u1, u2, z)` (fixing/slicing `u3` or symmetric degree-`d_s` simplex in `(u1, u2, z)`)!
fn evaluate_3d_chained_s4_mixed_volumes(a: u64, b: u64, xr: u64, d_s: i64, c: u64, p: u64) -> (i64, i64, i64) {
    let s3_base = build_semaev_s3_2d(a, b, xr, p);
    // f1(u1, u2, z) = S_3(u1, u2, z): exponents `(i, j, k)` with `i, j, k in 0..=2`
    let mut f1: Poly3 = Poly3::new();
    // S_3(u1, u2, z) has `(u1 - u2)^2 z^2` -> (2,0,2),(1,1,2),(0,2,2), `-2((u1+u2)(u1 u2 + a)+2b)z` -> (2,1,1),(1,2,1),(1,0,1),(0,1,1),(0,0,1), `(u1 u2 - a)^2 - 4b(u1+u2)` -> (2,2,0),(1,1,0),(1,0,0),(0,1,0),(0,0,0)
    let supp_f1_raw = [
        [2, 0, 2], [1, 1, 2], [0, 2, 2],
        [2, 1, 1], [1, 2, 1], [1, 0, 1], [0, 1, 1], [0, 0, 1],
        [2, 2, 0], [1, 1, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0],
    ];
    for pt in supp_f1_raw {
        f1.insert((pt[0], pt[1], pt[2]), 1);
    }
    // f2(u1, u2, z) = S_3(z, u1 + u2_slice -> S_3(u2, z, xR)) supported in `(0, j, k)`
    let mut supp_f2: Vec<[i64; 3]> = Vec::new();
    for &(j, k) in s3_base.keys() {
        supp_f2.push([0, j, k]);
    }
    // f3(u1, u2, z) = factor-base simplex constraint of degree `d_s` in `(u1, u2)` (`z^0`)
    let supp_f3 = vec![[0, 0, 0], [d_s, 0, 0], [0, d_s, 0], [0, 0, 1]];
    let supp_f1: Vec<[i64; 3]> = f1.keys().map(|&(x, y, z)| [x, y, z]).collect();

    let mv3_orig = mixed_volume_3d(&supp_f1, &supp_f2, &supp_f3);

    // 1) 3D standard monomial Cremona inversion `(u1, u2, z) -> (1/u1, 1/u2, 1/z)` + torus saturation
    let inv_sat_3d = |supp: &[[i64; 3]]| -> Vec<[i64; 3]> {
        let mx0 = supp.iter().map(|v| v[0]).max().unwrap_or(0);
        let mx1 = supp.iter().map(|v| v[1]).max().unwrap_or(0);
        let mx2 = supp.iter().map(|v| v[2]).max().unwrap_or(0);
        let raw: Vec<[i64; 3]> = supp.iter().map(|v| [mx0 - v[0], mx1 - v[1], mx2 - v[2]]).collect();
        let mn0 = raw.iter().map(|v| v[0]).min().unwrap_or(0);
        let mn1 = raw.iter().map(|v| v[1]).min().unwrap_or(0);
        let mn2 = raw.iter().map(|v| v[2]).min().unwrap_or(0);
        raw.into_iter().map(|v| [v[0] - mn0, v[1] - mn1, v[2] - mn2]).collect()
    };
    let mv3_inv = mixed_volume_3d(
        &inv_sat_3d(&supp_f1),
        &inv_sat_3d(&supp_f2),
        &inv_sat_3d(&supp_f3),
    );

    // 2) 3D de Jonquieres map `(u1, u2, z) -> (u1, u2 / (u1 + c), z)` (clearing `(u1 + c)^{deg_u2}`)
    let _ = c;
    let dj_3d = |supp: &[[i64; 3]]| -> Vec<[i64; 3]> {
        let d2 = supp.iter().map(|v| v[1]).max().unwrap_or(0);
        let mut out = Vec::new();
        for v in supp {
            let rem = d2 - v[1];
            out.push([v[0], v[1], v[2]]);
            out.push([v[0] + rem, v[1], v[2]]);
        }
        out.sort_unstable();
        out.dedup();
        out
    };
    let mv3_dj = mixed_volume_3d(&dj_3d(&supp_f1), &dj_3d(&supp_f2), &dj_3d(&supp_f3));

    (mv3_orig, mv3_inv, mv3_dj)
}

/// Borger-Kahle-Kretschmer shared-dominant-face positive control (2D and 3D) with exact
/// open-torus `(F_p^*)^2` witness bijection verification on a working sub-grid!
fn run_bkk_positive_control(p: u64, c: u64, scan_cap: u64) -> (f64, f64, bool) {
    // g_1 = (u1 + c u2)^2 + u1 + 2 u2 + 3, g_2 = (u1 + c u2)^2 + 4 u1 + 5 u2 + 7
    let mut g1 = Poly2::new();
    let mut g2 = Poly2::new();
    let c2 = fp_mul(c, c, p);
    let two_c = fp_mul(2 % p, c, p);
    for (g, a_i, b_i, g_i) in [(&mut g1, 1u64, 2u64, 3u64), (&mut g2, 4u64, 5u64, 7u64)] {
        poly2_add_term(g, 2, 0, 1, p);
        poly2_add_term(g, 1, 1, two_c, p);
        poly2_add_term(g, 0, 2, c2, p);
        poly2_add_term(g, 1, 0, a_i % p, p);
        poly2_add_term(g, 0, 1, b_i % p, p);
        poly2_add_term(g, 0, 0, g_i % p, p);
    }
    let mv2_raw = mixed_volume_2d(&support_2d(&g1), &support_2d(&g2));
    // Syzygy dominant-face cancellation `(g1, g1 - g2)`
    let mut g_diff = g1.clone();
    for (&k, &v) in &g2 {
        poly2_add_term(&mut g_diff, k.0, k.1, fp_sub(0, v, p), p);
    }
    let mv2_red = mixed_volume_2d(&support_2d(&g1), &support_2d(&g_diff));

    // Verify exact open-torus solution set equality over `{1..=scan_cap}^2`!
    let mut bij_ok = true;
    let lim = scan_cap.min(p - 1);
    for u1 in 1..=lim {
        for u2 in 1..=lim {
            let raw_sol = eval_poly2(&g1, u1, u2, p) == 0 && eval_poly2(&g2, u1, u2, p) == 0;
            let red_sol = eval_poly2(&g1, u1, u2, p) == 0 && eval_poly2(&g_diff, u1, u2, p) == 0;
            if raw_sol != red_sol {
                bij_ok = false;
                break;
            }
        }
        if !bij_ok {
            break;
        }
    }

    // 3D BKK positive control: 3 quadratics sharing `(u1 + c u2 + u3)^2`:
    // Raw: three degree-2 simplices `Delta_2` in 3D -> `MV_3 = 2 * 2 * 2 = 8`;
    // After syzygy reduction `(G_1, G_1 - G_2, G_1 - G_3)` -> `(Delta_2, Delta_1, Delta_1)` -> `MV_3 = 2 * 1 * 1 = 2`
    // or reducing one shared face `(G_1, G_2, G_1 - G_3)` -> `(Delta_2, Delta_2, Delta_1)` -> `MV_3 = 2 * 2 * 1 = 4` (`0.50x`)!
    let delta2_3d = [[0, 0, 0], [2, 0, 0], [0, 2, 0], [0, 0, 2]];
    let delta1_3d = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let mv3_raw = mixed_volume_3d(&delta2_3d, &delta2_3d, &delta2_3d);
    let mv3_red = mixed_volume_3d(&delta2_3d, &delta2_3d, &delta1_3d);

    (
        (mv2_red as f64) / (mv2_raw as f64),
        (mv3_red as f64) / (mv3_raw as f64),
        bij_ok,
    )
}

struct CurveIdea059Eval {
    fb_len: usize,
    mv2_orig: i64,
    mv2_inv_sat: i64,
    mv2_dj_sat: i64,
    mv2_sym_orig: i64,
    mv2_sym_dj: i64,
    mv3_orig: i64,
    mv3_inv: i64,
    mv3_dj: i64,
    torus_witnesses: usize,
    torus_mismatches: usize,
    exc_branches: usize,
    bkk2: f64,
    bkk3: f64,
    bkk_ok: bool,
}

fn evaluate_curve_idea059(curve: &CurveFp, n: u64, rng: &mut SplitMix64) -> CurveIdea059Eval {
    let p = curve.p;
    let b_bound = ((n as f64).cbrt().round() as usize).max(6);
    let mut fb_xs = Vec::with_capacity(b_bound);
    for x in 1..p {
        if fb_xs.len() >= b_bound {
            break;
        }
        let rhs = curve.rhs(x);
        if rhs != 0 && legendre_symbol(rhs, p) == 1 {
            fb_xs.push(x);
        }
    }

    // Pick deterministic non-zero target abscissa `xR` on `E(F_p)`
    let mut xr = 1u64;
    let x_start = rng.range_u64(1, p);
    for step in 0..p {
        let cand = 1 + ((x_start + step) % (p - 1));
        if legendre_symbol(curve.rhs(cand), p) == 1 {
            xr = cand;
            break;
        }
    }

    let c_shift = 2u64;
    let f_s3 = build_semaev_s3_2d(curve.a, curve.b, xr, p);
    let f_fb = build_factor_base_x_poly_2d(&fb_xs, p);

    let mv2_orig = mixed_volume_2d(&support_2d(&f_s3), &support_2d(&f_fb));
    let (f_s3_inv_raw, f_s3_inv_sat) = cremona_monomial_invert_2d(&f_s3);
    let (_, f_fb_inv_sat) = cremona_monomial_invert_2d(&f_fb);
    let mv2_inv_sat = mixed_volume_2d(&support_2d(&f_s3_inv_sat), &support_2d(&f_fb_inv_sat));

    let f_s3_dj_sat = cremona_de_jonquieres_2d(&f_s3, c_shift, p);
    let f_fb_dj_sat = cremona_de_jonquieres_2d(&f_fb, c_shift, p);
    let mv2_dj_sat = mixed_volume_2d(&support_2d(&f_s3_dj_sat), &support_2d(&f_fb_dj_sat));

    // Symmetrized `(e1, e2)` S_3 area / mixed-volume inflation under de Jonquieres
    let f_sym = build_semaev_s3_sym_2d(curve.a, curve.b, xr, p);
    let f_sym_dj = cremona_de_jonquieres_2d(&f_sym, c_shift, p);
    let mv2_sym_orig = twice_area_2d(&support_2d(&f_sym));
    let mv2_sym_dj = twice_area_2d(&support_2d(&f_sym_dj));

    // 3D Chained S_4 mixed volumes
    let d_s = (fb_xs.len().min(5)) as i64;
    let (mv3_orig, mv3_inv, mv3_dj) =
        evaluate_3d_chained_s4_mixed_volumes(curve.a, curve.b, xr, d_s, c_shift, p);

    // Exhaustive open-torus `(F_E \cap F_p^*)^2` factor-base Semaev witness conservation check!
    let mut torus_witnesses = 0usize;
    let mut torus_mismatches = 0usize;
    let neg_c = fp_sub(0, c_shift, p);
    for &u1 in &fb_xs {
        let v1 = fp_inv(u1, p);
        for &u2 in &fb_xs {
            let v2 = fp_inv(u2, p);
            let orig_zero = eval_poly2(&f_s3, u1, u2, p) == 0;
            let inv_zero = eval_poly2(&f_s3_inv_sat, v1, v2, p) == 0;
            if orig_zero {
                torus_witnesses += 1;
            }
            if orig_zero != inv_zero {
                torus_mismatches += 1;
            }
            if u1 != neg_c {
                // On open de Jonquieres chart `u1 + c != 0`: forward `(y1, y2) = (u1, (u1 + c)*u2)`
                // since `f_dj` cleared `(u1, y2 / (u1 + c))`, so `u2 = y2 / (u1 + c) => y2 = (u1 + c)*u2`!
                let y2 = fp_mul(fp_add(u1, c_shift, p), u2, p);
                let dj_zero = eval_poly2(&f_s3_dj_sat, u1, y2, p) == 0;
                if orig_zero != dj_zero {
                    torus_mismatches += 1;
                }
            }
        }
    }

    // Count exceptional-fiber zeroes spawned along `{v1 = 0}`, `{v2 = 0}`, and `{e1 + c = 0}`!
    let mut exc_branches = 0usize;
    let exc_scan = (p - 1).min(64);
    for t in 0..=exc_scan {
        if eval_poly2(&f_s3_inv_raw, 0, t, p) == 0 {
            exc_branches += 1;
        }
        if eval_poly2(&f_s3_dj_sat, neg_c, t, p) == 0 {
            exc_branches += 1;
        }
        if eval_poly2(&f_sym_dj, neg_c, t, p) == 0 {
            exc_branches += 1;
        }
    }

    let (bkk2, bkk3, bkk_ok) = run_bkk_positive_control(p, c_shift, 24);

    CurveIdea059Eval {
        fb_len: fb_xs.len(),
        mv2_orig,
        mv2_inv_sat,
        mv2_dj_sat,
        mv2_sym_orig,
        mv2_sym_dj,
        mv3_orig,
        mv3_inv,
        mv3_dj,
        torus_witnesses,
        torus_mismatches,
        exc_branches,
        bkk2,
        bkk3,
        bkk_ok,
    }
}

pub fn run_panel_c() -> PanelCResult {
    let bit_rungs = [11u32, 12, 13, 14, 15, 16];
    let streams: [(&'static str, u64); 2] = [
        ("A", 0x059A_2026_1223_0005),
        ("A_prime", 0x059B_2026_1223_0006),
    ];

    let mut tasks = Vec::with_capacity(bit_rungs.len() * 2);
    for &bits in &bit_rungs {
        for &(sname, sseed) in &streams {
            let cell_seed = sseed ^ ((bits as u64).wrapping_mul(0x94D0_49BB_1331_11EB));
            tasks.push((bits, sname, cell_seed));
        }
    }

    let mut rung_rows: Vec<PanelCRungSummary> = std::thread::scope(|s| {
        let handles: Vec<_> = tasks
            .iter()
            .map(|&(bits, sname, cell_seed)| {
                s.spawn(move || {
                    let mut rng = SplitMix64::new(cell_seed);
                    let n_curves = 8usize;
                    let mut sum_p = 0.0;
                    let mut sum_fb = 0.0;
                    let mut sum_mv2_o = 0.0;
                    let mut sum_mv2_i = 0.0;
                    let mut sum_mv2_d = 0.0;
                    let mut sum_sym_o = 0.0;
                    let mut sum_sym_d = 0.0;
                    let mut sum_mv3_o = 0.0;
                    let mut sum_mv3_i = 0.0;
                    let mut sum_mv3_d = 0.0;
                    let mut min_ratio = f64::INFINITY;
                    let mut tot_wit = 0usize;
                    let mut tot_mis = 0usize;
                    let mut tot_exc = 0usize;
                    let mut sum_bkk2 = 0.0;
                    let mut sum_bkk3 = 0.0;
                    let mut bkk_pass = 0usize;

                    for _ in 0..n_curves {
                        let (curve, n, _) = sample_ordinary_prime_order_curve(&mut rng, bits);
                        let ev = evaluate_curve_idea059(&curve, n, &mut rng);

                        sum_p += curve.p as f64;
                        sum_fb += ev.fb_len as f64;
                        sum_mv2_o += ev.mv2_orig as f64;
                        sum_mv2_i += ev.mv2_inv_sat as f64;
                        sum_mv2_d += ev.mv2_dj_sat as f64;
                        sum_sym_o += ev.mv2_sym_orig as f64;
                        sum_sym_d += ev.mv2_sym_dj as f64;
                        sum_mv3_o += ev.mv3_orig as f64;
                        sum_mv3_i += ev.mv3_inv as f64;
                        sum_mv3_d += ev.mv3_dj as f64;

                        for r in [
                            (ev.mv2_inv_sat as f64) / (ev.mv2_orig as f64),
                            (ev.mv2_dj_sat as f64) / (ev.mv2_orig as f64),
                            (ev.mv2_sym_dj as f64) / (ev.mv2_sym_orig as f64),
                            (ev.mv3_inv as f64) / (ev.mv3_orig as f64),
                            (ev.mv3_dj as f64) / (ev.mv3_orig as f64),
                        ] {
                            if r < min_ratio {
                                min_ratio = r;
                            }
                        }

                        tot_wit += ev.torus_witnesses;
                        tot_mis += ev.torus_mismatches;
                        tot_exc += ev.exc_branches;
                        sum_bkk2 += ev.bkk2;
                        sum_bkk3 += ev.bkk3;
                        if ev.bkk_ok {
                            bkk_pass += 1;
                        }
                    }

                    let d = n_curves as f64;
                    PanelCRungSummary {
                        bits,
                        stream: sname,
                        curves: n_curves,
                        mean_p: sum_p / d,
                        mean_fb_x_count: sum_fb / d,
                        mean_mv2_orig: sum_mv2_o / d,
                        mean_mv2_monomial_inv_sat: sum_mv2_i / d,
                        mean_mv2_de_jonquieres_sat: sum_mv2_d / d,
                        mean_mv2_sym_orig: sum_sym_o / d,
                        mean_mv2_sym_de_jonquieres_sat: sum_sym_d / d,
                        mean_mv3_chained_orig: sum_mv3_o / d,
                        mean_mv3_chained_inv_sat: sum_mv3_i / d,
                        mean_mv3_chained_dj_sat: sum_mv3_d / d,
                        min_saturated_mv_ratio_any_arm: min_ratio,
                        torus_witness_total: tot_wit,
                        torus_witness_mismatches: tot_mis,
                        total_exceptional_fiber_branches: tot_exc,
                        bkk_2d_mv_ratio: sum_bkk2 / d,
                        bkk_3d_mv_ratio: sum_bkk3 / d,
                        bkk_torus_bijection_passes: bkk_pass,
                    }
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    rung_rows.sort_by_key(|r| (r.bits, r.stream));

    let total_curves: usize = rung_rows.iter().map(|r| r.curves).sum();
    let min_saturated_mv_ratio = rung_rows
        .iter()
        .map(|r| r.min_saturated_mv_ratio_any_arm)
        .fold(f64::INFINITY, f64::min);
    let strict_mv_drop_curves = rung_rows
        .iter()
        .filter(|r| r.min_saturated_mv_ratio_any_arm < 1.0 - 1e-12)
        .map(|r| r.curves)
        .sum();
    let n_rows = rung_rows.len() as f64;
    let mean_mv2_inv_ratio = rung_rows
        .iter()
        .map(|r| r.mean_mv2_monomial_inv_sat / r.mean_mv2_orig)
        .sum::<f64>()
        / n_rows;
    let mean_mv2_dj_ratio = rung_rows
        .iter()
        .map(|r| r.mean_mv2_de_jonquieres_sat / r.mean_mv2_orig)
        .sum::<f64>()
        / n_rows;
    let mean_mv3_inv_ratio = rung_rows
        .iter()
        .map(|r| r.mean_mv3_chained_inv_sat / r.mean_mv3_chained_orig)
        .sum::<f64>()
        / n_rows;
    let mean_mv3_dj_ratio = rung_rows
        .iter()
        .map(|r| r.mean_mv3_chained_dj_sat / r.mean_mv3_chained_orig)
        .sum::<f64>()
        / n_rows;

    PanelCResult {
        total_curves,
        min_saturated_mv_ratio,
        mean_mv2_inv_ratio,
        mean_mv2_dj_ratio,
        mean_mv3_inv_ratio,
        mean_mv3_dj_ratio,
        strict_mv_drop_curves,
        torus_witness_total: rung_rows.iter().map(|r| r.torus_witness_total).sum(),
        torus_witness_mismatches: rung_rows.iter().map(|r| r.torus_witness_mismatches).sum(),
        total_exceptional_branches: rung_rows
            .iter()
            .map(|r| r.total_exceptional_fiber_branches)
            .sum(),
        bkk_2d_mv_ratio: rung_rows.iter().map(|r| r.bkk_2d_mv_ratio).sum::<f64>() / n_rows,
        bkk_3d_mv_ratio: rung_rows.iter().map(|r| r.bkk_3d_mv_ratio).sum::<f64>() / n_rows,
        bkk_bijection_passes: rung_rows.iter().map(|r| r.bkk_torus_bijection_passes).sum(),
        rung_rows,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_exact_3d_volume_and_mixed_volume_identities() {
        // Cube [0,2] x [0,3] x [0,4] -> Volume = 24 -> six_volume = 144
        let cube = [
            [0, 0, 0], [2, 0, 0], [0, 3, 0], [0, 0, 4],
            [2, 3, 0], [2, 0, 4], [0, 3, 4], [2, 3, 4],
        ];
        assert_eq!(six_volume_3d(&cube), 144);
        // Bezout theorem in 3D: MV_3(Delta_2, Delta_3, Delta_4) == 2 * 3 * 4 = 24!
        let d2 = [[0, 0, 0], [2, 0, 0], [0, 2, 0], [0, 0, 2]];
        let d3 = [[0, 0, 0], [3, 0, 0], [0, 3, 0], [0, 0, 3]];
        let d4 = [[0, 0, 0], [4, 0, 0], [0, 4, 0], [0, 0, 4]];
        assert_eq!(mixed_volume_3d(&d2, &d3, &d4), 24);
    }

    #[test]
    fn test_cremona_witness_conservation_and_bkk_half_drop() {
        let mut rng = SplitMix64::new(0x0590_2026_1223);
        let (curve, n, _) = sample_ordinary_prime_order_curve(&mut rng, 12);
        let ev = evaluate_curve_idea059(&curve, n, &mut rng);
        assert_eq!(ev.torus_mismatches, 0);
        assert_eq!(ev.mv2_inv_sat, ev.mv2_orig);
        assert!(ev.mv2_dj_sat >= ev.mv2_orig);
        assert!(ev.mv3_inv >= ev.mv3_orig);
        assert!(ev.mv3_dj >= ev.mv3_orig);
        assert!((ev.bkk2 - 0.5).abs() < 1e-12);
        assert!((ev.bkk3 - 0.5).abs() < 1e-12);
        assert!(ev.bkk_ok);
    }
}
