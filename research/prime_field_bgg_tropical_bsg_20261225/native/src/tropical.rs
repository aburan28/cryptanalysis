//! Panel 2 — Tropical Hypersurface / BKK Exact Mixed Volume & Monomial-Order Audit
//! Exact i128 3D/4D Beneath-Beyond convex hull & normalized lattice volume,
//! exact Cayley-trick regular-subdivision mixed-cell enumeration cross-checked
//! against Minkowski inclusion-exclusion, sparse toric positive control (>= 10x collapse),
//! and exact msolve 0.11.0 F4 root/cell & monomial-order audit.

use crate::fp::{mod_add, mod_mul, Curve, Point, SplitMix64};
use crate::semaev::{
    fb_symmetric_remainders_3, fb_vanishing_poly, semaev_s3_raw, semaev_s3_sym, semaev_s4_raw,
    semaev_s4_sym, MPoly,
};
use std::collections::{BTreeSet, HashMap};
use std::fs;
use std::process::Command;

fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn det3(a: [i128; 3], b: [i128; 3], c: [i128; 3]) -> i128 {
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

fn cross3(a: [i128; 3], b: [i128; 3]) -> [i128; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot3(a: [i128; 3], b: [i128; 3]) -> i128 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub3(a: [i128; 3], b: [i128; 3]) -> [i128; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn det4(m: [[i128; 4]; 4]) -> i128 {
    let mut acc = 0i128;
    for col in 0..4 {
        let mut sub = [[0i128; 3]; 3];
        for r in 1..4 {
            let mut sc = 0;
            for (c, &val) in m[r].iter().enumerate() {
                if c == col {
                    continue;
                }
                sub[r - 1][sc] = val;
                sc += 1;
            }
        }
        let minor = det3(sub[0], sub[1], sub[2]);
        if col % 2 == 0 {
            acc += m[0][col] * minor;
        } else {
            acc -= m[0][col] * minor;
        }
    }
    acc
}

/// 4D generalized cross product: normal vector orthogonal to e1, e2, e3 in R^4.
fn cross4(e1: [i128; 4], e2: [i128; 4], e3: [i128; 4]) -> [i128; 4] {
    let mut n = [0i128; 4];
    for (col, n_slot) in n.iter_mut().enumerate() {
        let mut sub = [[0i128; 3]; 3];
        let rows = [e1, e2, e3];
        for r in 0..3 {
            let mut sc = 0;
            for (c, &val) in rows[r].iter().enumerate() {
                if c == col {
                    continue;
                }
                sub[r][sc] = val;
                sc += 1;
            }
        }
        let minor = det3(sub[0], sub[1], sub[2]);
        *n_slot = if col % 2 == 0 { minor } else { -minor };
    }
    n
}

fn dot4(a: [i128; 4], b: [i128; 4]) -> i128 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}

fn sub4(a: [i128; 4], b: [i128; 4]) -> [i128; 4] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}

fn normalize_vec3(v: [i128; 3]) -> [i128; 3] {
    let g = gcd_i128(gcd_i128(v[0], v[1]), v[2]);
    if g > 1 {
        [v[0] / g, v[1] / g, v[2] / g]
    } else {
        v
    }
}

fn normalize_vec4(v: [i128; 4]) -> [i128; 4] {
    let g = gcd_i128(gcd_i128(v[0], v[1]), gcd_i128(v[2], v[3]));
    if g > 1 {
        [v[0] / g, v[1] / g, v[2] / g, v[3] / g]
    } else {
        v
    }
}

/// Exact 3D Beneath-Beyond convex hull returning `(normalized_lattice_vol_3!, hull_vertices)`.
pub fn convex_hull_3d(raw_pts: &[[i128; 3]]) -> (i128, Vec<[i128; 3]>) {
    let mut pts: Vec<[i128; 3]> = raw_pts.to_vec();
    pts.sort_unstable();
    pts.dedup();
    let n = pts.len();
    if n < 4 {
        return (0, pts);
    }

    // Find initial non-degenerate tetrahedron
    let p0 = 0usize;
    let mut p1 = None;
    for i in 1..n {
        if pts[i] != pts[p0] {
            p1 = Some(i);
            break;
        }
    }
    let Some(p1) = p1 else { return (0, pts); };
    let mut p2 = None;
    for i in (p1 + 1)..n {
        let cr = cross3(sub3(pts[p1], pts[p0]), sub3(pts[i], pts[p0]));
        if cr != [0, 0, 0] {
            p2 = Some(i);
            break;
        }
    }
    let Some(p2) = p2 else { return (0, pts); };
    let mut p3 = None;
    for i in (p2 + 1)..n {
        let d = det3(
            sub3(pts[p1], pts[p0]),
            sub3(pts[p2], pts[p0]),
            sub3(pts[i], pts[p0]),
        );
        if d != 0 {
            p3 = Some(i);
            break;
        }
    }
    let Some(p3) = p3 else { return (0, pts); };

    // Scaled interior point = sum of initial 4 vertices (scale factor 4)
    let interior_4 = [
        pts[p0][0] + pts[p1][0] + pts[p2][0] + pts[p3][0],
        pts[p0][1] + pts[p1][1] + pts[p2][1] + pts[p3][1],
        pts[p0][2] + pts[p1][2] + pts[p2][2] + pts[p3][2],
    ];

    let make_facet = |a: usize, b: usize, c: usize| -> ([usize; 3], [i128; 3], i128) {
        let mut normal = normalize_vec3(cross3(sub3(pts[b], pts[a]), sub3(pts[c], pts[a])));
        let mut rhs = dot3(normal, pts[a]);
        // Ensure outward: 4 * rhs > dot(normal, interior_4)
        if 4 * rhs < dot3(normal, interior_4) {
            normal = [-normal[0], -normal[1], -normal[2]];
            rhs = -rhs;
        }
        ([a, b, c], normal, rhs)
    };

    let mut facets = vec![
        make_facet(p0, p1, p2),
        make_facet(p0, p1, p3),
        make_facet(p0, p2, p3),
        make_facet(p1, p2, p3),
    ];

    for (idx, &q) in pts.iter().enumerate() {
        if idx == p0 || idx == p1 || idx == p2 || idx == p3 {
            continue;
        }
        let mut visible = Vec::new();
        let mut kept = Vec::new();
        for f in facets {
            if dot3(f.1, q) > f.2 {
                visible.push(f);
            } else {
                kept.push(f);
            }
        }
        if visible.is_empty() {
            facets = kept;
            continue;
        }
        // Horizon edges: edges appearing exactly once among visible facets
        let mut edge_count: HashMap<(usize, usize), usize> = HashMap::new();
        for (verts, _, _) in &visible {
            let edges = [
                (verts[0].min(verts[1]), verts[0].max(verts[1])),
                (verts[1].min(verts[2]), verts[1].max(verts[2])),
                (verts[2].min(verts[0]), verts[2].max(verts[0])),
            ];
            for e in edges {
                *edge_count.entry(e).or_insert(0) += 1;
            }
        }
        for ((u, v), cnt) in edge_count {
            if cnt == 1 {
                kept.push(make_facet(u, v, idx));
            }
        }
        facets = kept;
    }

    // Exact normalized lattice volume = sum_F |det(v0 - p0, v1 - p0, v2 - p0)|
    // Wait: using anchor p0, every facet not containing p0 has strictly positive signed volume
    // because p0 is on/inside the convex hull and all facets are outward-oriented!
    let mut vol = 0i128;
    let mut used = BTreeSet::new();
    for (verts, _, _) in &facets {
        used.insert(verts[0]);
        used.insert(verts[1]);
        used.insert(verts[2]);
        let d = det3(
            sub3(pts[verts[0]], pts[p0]),
            sub3(pts[verts[1]], pts[p0]),
            sub3(pts[verts[2]], pts[p0]),
        );
        vol += d.abs();
    }

    // Extract minimal convex hull vertices (strictly extreme points: unique max along some normal,
    // or all vertices referenced by facets after removing coplanar interior points).
    // Even simpler: keep points that appear on facets with at least 3 distinct facet normals!
    let mut vert_normals: HashMap<usize, BTreeSet<[i128; 3]>> = HashMap::new();
    for (verts, normal, _) in &facets {
        for &v in verts {
            vert_normals.entry(v).or_default().insert(*normal);
        }
    }
    let hull_verts: Vec<[i128; 3]> = used
        .into_iter()
        .filter(|v| {
            let ns = &vert_normals[v];
            if ns.len() < 3 {
                return false;
            }
            // Check that the normals span R^3
            let nv: Vec<[i128; 3]> = ns.iter().copied().collect();
            for i in 0..nv.len() {
                for j in (i + 1)..nv.len() {
                    for k in (j + 1)..nv.len() {
                        if det3(nv[i], nv[j], nv[k]) != 0 {
                            return true;
                        }
                    }
                }
            }
            false
        })
        .map(|v| pts[v])
        .collect();

    (vol, hull_verts)
}

/// Exact 4D Beneath-Beyond convex hull returning `(normalized_lattice_vol_4!, hull_vertices)`.
pub fn convex_hull_4d(raw_pts: &[[i128; 4]]) -> (i128, Vec<[i128; 4]>) {
    let mut pts: Vec<[i128; 4]> = raw_pts.to_vec();
    pts.sort_unstable();
    pts.dedup();
    let n = pts.len();
    if n < 5 {
        return (0, pts);
    }

    let p0 = 0usize;
    let p1 = (1..n).find(|&i| pts[i] != pts[p0]);
    let Some(p1) = p1 else { return (0, pts); };
    let p2 = ((p1 + 1)..n).find(|&i| {
        let u = sub4(pts[p1], pts[p0]);
        let v = sub4(pts[i], pts[p0]);
        // Not collinear iff some 2x2 minor != 0
        for a in 0..4 {
            for b in (a + 1)..4 {
                if u[a] * v[b] != u[b] * v[a] {
                    return true;
                }
            }
        }
        false
    });
    let Some(p2) = p2 else { return (0, pts); };
    let p3 = ((p2 + 1)..n).find(|&i| {
        let cr = cross4(
            sub4(pts[p1], pts[p0]),
            sub4(pts[p2], pts[p0]),
            sub4(pts[i], pts[p0]),
        );
        cr != [0, 0, 0, 0]
    });
    let Some(p3) = p3 else { return (0, pts); };
    let p4 = ((p3 + 1)..n).find(|&i| {
        det4([
            sub4(pts[p1], pts[p0]),
            sub4(pts[p2], pts[p0]),
            sub4(pts[p3], pts[p0]),
            sub4(pts[i], pts[p0]),
        ]) != 0
    });
    let Some(p4) = p4 else { return (0, pts); };

    let mut interior_5 = [0i128; 4];
    for c in 0..4 {
        interior_5[c] = pts[p0][c] + pts[p1][c] + pts[p2][c] + pts[p3][c] + pts[p4][c];
    }

    let make_facet = |a: usize, b: usize, c: usize, d: usize| -> ([usize; 4], [i128; 4], i128) {
        let mut normal = normalize_vec4(cross4(
            sub4(pts[b], pts[a]),
            sub4(pts[c], pts[a]),
            sub4(pts[d], pts[a]),
        ));
        let mut rhs = dot4(normal, pts[a]);
        if 5 * rhs < dot4(normal, interior_5) {
            normal = [-normal[0], -normal[1], -normal[2], -normal[3]];
            rhs = -rhs;
        }
        ([a, b, c, d], normal, rhs)
    };

    let mut facets = vec![
        make_facet(p0, p1, p2, p3),
        make_facet(p0, p1, p2, p4),
        make_facet(p0, p1, p3, p4),
        make_facet(p0, p2, p3, p4),
        make_facet(p1, p2, p3, p4),
    ];

    for (idx, &q) in pts.iter().enumerate() {
        if idx == p0 || idx == p1 || idx == p2 || idx == p3 || idx == p4 {
            continue;
        }
        let mut visible = Vec::new();
        let mut kept = Vec::new();
        for f in facets {
            if dot4(f.1, q) > f.2 {
                visible.push(f);
            } else {
                kept.push(f);
            }
        }
        if visible.is_empty() {
            facets = kept;
            continue;
        }
        // Horizon ridges: 3-vertex triangles appearing exactly once among visible facets
        let mut ridge_count: HashMap<[usize; 3], usize> = HashMap::new();
        for (verts, _, _) in &visible {
            let mut ridges = [
                [verts[0], verts[1], verts[2]],
                [verts[0], verts[1], verts[3]],
                [verts[0], verts[2], verts[3]],
                [verts[1], verts[2], verts[3]],
            ];
            for r in &mut ridges {
                r.sort_unstable();
                *ridge_count.entry(*r).or_insert(0) += 1;
            }
        }
        for (r, cnt) in ridge_count {
            if cnt == 1 {
                kept.push(make_facet(r[0], r[1], r[2], idx));
            }
        }
        facets = kept;
    }

    let mut vol = 0i128;
    let mut used = BTreeSet::new();
    let mut vert_normals: HashMap<usize, BTreeSet<[i128; 4]>> = HashMap::new();
    for (verts, normal, _) in &facets {
        for &v in verts {
            used.insert(v);
            vert_normals.entry(v).or_default().insert(*normal);
        }
        let d = det4([
            sub4(pts[verts[0]], pts[p0]),
            sub4(pts[verts[1]], pts[p0]),
            sub4(pts[verts[2]], pts[p0]),
            sub4(pts[verts[3]], pts[p0]),
        ]);
        vol += d.abs();
    }

    let hull_verts: Vec<[i128; 4]> = used
        .into_iter()
        .filter(|v| {
            let ns = &vert_normals[v];
            if ns.len() < 4 {
                return false;
            }
            let nv: Vec<[i128; 4]> = ns.iter().copied().collect();
            for i in 0..nv.len() {
                for j in (i + 1)..nv.len() {
                    for k in (j + 1)..nv.len() {
                        for l in (k + 1)..nv.len() {
                            if det4([nv[i], nv[j], nv[k], nv[l]]) != 0 {
                                return true;
                            }
                        }
                    }
                }
            }
            false
        })
        .map(|v| pts[v])
        .collect();

    (vol, hull_verts)
}

fn minkowski_sum_3d(a: &[[i128; 3]], b: &[[i128; 3]]) -> Vec<[i128; 3]> {
    let mut out = Vec::with_capacity(a.len() * b.len());
    for &p in a {
        for &q in b {
            out.push([p[0] + q[0], p[1] + q[1], p[2] + q[2]]);
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

fn minkowski_sum_4d(a: &[[i128; 4]], b: &[[i128; 4]]) -> Vec<[i128; 4]> {
    let mut out = Vec::with_capacity(a.len() * b.len());
    for &p in a {
        for &q in b {
            out.push([p[0] + q[0], p[1] + q[1], p[2] + q[2], p[3] + q[3]]);
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Exact 3D mixed volume via Minkowski-sum inclusion-exclusion: (1/3!) * sum (-1)^{3-|J|} Vol_3(sum Q_j).
pub fn mixed_volume_3d_minkowski(q1: &[[i128; 3]], q2: &[[i128; 3]], q3: &[[i128; 3]]) -> i128 {
    let (_, v1) = convex_hull_3d(q1);
    let (_, v2) = convex_hull_3d(q2);
    let (_, v3) = convex_hull_3d(q3);
    let v12 = minkowski_sum_3d(&v1, &v2);
    let v13 = minkowski_sum_3d(&v1, &v3);
    let v23 = minkowski_sum_3d(&v2, &v3);
    let v123 = minkowski_sum_3d(&v12, &v3);

    let sum = convex_hull_3d(&v123).0 - convex_hull_3d(&v12).0 - convex_hull_3d(&v13).0
        - convex_hull_3d(&v23).0
        + convex_hull_3d(&v1).0
        + convex_hull_3d(&v2).0
        + convex_hull_3d(&v3).0;
    assert_eq!(sum % 6, 0, "3D normalized volume inclusion-exclusion must be divisible by 3!");
    sum / 6
}

/// Exact 3D Cayley-trick regular-subdivision mixed-cell enumeration.
/// Returns `(mixed_volume, mixed_cell_count)` using exact i128 Cramer's rule (zero floating point).
pub fn mixed_volume_3d_cayley(
    q1: &[[i128; 3]],
    q2: &[[i128; 3]],
    q3: &[[i128; 3]],
    lift_seed: u64,
) -> (i128, usize) {
    let (_, v1) = convex_hull_3d(q1);
    let (_, v2) = convex_hull_3d(q2);
    let (_, v3) = convex_hull_3d(q3);
    let vs = [&v1, &v2, &v3];

    let mut rng = SplitMix64::new(lift_seed);
    // Try deterministic generic lifting until strictly non-degenerate (1st draw almost always succeeds)
    for _attempt in 0..16 {
        let mut lifts: Vec<Vec<i128>> = Vec::with_capacity(3);
        for v in &vs {
            let mut l = Vec::with_capacity(v.len());
            for _ in 0..v.len() {
                l.push(i128::from(rng.gen_range(1_000_000) + 1));
            }
            lifts.push(l);
        }

        let mut mv = 0i128;
        let mut cells = 0usize;
        let mut degenerate = false;

        'outer: for i1 in 0..v1.len() {
            for j1 in (i1 + 1)..v1.len() {
                let d1 = sub3(v1[j1], v1[i1]);
                let rhs1 = lifts[0][i1] - lifts[0][j1];
                for i2 in 0..v2.len() {
                    for j2 in (i2 + 1)..v2.len() {
                        let d2 = sub3(v2[j2], v2[i2]);
                        let rhs2 = lifts[1][i2] - lifts[1][j2];
                        for i3 in 0..v3.len() {
                            for j3 in (i3 + 1)..v3.len() {
                                let d3 = sub3(v3[j3], v3[i3]);
                                let det = det3(d1, d2, d3);
                                if det == 0 {
                                    continue;
                                }
                                let rhs3 = lifts[2][i3] - lifts[2][j3];
                                // Solve [d1; d2; d3] * alpha = [rhs1; rhs2; rhs3] via Cramer's rule
                                // Multiply by sign(det) so denominator `den = det.abs() > 0`
                                let den = det.abs();
                                let sign = if det > 0 { 1i128 } else { -1i128 };
                                let a0 = sign
                                    * det3(
                                        [rhs1, d1[1], d1[2]],
                                        [rhs2, d2[1], d2[2]],
                                        [rhs3, d3[1], d3[2]],
                                    );
                                let a1 = sign
                                    * det3(
                                        [d1[0], rhs1, d1[2]],
                                        [d2[0], rhs2, d2[2]],
                                        [d3[0], rhs3, d3[2]],
                                    );
                                let a2 = sign
                                    * det3(
                                        [d1[0], d1[1], rhs1],
                                        [d2[0], d2[1], rhs2],
                                        [d3[0], d3[1], rhs3],
                                    );
                                let alpha = [a0, a1, a2];

                                // Check strict minimality on each polytope (scaled by den > 0)
                                let pairs = [(0usize, i1, j1), (1, i2, j2), (2, i3, j3)];
                                let mut ok = true;
                                for &(k, ia, ib) in &pairs {
                                    let min_val = dot3(alpha, vs[k][ia]) + den * lifts[k][ia];
                                    for (idx, &w) in vs[k].iter().enumerate() {
                                        if idx == ia || idx == ib {
                                            continue;
                                        }
                                        let val = dot3(alpha, w) + den * lifts[k][idx];
                                        if val < min_val {
                                            ok = false;
                                            break;
                                        } else if val == min_val {
                                            degenerate = true;
                                            break 'outer;
                                        }
                                    }
                                    if !ok {
                                        break;
                                    }
                                }
                                if ok {
                                    mv += den;
                                    cells += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        if !degenerate {
            return (mv, cells);
        }
    }
    panic!("Cayley lifting failed to find non-degenerate lift");
}

/// Exact 4D mixed volume via Minkowski inclusion-exclusion (exact for S_4 + 3 axis segments!).
pub fn mixed_volume_4d_minkowski(
    q1: &[[i128; 4]],
    q2: &[[i128; 4]],
    q3: &[[i128; 4]],
    q4: &[[i128; 4]],
) -> i128 {
    let (_, v1) = convex_hull_4d(q1);
    let (_, v2) = convex_hull_4d(q2);
    let (_, v3) = convex_hull_4d(q3);
    let (_, v4) = convex_hull_4d(q4);
    let qs = [&v1, &v2, &v3, &v4];
    let mut mv = 0i128;
    for mask in 1u32..16u32 {
        let mut sum: Option<Vec<[i128; 4]>> = None;
        let mut bits = 0u32;
        for (i, q) in qs.iter().enumerate() {
            if (mask >> i) & 1 == 1 {
                bits += 1;
                sum = Some(match sum {
                    None => (*q).clone(),
                    Some(prev) => minkowski_sum_4d(&prev, q),
                });
            }
        }
        let vol = convex_hull_4d(&sum.unwrap()).0;
        if (4 - bits).is_multiple_of(2) {
            mv += vol;
        } else {
            mv -= vol;
        }
    }
    assert_eq!(mv % 24, 0, "4D normalized volume inclusion-exclusion must be divisible by 4!");
    mv / 24
}

/// Exact 4D Cayley-trick mixed cells when q2, q3, q4 are 1D segments (2 vertices each).
pub fn mixed_volume_4d_cayley_segments(
    q1: &[[i128; 4]],
    seg2: [[i128; 4]; 2],
    seg3: [[i128; 4]; 2],
    seg4: [[i128; 4]; 2],
    lift_seed: u64,
) -> (i128, usize) {
    let (_, v1) = convex_hull_4d(q1);
    let d2 = sub4(seg2[1], seg2[0]);
    let d3 = sub4(seg3[1], seg3[0]);
    let d4 = sub4(seg4[1], seg4[0]);
    let mut rng = SplitMix64::new(lift_seed);
    let lifts1: Vec<i128> = (0..v1.len())
        .map(|_| i128::from(rng.gen_range(1_000_000) + 1))
        .collect();
    let rhs2 = i128::from(rng.gen_range(1000) + 1) - i128::from(rng.gen_range(1000) + 1);
    let rhs3 = i128::from(rng.gen_range(1000) + 1) - i128::from(rng.gen_range(1000) + 1);
    let rhs4 = i128::from(rng.gen_range(1000) + 1) - i128::from(rng.gen_range(1000) + 1);

    let mut mv = 0i128;
    let mut cells = 0usize;
    for i in 0..v1.len() {
        for j in (i + 1)..v1.len() {
            let d1 = sub4(v1[j], v1[i]);
            let det = det4([d1, d2, d3, d4]);
            if det == 0 {
                continue;
            }
            let rhs1 = lifts1[i] - lifts1[j];
            let den = det.abs();
            let sign = if det > 0 { 1i128 } else { -1i128 };
            let mut alpha = [0i128; 4];
            for col in 0..4 {
                let mut m = [d1, d2, d3, d4];
                m[0][col] = rhs1;
                m[1][col] = rhs2;
                m[2][col] = rhs3;
                m[3][col] = rhs4;
                alpha[col] = sign * det4(m);
            }
            let min_val = dot4(alpha, v1[i]) + den * lifts1[i];
            let mut ok = true;
            for (idx, &w) in v1.iter().enumerate() {
                if idx == i || idx == j {
                    continue;
                }
                if dot4(alpha, w) + den * lifts1[idx] <= min_val {
                    ok = false;
                    break;
                }
            }
            if ok {
                mv += den;
                cells += 1;
            }
        }
    }
    (mv, cells)
}

#[derive(Clone, Debug)]
pub struct MsolveRun {
    pub sat: bool,
    pub quotient_dim: i64,
    pub d_solv: usize,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub peak_cells: usize,
    pub f4_rounds: usize,
}

/// Run `msolve 0.11.0 -v 2 -t 1` on a prime-field polynomial system and parse exact F4 telemetry.
pub fn run_msolve_fp(var_names: &[&str], p: u64, polys: &[MPoly], tag: &str) -> MsolveRun {
    let mut content = String::new();
    content.push_str(&var_names.join(", "));
    content.push('\n');
    content.push_str(&p.to_string());
    content.push('\n');
    for (idx, poly) in polys.iter().enumerate() {
        content.push_str(&poly.to_msolve_string(var_names));
        if idx + 1 < polys.len() {
            content.push_str(",\n");
        } else {
            content.push('\n');
        }
    }

    let tmp_path = format!(
        "/tmp/msolve_bgg_trop_{}_{}.ms",
        std::process::id(),
        tag
    );
    fs::write(&tmp_path, &content).expect("write msolve input");
    let output = Command::new("msolve")
        .args(["-v", "2", "-t", "1", "-f", &tmp_path])
        .output()
        .expect("execute msolve 0.11.0");
    let _ = fs::remove_file(&tmp_path);
    assert!(
        output.status.success(),
        "msolve failed on {tag}: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);

    // Parse quotient dimension / SAT status from stdout
    let trimmed = stdout.trim();
    let (sat, quotient_dim) = if trimmed.starts_with("[-1]") {
        (false, 0i64)
    } else if trimmed.starts_with("[0,") {
        // Format: [0, [p, nvars, quot_dim, ...
        let parts: Vec<&str> = trimmed
            .trim_start_matches("[0,")
            .trim()
            .trim_start_matches('[')
            .split(',')
            .collect();
        let qdim = parts
            .get(2)
            .and_then(|s| s.trim().parse::<i64>().ok())
            .unwrap_or(-1);
        (qdim > 0, qdim)
    } else {
        (true, -1)
    };

    // Parse F4 round table from stderr: lines like "  6   2   2   15 x 62   15.81% ..."
    let mut d_solv = 0usize;
    let mut peak_rows = 0usize;
    let mut peak_cols = 0usize;
    let mut peak_cells = 0usize;
    let mut f4_rounds = 0usize;
    for line in stderr.lines() {
        let toks: Vec<&str> = line.split_whitespace().collect();
        if toks.len() >= 6 && toks[4] == "x" {
            if let (Ok(deg), Ok(r), Ok(c)) = (
                toks[0].parse::<usize>(),
                toks[3].parse::<usize>(),
                toks[5].parse::<usize>(),
            ) {
                f4_rounds += 1;
                if deg > d_solv {
                    d_solv = deg;
                }
                let cells = r * c;
                if cells > peak_cells {
                    peak_cells = cells;
                    peak_rows = r;
                    peak_cols = c;
                }
            }
        }
    }

    MsolveRun {
        sat,
        quotient_dim,
        d_solv,
        peak_rows,
        peak_cols,
        peak_cells,
        f4_rounds,
    }
}

fn poly_support_3d(poly: &MPoly) -> Vec<[i128; 3]> {
    poly.terms
        .keys()
        .map(|k| [i128::from(k[0]), i128::from(k[1]), i128::from(k[2])])
        .collect()
}

fn poly_support_4d(poly: &MPoly) -> Vec<[i128; 4]> {
    poly.terms
        .keys()
        .map(|k| {
            [
                i128::from(k[0]),
                i128::from(k[1]),
                i128::from(k[2]),
                i128::from(k[3]),
            ]
        })
        .collect()
}

/// Permute variables of an MPoly according to `perm[old_var] = new_var`.
fn permute_vars(poly: &MPoly, perm: &[usize]) -> MPoly {
    let mut out = MPoly::zero(poly.nvars, poly.p);
    for (k, &v) in &poly.terms {
        let mut nk = vec![0u8; poly.nvars];
        for (old_i, &new_i) in perm.iter().enumerate() {
            nk[new_i] = k[old_i];
        }
        out.add_term(nk, v);
    }
    out
}

#[derive(Clone, Debug)]
pub struct PolytopeGeom {
    pub name: String,
    pub j_class: String,
    pub dim: usize,
    pub support_size: usize,
    pub vertex_count: usize,
    pub total_degree: usize,
    pub normalized_vol: i128,
    pub dense_simplex_vol: i128,
    pub vol_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2CellRecord {
    pub p: u64,
    pub fb_size: usize,
    pub j_class: String,
    pub s3_raw_bezout: i128,
    pub s3_raw_mv_cayley: i128,
    pub s3_raw_mv_minkowski: i128,
    pub s3_raw_mixed_cells: usize,
    pub s3_raw_msolve_roots: i64,
    pub s3_raw_d_solv_x123: usize,
    pub s3_raw_peak_cells_x123: usize,
    pub s3_raw_d_solv_x312: usize,
    pub s3_raw_peak_cells_x312: usize,
    pub s3_sym_bezout: i128,
    pub s3_sym_mv_cayley: i128,
    pub s3_sym_mv_minkowski: i128,
    pub s3_sym_mixed_cells: usize,
    pub s3_sym_msolve_roots: i64,
    pub s3_sym_d_solv_e123: usize,
    pub s3_sym_peak_cells_e123: usize,
    pub s3_sym_d_solv_e321: usize,
    pub s3_sym_peak_cells_e321: usize,
    pub s4_raw_bezout: i128,
    pub s4_raw_mv_cayley: i128,
    pub s4_raw_mv_minkowski: i128,
    pub s4_raw_mixed_cells: usize,
    pub overdet_s4_parity_ok: bool,
    pub overdet_sym_parity_ok: bool,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub polytopes: Vec<PolytopeGeom>,
    pub toric_ctrl_bezout: i128,
    pub toric_ctrl_mv_cayley: i128,
    pub toric_ctrl_mv_minkowski: i128,
    pub toric_ctrl_mixed_cells: usize,
    pub toric_ctrl_msolve_roots: i64,
    pub toric_ctrl_collapse_factor: f64,
    pub total_cells: usize,
    pub cayley_minkowski_exact_matches: usize,
    pub msolve_parity_ok_count: usize,
    pub s3_raw_mv_bezout_ratio: f64,
    pub s4_raw_mv_bezout_ratio: f64,
    pub s3_sym_min_mv_bezout_ratio: f64,
    pub cells: Vec<Panel2CellRecord>,
}

pub fn run_panel2(seed: u64) -> Panel2Summary {
    let mut rng = SplitMix64::new(seed);
    let p_ref = 1009u64;
    let ref_curves = [
        ("generic", Curve::new(p_ref, 7, 11).unwrap()),
        ("j0", Curve::new(p_ref, 0, 11).unwrap()),
        ("j1728", Curve::new(p_ref, 7, 0).unwrap()),
    ];

    // 1. Exact Newton polytope geometry of NP(S_3) and NP(S_4) in raw & elementary-symmetric presentations
    let mut polytopes = Vec::new();
    for (j_class, curve) in ref_curves {
        let s3r = semaev_s3_raw(curve);
        let (v, verts) = convex_hull_3d(&poly_support_3d(&s3r));
        let d = s3r.total_degree() as i128;
        polytopes.push(PolytopeGeom {
            name: "NP(S3_raw)".to_string(),
            j_class: j_class.to_string(),
            dim: 3,
            support_size: s3r.terms.len(),
            vertex_count: verts.len(),
            total_degree: s3r.total_degree(),
            normalized_vol: v,
            dense_simplex_vol: d.pow(3),
            vol_ratio: (v as f64) / (d.pow(3) as f64),
        });

        let s3s = semaev_s3_sym(curve);
        let (v, verts) = convex_hull_3d(&poly_support_3d(&s3s));
        let d = s3s.total_degree() as i128;
        polytopes.push(PolytopeGeom {
            name: "NP(S3_sym)".to_string(),
            j_class: j_class.to_string(),
            dim: 3,
            support_size: s3s.terms.len(),
            vertex_count: verts.len(),
            total_degree: s3s.total_degree(),
            normalized_vol: v,
            dense_simplex_vol: d.pow(3),
            vol_ratio: (v as f64) / (d.pow(3) as f64),
        });

        let s4r = semaev_s4_raw(curve);
        let (v, verts) = convex_hull_4d(&poly_support_4d(&s4r));
        let d = s4r.total_degree() as i128;
        polytopes.push(PolytopeGeom {
            name: "NP(S4_raw)".to_string(),
            j_class: j_class.to_string(),
            dim: 4,
            support_size: s4r.terms.len(),
            vertex_count: verts.len(),
            total_degree: s4r.total_degree(),
            normalized_vol: v,
            dense_simplex_vol: d.pow(4),
            vol_ratio: (v as f64) / (d.pow(4) as f64),
        });

        let s4s = semaev_s4_sym(curve);
        let (v, verts) = convex_hull_4d(&poly_support_4d(&s4s));
        let d = s4s.total_degree() as i128;
        polytopes.push(PolytopeGeom {
            name: "NP(S4_sym)".to_string(),
            j_class: j_class.to_string(),
            dim: 4,
            support_size: s4s.terms.len(),
            vertex_count: verts.len(),
            total_degree: s4s.total_degree(),
            normalized_vol: v,
            dense_simplex_vol: d.pow(4),
            vol_ratio: (v as f64) / (d.pow(4) as f64),
        });
    }

    // 2. Positive control: sparse degree-8 toric system (dense Bezout 512, exact MV = 8 -> 64x collapse!)
    let mut toric_polys = Vec::new();
    let coeffs = [(13u64, 29u64), (17, 31), (19, 37)];
    for (i, &(c1, c2)) in coeffs.iter().enumerate() {
        let mut poly = MPoly::zero(3, p_ref);
        poly.add_term(vec![3, 3, 2], 1);
        let mut lin = vec![0u8; 3];
        lin[i] = 1;
        poly.add_term(lin, c1);
        poly.add_term(vec![0, 0, 0], c2);
        toric_polys.push(poly);
    }
    let tq1 = poly_support_3d(&toric_polys[0]);
    let tq2 = poly_support_3d(&toric_polys[1]);
    let tq3 = poly_support_3d(&toric_polys[2]);
    let (toric_mv_c, toric_cells) = mixed_volume_3d_cayley(&tq1, &tq2, &tq3, seed ^ 0x7071);
    let toric_mv_m = mixed_volume_3d_minkowski(&tq1, &tq2, &tq3);
    assert_eq!(toric_mv_c, toric_mv_m);
    let toric_ms = run_msolve_fp(&["x1", "x2", "x3"], p_ref, &toric_polys, "toric_ctrl");
    assert_eq!(toric_ms.quotient_dim as i128, toric_mv_c);
    let toric_bezout = 8i128.pow(3);

    // 3. Prime-field S_3 and S_4 BKK + msolve 0.11.0 audit across p in {307, 1009, 4099}, |B| in {4, 6, 8}, j in {j0, j1728, generic}
    let primes = [307u64, 1009, 4099];
    let fb_sizes = [4usize, 6, 8];
    let mut cells = Vec::new();
    let mut cayley_minkowski_exact_matches = 0usize;
    let mut msolve_parity_ok_count = 0usize;
    let mut s3_sym_min_ratio = f64::INFINITY;

    for &p in &primes {
        let curves_p = [
            ("j0", Curve::new(p, 0, 11).unwrap()),
            ("j1728", Curve::new(p, 7, 0).unwrap()),
            ("generic", Curve::new(p, 7, 11).unwrap()),
        ];
        for (j_class, curve) in curves_p {
            let s3_raw = semaev_s3_raw(curve);
            let s3_sym = semaev_s3_sym(curve);
            let s4_raw = semaev_s4_raw(curve);
            let s3_raw_sup = poly_support_3d(&s3_raw);
            let s3_sym_sup = poly_support_3d(&s3_sym);
            // Pre-extract convex hull vertices of NP(S_4_raw) once per curve (24/20/8 vertices vs 439 points!)
            let (_, s4_raw_verts) = convex_hull_4d(&poly_support_4d(&s4_raw));

            // Collect valid factor-base points on E(F_p)
            let mut valid_pts: Vec<(u64, Point)> = Vec::new();
            for x in 1..p {
                if let Some(pt) = curve.lift_x_canonical(x) {
                    valid_pts.push((x, pt));
                    if valid_pts.len() >= 12 {
                        break;
                    }
                }
            }

            for &fb_size in &fb_sizes {
                let fb_pts = &valid_pts[..fb_size];
                let fb_xs: Vec<u64> = fb_pts.iter().map(|&(x, _)| x).collect();
                let fb1 = fb_vanishing_poly(3, 0, &fb_xs, p);
                let fb2 = fb_vanishing_poly(3, 1, &fb_xs, p);
                let fb3 = fb_vanishing_poly(3, 2, &fb_xs, p);

                // A. Raw square S_3 system: {S_3(x1,x2,x3), f_B(x1), f_B(x2)}
                let b_i = fb_size as i128;
                let s3_raw_bezout = 4 * b_i * b_i;
                let q_fb1 = poly_support_3d(&fb1);
                let q_fb2 = poly_support_3d(&fb2);
                let (s3_mv_c, s3_mc) =
                    mixed_volume_3d_cayley(&s3_raw_sup, &q_fb1, &q_fb2, seed ^ (p * 31 + b_i as u64));
                let s3_mv_m = mixed_volume_3d_minkowski(&s3_raw_sup, &q_fb1, &q_fb2);

                let tag_base = format!("p{p}_{j_class}_b{fb_size}");
                let ms_x123 = run_msolve_fp(
                    &["x1", "x2", "x3"],
                    p,
                    &[s3_raw.clone(), fb1.clone(), fb2.clone()],
                    &format!("{tag_base}_x123"),
                );
                // Permuted variable order (x3, x1, x2)
                let perm = [1usize, 2, 0]; // old 0->1(x1), old 1->2(x2), old 2->0(x3)
                let ms_x312 = run_msolve_fp(
                    &["x3", "x1", "x2"],
                    p,
                    &[
                        permute_vars(&s3_raw, &perm),
                        permute_vars(&fb1, &perm),
                        permute_vars(&fb2, &perm),
                    ],
                    &format!("{tag_base}_x312"),
                );
                assert_eq!(ms_x123.quotient_dim, ms_x312.quotient_dim);
                assert_eq!(ms_x123.quotient_dim, (2 * b_i * b_i - b_i) as i64);

                // B. Elementary-symmetric square S_3 system: {S_3_sym(e1,e2,e3), c1(e), c2(e)}
                let (c0, c1, c2) = fb_symmetric_remainders_3(&fb_xs, p);
                let s3_sym_bezout =
                    (s3_sym.total_degree() * c1.total_degree() * c2.total_degree()) as i128;
                let qc1 = poly_support_3d(&c1);
                let qc2 = poly_support_3d(&c2);
                let (s3s_mv_c, s3s_mc) = mixed_volume_3d_cayley(
                    &s3_sym_sup,
                    &qc1,
                    &qc2,
                    seed ^ (p * 97 + b_i as u64 + 7),
                );
                let s3s_mv_m = mixed_volume_3d_minkowski(&s3_sym_sup, &qc1, &qc2);
                let sym_ratio = (s3s_mv_c as f64) / (s3_sym_bezout as f64);
                if sym_ratio < s3_sym_min_ratio {
                    s3_sym_min_ratio = sym_ratio;
                }

                let ms_e123 = run_msolve_fp(
                    &["e1", "e2", "e3"],
                    p,
                    &[s3_sym.clone(), c1.clone(), c2.clone()],
                    &format!("{tag_base}_e123"),
                );
                let perm_rev = [2usize, 1, 0];
                let ms_e321 = run_msolve_fp(
                    &["e3", "e2", "e1"],
                    p,
                    &[
                        permute_vars(&s3_sym, &perm_rev),
                        permute_vars(&c1, &perm_rev),
                        permute_vars(&c2, &perm_rev),
                    ],
                    &format!("{tag_base}_e321"),
                );
                assert_eq!(ms_e123.quotient_dim, ms_e321.quotient_dim);

                // C. Raw square S_4 system: {S_4(x1,x2,x3,x4), f_B(x1), f_B(x2), f_B(x3)}
                let s4_raw_bezout = 12 * b_i * b_i * b_i;
                let seg1 = [[0, 0, 0, 0], [b_i, 0, 0, 0]];
                let seg2 = [[0, 0, 0, 0], [0, b_i, 0, 0]];
                let seg3 = [[0, 0, 0, 0], [0, 0, b_i, 0]];
                let (s4_mv_c, s4_mc) = mixed_volume_4d_cayley_segments(
                    &s4_raw_verts,
                    seg1,
                    seg2,
                    seg3,
                    seed ^ (p * 131 + b_i as u64),
                );
                let s4_mv_m = mixed_volume_4d_minkowski(&s4_raw_verts, &seg1, &seg2, &seg3);

                if s3_mv_c == s3_mv_m && s3s_mv_c == s3s_mv_m && s4_mv_c == s4_mv_m {
                    cayley_minkowski_exact_matches += 1;
                }

                // D. Overdetermined target-decomposition parity check against exhaustive B^3 enumeration!
                // Pick a target x_R = x(P0 + P1 + P2) (planted SAT) on even cells and random x_R on odd cells.
                let plant_sat = (fb_size + p as usize).is_multiple_of(2);
                let x_target = if plant_sat {
                    let sum_pt = curve.add(curve.add(fb_pts[0].1, fb_pts[1].1), fb_pts[2].1);
                    match sum_pt {
                        Point::Affine(xr, _) => xr,
                        Point::Inf => 1 + rng.gen_range(p - 1),
                    }
                } else {
                    1 + rng.gen_range(p - 1)
                };
                let s4_spec = s4_raw.specialize_last(x_target);
                let mut exact_s4_roots = 0i64;
                for &x1 in &fb_xs {
                    for &x2 in &fb_xs {
                        for &x3 in &fb_xs {
                            if s4_spec.eval(&[x1, x2, x3]) == 0 {
                                exact_s4_roots += 1;
                            }
                        }
                    }
                }
                let ms_overdet_s4 = run_msolve_fp(
                    &["x1", "x2", "x3"],
                    p,
                    &[s4_spec, fb1.clone(), fb2.clone(), fb3.clone()],
                    &format!("{tag_base}_overdet_s4"),
                );
                let overdet_s4_parity_ok = ms_overdet_s4.quotient_dim == exact_s4_roots;

                // Overdetermined symmetric S_3 decomposition: {S_3_sym, c0, c1, c2}
                // Because f_B(t) is square-free, (t-x1)(t-x2)(t-x3) | f_B(t) iff x1, x2, x3 are
                // DISTINCT elements of B!
                let mut exact_sym_roots: BTreeSet<(u64, u64, u64)> = BTreeSet::new();
                for i1 in 0..fb_xs.len() {
                    for i2 in (i1 + 1)..fb_xs.len() {
                        for i3 in (i2 + 1)..fb_xs.len() {
                            let (x1, x2, x3) = (fb_xs[i1], fb_xs[i2], fb_xs[i3]);
                            let e1 = mod_add(mod_add(x1, x2, p), x3, p);
                            let e2 = mod_add(
                                mod_add(mod_mul(x1, x2, p), mod_mul(x1, x3, p), p),
                                mod_mul(x2, x3, p),
                                p,
                            );
                            let e3 = mod_mul(mod_mul(x1, x2, p), x3, p);
                            if s3_sym.eval(&[e1, e2, e3]) == 0 {
                                exact_sym_roots.insert((e1, e2, e3));
                            }
                        }
                    }
                }
                let ms_overdet_sym = run_msolve_fp(
                    &["e1", "e2", "e3"],
                    p,
                    &[s3_sym.clone(), c0, c1, c2],
                    &format!("{tag_base}_overdet_sym"),
                );
                let overdet_sym_parity_ok = (ms_overdet_sym.sat == !exact_sym_roots.is_empty())
                    && (ms_overdet_sym.quotient_dim >= exact_sym_roots.len() as i64);

                if overdet_s4_parity_ok && overdet_sym_parity_ok {
                    msolve_parity_ok_count += 1;
                }

                cells.push(Panel2CellRecord {
                    p,
                    fb_size,
                    j_class: j_class.to_string(),
                    s3_raw_bezout,
                    s3_raw_mv_cayley: s3_mv_c,
                    s3_raw_mv_minkowski: s3_mv_m,
                    s3_raw_mixed_cells: s3_mc,
                    s3_raw_msolve_roots: ms_x123.quotient_dim,
                    s3_raw_d_solv_x123: ms_x123.d_solv,
                    s3_raw_peak_cells_x123: ms_x123.peak_cells,
                    s3_raw_d_solv_x312: ms_x312.d_solv,
                    s3_raw_peak_cells_x312: ms_x312.peak_cells,
                    s3_sym_bezout,
                    s3_sym_mv_cayley: s3s_mv_c,
                    s3_sym_mv_minkowski: s3s_mv_m,
                    s3_sym_mixed_cells: s3s_mc,
                    s3_sym_msolve_roots: ms_e123.quotient_dim,
                    s3_sym_d_solv_e123: ms_e123.d_solv,
                    s3_sym_peak_cells_e123: ms_e123.peak_cells,
                    s3_sym_d_solv_e321: ms_e321.d_solv,
                    s3_sym_peak_cells_e321: ms_e321.peak_cells,
                    s4_raw_bezout,
                    s4_raw_mv_cayley: s4_mv_c,
                    s4_raw_mv_minkowski: s4_mv_m,
                    s4_raw_mixed_cells: s4_mc,
                    overdet_s4_parity_ok,
                    overdet_sym_parity_ok,
                });
            }
        }
    }

    let s3_ratio = (cells[0].s3_raw_mv_cayley as f64) / (cells[0].s3_raw_bezout as f64);
    let s4_ratio = (cells[0].s4_raw_mv_cayley as f64) / (cells[0].s4_raw_bezout as f64);

    Panel2Summary {
        polytopes,
        toric_ctrl_bezout: toric_bezout,
        toric_ctrl_mv_cayley: toric_mv_c,
        toric_ctrl_mv_minkowski: toric_mv_m,
        toric_ctrl_mixed_cells: toric_cells,
        toric_ctrl_msolve_roots: toric_ms.quotient_dim,
        toric_ctrl_collapse_factor: (toric_bezout as f64) / (toric_mv_c as f64),
        total_cells: cells.len(),
        cayley_minkowski_exact_matches,
        msolve_parity_ok_count,
        s3_raw_mv_bezout_ratio: s3_ratio,
        s4_raw_mv_bezout_ratio: s4_ratio,
        s3_sym_min_mv_bezout_ratio: s3_sym_min_ratio,
        cells,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_convex_hull_3d_4d_volumes() {
        // Unit 3-cube has normalized volume 3! = 6
        let mut cube3 = Vec::new();
        for x in 0..=1 {
            for y in 0..=1 {
                for z in 0..=1 {
                    cube3.push([x, y, z]);
                }
            }
        }
        let (v3, verts3) = convex_hull_3d(&cube3);
        assert_eq!(v3, 6);
        assert_eq!(verts3.len(), 8);

        // Unit 4-cube has normalized volume 4! = 24
        let mut cube4 = Vec::new();
        for a in 0..=1 {
            for b in 0..=1 {
                for c in 0..=1 {
                    for d in 0..=1 {
                        cube4.push([a, b, c, d]);
                    }
                }
            }
        }
        let (v4, verts4) = convex_hull_4d(&cube4);
        assert_eq!(v4, 24);
        assert_eq!(verts4.len(), 16);

        // Mixed volume of 3 unit cubes is 6
        let (mv_c, cells) = mixed_volume_3d_cayley(&cube3, &cube3, &cube3, 12345);
        let mv_m = mixed_volume_3d_minkowski(&cube3, &cube3, &cube3);
        assert_eq!(mv_c, 6);
        assert_eq!(mv_m, 6);
        assert_eq!(cells, 6);
    }
}
