#![forbid(unsafe_code)]

use std::collections::{BTreeSet, HashMap};

/// Exact 2D integer lattice point.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Pt2 {
    pub x: i64,
    pub y: i64,
}

impl Pt2 {
    pub const fn new(x: i64, y: i64) -> Self {
        Self { x, y }
    }

    pub const fn add(self, other: Self) -> Self {
        Self {
            x: self.x + other.x,
            y: self.y + other.y,
        }
    }

    pub const fn sub(self, other: Self) -> Self {
        Self {
            x: self.x - other.x,
            y: self.y - other.y,
        }
    }
}

/// Exact 2D cross product `(b - a) x (c - a)` in `i128`.
pub fn cross2(a: Pt2, b: Pt2, c: Pt2) -> i128 {
    let abx = i128::from(b.x) - i128::from(a.x);
    let aby = i128::from(b.y) - i128::from(a.y);
    let acx = i128::from(c.x) - i128::from(a.x);
    let acy = i128::from(c.y) - i128::from(a.y);
    abx * acy - aby * acx
}

/// Exact 2D convex hull (strict extreme vertices in CCW order) via Andrew's monotone chain.
pub fn convex_hull_2d(points: &[Pt2]) -> Vec<Pt2> {
    let mut pts: Vec<Pt2> = points.to_vec();
    pts.sort();
    pts.dedup();
    if pts.len() <= 2 {
        return pts;
    }
    let mut lower: Vec<Pt2> = Vec::with_capacity(pts.len());
    for &p in &pts {
        while lower.len() >= 2 && cross2(lower[lower.len() - 2], lower[lower.len() - 1], p) <= 0 {
            lower.pop();
        }
        lower.push(p);
    }
    let mut upper: Vec<Pt2> = Vec::with_capacity(pts.len());
    for &p in pts.iter().rev() {
        while upper.len() >= 2 && cross2(upper[upper.len() - 2], upper[upper.len() - 1], p) <= 0 {
            upper.pop();
        }
        upper.push(p);
    }
    lower.pop();
    upper.pop();
    lower.extend(upper);
    lower
}

/// Exact normalized 2D lattice area `2! * Area(P)` (always a non-negative integer).
pub fn normalized_area_2d(points: &[Pt2]) -> u128 {
    let hull = convex_hull_2d(points);
    if hull.len() < 3 {
        return 0;
    }
    let mut sum: i128 = 0;
    let m = hull.len();
    for i in 0..m {
        let a = hull[i];
        let b = hull[(i + 1) % m];
        sum += i128::from(a.x) * i128::from(b.y) - i128::from(a.y) * i128::from(b.x);
    }
    sum.unsigned_abs()
}

/// Exact Minkowski sum of two 2D polytopes (returned as strict extreme vertices).
pub fn minkowski_sum_2d(p: &[Pt2], q: &[Pt2]) -> Vec<Pt2> {
    let hp = convex_hull_2d(p);
    let hq = convex_hull_2d(q);
    if hp.is_empty() || hq.is_empty() {
        return Vec::new();
    }
    let mut sums = Vec::with_capacity(hp.len() * hq.len());
    for &a in &hp {
        for &b in &hq {
            sums.push(a.add(b));
        }
    }
    convex_hull_2d(&sums)
}

/// Exact 2D BKK Mixed Volume `MV_2(P, Q) = (A_2(P + Q) - A_2(P) - A_2(Q)) / 2`.
pub fn mixed_volume_2d(p: &[Pt2], q: &[Pt2]) -> u128 {
    let a_p = normalized_area_2d(p);
    let a_q = normalized_area_2d(q);
    let pq = minkowski_sum_2d(p, q);
    let a_pq = normalized_area_2d(&pq);
    let two_mv = a_pq
        .checked_sub(a_p + a_q)
        .expect("Minkowski area must be >= sum of individual areas");
    assert_eq!(two_mv % 2, 0, "2 * MV_2 must be even");
    two_mv / 2
}

/// Enumerate all integer lattice points inside the 2D convex hull of `points`.
pub fn lattice_points_in_hull_2d(points: &[Pt2]) -> Vec<Pt2> {
    let hull = convex_hull_2d(points);
    if hull.is_empty() {
        return Vec::new();
    }
    if hull.len() == 1 {
        return hull;
    }
    let min_x = hull.iter().map(|p| p.x).min().unwrap();
    let max_x = hull.iter().map(|p| p.x).max().unwrap();
    let min_y = hull.iter().map(|p| p.y).min().unwrap();
    let max_y = hull.iter().map(|p| p.y).max().unwrap();

    let mut out = Vec::new();
    if hull.len() == 2 {
        let a = hull[0];
        let b = hull[1];
        for x in min_x..=max_x {
            for y in min_y..=max_y {
                let p = Pt2::new(x, y);
                if cross2(a, b, p) == 0 {
                    out.push(p);
                }
            }
        }
        return out;
    }

    let m = hull.len();
    for x in min_x..=max_x {
        for y in min_y..=max_y {
            let p = Pt2::new(x, y);
            let mut inside = true;
            for i in 0..m {
                if cross2(hull[i], hull[(i + 1) % m], p) < 0 {
                    inside = false;
                    break;
                }
            }
            if inside {
                out.push(p);
            }
        }
    }
    out
}

/// Exact 3D integer lattice point.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Pt3 {
    pub x: i64,
    pub y: i64,
    pub z: i64,
}

impl Pt3 {
    pub const fn new(x: i64, y: i64, z: i64) -> Self {
        Self { x, y, z }
    }

    pub const fn add(self, other: Self) -> Self {
        Self {
            x: self.x + other.x,
            y: self.y + other.y,
            z: self.z + other.z,
        }
    }

    pub const fn sub(self, other: Self) -> Self {
        Self {
            x: self.x - other.x,
            y: self.y - other.y,
            z: self.z - other.z,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct Vec3 {
    x: i128,
    y: i128,
    z: i128,
}

impl Vec3 {
    fn from_diff(a: Pt3, b: Pt3) -> Self {
        Self {
            x: i128::from(b.x) - i128::from(a.x),
            y: i128::from(b.y) - i128::from(a.y),
            z: i128::from(b.z) - i128::from(a.z),
        }
    }

    fn cross(self, o: Self) -> Self {
        Self {
            x: self.y * o.z - self.z * o.y,
            y: self.z * o.x - self.x * o.z,
            z: self.x * o.y - self.y * o.x,
        }
    }

    fn dot(self, o: Self) -> i128 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }

    fn is_zero(self) -> bool {
        self.x == 0 && self.y == 0 && self.z == 0
    }

    fn primitive(self) -> Self {
        let g = gcd_u128(
            gcd_u128(self.x.unsigned_abs(), self.y.unsigned_abs()),
            self.z.unsigned_abs(),
        ) as i128;
        if g == 0 {
            self
        } else {
            Self {
                x: self.x / g,
                y: self.y / g,
                z: self.z / g,
            }
        }
    }
}

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Exact signed determinant `det(b - a, c - a, d - a)` (= `6 * signed_vol(tet)`).
pub fn orient3(a: Pt3, b: Pt3, c: Pt3, d: Pt3) -> i128 {
    let ab = Vec3::from_diff(a, b);
    let ac = Vec3::from_diff(a, c);
    let ad = Vec3::from_diff(a, d);
    ab.cross(ac).dot(ad)
}

#[derive(Clone, Copy, Debug)]
struct Face3 {
    v: [usize; 3],
    normal: Vec3,
}

impl Face3 {
    fn new(pts: &[Pt3], a: usize, b: usize, c: usize) -> Self {
        let ab = Vec3::from_diff(pts[a], pts[b]);
        let ac = Vec3::from_diff(pts[a], pts[c]);
        let normal = ab.cross(ac);
        debug_assert!(!normal.is_zero(), "degenerate face in 3D hull");
        Self {
            v: [a, b, c],
            normal,
        }
    }

    fn signed_dist(self, pts: &[Pt3], p: Pt3) -> i128 {
        self.normal.dot(Vec3::from_diff(pts[self.v[0]], p))
    }
}

/// Exact 3D lattice convex hull result: extreme vertices, normalized volume `3! Vol`, and supporting planes.
#[derive(Clone, Debug)]
pub struct Hull3D {
    pub extreme_vertices: Vec<Pt3>,
    pub normalized_volume: u128,
    /// Primitive outward half-space planes `(normal, rhs)` where `n . x <= rhs`.
    planes: Vec<(Vec3, i128)>,
}

impl Hull3D {
    pub fn contains(&self, p: Pt3) -> bool {
        let pv = Vec3 {
            x: i128::from(p.x),
            y: i128::from(p.y),
            z: i128::from(p.z),
        };
        for &(n, rhs) in &self.planes {
            if n.dot(pv) > rhs {
                return false;
            }
        }
        true
    }

    /// Enumerate all integer lattice points inside this full-dimensional 3D convex hull.
    pub fn lattice_points(&self) -> Vec<Pt3> {
        if self.extreme_vertices.is_empty() {
            return Vec::new();
        }
        let min_x = self.extreme_vertices.iter().map(|p| p.x).min().unwrap();
        let max_x = self.extreme_vertices.iter().map(|p| p.x).max().unwrap();
        let min_y = self.extreme_vertices.iter().map(|p| p.y).min().unwrap();
        let max_y = self.extreme_vertices.iter().map(|p| p.y).max().unwrap();
        let min_z = self.extreme_vertices.iter().map(|p| p.z).min().unwrap();
        let max_z = self.extreme_vertices.iter().map(|p| p.z).max().unwrap();

        let mut out = Vec::new();
        for x in min_x..=max_x {
            for y in min_y..=max_y {
                for z in min_z..=max_z {
                    let p = Pt3::new(x, y, z);
                    if self.contains(p) {
                        out.push(p);
                    }
                }
            }
        }
        out
    }
}

/// Exact zero-floating-point incremental beneath-beyond 3D convex hull.
pub fn convex_hull_3d(points: &[Pt3]) -> Hull3D {
    let mut pts: Vec<Pt3> = points.to_vec();
    pts.sort();
    pts.dedup();
    if pts.len() < 4 {
        return Hull3D {
            extreme_vertices: pts,
            normalized_volume: 0,
            planes: Vec::new(),
        };
    }

    // 1. Find 4 non-coplanar points for the initial tetrahedron.
    let i0 = 0usize;
    let i1 = 1usize;
    let mut i2 = None;
    for k in 2..pts.len() {
        let cross = Vec3::from_diff(pts[i0], pts[i1]).cross(Vec3::from_diff(pts[i0], pts[k]));
        if !cross.is_zero() {
            i2 = Some(k);
            break;
        }
    }
    let Some(i2) = i2 else {
        // Collinear points.
        return Hull3D {
            extreme_vertices: vec![pts[0], *pts.last().unwrap()],
            normalized_volume: 0,
            planes: Vec::new(),
        };
    };

    let mut i3 = None;
    for k in 2..pts.len() {
        if k == i2 {
            continue;
        }
        if orient3(pts[i0], pts[i1], pts[i2], pts[k]) != 0 {
            i3 = Some(k);
            break;
        }
    }
    let Some(i3) = i3 else {
        // All points are coplanar (zero 3D volume).
        // Project onto a coordinate plane where normal is nonzero to get exact extreme vertices.
        let n = Vec3::from_diff(pts[i0], pts[i1]).cross(Vec3::from_diff(pts[i0], pts[i2]));
        let proj: Vec<Pt2> = if n.z != 0 {
            pts.iter().map(|p| Pt2::new(p.x, p.y)).collect()
        } else if n.y != 0 {
            pts.iter().map(|p| Pt2::new(p.x, p.z)).collect()
        } else {
            pts.iter().map(|p| Pt2::new(p.y, p.z)).collect()
        };
        let h2: BTreeSet<Pt2> = convex_hull_2d(&proj).into_iter().collect();
        let ext: Vec<Pt3> = pts
            .iter()
            .zip(proj.iter())
            .filter(|(_, q)| h2.contains(q))
            .map(|(&p, _)| p)
            .collect();
        return Hull3D {
            extreme_vertices: ext,
            normalized_volume: 0,
            planes: Vec::new(),
        };
    };

    // Orient initial tetrahedron so all 4 faces have outward normals (i.e., inward point has signed_dist < 0).
    let (a, b, c, d) = if orient3(pts[i0], pts[i1], pts[i2], pts[i3]) < 0 {
        (i0, i1, i2, i3)
    } else {
        (i0, i2, i1, i3)
    };
    let mut faces: Vec<Face3> = vec![
        Face3::new(&pts, a, b, c),
        Face3::new(&pts, a, d, b),
        Face3::new(&pts, b, d, c),
        Face3::new(&pts, c, d, a),
    ];

    // 2. Beneath-beyond incremental insertion with strict visibility (`signed_dist > 0`).
    for idx in 0..pts.len() {
        if idx == a || idx == b || idx == c || idx == d {
            continue;
        }
        let p = pts[idx];
        let mut visible = vec![false; faces.len()];
        let mut any_vis = false;
        for (fi, f) in faces.iter().enumerate() {
            if f.signed_dist(&pts, p) > 0 {
                visible[fi] = true;
                any_vis = true;
            }
        }
        if !any_vis {
            continue;
        }

        // Horizon edges: directed edge `(u, v)` of a visible face whose reverse `(v, u)`
        // belongs to a retained (non-visible) face.
        let mut retained_edges: BTreeSet<(usize, usize)> = BTreeSet::new();
        for (fi, f) in faces.iter().enumerate() {
            if !visible[fi] {
                retained_edges.insert((f.v[0], f.v[1]));
                retained_edges.insert((f.v[1], f.v[2]));
                retained_edges.insert((f.v[2], f.v[0]));
            }
        }

        let mut horizon: Vec<(usize, usize)> = Vec::new();
        for (fi, f) in faces.iter().enumerate() {
            if visible[fi] {
                let edges = [(f.v[0], f.v[1]), (f.v[1], f.v[2]), (f.v[2], f.v[0])];
                for &(u, v) in &edges {
                    if retained_edges.contains(&(v, u)) {
                        horizon.push((u, v));
                    }
                }
            }
        }

        let mut next_faces: Vec<Face3> = Vec::with_capacity(faces.len() + horizon.len());
        for (fi, f) in faces.into_iter().enumerate() {
            if !visible[fi] {
                next_faces.push(f);
            }
        }
        for (u, v) in horizon {
            next_faces.push(Face3::new(&pts, u, v, idx));
        }
        faces = next_faces;
    }

    // 3. Compute exact normalized lattice volume `3! Vol = sum det(a - ref, b - ref, c - ref)`.
    let origin = pts[a];
    let mut vol6: i128 = 0;
    let mut plane_set: BTreeSet<(Vec3, i128)> = BTreeSet::new();
    let mut incident_normals: HashMap<usize, BTreeSet<Vec3>> = HashMap::new();

    for f in &faces {
        let va = Vec3::from_diff(origin, pts[f.v[0]]);
        let vb = Vec3::from_diff(origin, pts[f.v[1]]);
        let vc = Vec3::from_diff(origin, pts[f.v[2]]);
        vol6 += va.cross(vb).dot(vc);

        let pn = f.normal.primitive();
        let p0 = pts[f.v[0]];
        let rhs = pn.dot(Vec3 {
            x: i128::from(p0.x),
            y: i128::from(p0.y),
            z: i128::from(p0.z),
        });
        plane_set.insert((pn, rhs));
        for &vi in &f.v {
            incident_normals.entry(vi).or_default().insert(pn);
        }
    }

    // 4. Filter strict extreme vertices: a vertex is extreme iff its incident facet normals span rank 3.
    let mut extreme_vertices = Vec::new();
    for (vi, normals) in incident_normals {
        if has_rank_3(&normals) {
            extreme_vertices.push(pts[vi]);
        }
    }
    extreme_vertices.sort();

    Hull3D {
        extreme_vertices,
        normalized_volume: vol6.unsigned_abs(),
        planes: plane_set.into_iter().collect(),
    }
}

fn has_rank_3(normals: &BTreeSet<Vec3>) -> bool {
    let ns: Vec<Vec3> = normals.iter().copied().collect();
    let m = ns.len();
    if m < 3 {
        return false;
    }
    for i in 0..m {
        for j in (i + 1)..m {
            let c = ns[i].cross(ns[j]);
            if c.is_zero() {
                continue;
            }
            for &nk in &ns[(j + 1)..m] {
                if c.dot(nk) != 0 {
                    return true;
                }
            }
        }
    }
    false
}

/// Exact normalized 3D lattice volume `3! * Vol(P)` (always an integer).
pub fn normalized_volume_3d(points: &[Pt3]) -> u128 {
    convex_hull_3d(points).normalized_volume
}

/// Exact Minkowski sum of two 3D polytopes (returned as extreme vertices).
pub fn minkowski_sum_3d(p: &[Pt3], q: &[Pt3]) -> Vec<Pt3> {
    let hp = convex_hull_3d(p).extreme_vertices;
    let hq = convex_hull_3d(q).extreme_vertices;
    if hp.is_empty() || hq.is_empty() {
        return Vec::new();
    }
    let mut sums = Vec::with_capacity(hp.len() * hq.len());
    for &a in &hp {
        for &b in &hq {
            sums.push(a.add(b));
        }
    }
    convex_hull_3d(&sums).extreme_vertices
}

/// Exact 3D BKK Mixed Volume `MV_3(P1, P2, P3)` via inclusion-exclusion on `V_3 = 6 Vol_3`.
pub fn mixed_volume_3d(p1: &[Pt3], p2: &[Pt3], p3: &[Pt3]) -> u128 {
    let h1 = convex_hull_3d(p1);
    let h2 = convex_hull_3d(p2);
    let h3 = convex_hull_3d(p3);
    let v1 = i128::try_from(h1.normalized_volume).unwrap();
    let v2 = i128::try_from(h2.normalized_volume).unwrap();
    let v3 = i128::try_from(h3.normalized_volume).unwrap();

    let p12 = minkowski_sum_3d(&h1.extreme_vertices, &h2.extreme_vertices);
    let p13 = minkowski_sum_3d(&h1.extreme_vertices, &h3.extreme_vertices);
    let p23 = minkowski_sum_3d(&h2.extreme_vertices, &h3.extreme_vertices);
    let p123 = minkowski_sum_3d(&p12, &h3.extreme_vertices);

    let v12 = i128::try_from(normalized_volume_3d(&p12)).unwrap();
    let v13 = i128::try_from(normalized_volume_3d(&p13)).unwrap();
    let v23 = i128::try_from(normalized_volume_3d(&p23)).unwrap();
    let v123 = i128::try_from(normalized_volume_3d(&p123)).unwrap();

    let six_mv = v123 - v12 - v13 - v23 + v1 + v2 + v3;
    assert!(six_mv >= 0, "6 * MV_3 must be non-negative, got {six_mv}");
    assert_eq!(six_mv % 6, 0, "6 * MV_3 must be divisible by 6");
    (six_mv / 6) as u128
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_2d_box_and_simplex_mv() {
        let box11 = vec![
            Pt2::new(0, 0),
            Pt2::new(1, 0),
            Pt2::new(0, 1),
            Pt2::new(1, 1),
        ];
        assert_eq!(normalized_area_2d(&box11), 2);
        assert_eq!(mixed_volume_2d(&box11, &box11), 2);

        let box22 = vec![
            Pt2::new(0, 0),
            Pt2::new(2, 0),
            Pt2::new(0, 2),
            Pt2::new(2, 2),
        ];
        assert_eq!(normalized_area_2d(&box22), 8);
        let seg_b = vec![Pt2::new(0, 0), Pt2::new(16, 0)];
        assert_eq!(mixed_volume_2d(&box22, &seg_b), 32);

        let tri4 = vec![Pt2::new(0, 0), Pt2::new(4, 0), Pt2::new(0, 4)];
        assert_eq!(normalized_area_2d(&tri4), 16);
        assert_eq!(mixed_volume_2d(&tri4, &tri4), 16);
    }

    #[test]
    fn test_3d_cube_simplex_and_s3_polytope() {
        let cube1 = vec![
            Pt3::new(0, 0, 0),
            Pt3::new(1, 0, 0),
            Pt3::new(0, 1, 0),
            Pt3::new(0, 0, 1),
            Pt3::new(1, 1, 0),
            Pt3::new(1, 0, 1),
            Pt3::new(0, 1, 1),
            Pt3::new(1, 1, 1),
        ];
        let hc = convex_hull_3d(&cube1);
        assert_eq!(hc.extreme_vertices.len(), 8);
        assert_eq!(hc.normalized_volume, 6);
        assert_eq!(mixed_volume_3d(&cube1, &cube1, &cube1), 6);

        let simp4 = vec![
            Pt3::new(0, 0, 0),
            Pt3::new(4, 0, 0),
            Pt3::new(0, 4, 0),
            Pt3::new(0, 0, 4),
        ];
        assert_eq!(normalized_volume_3d(&simp4), 64);
        assert_eq!(mixed_volume_3d(&simp4, &simp4, &simp4), 64);

        // Exact Newt(S_3) generic (13 monomials, 7 extreme vertices, V_3 = 28)
        let s3_gen = vec![
            Pt3::new(2, 2, 0),
            Pt3::new(2, 0, 2),
            Pt3::new(0, 2, 2),
            Pt3::new(2, 1, 1),
            Pt3::new(1, 2, 1),
            Pt3::new(1, 1, 2),
            Pt3::new(1, 1, 0),
            Pt3::new(1, 0, 1),
            Pt3::new(0, 1, 1),
            Pt3::new(1, 0, 0),
            Pt3::new(0, 1, 0),
            Pt3::new(0, 0, 1),
            Pt3::new(0, 0, 0),
        ];
        let h_gen = convex_hull_3d(&s3_gen);
        assert_eq!(h_gen.extreme_vertices.len(), 7);
        assert_eq!(h_gen.normalized_volume, 28);

        // j = 0 (A = 0): 9 monomials, 6 extreme vertices, V_3 = 27
        let s3_j0 = vec![
            Pt3::new(2, 2, 0),
            Pt3::new(2, 0, 2),
            Pt3::new(0, 2, 2),
            Pt3::new(2, 1, 1),
            Pt3::new(1, 2, 1),
            Pt3::new(1, 1, 2),
            Pt3::new(1, 0, 0),
            Pt3::new(0, 1, 0),
            Pt3::new(0, 0, 1),
        ];
        let h_j0 = convex_hull_3d(&s3_j0);
        assert_eq!(h_j0.extreme_vertices.len(), 6);
        assert_eq!(h_j0.normalized_volume, 27);

        // j = 1728 (B = 0): 10 monomials, 4 extreme vertices, V_3 = 16
        let s3_j1728 = vec![
            Pt3::new(2, 2, 0),
            Pt3::new(2, 0, 2),
            Pt3::new(0, 2, 2),
            Pt3::new(2, 1, 1),
            Pt3::new(1, 2, 1),
            Pt3::new(1, 1, 2),
            Pt3::new(1, 1, 0),
            Pt3::new(1, 0, 1),
            Pt3::new(0, 1, 1),
            Pt3::new(0, 0, 0),
        ];
        let h_j1728 = convex_hull_3d(&s3_j1728);
        assert_eq!(h_j1728.extreme_vertices.len(), 4);
        assert_eq!(h_j1728.normalized_volume, 16);

        // Factor-base segments [0, B] e_1 and [0, B] e_2 -> MV_3 = 2 B^2 for ALL three!
        let seg1 = vec![Pt3::new(0, 0, 0), Pt3::new(12, 0, 0)];
        let seg2 = vec![Pt3::new(0, 0, 0), Pt3::new(0, 12, 0)];
        assert_eq!(mixed_volume_3d(&s3_gen, &seg1, &seg2), 2 * 12 * 12);
        assert_eq!(mixed_volume_3d(&s3_j0, &seg1, &seg2), 2 * 12 * 12);
        assert_eq!(mixed_volume_3d(&s3_j1728, &seg1, &seg2), 2 * 12 * 12);

        // Sparse corner (2,1,1) -> V_3 = 4 vs Bezout 64 (16x compression!)
        let sp211 = vec![
            Pt3::new(0, 0, 0),
            Pt3::new(1, 0, 0),
            Pt3::new(0, 1, 0),
            Pt3::new(0, 0, 1),
            Pt3::new(2, 1, 1),
        ];
        assert_eq!(normalized_volume_3d(&sp211), 4);
        assert_eq!(mixed_volume_3d(&sp211, &sp211, &sp211), 4);
    }
}
