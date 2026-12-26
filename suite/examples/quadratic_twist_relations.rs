//! Exhaustive quadratic-twist relation projection experiment.
//!
//! Public toy curve: E/F_103: y^2 = x^3 + 2x + 11, order 97.
//! This standalone example deliberately uses only the Rust standard library so
//! its arithmetic and relation accounting can be replayed without the suite.

use std::collections::{BTreeMap, BTreeSet};

const P: i64 = 103;
const A: i64 = 2;
const B: i64 = 11;
const ORDER: i64 = 97;
const TWIST_ORDER: i64 = 111;
const DELTA: i64 = 3;

fn norm(mut x: i64) -> i64 {
    x %= P;
    if x < 0 {
        x += P;
    }
    x
}

fn powmod(mut x: i64, mut e: i64) -> i64 {
    let mut out = 1i64;
    x = norm(x);
    while e > 0 {
        if e & 1 == 1 {
            out = out * x % P;
        }
        x = x * x % P;
        e >>= 1;
    }
    out
}

fn inv(x: i64) -> i64 {
    assert_ne!(norm(x), 0);
    powmod(x, P - 2)
}

fn rhs(x: i64) -> i64 {
    norm(x * x * x + A * x + B)
}
fn sqrt_fp(x: i64) -> i64 {
    let y = powmod(x, (P + 1) / 4);
    assert_eq!(y * y % P, norm(x));
    y
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct F2(i64, i64);

impl F2 {
    fn add(self, rhs: Self) -> Self {
        Self(norm(self.0 + rhs.0), norm(self.1 + rhs.1))
    }
    fn neg(self) -> Self {
        Self(norm(-self.0), norm(-self.1))
    }
    fn sub(self, rhs: Self) -> Self {
        self.add(rhs.neg())
    }
    fn mul(self, rhs: Self) -> Self {
        Self(
            norm(self.0 * rhs.0 + DELTA * self.1 * rhs.1),
            norm(self.0 * rhs.1 + self.1 * rhs.0),
        )
    }
    fn inv(self) -> Self {
        let den = inv(self.0 * self.0 - DELTA * self.1 * self.1);
        Self(self.0 * den % P, norm(-self.1 * den))
    }
    fn frobenius(self) -> Self {
        Self(self.0, norm(-self.1))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum Point {
    Infinity,
    Affine(F2, F2),
}
use Point::{Affine, Infinity};

fn neg(p: Point) -> Point {
    match p {
        Infinity => Infinity,
        Affine(x, y) => Affine(x, y.neg()),
    }
}

fn add(p: Point, q: Point) -> Point {
    match (p, q) {
        (Infinity, r) | (r, Infinity) => r,
        (Affine(x1, y1), Affine(x2, y2)) => {
            if x1 == x2 && y1.add(y2) == F2::default() {
                return Infinity;
            }
            let slope = if x1 == x2 && y1 == y2 {
                assert_ne!(y1, F2::default());
                F2(3, 0)
                    .mul(x1.mul(x1))
                    .add(F2(A, 0))
                    .mul(F2(2, 0).mul(y1).inv())
            } else {
                y2.sub(y1).mul(x2.sub(x1).inv())
            };
            let x3 = slope.mul(slope).sub(x1).sub(x2);
            let y3 = slope.mul(x1.sub(x3)).sub(y1);
            Affine(x3, y3)
        }
    }
}

fn sum(points: impl IntoIterator<Item = Point>) -> Point {
    points.into_iter().fold(Infinity, add)
}

fn frobenius(p: Point) -> Point {
    match p {
        Infinity => Infinity,
        Affine(x, y) => Affine(x.frobenius(), y.frobenius()),
    }
}

fn embed(p: (i64, i64)) -> Point {
    Affine(F2(p.0, 0), F2(p.1, 0))
}
fn target_id(p: Point) -> (i64, i64) {
    match p {
        Affine(x, y) => {
            assert_eq!(x.1, 0);
            assert_eq!(y.1, 0);
            (x.0, y.0)
        }
        Infinity => panic!("infinity has no affine target id"),
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Ordinary,
    Twist,
}

#[derive(Clone, Copy, Debug)]
struct BasePoint {
    kind: Kind,
    point: Point,
}

fn base_point(x: i64) -> BasePoint {
    let f = rhs(x);
    assert_ne!(f, 0, "the frozen boxes exclude two-torsion x-positions");
    if powmod(f, (P - 1) / 2) == 1 {
        let point = embed((x, sqrt_fp(f)));
        assert_eq!(frobenius(point), point);
        BasePoint {
            kind: Kind::Ordinary,
            point,
        }
    } else {
        let point = Affine(F2(x, 0), F2(0, sqrt_fp(f * inv(DELTA))));
        assert_eq!(frobenius(point), neg(point));
        BasePoint {
            kind: Kind::Twist,
            point,
        }
    }
}

fn ordinary_targets() -> Vec<(Point, Point)> {
    let mut by_x = BTreeMap::<i64, Vec<(i64, i64)>>::new();
    let mut count = 1usize;
    for x in 0..P {
        let f = rhs(x);
        if f == 0 {
            by_x.entry(x).or_default().push((x, 0));
            count += 1;
        } else if powmod(f, (P - 1) / 2) == 1 {
            let y = sqrt_fp(f);
            by_x.entry(x).or_default().push((x, y));
            by_x.entry(x).or_default().push((x, P - y));
            count += 2;
        }
    }
    assert_eq!(count as i64, ORDER);
    assert_eq!(2 * P + 2 - ORDER, TWIST_ORDER);
    by_x.into_values()
        .map(|mut v| {
            v.sort();
            assert_eq!(v.len(), 2);
            (embed(v[0]), embed(v[1]))
        })
        .collect()
}

fn trim(v: &mut Vec<i64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}
fn poly_add(a: &[i64], b: &[i64]) -> Vec<i64> {
    let mut out = vec![0; a.len().max(b.len())];
    for (i, x) in a.iter().enumerate() {
        out[i] = norm(out[i] + x);
    }
    for (i, x) in b.iter().enumerate() {
        out[i] = norm(out[i] + x);
    }
    trim(&mut out);
    out
}
fn poly_mul(a: &[i64], b: &[i64]) -> Vec<i64> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] = norm(out[i + j] + x * y);
        }
    }
    trim(&mut out);
    out
}

/// Semaev S3(u,v,z), coefficients ascending in z.
fn s3(u: i64, v: i64) -> Vec<i64> {
    vec![
        norm((u * v - A) * (u * v - A) - 4 * B * (u + v)),
        norm(-2 * ((u * v + A) * (u + v) + 2 * B)),
        norm((u - v) * (u - v)),
    ]
}

/// S3(x3,X,z), coefficients in z, each itself a polynomial in X.
fn s3_with_symbolic_second(x3: i64) -> [Vec<i64>; 3] {
    [
        vec![
            norm(A * A - 4 * B * x3),
            norm(-2 * A * x3 - 4 * B),
            norm(x3 * x3),
        ],
        vec![
            norm(-2 * (2 * B + A * x3)),
            norm(-2 * (x3 * x3 + A)),
            norm(-2 * x3),
        ],
        vec![norm(x3 * x3), norm(-2 * x3), 1],
    ]
}

fn permutation_sign(p: &[usize]) -> i64 {
    let mut inversions = 0;
    for i in 0..p.len() {
        for j in i + 1..p.len() {
            if p[i] > p[j] {
                inversions += 1;
            }
        }
    }
    if inversions % 2 == 0 {
        1
    } else {
        -1
    }
}

fn det4_poly(m: &[[Vec<i64>; 4]; 4]) -> Vec<i64> {
    let mut out = vec![];
    let mut perm = [0usize, 1, 2, 3];
    loop {
        let mut term = vec![permutation_sign(&perm)];
        for row in 0..4 {
            term = poly_mul(&term, &m[row][perm[row]]);
        }
        out = poly_add(&out, &term);
        let mut i = 2;
        let mut found = false;
        loop {
            if perm[i] < perm[i + 1] {
                found = true;
                break;
            }
            if i == 0 {
                break;
            }
            i -= 1;
        }
        if !found {
            break;
        }
        let mut j = 3;
        while perm[j] < perm[i] {
            j -= 1;
        }
        perm.swap(i, j);
        perm[i + 1..].reverse();
    }
    trim(&mut out);
    out
}

/// S4(x1,x2,x3,X) = Res_z(S3(x1,x2,z), S3(x3,X,z)).
fn s4(x1: i64, x2: i64, x3: i64) -> Vec<i64> {
    let f = s3(x1, x2);
    let g = s3_with_symbolic_second(x3);
    let c = |x: i64| vec![norm(x)];
    let m = [
        [c(f[2]), c(f[1]), c(f[0]), vec![]],
        [vec![], c(f[2]), c(f[1]), c(f[0])],
        [g[2].clone(), g[1].clone(), g[0].clone(), vec![]],
        [vec![], g[2].clone(), g[1].clone(), g[0].clone()],
    ];
    let mut out = det4_poly(&m);
    // Preserve the formal degree four even when specialization kills its leading coefficient.
    out.resize(5, 0);
    out
}

fn det_mod(mut m: Vec<Vec<i64>>) -> i64 {
    let n = m.len();
    if n == 0 {
        return 1;
    }
    let mut out = 1i64;
    for col in 0..n {
        let pivot = (col..n).find(|r| norm(m[*r][col]) != 0);
        let Some(pivot) = pivot else {
            return 0;
        };
        if pivot != col {
            m.swap(pivot, col);
            out = norm(-out);
        }
        let pivot_value = m[col][col];
        out = out * pivot_value % P;
        let inverse = inv(pivot_value);
        for r in col + 1..n {
            let factor = m[r][col] * inverse % P;
            for c in col + 1..n {
                m[r][c] = norm(m[r][c] - factor * m[col][c]);
            }
        }
    }
    norm(out)
}

/// Formal-degree field resultant through the Sylvester determinant.
/// Input lengths, including zero leading coefficients, define the formal degrees.
fn resultant(a: &[i64], b: &[i64]) -> i64 {
    if a.is_empty() || b.is_empty() {
        return 0;
    }
    let da = a.len() - 1;
    let db = b.len() - 1;
    let n = da + db;
    if n == 0 {
        return 1;
    }
    let mut m = vec![vec![0; n]; n];
    for i in 0..db {
        for (j, x) in a.iter().rev().enumerate() {
            m[i][i + j] = *x;
        }
    }
    for i in 0..da {
        for (j, x) in b.iter().rev().enumerate() {
            m[db + i][i + j] = *x;
        }
    }
    det_mod(m)
}

fn s5(cached_s4: &BTreeMap<(i64, i64, i64), Vec<i64>>, xs: [i64; 4], xr: i64) -> i64 {
    let a = &cached_s4[&(xs[0], xs[1], xs[2])];
    let b = s3(xs[3], xr);
    resultant(a, &b)
}

type Row = Vec<i64>;
type Target = (i64, i64);
type TargetRow = (Target, Row);

#[derive(Default)]
struct Search {
    evals: i64,
    roots: i64,
    decompositions: i64,
    rows: BTreeSet<Row>,
    target_rows: BTreeSet<TargetRow>,
    covered: BTreeSet<Target>,
}

impl Search {
    fn record(&mut self, target: Point, row: Row) {
        let id = target_id(target);
        self.decompositions += 1;
        self.rows.insert(row.clone());
        self.target_rows.insert((id, row));
        self.covered.insert(id);
    }
}

#[derive(Default)]
struct BoxResult {
    box_size: i64,
    ordinary_x: Vec<i64>,
    types: String,
    ordinary: Search,
    mixed: Search,
    direct: Search,
    s5_roots: i64,
    ordinary_roots: i64,
    mixed_roots: i64,
    unusable_roots: i64,
    mixed_repeat_twist: i64,
    mixed_nonrepeat_twist: i64,
    arity: BTreeMap<(usize, usize), i64>,
    union_target_rows: i64,
    union_rank: i64,
    union_coverage: i64,
    union_failed: i64,
    union_rows_equal: bool,
    mixed_rows_equal_direct: bool,
}

fn rank_mod(rows: &BTreeSet<Row>, modulus: i64, columns: usize) -> i64 {
    let mut m: Vec<Vec<i64>> = rows
        .iter()
        .map(|r| (0..columns).map(|j| r[j].rem_euclid(modulus)).collect())
        .collect();
    let mut rank = 0usize;
    for col in 0..columns {
        let pivot = (rank..m.len()).find(|r| m[*r][col] != 0);
        let Some(pivot) = pivot else {
            continue;
        };
        m.swap(rank, pivot);
        let inverse = powmod(m[rank][col], modulus - 2);
        for c in 0..columns {
            m[rank][c] = m[rank][c] * inverse % modulus;
        }
        for r in 0..m.len() {
            if r == rank || m[r][col] == 0 {
                continue;
            }
            let factor = m[r][col];
            for c in 0..columns {
                m[r][c] = (m[r][c] - factor * m[rank][c]).rem_euclid(modulus);
            }
        }
        rank += 1;
        if rank == m.len() {
            break;
        }
    }
    rank as i64
}

fn projected_row(
    xs: [i64; 4],
    signs: [i64; 4],
    base: &BTreeMap<i64, BasePoint>,
    ordinary_x: &[i64],
) -> (Row, usize, usize, bool) {
    let mut row = vec![0; ordinary_x.len()];
    let mut k = 0;
    let mut r = 0;
    let mut twist_x = vec![];
    for (x, sign) in xs.into_iter().zip(signs) {
        match base[&x].kind {
            Kind::Ordinary => {
                let index = ordinary_x.iter().position(|z| *z == x).unwrap();
                row[index] += sign;
                k += 1;
            }
            Kind::Twist => {
                r += 1;
                twist_x.push(x);
            }
        }
    }
    let distinct = twist_x.iter().collect::<BTreeSet<_>>().len();
    (row, k, r, distinct != twist_x.len())
}

fn direct_search(
    box_size: i64,
    targets: &[(Point, Point)],
    base: &BTreeMap<i64, BasePoint>,
    ordinary_x: &[i64],
) -> Search {
    let mut out = Search::default();
    let include_one_summand = box_size == 12;
    for (r, rneg) in targets {
        let xr = target_id(*r).0;
        if include_one_summand {
            for u in ordinary_x {
                out.evals += 1;
                if *u != xr {
                    continue;
                }
                out.roots += 1;
                for target in [*r, *rneg] {
                    let bp = base[u].point;
                    if target != bp && target != neg(bp) {
                        continue;
                    }
                    let mut row = vec![0; ordinary_x.len()];
                    let index = ordinary_x.iter().position(|z| z == u).unwrap();
                    row[index] = if target == bp { 1 } else { -1 };
                    out.record(target, row);
                }
            }
        }
        for u in ordinary_x {
            for v in ordinary_x {
                out.evals += 1;
                if s3(*u, *v).iter().rev().fold(0, |acc, c| norm(acc * xr + c)) != 0 {
                    continue;
                }
                out.roots += 1;
                for mask in 0..4 {
                    let signs = [
                        if mask & 1 == 0 { -1 } else { 1 },
                        if mask & 2 == 0 { -1 } else { 1 },
                    ];
                    let s = sum([base[u].point, base[v].point]
                        .into_iter()
                        .enumerate()
                        .map(|(i, p)| if signs[i] == 1 { p } else { neg(p) }));
                    for target in [*r, *rneg] {
                        if s != target && s != neg(target) {
                            continue;
                        }
                        let normalized = if s == target {
                            signs
                        } else {
                            [-signs[0], -signs[1]]
                        };
                        let mut row = vec![0; ordinary_x.len()];
                        for (x, sign) in [*u, *v].into_iter().zip(normalized) {
                            let index = ordinary_x.iter().position(|z| *z == x).unwrap();
                            row[index] += sign;
                        }
                        out.record(target, row);
                    }
                }
            }
        }
    }
    out
}

fn run_box(box_size: i64) -> BoxResult {
    assert!(box_size == 8 || box_size == 12);
    let targets = ordinary_targets();
    assert_eq!(targets.len(), 48);
    let xs: Vec<i64> = (0..box_size).collect();
    let base: BTreeMap<i64, BasePoint> = xs.iter().map(|x| (*x, base_point(*x))).collect();
    let ordinary_x: Vec<i64> = xs
        .iter()
        .copied()
        .filter(|x| base[x].kind == Kind::Ordinary)
        .collect();
    let types: String = xs
        .iter()
        .map(|x| match base[x].kind {
            Kind::Ordinary => 'E',
            Kind::Twist => 'T',
        })
        .collect();
    let mut result = BoxResult {
        box_size,
        ordinary_x: ordinary_x.clone(),
        types,
        ..BoxResult::default()
    };
    result.direct = direct_search(box_size, &targets, &base, &ordinary_x);

    let mut cached_s4 = BTreeMap::new();
    for x1 in &xs {
        for x2 in &xs {
            for x3 in &xs {
                cached_s4.insert((*x1, *x2, *x3), s4(*x1, *x2, *x3));
            }
        }
    }

    for (target_index, (r, rneg)) in targets.iter().enumerate() {
        let xr = target_id(*r).0;
        result.mixed.evals += box_size.pow(4);
        result.ordinary.evals += (ordinary_x.len() as i64).pow(4);
        for x4 in &xs {
            for x1 in &xs {
                for x2 in &xs {
                    for x3 in &xs {
                        let tuple = [*x1, *x2, *x3, *x4];
                        if s5(&cached_s4, tuple, xr) != 0 {
                            continue;
                        }
                        result.s5_roots += 1;
                        let twist_count =
                            tuple.iter().filter(|x| base[x].kind == Kind::Twist).count();
                        if twist_count == 0 {
                            result.ordinary_roots += 1;
                        } else if twist_count < 4 {
                            result.mixed_roots += 1;
                        } else {
                            result.unusable_roots += 1;
                        }
                        for mask in 0..16 {
                            let signs =
                                std::array::from_fn(|i| if mask & (1 << i) == 0 { -1 } else { 1 });
                            let points: Vec<Point> = tuple
                                .iter()
                                .zip(signs)
                                .map(|(x, sign)| {
                                    let p = base[x].point;
                                    if sign == 1 {
                                        p
                                    } else {
                                        neg(p)
                                    }
                                })
                                .collect();
                            let s = sum(points);
                            for target in [*r, *rneg] {
                                if s != target && s != neg(target) {
                                    continue;
                                }
                                let normalized = if s == target {
                                    signs
                                } else {
                                    signs.map(|z| -z)
                                };
                                let ordinary_sum =
                                    sum(tuple.iter().zip(normalized).filter_map(|(x, sign)| {
                                        if base[x].kind != Kind::Ordinary {
                                            return None;
                                        }
                                        let p = base[x].point;
                                        Some(if sign == 1 { p } else { neg(p) })
                                    }));
                                let twist_sum =
                                    sum(tuple.iter().zip(normalized).filter_map(|(x, sign)| {
                                        if base[x].kind != Kind::Twist {
                                            return None;
                                        }
                                        let p = base[x].point;
                                        Some(if sign == 1 { p } else { neg(p) })
                                    }));
                                assert_eq!(ordinary_sum, target);
                                assert_eq!(twist_sum, Infinity);
                                let (row, k, rcount, repeated) =
                                    projected_row(tuple, normalized, &base, &ordinary_x);
                                if rcount == 0 {
                                    result.ordinary.record(target, row);
                                } else {
                                    result.mixed.record(target, row);
                                    *result.arity.entry((k, rcount)).or_default() += 1;
                                    if repeated {
                                        result.mixed_repeat_twist += 1;
                                    } else {
                                        result.mixed_nonrepeat_twist += 1;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        if target_index % 12 == 0 {
            eprintln!("box {box_size}: target-x {target_index}/48");
        }
    }

    result.mixed_rows_equal_direct = result.mixed.target_rows == result.direct.target_rows;
    let union_om: BTreeSet<_> = result
        .ordinary
        .target_rows
        .union(&result.mixed.target_rows)
        .cloned()
        .collect();
    let union_od: BTreeSet<_> = result
        .ordinary
        .target_rows
        .union(&result.direct.target_rows)
        .cloned()
        .collect();
    result.union_rows_equal = union_om == union_od;
    result.union_target_rows = union_om.len() as i64;
    let union_rows: BTreeSet<_> = result
        .ordinary
        .rows
        .union(&result.mixed.rows)
        .cloned()
        .collect();
    result.union_rank = rank_mod(&union_rows, ORDER, ordinary_x.len());
    let union_coverage: BTreeSet<_> = result
        .ordinary
        .covered
        .union(&result.mixed.covered)
        .collect();
    result.union_coverage = union_coverage.len() as i64;
    result.union_failed = 96 - result.union_coverage;
    result
}

fn json_map(metrics: &BTreeMap<&str, i64>) -> String {
    format!(
        "{{{}}}",
        metrics
            .iter()
            .map(|(k, v)| format!("\"{k}\":{v}"))
            .collect::<Vec<_>>()
            .join(",")
    )
}

impl BoxResult {
    fn metrics(&self) -> BTreeMap<&'static str, i64> {
        BTreeMap::from([
            ("box", self.box_size),
            ("direct_evals", self.direct.evals),
            ("direct_roots", self.direct.roots),
            ("direct_decompositions", self.direct.decompositions),
            ("direct_unique_global", self.direct.rows.len() as i64),
            (
                "direct_unique_target_rows",
                self.direct.target_rows.len() as i64,
            ),
            ("direct_coverage", self.direct.covered.len() as i64),
            ("mixed_evals", self.mixed.evals),
            ("ordinary_evals", self.ordinary.evals),
            ("s5_roots", self.s5_roots),
            ("ordinary_roots", self.ordinary_roots),
            ("mixed_roots", self.mixed_roots),
            ("unusable_roots", self.unusable_roots),
            ("ordinary_decompositions", self.ordinary.decompositions),
            ("mixed_decompositions", self.mixed.decompositions),
            ("mixed_repeat_twist", self.mixed_repeat_twist),
            ("mixed_nonrepeat_twist", self.mixed_nonrepeat_twist),
            ("mixed_unique_global", self.mixed.rows.len() as i64),
            (
                "mixed_unique_target_rows",
                self.mixed.target_rows.len() as i64,
            ),
            ("mixed_coverage", self.mixed.covered.len() as i64),
            (
                "ordinary_unique_target_rows",
                self.ordinary.target_rows.len() as i64,
            ),
            ("ordinary_coverage", self.ordinary.covered.len() as i64),
            (
                "mixed_rank",
                rank_mod(&self.mixed.rows, ORDER, self.ordinary_x.len()),
            ),
            (
                "direct_rank",
                rank_mod(&self.direct.rows, ORDER, self.ordinary_x.len()),
            ),
            (
                "ordinary_rank",
                rank_mod(&self.ordinary.rows, ORDER, self.ordinary_x.len()),
            ),
            ("union_target_rows", self.union_target_rows),
            ("union_rank", self.union_rank),
            ("union_coverage", self.union_coverage),
            ("union_failed", self.union_failed),
            (
                "mixed_rows_equal_direct",
                self.mixed_rows_equal_direct as i64,
            ),
            ("union_rows_equal", self.union_rows_equal as i64),
            ("arity_e2_t2", *self.arity.get(&(2, 2)).unwrap_or(&0)),
            ("arity_e1_t3", *self.arity.get(&(1, 3)).unwrap_or(&0)),
        ])
    }

    fn check_expected(&self) {
        let m = self.metrics();
        let expected: &[(&str, i64)] = if self.box_size == 8 {
            &[
                ("direct_evals", 1200),
                ("direct_decompositions", 180),
                ("mixed_evals", 196608),
                ("ordinary_evals", 30000),
                ("s5_roots", 4364),
                ("ordinary_roots", 3554),
                ("mixed_roots", 810),
                ("ordinary_decompositions", 19252),
                ("mixed_decompositions", 6480),
                ("mixed_repeat_twist", 6480),
                ("mixed_nonrepeat_twist", 0),
                ("mixed_unique_target_rows", 50),
                ("direct_unique_target_rows", 50),
                ("ordinary_unique_target_rows", 492),
                ("mixed_coverage", 36),
                ("ordinary_coverage", 94),
                ("union_target_rows", 492),
                ("union_coverage", 94),
                ("union_failed", 2),
                ("union_rank", 5),
                ("arity_e2_t2", 6480),
                ("arity_e1_t3", 0),
            ]
        } else {
            &[
                ("direct_evals", 2688),
                ("direct_decompositions", 378),
                ("mixed_evals", 995328),
                ("ordinary_evals", 115248),
                ("s5_roots", 17994),
                ("ordinary_roots", 15096),
                ("mixed_roots", 2898),
                ("ordinary_decompositions", 75052),
                ("mixed_decompositions", 23184),
                ("mixed_repeat_twist", 21840),
                ("mixed_nonrepeat_twist", 1344),
                ("mixed_unique_target_rows", 112),
                ("direct_unique_target_rows", 112),
                ("ordinary_unique_target_rows", 1742),
                ("mixed_coverage", 64),
                ("ordinary_coverage", 96),
                ("union_target_rows", 1756),
                ("union_coverage", 96),
                ("union_failed", 0),
                ("union_rank", 7),
                ("arity_e2_t2", 21840),
                ("arity_e1_t3", 1344),
            ]
        };
        for (key, value) in expected {
            assert_eq!(m[key], *value, "box {} metric {key}", self.box_size);
        }
        assert!(self.mixed_rows_equal_direct);
        assert!(self.union_rows_equal);
    }

    fn json(&self) -> String {
        format!("{{\"parameters\":{{\"p\":103,\"a\":2,\"b\":11,\"order\":97,\"twist_order\":111,\"delta\":3,\"box\":{},\"types\":\"{}\",\"ordinary_x\":{:?}}},\"metrics\":{}}}",
            self.box_size, self.types, self.ordinary_x, json_map(&self.metrics()))
    }
}

fn main() {
    let small = run_box(8);
    small.check_expected();
    let large = run_box(12);
    large.check_expected();
    println!("[\n{},\n{}\n]", small.json(), large.json());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frobenius_separates_every_factor_base_point() {
        for x in 0..12 {
            let b = base_point(x);
            match b.kind {
                Kind::Ordinary => assert_eq!(frobenius(b.point), b.point),
                Kind::Twist => assert_eq!(frobenius(b.point), neg(b.point)),
            }
        }
    }

    #[test]
    fn s4_has_expected_degree_and_symmetry() {
        assert_eq!(s4(1, 2, 3), vec![50, 47, 86, 80, 15]);
        assert_eq!(s4(2, 2, 3), vec![85, 96, 70, 27, 60]);
        assert_eq!(s4(1, 1, 2), vec![32, 49, 20, 56, 49]);
        assert_eq!(s4(2, 4, 3), vec![75, 60, 95, 14, 30]);
        assert_eq!(s4(0, 0, 1), vec![30, 66, 39, 16, 55]);
        for x1 in 0..4 {
            for x2 in 0..4 {
                for x3 in 0..4 {
                    let p = s4(x1, x2, x3);
                    assert!(p.len() <= 5);
                    assert_eq!(p, s4(x2, x1, x3));
                }
            }
        }
    }

    #[test]
    fn every_actual_s3_decomposition_is_a_root() {
        let targets = ordinary_targets();
        let ordinary_x = [1, 2, 4, 6, 7];
        let base: BTreeMap<_, _> = ordinary_x.iter().map(|x| (*x, base_point(*x))).collect();
        let mut checked = 0;
        for (r, _) in targets.iter().take(6) {
            let xr = target_id(*r).0;
            for u in ordinary_x {
                for v in ordinary_x {
                    for mask in 0..4 {
                        let signs = [
                            if mask & 1 == 0 { -1 } else { 1 },
                            if mask & 2 == 0 { -1 } else { 1 },
                        ];
                        let s = add(
                            if signs[0] == 1 {
                                base[&u].point
                            } else {
                                neg(base[&u].point)
                            },
                            if signs[1] == 1 {
                                base[&v].point
                            } else {
                                neg(base[&v].point)
                            },
                        );
                        if s == *r || s == neg(*r) {
                            let value = s3(u, v).iter().rev().fold(0, |acc, c| norm(acc * xr + c));
                            assert_eq!(value, 0);
                            checked += 1;
                        }
                    }
                }
            }
        }
        assert!(checked > 0);
    }

    fn quartic_quadratic_formula(a: &[i64], b: &[i64]) -> i64 {
        if a.is_empty() || b.is_empty() {
            return 0;
        }
        let da = a.len() - 1;
        let (b0, b1, b2) = (b[0], *b.get(1).unwrap_or(&0), *b.get(2).unwrap_or(&0));
        if b2 != 0 {
            let h = b1 * inv(b2) % P;
            let k = b0 * inv(b2) % P;
            let mut c = vec![0; da + 1];
            let mut d = vec![0; da + 1];
            d[0] = 1;
            if da >= 1 {
                c[1] = 1;
                d[1] = 0;
            }
            for j in 2..=da {
                c[j] = norm(d[j - 1] - h * c[j - 1]);
                d[j] = norm(-k * c[j - 1]);
            }
            let mut cc = 0;
            let mut dd = 0;
            for j in 0..=da {
                cc = norm(cc + a[j] * c[j]);
                dd = norm(dd + a[j] * d[j]);
            }
            norm(powmod(b2, da as i64) * norm(k * cc * cc - h * cc * dd + dd * dd))
        } else if b1 != 0 {
            let root = norm(-b0 * inv(b1));
            let value = a.iter().rev().fold(0, |acc, c| norm(acc * root + c));
            norm(powmod(b1, da as i64) * value)
        } else {
            powmod(b0, da as i64)
        }
    }

    #[test]
    fn resultant_matches_independent_quartic_quadratic_formula() {
        let mut state = 12345u64;
        for _ in 0..150 {
            let mut next = || {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                (state >> 32) as i64 % P
            };
            let mut a: Vec<_> = (0..5).map(|_| norm(next())).collect();
            let mut b: Vec<_> = (0..3).map(|_| norm(next())).collect();
            if a[4] == 0 {
                a[4] = 1;
            }
            if b[2] == 0 {
                b[2] = 1;
            }
            assert_eq!(resultant(&a, &b), quartic_quadratic_formula(&a, &b));
        }
        let targets = ordinary_targets();
        let mut cache = BTreeMap::new();
        for x1 in 0..4 {
            for x2 in 0..4 {
                for x3 in 0..4 {
                    cache.insert((x1, x2, x3), s4(x1, x2, x3));
                }
            }
        }
        for j in 0i64..25 {
            let xs = [j % 4, (3 * j + 1) % 4, (5 * j + 2) % 4, (7 * j + 3) % 4];
            let xr = target_id(targets[(j % 48) as usize].0).0;
            let a = &cache[&(xs[0], xs[1], xs[2])];
            let b = s3(xs[3], xr);
            if a[4] == 0 || b[2] == 0 {
                continue;
            }
            assert_eq!(s5(&cache, xs, xr), quartic_quadratic_formula(a, &b));
        }
    }

    #[test]
    fn formal_s5_matches_independent_symbolic_controls() {
        let cases = [
            ([0, 1, 2, 3], 1, 70),
            ([1, 4, 7, 2], 1, 87),
            ([2, 7, 4, 1], 1, 87),
            ([3, 2, 1, 0], 1, 70),
            ([4, 5, 6, 7], 1, 41),
            ([5, 0, 3, 6], 1, 82),
            ([6, 3, 0, 5], 1, 82),
            ([7, 6, 5, 4], 1, 41),
            ([0, 0, 0, 1], 1, 74),
            ([1, 1, 1, 1], 1, 46),
            ([2, 2, 2, 1], 1, 28),
            ([1, 2, 4, 1], 1, 9),
            ([2, 2, 3, 1], 1, 101),
            ([0, 0, 1, 1], 1, 66),
            ([3, 5, 7, 1], 1, 65),
        ];
        let mut cache = BTreeMap::new();
        for x1 in 0..8 {
            for x2 in 0..8 {
                for x3 in 0..8 {
                    cache.insert((x1, x2, x3), s4(x1, x2, x3));
                }
            }
        }
        for (xs, xr, expected) in cases {
            assert_eq!(s5(&cache, xs, xr), expected, "formal S5 control {xs:?}");
        }
    }

    #[test]
    fn small_box_expected_counts() {
        run_box(8).check_expected();
    }
    #[test]
    fn large_box_expected_counts() {
        run_box(12).check_expected();
    }
}
