//! Independent replay from the saved input list. Only the final comparison
//! reads the observed witnesses. Reuse the suite's small field primitives.
#[path = "../src/cryptanalysis/cm19/field49_a.rs"]
mod field49_a;
#[path = "../src/cryptanalysis/cm19/field_d.rs"]
mod field_d;
use field49_a::{BASE as F, K};
use field_d::{inv, mul, sub};
use serde_json::Value;

type Point = Option<(K, K)>; // (x,y/z)
type Cubic = [K; 4];
type Row = [u8; 9];
const ZERO: K = K([0, 0]);
const Z2: K = K([2, 1]);

fn phi(a: K) -> K {
    F.mul(F.pow(Z2, 3), F.conjugate(a))
}

fn product(a: Cubic, b: Cubic) -> [K; 7] {
    let mut c = [ZERO; 7];
    for (j, x) in a.into_iter().enumerate() {
        for (k, y) in b.into_iter().enumerate() {
            c[j + k] = F.add(c[j + k], F.mul(x, y));
        }
    }
    c
}

// Descending monic division, returning the three low coefficients.
fn rem(mut a: [K; 7], u: Cubic) -> [K; 3] {
    for j in (3..7).rev() {
        for k in 0..3 {
            a[j - 3 + k] = F.sub(a[j - 3 + k], F.mul(a[j], u[k]));
        }
    }
    [a[0], a[1], a[2]]
}

struct Fibre {
    u: Cubic,
    rows: [Row; 6],
}
fn fibre(point: Point, n: [u8; 4], d: [u8; 4], r: [u8; 4]) -> Fibre {
    let den = d.map(|x| F.base(x));
    let raw = point.map_or(den, |(x, _)| {
        std::array::from_fn(|j| F.sub(F.base(n[j]), F.scale(x, d[j])))
    });
    let u = raw.map(|x| F.mul(x, F.inv(raw[3])));
    let mut rows = [[0; 9]; 6];
    for col in 0..=8 {
        let a = if col == 8 {
            let y = point.map_or(ZERO, |(_, y)| y);
            product(den, den).map(|x| F.mul(y, x))
        } else {
            let mut v = [ZERO; 4];
            v[col / 2].0[col % 2] = 1;
            product(v, r.map(|x| F.base(x)))
        };
        for (j, k) in rem(a, u).into_iter().enumerate() {
            rows[2 * j][col] = k.0[0];
            rows[2 * j + 1][col] = k.0[1];
        }
    }
    Fibre { u, rows }
}

fn solve(a: &Fibre, b: &Fibre) -> Option<Cubic> {
    assert_ne!(a.u, b.u);
    let mut m = [[0; 9]; 12];
    m[..6].copy_from_slice(&a.rows);
    m[6..].copy_from_slice(&b.rows);
    for j in 0..8 {
        let p = (j..12).find(|&i| m[i][j] != 0).expect("rank eight");
        m.swap(j, p);
        let scale = inv(m[j][j]);
        m[j] = m[j].map(|v| mul(v, scale));
        let pivot = m[j];
        for row in &mut m[j + 1..] {
            let factor = row[j];
            for (x, y) in row.iter_mut().zip(pivot) {
                *x = sub(*x, mul(factor, y));
            }
        }
    }
    if m[8..].iter().any(|row| row[8] != 0) {
        return None;
    }
    let mut x = [0; 8];
    for i in (0..8).rev() {
        x[i] = (i + 1..8).fold(m[i][8], |s, j| sub(s, mul(m[i][j], x[j])));
    }
    Some(std::array::from_fn(|i| K([x[2 * i], x[2 * i + 1]])))
}

fn norm(a: &Fibre, b: &Fibre, v: Cubic, factor: K) -> bool {
    let h = [1, 0, 0, 0, 2, 0, 6];
    let lhs = product(v, v).map(|x| F.mul(x, factor));
    let rhs = product(a.u, b.u);
    let scale = F.sub(lhs[6], F.base(6));
    scale != ZERO && (0..7).all(|j| F.sub(lhs[j], F.base(h[j])) == F.mul(scale, rhs[j]))
}

#[test]
fn cm19_certificates_from_frobenius_orbits() {
    F.validate();
    let data: Value = serde_json::from_str(include_str!(
        "../../research/cm19_complement_20261215/qualification/cli.stdout"
    ))
    .unwrap();
    let points: Vec<Point> = data["kernel"]["points"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| {
            let raw: Option<[[u8; 4]; 2]> = serde_json::from_value(p.clone()).unwrap();
            raw.map(|[[a, b, c, d], [e, f, g, h]]| {
                assert_eq!([c, d, e, f], [0; 4]);
                let x = K([a, b]);
                let y = K([g, h]);
                assert_eq!(
                    F.mul(Z2, F.mul(y, y)),
                    F.add(F.pow(x, 3), F.add(F.scale(x, 2), F.base(6)))
                );
                assert_eq!(phi(phi(y)), F.neg(y));
                (x, y)
            })
        })
        .collect();
    assert_eq!(points.len(), 9);
    assert_eq!(points[0], None);
    let next: Vec<_> = points
        .iter()
        .map(|p| {
            let image = p.map(|(x, y)| (F.conjugate(x), phi(y)));
            points.iter().position(|&q| q == image).unwrap()
        })
        .collect();
    let mut records = [None; 81];
    let mut orbits = 0;
    let mut nonzero = 0;
    for index in 0..81 {
        if records[index].is_some() {
            continue;
        }
        orbits += 1;
        let (mut i, mut j) = (index % 9, index / 9);
        let a = fibre(points[i], [3, 1, 5, 1], [1, 4, 1, 6], [2, 1, 0, 2]);
        let b = fibre(points[j], [5, 0, 0, 6], [1, 3, 1, 1], [1, 6, 1, 2]);
        let mut v = solve(&a, &b).filter(|&x| norm(&a, &b, x, Z2));
        if let Some(w) = v.filter(|_| index != 0) {
            nonzero += 1;
            assert!(!norm(&a, &b, w, F.base(1)));
            assert_ne!(w.map(phi), w.map(|x| F.conjugate(x)));
            let mut changed = w;
            changed[0] = F.add(changed[0], F.base(1));
            assert!(!norm(&a, &b, changed, Z2));
        }
        let initial = v;
        for _ in 0..if index == 0 { 1 } else { 4 } {
            assert!(records[9 * j + i].replace(v).is_none());
            (i, j) = (next[i], next[j]);
            v = v.map(|w| w.map(phi));
        }
        assert_eq!((9 * j + i, v), (index, initial));
    }
    assert_eq!((orbits, nonzero), (21, 2));
    let pairs = data["kernel"]["pairs"].as_array().unwrap();
    assert_eq!(pairs.len(), 81);
    for (index, record) in records.into_iter().enumerate() {
        let digits = record.unwrap().map(|w| w.map(|K([x, y])| [0, 0, x, y]));
        assert_eq!(
            pairs[index],
            serde_json::json!([index % 9, index / 9, digits])
        );
    }
    println!("21 systems, 2 nonzero witness orbits, 81 records matched");
}
