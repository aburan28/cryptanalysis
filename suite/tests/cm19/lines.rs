//! Recover using only the two output coordinates, the depth, and the line.
use super::elliptic_a::{add_base, mul_base, points, EP};
use serde_json::{json, Value};
use std::collections::BTreeMap;

fn bezout(a: i64, b: i64) -> (i64, i64, i64) {
    if b == 0 {
        return (a.abs(), a.signum(), 0);
    }
    let (g, x, y) = bezout(b, a % b);
    (g, y, x - (a / b) * y)
}

trait Module: Copy {
    fn add(self, r: Self) -> Self;
    fn scale(self, n: i64) -> Self;
    fn w(self) -> Self;
}
impl Module for EP {
    fn add(self, r: Self) -> Self {
        add_base(self, r)
    }
    fn scale(self, n: i64) -> Self {
        mul_base(self, n.rem_euclid(11) as usize)
    }
    fn w(self) -> Self {
        self.scale(3)
    }
}

#[derive(Copy, Clone, Eq, PartialEq, Debug)]
struct Vector(i64, i64);
impl Module for Vector {
    fn add(self, r: Self) -> Self {
        Vector((self.0 + r.0).rem_euclid(81), (self.1 + r.1).rem_euclid(81))
    }
    fn scale(self, n: i64) -> Self {
        Vector((self.0 * n).rem_euclid(81), (self.1 * n).rem_euclid(81))
    }
    fn w(self) -> Self {
        let pi = Vector(-7 * self.1, self.0 - 3 * self.1);
        self.scale(2).add(pi)
    }
}

struct Inverse {
    a: i64,
    c: i64,
    t: i64,
    u: i64,
    v: i64,
    r: i64,
    s: i64,
}
impl Inverse {
    fn new(a: i64, c: i64, n: u32) -> Self {
        let t = 3i64.pow(n);
        let norm = 4 * a * a + 2 * a * c + 5 * c * c;
        let (g, u, v) = bezout(a, c);
        let (h, r, s) = bezout(norm, t);
        assert_eq!((g, h, u * a + v * c, r * norm + s * t), (1, 1, 1, 1));
        Self {
            a,
            c,
            t,
            u,
            v,
            r,
            s,
        }
    }
    fn recover<A: Module>(&self, x: A, y: A) -> A {
        let z = x.scale(2).add(y.w());
        let b_z = z.add(z.w().scale(-1));
        let norm = z.scale(2 * self.a).add(b_z.scale(self.c));
        let ta = x.scale(self.t).add(y.w().scale((self.t - 1) / 2));
        let tq = ta.scale(self.u).add(y.scale(self.v));
        norm.scale(self.r).add(tq.scale(self.s))
    }
}
#[test]
fn cm19_primitive_lines() {
    let data: Value = serde_json::from_str(include_str!(
        "../../../research/cm19_complement_20261215/qualification/cli.stdout"
    ))
    .unwrap();
    let mut table = BTreeMap::new();
    for row in data["classes"].as_array().unwrap() {
        let get = |i: usize| -> EP { serde_json::from_value(row[i].clone()).unwrap() };
        assert!(table.insert((get(0), get(1)), (get(4), get(7))).is_none());
    }
    let mut lines = 0;
    let mut rational = 0;
    let mut vectors = 0;
    for a in -3..=3 {
        for c in -3..=3 {
            if bezout(a, c).0 != 1 {
                continue;
            }
            lines += 1;
            let inv: Vec<_> = (1..=5).map(|n| Inverse::new(a, c, n)).collect();
            for q in points() {
                let mut state = (q.scale(a), q.scale(c));
                for decoder in &inv {
                    state = table[&state];
                    assert_eq!(decoder.recover(state.0, state.1), q);
                    rational += 1;
                }
            }
            for i in 0..81 {
                for j in 0..81 {
                    let q = Vector(i, j);
                    let (mut x, mut y) = (q.scale(a), q.scale(c));
                    for decoder in &inv[..4] {
                        (x, y) = (x.add(y.w().scale(-1)), y.scale(3));
                        assert_eq!(decoder.recover(x, y), q);
                        vectors += 1;
                    }
                }
            }
        }
    }
    // The geometric slope is the graph itself. Check all its inputs
    // against the blind principal-divisor results and the Frobenius orbit.
    let torsion = super::parse_points(&data);
    let pi = super::permutation(&torsion);
    let pairs = data["kernel"]["pairs"].as_array().unwrap();
    let mut killed = 0;
    for (j, &q) in torsion.iter().enumerate() {
        let hits: Vec<_> = pairs
            .iter()
            .filter(|r| r[1] == j && !r[2].is_null())
            .collect();
        assert_eq!(hits.len(), 1);
        let graph = q.map(|(x, y)| {
            use super::F;
            let l = F.add(F.base(3), F.add(x, F.scale(F.pow(x, 2), 5)));
            let m = F.add(F.add(l, F.base(3)), F.pow(x, 3));
            (l, F.mul(y, m))
        });
        assert_eq!(torsion[hits[0][0].as_u64().unwrap() as usize], graph);
        if q.is_some() {
            assert_ne!(pi[j], j);
            assert_ne!(hits[0][0], 0);
            killed += 1;
        }
    }
    assert_eq!((lines, killed), (32, 8));
    println!(
        "{}",
        json!({"lines":lines,"rational":rational,"vectors":vectors,"nonzero_graph_kernel":killed})
    );
}
