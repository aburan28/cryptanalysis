//! Split rational quartic points into the + and - eigenspaces of pi².
//! The minus component is written (x,y/z) with z²=2+i.
use super::{elliptic_a, phi, Point, F, K, Z2, ZERO};
use serde_json::json;

fn valid(p: Point, t: K) -> bool {
    p.is_none_or(|(x, y)| {
        F.mul(t, F.pow(y, 2)) == F.add(F.add(F.pow(x, 3), F.scale(x, 2)), F.base(6))
    })
}
fn sum(p: Point, q: Point, t: K) -> Point {
    if t == F.base(1) {
        return elliptic_a::add(F, p, q);
    }
    let (Some((x, y)), Some((u, v))) = (p, q) else {
        return p.or(q);
    };
    if x == u && F.add(y, v) == ZERO {
        return None;
    }
    let slope = if x == u {
        assert_eq!(y, v);
        F.mul(
            F.add(F.scale(F.pow(x, 2), 3), F.base(2)),
            F.inv(F.scale(F.mul(t, y), 2)),
        )
    } else {
        F.mul(F.sub(y, v), F.inv(F.sub(x, u)))
    };
    let r = F.sub(F.sub(F.mul(t, F.pow(slope, 2)), x), u);
    let out = Some((r, F.sub(F.mul(slope, F.sub(x, r)), y)));
    assert!(valid(out, t));
    out
}

struct Group {
    points: Vec<Point>,
    add: Vec<Vec<usize>>,
    pi: Vec<usize>,
}
impl Group {
    fn new(t: K) -> Self {
        let field: Vec<_> = (0..49).map(|i| K([i % 7, i / 7])).collect();
        let mut points = vec![None];
        for &x in &field {
            for &y in &field {
                if valid(Some((x, y)), t) {
                    points.push(Some((x, y)));
                }
            }
        }
        let id = |p| points.iter().position(|&v| v == p).unwrap();
        let pi = points
            .iter()
            .map(|p| {
                id(p.map(|(x, y)| {
                    (
                        F.conjugate(x),
                        if t == Z2 { phi(y) } else { F.conjugate(y) },
                    )
                }))
            })
            .collect();
        let add = points
            .iter()
            .map(|&p| points.iter().map(|&q| id(sum(p, q, t))).collect())
            .collect();
        Self { points, add, pi }
    }
    fn mul(&self, n: usize, p: usize) -> usize {
        (0..n).fold(0, |a, _| self.add[a][p])
    }
    fn tr(&self, p: usize) -> usize {
        let mut x = p;
        let mut r = 0;
        for _ in 0..4 {
            r = self.add[r][x];
            x = self.pi[x];
        }
        assert_eq!(x, p);
        r
    }
    fn check(&self, minus: bool) {
        for p in 0..self.points.len() {
            let sq = self.pi[self.pi[p]];
            if minus {
                assert_eq!(self.add[p][sq], 0);
            } else {
                assert_eq!(sq, p);
            }
            assert_eq!(self.tr(p), self.mul(15, p));
            for q in 0..self.points.len() {
                assert_eq!(self.pi[self.add[p][q]], self.add[self.pi[p]][self.pi[q]]);
                for r in 0..self.points.len() {
                    assert_eq!(self.add[self.add[p][q]][r], self.add[p][self.add[q][r]]);
                }
            }
        }
    }
}
#[test]
fn cm19_quartic_trace() {
    let a = Group::new(F.base(1));
    let b = Group::new(Z2);
    assert_eq!((a.points.len(), b.points.len()), (55, 45));
    a.check(false);
    b.check(true);
    let rational = elliptic_a::points();
    let mut fibres = vec![0; rational.len()];
    let mut kernel = 0;
    let mut recovered = 0;
    for p in 0..a.points.len() {
        let x = a.mul(3, a.tr(p));
        assert_eq!(x, a.mul(45, p));
        assert_eq!(a.pi[x], x);
        assert_eq!(a.mul(45, x), x);
        if a.pi[p] == p {
            assert_eq!(p, x);
            assert_eq!(a.tr(p) == p, p == 0);
        }
        let i = rational
            .iter()
            .position(|&r| elliptic_a::lift(F, r) == a.points[x])
            .unwrap();
        for q in 0..b.points.len() {
            assert_eq!(b.mul(45, q), 0);
            let c = a.add[p][a.mul(10, x)];
            assert_eq!(a.add[x][c], p);
            assert_eq!(a.mul(15, c), 0);
            assert_eq!(b.mul(15, q), 0);
            assert_eq!(x == 0, a.mul(15, p) == 0 && b.mul(15, q) == 0);
            kernel += usize::from(x == 0);
            fibres[i] += 1;
            recovered += 1;
        }
    }
    assert_eq!(fibres, [225; 11]);
    assert_eq!((kernel, recovered), (225, 2475));
    let data = serde_json::from_str(include_str!(
        "../../../research/cm19_complement_20261215/qualification/cli.stdout"
    ))
    .unwrap();
    let archive = super::parse_points(&data);
    let torsion: Vec<_> = (0..b.points.len()).filter(|&p| b.mul(3, p) == 0).collect();
    assert_eq!(torsion.len(), 9);
    assert!(torsion.iter().all(|&p| archive.contains(&b.points[p])));
    let mut losses = [0; 10];
    for &q in &torsion {
        for (i, loss) in losses.iter_mut().enumerate() {
            let (x, y) = if i == 9 {
                (q, 0)
            } else {
                (b.add[b.mul(i % 3, q)][b.mul(i / 3, b.pi[q])], q)
            };
            let w = b.add[b.pi[y]][b.mul(2, y)];
            if q != 0 && x == w && b.mul(3, y) == 0 {
                *loss += 1;
            }
        }
    }
    assert_eq!(losses, [0, 0, 0, 0, 0, 8, 0, 0, 0, 0]);
    println!(
        "{}",
        json!({"plus":a.points.len(),"minus":b.points.len(),"recovered":recovered,"kernel":kernel,"fibres":fibres,"losses":losses})
    );
}

impl Group {
    fn w(&self, p: usize) -> usize {
        self.add[self.pi[p]][self.mul(2, p)]
    }
    fn minus(&self, p: usize, q: usize) -> usize {
        let neg = self.points[q].map(|(x, y)| (x, F.neg(y)));
        self.add[p][self.points.iter().position(|&r| r == neg).unwrap()]
    }
    fn dual(&self, p: usize) -> usize {
        self.minus(p, self.w(p))
    }
    fn run(&self, word: &str, mut p: usize, mut q: usize) -> (usize, usize) {
        for bit in word.bytes() {
            (p, q) = match bit {
                b'0' => (self.minus(p, self.w(q)), self.mul(3, q)),
                b'1' => (self.mul(3, p), self.add[self.dual(p)][q]),
                _ => unreachable!(),
            };
        }
        (p, q)
    }
    fn coords(&self, i: usize) -> Option<[[u8; 2]; 2]> {
        self.points[i].map(|(x, y)| [x.0, y.0])
    }
    fn agreement(&self, plus: bool) -> usize {
        let mut count = 0;
        let mut shown = false;
        for i in 0..self.points.len() {
            for j in 0..self.points.len() {
                let a = self.run("01010", i, j);
                let b = self.run("10101", i, j);
                let x = self.add[self.mul(2, i)][self.w(j)];
                let y = self.minus(self.dual(i), self.mul(2, j));
                assert_eq!(self.minus(a.0, b.0), self.mul(11, x));
                assert_eq!(self.minus(a.1, b.1), self.mul(11, y));
                assert_eq!(self.add[self.mul(2, x)][self.w(y)], self.mul(9, i));
                assert_eq!(self.minus(self.dual(x), self.mul(2, y)), self.mul(9, j));
                if a == b {
                    count += 1;
                } else if plus && !shown {
                    assert!(self.pi[i] != i || self.pi[j] != j);
                    let pair = |(p, q)| [self.coords(p), self.coords(q)];
                    println!(
                        "{}",
                        json!({"input":pair((i,j)),"01010":pair(a),"10101":pair(b)})
                    );
                    shown = true;
                }
            }
        }
        if plus {
            assert!(shown);
        }
        count
    }
}

#[test]
fn cm19_agreement_locus() {
    let plus = Group::new(F.base(1)).agreement(true);
    let minus = Group::new(Z2).agreement(false);
    assert_eq!((plus, plus * minus), (121, 1089));
    // On E[11], use the companion of the characteristic polynomial.
    // The distinct eigenvalues give a cyclic basis here too.
    let mut fixed = [0u32; 60];
    let mut images = std::collections::BTreeSet::new();
    for x in 0..11i32 {
        for y in 0..11i32 {
            let (mut a, mut b) = (x, y);
            for count in &mut fixed {
                (a, b) = ((-7 * b).rem_euclid(11), (a - 3 * b).rem_euclid(11));
                *count += u32::from((a, b) == (x, y));
            }
            for u in 0..11i32 {
                for v in 0..11i32 {
                    let image = [
                        2 * x + 2 * u - 7 * v,
                        2 * y + u - v,
                        7 * y - x - 2 * u,
                        2 * y - x - 2 * v,
                    ]
                    .map(|k| k.rem_euclid(11));
                    assert!(images.insert(image));
                }
            }
        }
    }
    for (e, &n) in fixed.iter().enumerate() {
        assert_eq!(n, if (e + 1) % 10 == 0 { 121 } else { 11 });
    }
    assert_eq!(images.len(), 14641);
    println!(
        "{}",
        json!({"fixed_11":fixed.as_slice(),"plus":plus,"minus":minus,"quartic":plus*minus,"image_11":images.len()})
    );
}
