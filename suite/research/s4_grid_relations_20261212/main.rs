//! Reproducible finite-grid arithmetic experiment. Run from this directory.
#[path = "../s4_rank_profile_20261212/baseline/evaluation.rs"]
mod evaluation;
#[path = "../s4_rank_profile_20261212/matrix.rs"]
mod matrix;
#[path = "../s4_rank_profile_20261212/stream.rs"]
mod stream;
include!("../s4_rank_profile_20261212/field.rs");
include!("../s4_rank_profile_20261212/baseline/target.rs");
mod direct;
mod structured;
#[cfg(test)]
mod tests;
use matrix::{Field, Mat, Profile};
use std::cmp::Reverse;
use std::collections::BTreeSet;

fn order(m: &Exp) -> (u32, Reverse<u32>, Reverse<u32>) {
    (degree(m), Reverse(m[2]), Reverse(m[1]))
}
fn divides(m: Exp, n: Exp) -> bool {
    (0..3).all(|i| m[i] <= n[i])
}
fn neg(x: u64, p: u64) -> u64 {
    if x == 0 {
        0
    } else {
        addmod(0, p - x, p)
    }
}
fn ordered(m: Exp, t: P) -> Poly {
    let mut v: Vec<_> = t.into_iter().collect();
    v.sort_by_key(|(a, _)| Reverse(order(a)));
    let mut f = vec![(m.to_vec(), 1)];
    f.extend(v.into_iter().map(|(e, c)| {
        assert!(order(&e) < order(&m) && c > 0);
        (e.to_vec(), c)
    }));
    f
}
fn heads(cols: &[Exp], pivots: &[usize]) -> Vec<usize> {
    let st: BTreeSet<_> = pivots.iter().map(|&j| cols[j]).collect();
    (0..cols.len())
        .filter(|&j| {
            let m = cols[j];
            !st.contains(&m)
                && (0..3).all(|i| {
                    if m[i] == 0 {
                        return true;
                    }
                    let mut t = m;
                    t[i] -= 1;
                    st.contains(&t)
                })
        })
        .collect()
}
#[derive(Default)]
struct Stages(Vec<(&'static str, [u64; 3])>);
impl Stages {
    fn record(&mut self, s: &'static str) {
        self.0.push((s, gb::read()));
    }
    fn total(&self) -> u64 {
        self.0.iter().map(|(_, c)| c[0] + c[1]).sum()
    }
}

fn h(d: u64, p: u64) -> P {
    let sq = mulmod(d, d, p);
    let a = sub(&con(mulmod(sq, d, p)), &scale(&var(0), sq, p), p);
    sub(&sum(&a, &scale(&var(1), d, p), p), &var(2), p)
}
fn target(family: &str, t: u64, p: u64) -> P {
    match family {
        "maximal" => (0..4).fold(con(1), |a, d| mul(&a, &h(d, p), p)),
        "interior" => mul(&mul(&h(0, p), &h(1, p), p), &mul(&var(0), &var(1), p), p),
        _ => symmetric(s4(t, p), p),
    }
}

fn hybrid(pts: &[Point], w: usize, cols: &[Exp], p: u64, cost: &mut Stages) -> Vec<Poly> {
    let s = pts.len();
    if stream::allowed(s, cols.len()) {
        let (out, matrix, solve) = stream::solve(pts, cols, p);
        cost.0.push(("lazy_matrix", matrix));
        cost.0.push(("eliminate_and_emit", solve));
        return out;
    }
    let mut f = Field::new(p, 32);
    let raw = evaluation::matrix(pts, w, cols, p);
    let a = Mat::from_fn(s, cols.len(), |i, j| raw[j][i]);
    cost.record("matrix");
    let prof = Profile::factor(&a, &mut f);
    assert_eq!(prof.pivots.len(), s);
    cost.record("profile");
    let hs = heads(cols, &prof.pivots);
    let b = a.select(&(0..s).collect::<Vec<_>>(), &hs);
    let z = prof.coefficients(&b, &mut f);
    cost.record("recover");
    let out = hs
        .iter()
        .enumerate()
        .map(|(k, &j)| {
            let t = prof
                .pivots
                .iter()
                .enumerate()
                .filter(|&(i, _)| z[(i, k)] != 0)
                .map(|(i, &l)| (cols[l], f.sub(0, z[(i, k)])))
                .collect();
            ordered(cols[j], t)
        })
        .collect();
    cost.record("emit");
    out
}

// The caller has already filtered the grid and enumerated the columns.
// Neither the input family nor prior measurements are used here.
fn selected(
    domain: &[u64],
    q: &P,
    p: u64,
    pts: &[Point],
    cols: &[Exp],
    cost: &mut Stages,
) -> (&'static str, Vec<Poly>) {
    let (w, s) = (domain.len(), pts.len());
    if s == 2 * w * w - 4 * w + 4 {
        (
            "selected_factored",
            direct::solve(domain, q, p, cols, cost, true),
        )
    } else if (s as u128).pow(2) <= w as u128 * (4 * w as u128 - 2).pow(2) {
        let (out, matrix, solve) = stream::solve(pts, cols, p);
        cost.0.push(("lazy_matrix", matrix));
        cost.0.push(("eliminate_and_emit", solve));
        ("selected_stream", out)
    } else {
        (
            "selected_structured",
            structured::solve(pts, q, p, w, cols, cost),
        )
    }
}

fn main() {
    println!("family\tw\tarm\ts\tdefect\theads\tadds_plus_muls");
    eprintln!("family\tw\tarm\tstage\tadds\tmuls\tinversions\tadds_plus_muls");
    let previous = include_str!("../s4_rank_profile_20261212/baseline/fixtures.tsv");
    for (extra, table) in [(false, previous), (true, include_str!("extra.tsv"))] {
        for line in table.lines().skip(1) {
            let v: Vec<_> = line.split('\t').collect();
            let (family, p, t, w) = (
                v[0],
                v[1].parse::<u64>().unwrap(),
                v[2].parse::<u64>().unwrap(),
                v[3].parse::<usize>().unwrap(),
            );
            let d: Vec<u64> = v[4].split(',').map(|s| s.parse().unwrap()).collect();
            assert!(
                p <= 1_000_000_007
                    && w >= 5
                    && d.len() == w
                    && d.iter().all(|&x| x < p)
                    && d.iter().collect::<BTreeSet<_>>().len() == w
            );
            let max = 2 * w * w - 4 * w + 4;
            let mut reference = None;
            for arm in ["hybrid", "structured", "direct", "selected"] {
                if arm == "direct" && family != "maximal" {
                    continue;
                }
                gb::read();
                let mut cost = Stages::default();
                let q = target(family, t, p);
                let ext = external(&q);
                cost.record("target");
                let pts = evaluation::filter(&d, &ext, p);
                let s = pts.len();
                assert!(s <= max);
                assert_eq!(s == max, family == "maximal");
                if family == "interior" {
                    assert!(s >= w * w && s < max);
                }
                cost.record("enumeration");
                let cols = evaluation::columns(w, &ext);
                cost.record("columns");
                let (arm, out) = match arm {
                    "hybrid" => (arm, hybrid(&pts, w, &cols, p, &mut cost)),
                    "direct" => (arm, direct::solve(&d, &q, p, &cols, &mut cost, false)),
                    "structured" => (arm, structured::solve(&pts, &q, p, w, &cols, &mut cost)),
                    "selected" => selected(&d, &q, p, &pts, &cols, &mut cost),
                    _ => unreachable!(),
                };
                assert_eq!(gb::read(), [0; 3]);
                if arm == "hybrid" {
                    if extra {
                        let raw = evaluation::matrix(&pts, w, &cols, p);
                        assert_eq!(out, evaluation::eliminate(&cols, raw, p).0);
                    } else {
                        let file = format!(
                            "../s4_rank_profile_20261212/baseline/basis/{family}-{w}.basis"
                        );
                        assert_eq!(format!("{out:?}\n"), std::fs::read_to_string(file).unwrap());
                        let prev = include_str!("../s4_rank_profile_20261212/hybrid-stages.tsv");
                        let replay: Vec<_> = prev
                            .lines()
                            .skip(1)
                            .filter_map(|line| {
                                let a: Vec<_> = line.split('\t').collect();
                                (a[0] == family && a[1] == v[3]).then(|| {
                                    (a[3], [a[4], a[5], a[6]].map(|x| x.parse::<u64>().unwrap()))
                                })
                            })
                            .collect();
                        assert_eq!(cost.0, replay);
                    }
                    reference = Some(out.clone());
                }
                assert_eq!(reference.as_ref(), Some(&out));
                let raw = evaluation::matrix(&pts, w, &cols, p);
                let index: BTreeMap<_, _> = cols
                    .iter()
                    .enumerate()
                    .map(|(j, &e)| (e.to_vec(), j))
                    .collect();
                for poly in &out {
                    for i in 0..s {
                        let val = poly
                            .iter()
                            .fold(0, |acc, (e, c)| (acc + raw[index[e]][i] * c) % p);
                        assert_eq!(val, 0);
                    }
                }
                println!(
                    "{family}\t{w}\t{arm}\t{s}\t{}\t{}\t{}",
                    max - s,
                    out.len(),
                    cost.total()
                );
                for (stage, [a, b, i]) in cost.0 {
                    eprintln!("{family}\t{w}\t{arm}\t{stage}\t{a}\t{b}\t{i}\t{}", a + b);
                }
            }
        }
    }
}
