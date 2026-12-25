//! Reproducible finite-grid arithmetic experiment. Run from this directory.
#[path = "../s4_rank_profile_20261212/baseline/evaluation.rs"]
mod evaluation;
#[path = "../s4_rank_profile_20261212/stream.rs"]
mod stream;
include!("../s4_rank_profile_20261212/field.rs");
include!("../s4_rank_profile_20261212/baseline/target.rs");
mod blocks;
#[path = "../s4_grid_boundary_20261212/boundary.rs"]
mod boundary;
#[path = "../s4_grid_relations_20261212/direct.rs"]
mod direct;
#[path = "../s4_rank_profile_20261212/matrix.rs"]
mod matrix;
#[path = "../s4_grid_relations_20261212/structured.rs"]
mod structured;
#[cfg(test)]
mod tests;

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
struct Stages(Vec<(&'static str, [u64; 3])>, u64);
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

fn fixture(family: &str, d: &[u64], p: u64, t: u64) -> P {
    let product = |a: &[u64]| a.iter().fold(con(1), |q, &x| mul(&q, &h(x, p), p));
    match family {
        "marked" => product(&[0, d[0], d[1], d[2]]),
        "unmarked" => product(&d[..4]),
        "near" => mul(&product(&d[..3]), &sub(&var(1), &con(5), p), p),
        "thin" => P::from([
            ([2, 1, 1], 1),
            ([0, 0, 4], 1),
            ([1, 1, 0], 1),
            ([0, 0, 0], 3),
        ]),
        _ => target(family, t, p),
    }
}
fn check_basis(out: &[Poly], pts: &[Point], w: usize, p: u64, cols: &[Exp]) {
    let raw = evaluation::matrix(pts, w, cols, p);
    let index: BTreeMap<_, _> = cols
        .iter()
        .enumerate()
        .map(|(j, &m)| (m.to_vec(), j))
        .collect();
    for f in out {
        for i in 0..pts.len() {
            let sum = f.iter().fold(0, |x, (m, c)| (x + c * raw[index[m]][i]) % p);
            assert_eq!(sum, 0);
        }
    }
    if w <= 8 {
        assert_eq!(evaluation::eliminate(cols, raw, p).0, out);
    }
}
fn check_pinned(family: &str, w: usize, method: &str, cost: &Stages) {
    let replay: Vec<_> = include_str!("../s4_grid_relations_20261212/selected-stages.tsv")
        .lines()
        .skip(1)
        .filter_map(|line| {
            let v: Vec<_> = line.split('\t').collect();
            (v[0] == family && v[1].parse::<usize>().unwrap() == w && v[2] == method)
                .then(|| (v[3], [v[4], v[5], v[6]].map(|s| s.parse::<u64>().unwrap())))
        })
        .collect();
    assert!(!replay.is_empty());
    assert_eq!(cost.0, replay);
}

fn main() {
    println!(
        "panel\tfamily\tw\tarm\tmethod\ts\tdefect\theads\tadds_plus_muls\tseven_product_nodes"
    );
    eprintln!("panel\tfamily\tw\tarm\tstage\tadds\tmuls\tinversions\tadds_plus_muls");
    for (panel, table) in [
        (
            "old",
            include_str!("../s4_rank_profile_20261212/baseline/fixtures.tsv"),
        ),
        (
            "old",
            include_str!("../s4_grid_relations_20261212/extra.tsv"),
        ),
        (
            "held",
            include_str!("../s4_grid_boundary_20261212/heldout.tsv"),
        ),
    ] {
        for line in table.lines().skip(1) {
            let a: Vec<_> = line.split('\t').collect();
            let (f, p, t, w) = (
                a[0],
                a[1].parse::<u64>().unwrap(),
                a[2].parse::<u64>().unwrap(),
                a[3].parse::<usize>().unwrap(),
            );
            let d: Vec<u64> = a[4].split(',').map(|s| s.parse().unwrap()).collect();
            assert!(
                p <= 1_000_000_007
                    && d.len() == w
                    && w >= 5
                    && d.iter().all(|&x| x < p)
                    && d.iter().collect::<BTreeSet<_>>().len() == w
            );
            let max = 2 * w * w - 4 * w + 4;
            let mut expected = None;
            for arm in ["previous", "blocks", "selected"] {
                gb::read();
                let mut cost = Stages::default();
                let q = fixture(f, &d, p, t);
                let ext = external(&q);
                cost.record("target");
                let pts = evaluation::filter(&d, &ext, p);
                cost.record("enumeration");
                let s = pts.len();
                assert!(s <= max);
                let cols = evaluation::columns(w, &ext);
                cost.record("columns");
                let (method, out) = if arm == "blocks"
                    || (arm == "selected"
                        && s != max
                        && (s as u128).pow(2) > w as u128 * (4 * w as u128 - 2).pow(2))
                {
                    ("blocks", blocks::solve(&pts, &q, w, p, &cols, &mut cost))
                } else if arm == "selected" && s == max {
                    ("slices", boundary::solve(&d, &q, p, &cols, &mut cost))
                } else {
                    selected(&d, &q, p, &pts, &cols, &mut cost)
                };
                assert_eq!(gb::read(), [0; 3]);
                if arm == "previous" {
                    let old: Vec<_> = include_str!("../s4_grid_boundary_20261212/stages.tsv")
                        .lines()
                        .skip(1)
                        .filter_map(|line| {
                            let v: Vec<_> = line.split('\t').collect();
                            (v[0] == panel && v[1] == f && v[2] == a[3] && v[3] == "previous").then(
                                || (v[4], [v[5], v[6], v[7]].map(|x| x.parse::<u64>().unwrap())),
                            )
                        })
                        .collect();
                    assert_eq!(cost.0, old);
                    if panel == "old" {
                        check_pinned(f, w, method, &cost);
                        if !matches!(f, "maximal" | "interior") {
                            // The ten original snapshots also used streaming
                            // under the earlier budget in PR #2728.
                            assert!(stream::allowed(s, cols.len()));
                            let path =
                                format!("../s4_rank_profile_20261212/baseline/basis/{f}-{w}.basis");
                            assert_eq!(
                                format!("{out:?}\n"),
                                std::fs::read_to_string(path).unwrap()
                            );
                        }
                    }
                    expected = Some(out.clone());
                }
                assert_eq!(expected.as_ref(), Some(&out));
                check_basis(&out, &pts, w, p, &cols);
                println!(
                    "{panel}\t{f}\t{w}\t{arm}\t{method}\t{s}\t{}\t{}\t{}\t{}",
                    max - s,
                    out.len(),
                    cost.total(),
                    cost.1
                );
                for (label, [a, b, i]) in cost.0 {
                    eprintln!(
                        "{panel}\t{f}\t{w}\t{arm}\t{label}\t{a}\t{b}\t{i}\t{}",
                        a + b
                    );
                }
            }
        }
    }
}
