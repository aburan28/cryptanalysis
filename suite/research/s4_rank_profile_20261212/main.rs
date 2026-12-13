//! Fixed experiment. Run from the directory containing baseline/.
#[path = "baseline/evaluation.rs"]
mod evaluation;
mod matrix;
mod stream;
#[cfg(test)]
mod tests;
include!("field.rs");
include!("baseline/target.rs");
use matrix::{Field, Mat, Profile};
use std::collections::BTreeSet;

fn minimal_heads(cols: &[Exp], pivots: &[usize]) -> Vec<usize> {
    let standard: BTreeSet<Exp> = pivots.iter().map(|&j| cols[j]).collect();
    let mut heads = Vec::new();
    for (j, m) in cols.iter().enumerate() {
        if !standard.contains(m)
            && (0..3).all(|i| {
                let mut pred = *m;
                if pred[i] == 0 {
                    return true;
                }
                pred[i] -= 1;
                standard.contains(&pred)
            })
        {
            heads.push(j);
        }
    }
    heads
}

fn emit(f: &Field, cols: &[Exp], pivots: &[usize], heads: &[usize], coeff: &Mat) -> Vec<Poly> {
    heads
        .iter()
        .enumerate()
        .map(|(k, &j)| {
            let mut poly = vec![(cols[j].to_vec(), 1)];
            for (i, &h) in pivots.iter().enumerate().rev() {
                let c = coeff[(i, k)];
                if c != 0 {
                    assert!(h < j);
                    poly.push((cols[h].to_vec(), f.sub(0, c)));
                }
            }
            poly
        })
        .collect()
}

// Stages cover the complete construction, with inversion products included.
struct Run<'a> {
    family: &'a str,
    w: usize,
    arm: &'a str,
    total: u64,
    stages: Vec<[u64; 3]>,
    previous_splits: u64,
}
impl Run<'_> {
    fn record(&mut self, stage: &str, f: &Field) {
        self.charge(stage, f, gb::read());
    }
    fn charge(&mut self, stage: &str, f: &Field, cost: [u64; 3]) {
        let [a, m, i] = cost;
        let nodes = f.splits - self.previous_splits;
        self.previous_splits = f.splits;
        self.total += a + m;
        self.stages.push(cost);
        eprintln!(
            "{}\t{}\t{}\t{stage}\t{a}\t{m}\t{i}\t{}\t{nodes}",
            self.family,
            self.w,
            self.arm,
            a + m
        );
    }
}

fn measure(family: &str, d: &[u64], p: u64, t: u64, arm: &str) -> (Vec<Poly>, u64) {
    gb::read();
    let w = d.len();
    let mut run = Run {
        family,
        w,
        arm,
        total: 0,
        stages: Vec::new(),
        previous_splits: 0,
    };
    let mut f = Field::new(p, 32);
    let q = external(&symmetric(s4(t, p), p));
    run.record("target", &f);
    let pts = evaluation::filter(d, &q, p);
    let s = pts.len();
    run.record("enumeration", &f);
    let mut cols = evaluation::columns(w, &q);
    if arm == "pruned" {
        cols.retain(|e| e.iter().map(|&x| x as usize + 1).product::<usize>() <= s + 1);
    }
    run.record("columns", &f);
    let streaming = arm == "hybrid" && stream::allowed(s, cols.len());
    let basis = if streaming {
        let (out, build, solve) = stream::solve(&pts, &cols, p);
        run.charge("lazy_matrix", &f, build);
        run.charge("eliminate_and_emit", &f, solve);
        out
    } else {
        let matrix = evaluation::matrix(&pts, w, &cols, p);
        run.record("matrix", &f);
        if arm == "baseline" {
            let (out, visited) = evaluation::eliminate(&cols, matrix, p);
            assert_eq!(visited, s + out.len());
            run.record("eliminate_and_emit", &f);
            out
        } else {
            let a = Mat::from_fn(s, cols.len(), |i, j| matrix[j][i]);
            let prof = Profile::factor(&a, &mut f);
            assert_eq!(prof.pivots.len(), s);
            run.record("profile", &f);
            let heads = minimal_heads(&cols, &prof.pivots);
            let rhs = a.select(&(0..s).collect::<Vec<_>>(), &heads);
            let coeff = prof.coefficients(&rhs, &mut f);
            run.record("recover", &f);
            let out = emit(&f, &cols, &prof.pivots, &heads, &coeff);
            run.record("emit", &f);
            // Outside all scopes: verify each recovered combination against its
            // complete column, independently of the triangular solves.
            for i in 0..s {
                for j in 0..heads.len() {
                    let sum = prof
                        .pivots
                        .iter()
                        .enumerate()
                        .fold(0, |v, (k, &h)| (v + a[(i, h)] * coeff[(k, j)]) % p);
                    assert_eq!(sum, rhs[(i, j)]);
                }
            }
            out
        }
    };
    if arm == "baseline" || streaming {
        let expected: Vec<_> = include_str!("baseline/stages.tsv")
            .lines()
            .skip(1)
            .filter_map(|line| {
                let a: Vec<_> = line.split('\t').collect();
                (a[0] == family && a[1].parse::<usize>().unwrap() == w && a[2] == "evaluation")
                    .then(|| [a[4], a[5], a[6]].map(|s| s.parse::<u64>().unwrap()))
            })
            .collect();
        if streaming {
            assert_eq!(&run.stages[..3], &expected[..3]);
            assert_eq!(run.stages[4], expected[4]);
            assert_eq!(run.stages[3], [0, (s * (s + basis.len() - 1)) as u64, 0]);
        } else {
            assert_eq!(run.stages, expected);
        }
    }
    assert_eq!(run.stages.iter().map(|c| c[2]).sum::<u64>(), s as u64);
    let pinned = std::fs::read_to_string(format!("baseline/basis/{family}-{w}.basis")).unwrap();
    assert_eq!(format!("{basis:?}\n"), pinned);
    println!(
        "{family}\t{p}\t{t}\t{w}\t{arm}\t{}\t{s}\t{}\t{}\t{}\t{}",
        w * (w + 1) * (w + 2) / 6,
        cols.len(),
        basis.len(),
        f.splits,
        run.total
    );
    (basis, run.total)
}

fn main() {
    let hybrid = match std::env::args().skip(1).collect::<Vec<_>>().as_slice() {
        [] => false,
        [s] if s == "--hybrid" => true,
        _ => panic!("expected no arguments or --hybrid"),
    };
    println!(
        "family\tp\tt\tw\tarm\tN\torbits\tcolumns\theads\tseven_product_nodes\tadds_plus_muls"
    );
    eprintln!("family\tw\tarm\tstage\tadds\tmuls\tinversions\tadds_plus_muls\tseven_product_nodes");
    for row in include_str!("baseline/fixtures.tsv").lines().skip(1) {
        let col: Vec<_> = row.split('\t').collect();
        let p = col[1].parse().unwrap();
        let t = col[2].parse().unwrap();
        let d: Vec<u64> = col[4].split(',').map(|x| x.parse().unwrap()).collect();
        assert!(
            p <= 1_000_000_007
                && t < p
                && d.len() == col[3].parse().unwrap()
                && d.iter().all(|&x| x < p)
        );
        if hybrid {
            measure(col[0], &d, p, t, "hybrid");
            continue;
        }
        let (expected, _) = measure(col[0], &d, p, t, "baseline");
        for arm in ["profile", "pruned"] {
            let (got, _) = measure(col[0], &d, p, t, arm);
            assert_eq!(got, expected);
        }
    }
}
