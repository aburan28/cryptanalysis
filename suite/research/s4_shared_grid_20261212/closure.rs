//! Degree-bounded linear algebra on a finite interpolation grid.
use super::{addmod, gb, mulmod, Exp, Poly, ORDER};
use std::collections::{BTreeMap, VecDeque};

type Row = Vec<(usize, u64)>;

pub struct Certificate {
    pub basis: Vec<Poly>,
    pub columns: usize,
    pub rank: usize,
    pub rows_tried: usize,
}

// Columns go from largest to smallest monomial in grevlex order.
fn monomials(bound: u32) -> Vec<Exp> {
    let mut cols = Vec::new();
    for k in (0..=bound).rev() {
        for r in 0..=k {
            for v in 0..=k - r {
                cols.push([k - r - v, v, r]);
            }
        }
    }
    cols
}

pub fn compute(grid: &[Poly], q: &Poly, w: u32, p: u64) -> Certificate {
    let cols = monomials(w);
    let index: BTreeMap<_, _> = cols.iter().enumerate().map(|(j, &e)| (e, j)).collect();
    let encode = |f: &Poly| -> Row {
        f.iter()
            .map(|(e, c)| (index[&[e[0], e[1], e[2]]], *c))
            .collect()
    };
    let mut pivots = vec![Row::new(); cols.len()];
    for g in grid {
        let row = encode(g);
        let (j, c) = row[0];
        assert!(j < grid.len() && c == 1 && pivots[j].is_empty());
        assert!(row.windows(2).all(|a| a[0].0 < a[1].0));
        pivots[j] = row;
    }
    assert_eq!(grid.len(), ((w + 1) * (w + 2) / 2) as usize);
    let shift: Vec<[usize; 3]> = cols
        .iter()
        .skip(grid.len())
        .map(|&m| {
            std::array::from_fn(|k| {
                let mut e = m;
                e[k] += 1;
                index[&e]
            })
        })
        .collect();
    // Every new pivot below the border is multiplied once in each variable.
    // A queued row is represented by its parent pivot and the variable.
    let mut queue = VecDeque::new();
    let mut row = vec![0; cols.len()];
    for (j, c) in encode(q) {
        row[j] = c;
    }
    let mut rows_tried = grid.len();
    loop {
        rows_tried += 1;
        for i in 0..row.len() {
            let c = row[i];
            if c == 0 {
                continue;
            }
            if pivots[i].is_empty() {
                assert!(i >= grid.len());
                let inv = gb::invmod(c, p);
                pivots[i] = (i..row.len())
                    .filter(|&j| row[j] != 0)
                    .map(|j| (j, mulmod(row[j], inv, p)))
                    .collect();
                for k in 0..3 {
                    queue.push_back((i, k));
                }
                break;
            }
            let neg = addmod(0, p - c, p); // one negation, as in F4
            row[i] = 0;
            for &(j, v) in &pivots[i][1..] {
                row[j] = addmod(row[j], mulmod(neg, v, p), p);
            }
        }
        let Some((i, k)) = queue.pop_front() else {
            break;
        };
        row.fill(0);
        for &(j, c) in &pivots[i] {
            row[shift[j - grid.len()][k]] = c;
        }
    }
    let rows: Vec<Poly> = pivots
        .into_iter()
        .filter(|r| !r.is_empty())
        .map(|r| r.into_iter().map(|(j, c)| (cols[j].to_vec(), c)).collect())
        .collect();
    let basis = gb::interreduce(&rows, p, ORDER);
    Certificate {
        basis,
        columns: cols.len(),
        rank: rows.len(),
        rows_tried,
    }
}
