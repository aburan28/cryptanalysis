//! A small-solution path. The switch is a proof budget, not a time estimate.
use super::{addmod, gb, mulmod, Exp, Point, Poly};
use std::collections::BTreeMap;

pub fn allowed(s: usize, columns: usize) -> bool {
    // Both powers fit for any matrix materializable on the tested platform.
    // Fall back to the unconditional recursive bound on overflow.
    match (
        (s as u128).checked_pow(3),
        7u128.checked_pow(columns.ilog2()),
    ) {
        (Some(cost), Some(limit)) => cost <= limit,
        _ => false,
    }
}

struct Pivot {
    pos: usize,
    values: Vec<u64>,
    coeffs: Vec<u64>,
}

fn accumulate(cost: &mut [u64; 3]) {
    for (v, c) in cost.iter_mut().zip(gb::read()) {
        *v += c;
    }
}

// Same scalar pivot policy and arithmetic convention as the pinned evaluation.rs.
// The evaluation of a child is built from its parent's unreduced vector.
pub fn solve(points: &[Point], cols: &[Exp], p: u64) -> (Vec<Poly>, [u64; 3], [u64; 3]) {
    let mut sources = BTreeMap::<Exp, Vec<u64>>::new();
    let mut standard = Vec::<Exp>::new();
    let mut pivots = Vec::<Pivot>::new();
    let mut out = Vec::<Poly>::new();
    let (mut matrix, mut solve) = ([0; 3], [0; 3]);
    assert_eq!(gb::read(), [0; 3]);
    for &m in cols {
        // A minimal head and a standard monomial have only standard
        // immediate predecessors. Each was processed in an earlier degree.
        let mut parent = None;
        let eligible = (0..3).all(|i| {
            if m[i] == 0 {
                return true;
            }
            let mut prev = m;
            prev[i] -= 1;
            parent = Some((i, prev));
            sources.contains_key(&prev)
        });
        if !eligible {
            continue;
        }
        let raw = if let Some((i, prev)) = parent {
            sources[&prev]
                .iter()
                .zip(points)
                .map(|(&v, e)| mulmod(v, e[i], p))
                .collect()
        } else {
            vec![1; points.len()]
        };
        accumulate(&mut matrix);
        let mut v = raw.clone();
        let mut a = vec![0; standard.len() + 1];
        a[standard.len()] = 1;
        for pivot in &pivots {
            let c = v[pivot.pos];
            if c == 0 {
                continue;
            }
            let minus = addmod(0, p - c, p);
            v[pivot.pos] = 0;
            let skip = pivot.pos + 1;
            for (x, &y) in v[skip..]
                .iter_mut()
                .zip(&pivot.values[skip..])
                .chain(a.iter_mut().zip(&pivot.coeffs))
            {
                if y != 0 {
                    *x = addmod(*x, mulmod(minus, y, p), p);
                }
            }
        }
        if let Some(pos) = v.iter().position(|&x| x != 0) {
            let inv = gb::invmod(v[pos], p);
            for x in v.iter_mut().chain(a.iter_mut()) {
                if *x != 0 {
                    *x = mulmod(*x, inv, p);
                }
            }
            pivots.push(Pivot {
                pos,
                values: v,
                coeffs: a,
            });
            sources.insert(m, raw);
            standard.push(m);
        } else {
            let mut f = vec![(m.to_vec(), 1)];
            for (&b, &c) in standard.iter().zip(&a).rev() {
                if c != 0 {
                    f.push((b.to_vec(), c));
                }
            }
            out.push(f);
        }
        accumulate(&mut solve);
    }
    assert_eq!(standard.len(), points.len());
    (out, matrix, solve)
}
