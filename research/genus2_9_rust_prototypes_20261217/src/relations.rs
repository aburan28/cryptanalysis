//! Exact toy relation bookkeeping. Rows are formal linear relations; no
//! Jacobian class identity is inferred from a row in this module.

use crate::field::Fp;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LargePrimeClass {
    Full,
    One,
    Two,
    Rejected,
}

pub fn classify_large_primes(
    degrees: &[usize],
    base_degree: usize,
    lp_degree: usize,
    max_large: usize,
) -> LargePrimeClass {
    if degrees.iter().any(|&d| d == 0 || d > lp_degree) {
        return LargePrimeClass::Rejected;
    }
    let large = degrees.iter().filter(|&&d| d > base_degree).count();
    if large > max_large {
        return LargePrimeClass::Rejected;
    }
    match large {
        0 => LargePrimeClass::Full,
        1 => LargePrimeClass::One,
        2 => LargePrimeClass::Two,
        _ => LargePrimeClass::Rejected,
    }
}

pub fn rank(rows: &[Vec<u64>], field: Fp) -> Result<usize, &'static str> {
    let width = rows.first().map_or(0, Vec::len);
    if rows.iter().any(|r| r.len() != width) {
        return Err("ragged relation matrix");
    }
    let mut a = rows.to_vec();
    let mut r = 0;
    for c in 0..width {
        let Some(pivot) = (r..a.len()).find(|&i| a[i][c] % field.order() != 0) else {
            continue;
        };
        a.swap(r, pivot);
        let inv = field.inv(a[r][c]).ok_or("noninvertible pivot")?;
        for j in c..width {
            a[r][j] = field.mul(a[r][j], inv);
        }
        for i in 0..a.len() {
            if i == r {
                continue;
            }
            let factor = a[i][c];
            for j in c..width {
                a[i][j] = field.sub(a[i][j], field.mul(factor, a[r][j]));
            }
        }
        r += 1;
        if r == a.len() {
            break;
        }
    }
    Ok(r)
}

#[derive(Clone, Debug)]
pub struct FoldResult {
    pub rows: Vec<Vec<u64>>,
    pub orbit_sizes: Vec<usize>,
    pub original_rank: usize,
    pub folded_rank: usize,
}

/// Accepts a proposed scalar action on a toy subgroup. A real application
/// must separately prove the curve automorphism and its scalar action.
pub fn fold_rows(
    rows: &[Vec<u64>],
    permutation: &[usize],
    scalar_action: Option<u64>,
    field: Fp,
) -> Result<FoldResult, &'static str> {
    let scalar = scalar_action.ok_or("automorphism scalar action not supplied")? % field.order();
    let n = permutation.len();
    if n == 0 || rows.iter().any(|row| row.len() != n) {
        return Err("folding column count mismatch");
    }
    let mut sorted = permutation.to_vec();
    sorted.sort_unstable();
    if sorted != (0..n).collect::<Vec<_>>() {
        return Err("automorphism is not a column permutation");
    }
    let mut visited = vec![false; n];
    let mut column_orbit = vec![0; n];
    let mut weights = vec![0; n];
    let mut orbit_sizes = Vec::new();
    for start in 0..n {
        if visited[start] {
            continue;
        }
        let orbit = orbit_sizes.len();
        let mut current = start;
        let mut weight = 1;
        let mut count = 0;
        while !visited[current] {
            visited[current] = true;
            column_orbit[current] = orbit;
            weights[current] = weight;
            weight = field.mul(weight, scalar);
            count += 1;
            current = permutation[current];
        }
        if current != start || weight != 1 {
            return Err("scalar is inconsistent with column orbit");
        }
        orbit_sizes.push(count);
    }
    let mut folded = Vec::with_capacity(rows.len());
    for row in rows {
        let mut new_row = vec![0; orbit_sizes.len()];
        for (column, &coefficient) in row.iter().enumerate() {
            let orbit = column_orbit[column];
            new_row[orbit] = field.add(new_row[orbit], field.mul(coefficient, weights[column]));
        }
        folded.push(new_row);
    }
    Ok(FoldResult {
        original_rank: rank(rows, field)?,
        folded_rank: rank(&folded, field)?,
        rows: folded,
        orbit_sizes,
    })
}

/// A partial relation with one large prime is an edge to the base vertex 0;
/// two large primes give an edge between their place IDs. The cycle count
/// is the graph's nullity, not the independent rank of divisor relations.
pub fn graph_cycle_count(
    edges: &[(usize, usize)],
    vertex_cap: usize,
) -> Result<usize, &'static str> {
    if vertex_cap == 0
        || edges
            .iter()
            .any(|&(a, b)| a >= vertex_cap || b >= vertex_cap)
    {
        return Err("large-prime vertex cap exceeded");
    }
    let mut parent: Vec<_> = (0..vertex_cap).collect();
    fn root(parent: &mut [usize], a: usize) -> usize {
        if parent[a] != a {
            parent[a] = root(parent, parent[a]);
        }
        parent[a]
    }
    let mut cycles = 0;
    for &(a, b) in edges {
        let ra = root(&mut parent, a);
        let rb = root(&mut parent, b);
        if ra == rb {
            cycles += 1;
        } else {
            parent[ra] = rb;
        }
    }
    Ok(cycles)
}

/// Repeatedly remove columns of incidence degree zero or one and any row
/// incident to a degree-one column. This is a sparse-matrix core proxy, not
/// a linear-algebra complexity estimate.
pub fn incidence_two_core(rows: &[Vec<u64>]) -> Result<(usize, usize), &'static str> {
    let width = rows.first().map_or(0, Vec::len);
    if rows.iter().any(|row| row.len() != width) {
        return Err("ragged incidence matrix");
    }
    let mut live_rows: Vec<_> = rows.iter().map(|row| row.iter().any(|&v| v != 0)).collect();
    let mut live_columns = vec![true; width];
    loop {
        let mut changed = false;
        for column in 0..width {
            if !live_columns[column] {
                continue;
            }
            let incident: Vec<_> = rows
                .iter()
                .enumerate()
                .filter(|(i, row)| live_rows[*i] && row[column] != 0)
                .map(|(i, _)| i)
                .collect();
            if incident.len() <= 1 {
                live_columns[column] = false;
                if let Some(&row) = incident.first() {
                    live_rows[row] = false;
                }
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    Ok((
        live_rows.into_iter().filter(|&x| x).count(),
        live_columns.into_iter().filter(|&x| x).count(),
    ))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ColdCost {
    pub setup: u64,
    pub relation: u64,
    pub graph: u64,
    pub linear_algebra: u64,
    pub descent: u64,
    pub independent_rank: usize,
}

impl ColdCost {
    pub fn total(self) -> Option<u64> {
        self.setup
            .checked_add(self.relation)?
            .checked_add(self.graph)?
            .checked_add(self.linear_algebra)?
            .checked_add(self.descent)
    }
}

pub fn choose_cold(candidates: &[ColdCost], required_rank: usize) -> Option<usize> {
    candidates
        .iter()
        .enumerate()
        .filter(|(_, c)| c.independent_rank >= required_rank)
        .filter_map(|(i, c)| c.total().map(|total| (total, i)))
        .min()
        .map(|(_, i)| i)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classification_cycles_and_rank_are_distinct() {
        assert_eq!(
            classify_large_primes(&[1, 1, 2, 2], 1, 2, 2),
            LargePrimeClass::Two
        );
        assert_eq!(
            classify_large_primes(&[1, 2, 2, 2], 1, 2, 2),
            LargePrimeClass::Rejected
        );
        assert_eq!(graph_cycle_count(&[(0, 1), (1, 2), (2, 0)], 3), Ok(1));
        assert_eq!(
            graph_cycle_count(&[(0, 3)], 3),
            Err("large-prime vertex cap exceeded")
        );
        let f = Fp::new(7).unwrap();
        assert_eq!(rank(&[vec![1, 0], vec![2, 0], vec![0, 1]], f), Ok(2));
    }

    #[test]
    fn fold_requires_consistent_scalar() {
        let f = Fp::new(13).unwrap();
        let rows = vec![vec![1, 0, 0], vec![0, 1, 0], vec![0, 0, 1]];
        assert!(fold_rows(&rows, &[1, 2, 0], None, f).is_err());
        assert!(fold_rows(&rows, &[1, 2, 0], Some(2), f).is_err());
        let folded = fold_rows(&rows, &[1, 2, 0], Some(3), f).unwrap();
        assert_eq!(folded.orbit_sizes, [3]);
        assert_eq!(folded.original_rank, 3);
        assert_eq!(folded.folded_rank, 1);
    }

    #[test]
    fn cold_selector_requires_rank_and_checks_overflow() {
        let a = ColdCost {
            setup: 1,
            relation: 10,
            graph: 2,
            linear_algebra: 5,
            descent: 1,
            independent_rank: 2,
        };
        let b = ColdCost {
            setup: 2,
            relation: 4,
            graph: 1,
            linear_algebra: 3,
            descent: 1,
            independent_rank: 1,
        };
        assert_eq!(choose_cold(&[a, b], 2), Some(0));
        assert_eq!(choose_cold(&[a, b], 3), None);
        assert_eq!(
            ColdCost {
                setup: u64::MAX,
                ..a
            }
            .total(),
            None
        );
    }

    #[test]
    fn sparse_core_peels_singletons() {
        let rows = vec![
            vec![1, 1, 0, 0],
            vec![0, 1, 1, 0],
            vec![1, 0, 1, 0],
            vec![0, 0, 0, 1],
        ];
        assert_eq!(incidence_two_core(&rows), Ok((3, 3)));
        assert_eq!(incidence_two_core(&[vec![0, 0]]), Ok((0, 0)));
        assert!(incidence_two_core(&[vec![1], vec![1, 0]]).is_err());
    }
}
