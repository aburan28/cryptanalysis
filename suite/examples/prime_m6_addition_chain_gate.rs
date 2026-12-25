//! Exact low-degree Macaulay screen for the generic affine six-point chain.
//! Only the degree-3 truncation is tested. No DLP solver is asserted.
use std::collections::BTreeMap;

const V: usize = 30;
type Mon = [u8; V];
type Poly = BTreeMap<Mon, u64>;

#[derive(Default)]
struct Count {
    mul: u64,
    add: u64,
    inv_mul: u64,
}

fn term(p: &mut Poly, modulus: u64, c: i64, vars: &[usize]) {
    let mut m = [0u8; V];
    for &v in vars {
        m[v] += 1;
    }
    let c = c.rem_euclid(modulus as i64) as u64;
    let old = p.get(&m).copied().unwrap_or(0);
    let value = (old + c) % modulus;
    if value == 0 {
        p.remove(&m);
    } else {
        p.insert(m, value);
    }
}

fn pow(mut x: u64, mut e: u64, p: u64, count: &mut Count) -> u64 {
    let mut y = 1;
    while e > 0 {
        if e & 1 != 0 {
            y = y * x % p;
            count.inv_mul += 1;
        }
        x = x * x % p;
        count.inv_mul += 1;
        e >>= 1;
    }
    y
}

fn point_at_x(p: u64, a: u64, b: u64, x: u64) -> Option<(u64, u64)> {
    let mut no_count = Count::default();
    let rhs = (x * x % p * x + a * x + b) % p;
    if rhs == 0 {
        return Some((x, 0));
    }
    if pow(rhs, (p - 1) / 2, p, &mut no_count) == 1 {
        let mut y = pow(rhs, (p + 1) / 4, p, &mut no_count);
        if y & 1 == 1 {
            y = p - y;
        }
        return Some((x, y));
    }
    None
}

fn panel_points(p: u64, a: u64, b: u64, n: usize) -> (Vec<(u64, u64)>, (u64, u64)) {
    let g = (0..p).find_map(|x| point_at_x(p, a, b, x)).unwrap();
    let mut base = Vec::new();
    for x in 0..p / 3 {
        if let Some(pt) = point_at_x(p, a, b, x) {
            if pt != g {
                base.push(pt);
            }
        }
        if base.len() == n {
            break;
        }
    }
    assert_eq!(base.len(), n);
    let q = (2 * p / 3..p).find_map(|x| point_at_x(p, a, b, x)).unwrap();
    (base, q)
}

fn interpolation_degree(points: &[(u64, u64)], p: u64) -> usize {
    let mut coeff = vec![0u64; points.len()];
    let mut count = Count::default();
    for (i, &(xi, yi)) in points.iter().enumerate() {
        let mut poly = vec![1u64];
        let mut denom = 1u64;
        for (j, &(xj, _)) in points.iter().enumerate() {
            if i == j {
                continue;
            }
            let mut next = vec![0u64; poly.len() + 1];
            for (k, &v) in poly.iter().enumerate() {
                next[k] = (next[k] + p - v * xj % p) % p;
                next[k + 1] = (next[k + 1] + v) % p;
            }
            poly = next;
            denom = denom * ((xi + p - xj) % p) % p;
        }
        let weight = yi * pow(denom, p - 2, p, &mut count) % p;
        for (k, &v) in poly.iter().enumerate() {
            coeff[k] = (coeff[k] + weight * v) % p;
        }
    }
    for &(x, y) in points {
        let value = coeff.iter().rev().fold(0u64, |z, &c| (z * x + c) % p);
        assert_eq!(value, y, "signed interpolation mismatch");
    }
    coeff.iter().rposition(|&x| x != 0).unwrap_or(0)
}

fn equations(p: u64, a: u64, b: u64, q: (u64, u64)) -> Vec<(Poly, u8)> {
    let mut out = Vec::new();
    for i in 0..6 {
        let mut e = Poly::new();
        term(&mut e, p, 1, &[6 + i, 6 + i]);
        term(&mut e, p, -1, &[i, i, i]);
        term(&mut e, p, -(a as i64), &[i]);
        term(&mut e, p, -(b as i64), &[]);
        out.push((e, 3));
    }
    for j in 0..5 {
        let lx = if j == 0 { 0 } else { 12 + j - 1 };
        let ly = if j == 0 { 6 } else { 16 + j - 1 };
        let rx = j + 1;
        let ry = 6 + j + 1;
        let lambda = 20 + j;
        let witness = 25 + j;
        let ox = if j < 4 { Some(12 + j) } else { None };
        let oy = if j < 4 { Some(16 + j) } else { None };
        let mut e = Poly::new();
        term(&mut e, p, 1, &[lambda, lx]);
        term(&mut e, p, -1, &[lambda, rx]);
        term(&mut e, p, -1, &[ly]);
        term(&mut e, p, 1, &[ry]);
        out.push((e, 2));
        let mut e = Poly::new();
        term(&mut e, p, 1, &[lambda, lambda]);
        term(&mut e, p, -1, &[lx]);
        term(&mut e, p, -1, &[rx]);
        if let Some(v) = ox {
            term(&mut e, p, -1, &[v]);
        } else {
            term(&mut e, p, -(q.0 as i64), &[]);
        }
        out.push((e, 2));
        let mut e = Poly::new();
        term(&mut e, p, 1, &[lambda, lx]);
        if let Some(v) = ox {
            term(&mut e, p, -1, &[lambda, v]);
        } else {
            term(&mut e, p, -(q.0 as i64), &[lambda]);
        }
        term(&mut e, p, -1, &[ly]);
        if let Some(v) = oy {
            term(&mut e, p, -1, &[v]);
        } else {
            term(&mut e, p, -(q.1 as i64), &[]);
        }
        out.push((e, 2));
        let mut e = Poly::new();
        term(&mut e, p, 1, &[witness, lx]);
        term(&mut e, p, -1, &[witness, rx]);
        term(&mut e, p, -1, &[]);
        out.push((e, 2));
    }
    out
}

fn scale(row: &mut Poly, p: u64, factor: u64, count: &mut Count) {
    for v in row.values_mut() {
        *v = *v * factor % p;
        count.mul += 1;
    }
}

fn subtract(row: &mut Poly, pivot: &Poly, p: u64, factor: u64, count: &mut Count) {
    for (m, &v) in pivot {
        let delta = factor * v % p;
        count.mul += 1;
        let old = row.get(m).copied().unwrap_or(0);
        let next = (old + p - delta) % p;
        count.add += 1;
        if next == 0 {
            row.remove(m);
        } else {
            row.insert(*m, next);
        }
    }
}

fn rank(mut rows: Vec<Poly>, p: u64) -> (usize, Count, usize) {
    let mut pivots: BTreeMap<Mon, Poly> = BTreeMap::new();
    let mut count = Count::default();
    let mut peak_terms = 0;
    for mut row in rows.drain(..) {
        while let Some((&lead, &lc)) = row.last_key_value() {
            if let Some(pivot) = pivots.get(&lead) {
                subtract(&mut row, pivot, p, lc, &mut count);
            } else {
                let inv = pow(lc, p - 2, p, &mut count);
                scale(&mut row, p, inv, &mut count);
                peak_terms += row.len();
                pivots.insert(lead, row);
                break;
            }
        }
    }
    (pivots.len(), count, peak_terms)
}

fn rows_at_three(polys: &[(Poly, u8)]) -> Vec<Poly> {
    let mut rows = Vec::new();
    for (poly, degree) in polys {
        rows.push(poly.clone());
        if *degree == 2 {
            for v in 0..V {
                let mut row = Poly::new();
                for (&m, &c) in poly {
                    let mut n = m;
                    n[v] += 1;
                    row.insert(n, c);
                }
                rows.push(row);
            }
        }
    }
    rows
}

fn main() {
    let panel = [
        (4099, 4073, 9, 3368, 1303, 84),
        (65519, 65831, 14, 35217, 65113, 2926),
        (131071, 131009, 15, 35095, 108302, 4972),
        (524287, 524497, 19, 45093, 323012, 26007),
    ];
    println!("p,r,n,support,p_rel,query_x,query_y,signed_interpolation_degree,rows_d3,cols_d3,rank_d3,fp_mul,fp_add,inv_mul,peak_pivot_terms,x_membership_degree,dense_cols_at_x_membership,certified_relations,effective_cost");
    for (p, r, n, a, b, support) in panel {
        let (base, q) = panel_points(p, a, b, n);
        let interp_degree = interpolation_degree(&base, p);
        let eqs = equations(p, a, b, q);
        let rows = rows_at_three(&eqs);
        let nrows = rows.len();
        let (rk, counts, peak) = rank(rows, p);
        let dense = (1..=V).fold(1u128, |acc, k| acc * (n as u128 + k as u128) / k as u128);
        println!("{p},{r},{n},{support},{:.9},{},{},{interp_degree},{nrows},5456,{rk},{},{},{},{peak},{n},{dense},0,infinity", support as f64/r as f64,q.0,q.1,counts.mul,counts.add,counts.inv_mul);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn eval(poly: &Poly, values: &[u64; V], p: u64) -> u64 {
        poly.iter().fold(0, |total, (m, c)| {
            let mut value = *c;
            for (e, x) in m.iter().zip(values.iter()) {
                for _ in 0..*e {
                    value = value * x % p;
                }
            }
            (total + value) % p
        })
    }

    #[test]
    fn chain_equations_accept_and_reject_generic_witness() {
        let (p, a, b) = (4099, 3368, 1303);
        let mut no_count = Count::default();
        let mut points = Vec::new();
        for x in 0..p {
            let rhs = (x * x % p * x + a * x + b) % p;
            if rhs != 0 && pow(rhs, (p - 1) / 2, p, &mut no_count) == 1 {
                points.push((x, pow(rhs, (p + 1) / 4, p, &mut no_count)));
            }
            if points.len() == 20 {
                break;
            }
        }
        let mut values = [0u64; V];
        let mut chosen = Vec::new();
        let mut acc = points[0];
        chosen.push(acc);
        for j in 0..5 {
            let candidate = points
                .iter()
                .copied()
                .find(|&(x, _)| x != acc.0 && !chosen.iter().any(|&(u, _)| u == x))
                .unwrap();
            let numerator = (candidate.1 + p - acc.1) % p;
            let denominator = (candidate.0 + p - acc.0) % p;
            let inv = pow(denominator, p - 2, p, &mut no_count);
            let lambda = numerator * inv % p;
            let next_x = (lambda * lambda + 2 * p - acc.0 - candidate.0) % p;
            let next_y = (lambda * ((acc.0 + p - next_x) % p) + p - acc.1) % p;
            values[20 + j] = lambda;
            values[25 + j] = p - inv;
            if j < 4 {
                values[12 + j] = next_x;
                values[16 + j] = next_y;
            }
            chosen.push(candidate);
            acc = (next_x, next_y);
        }
        for (i, &(x, y)) in chosen.iter().enumerate() {
            values[i] = x;
            values[6 + i] = y;
        }
        let eqs = equations(p, a, b, acc);
        for (i, (e, _)) in eqs.iter().enumerate() {
            assert_eq!(
                eval(e, &values, p),
                0,
                "equation {i}, chosen={chosen:?}, target={acc:?}"
            );
        }
        values[20] = (values[20] + 1) % p;
        assert!(eqs.iter().any(|(e, _)| eval(e, &values, p) != 0));
    }
    #[test]
    fn full_low_degree_row_count() {
        let e = equations(4099, 3368, 1303, (10, 20));
        assert_eq!(e.len(), 26);
        assert_eq!(rows_at_three(&e).len(), 626);
    }
    #[test]
    fn rank_handles_duplicate_rows() {
        let mut e = Poly::new();
        term(&mut e, 101, 1, &[0]);
        let (r, _, _) = rank(vec![e.clone(), e], 101);
        assert_eq!(r, 1);
    }
}
