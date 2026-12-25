//! Buchberger–Möller on a finite set in three variables. The quartic
//! support gives an a priori bound on both matrix dimensions.
use super::{addmod, gb, mulmod, Exp, Point, Poly};

pub fn filter(domain: &[u64], q: &Poly, p: u64) -> Vec<Point> {
    let mut keep = Vec::new();
    for (i, &x) in domain.iter().enumerate() {
        for (j, &y) in domain.iter().enumerate().skip(i) {
            let sum = addmod(x, y, p);
            let xy = mulmod(x, y, p);
            for &z in &domain[j..] {
                let e = [
                    addmod(sum, z, p),
                    addmod(xy, mulmod(sum, z, p), p),
                    mulmod(xy, z, p),
                ];
                let mut powers = [[1; 5]; 3];
                for k in 0..3 {
                    powers[k][1] = e[k];
                    for l in 2..5 {
                        powers[k][l] = mulmod(powers[k][l - 1], e[k], p);
                    }
                }
                let mut value = 0;
                for (a, c) in q {
                    let mut f = *c;
                    for k in 0..3 {
                        if a[k] > 0 {
                            f = mulmod(f, powers[k][a[k] as usize], p);
                        }
                    }
                    value = addmod(value, f, p);
                }
                if value == 0 {
                    keep.push(e);
                }
            }
        }
    }
    keep
}

fn divides(a: &[u32], b: &Exp) -> bool {
    a.iter().zip(b).all(|(x, y)| x <= y)
}

// Ascending grevlex. Keep the quartic head itself since it could be a
// minimal generator. Its proper multiples never can be minimal.
pub fn columns(w: usize, q: &Poly) -> Vec<Exp> {
    let lm = q
        .iter()
        .map(|(m, _)| m)
        .max_by_key(|m| {
            (
                super::degree(m),
                std::cmp::Reverse(m[2]),
                std::cmp::Reverse(m[1]),
            )
        })
        .unwrap();
    assert_eq!(super::degree(lm), 4);
    let mut monomials = Vec::new();
    for d in 0..=w as u32 {
        for k in (0..=d).rev() {
            for j in (0..=d - k).rev() {
                let m = [d - k - j, j, k];
                if d == 4 || !divides(lm, &m) {
                    monomials.push(m);
                }
            }
        }
    }
    assert_eq!(monomials.len(), 2 * w * w + 3);
    monomials
}

pub fn matrix(pts: &[Point], w: usize, cols: &[Exp], p: u64) -> Vec<Vec<u64>> {
    let mut a = vec![vec![0; pts.len()]; cols.len()];
    let mut powers = vec![vec![1; w + 1]; 3];
    for (j, &pt) in pts.iter().enumerate() {
        for k in 0..3 {
            powers[k][1] = pt[k];
            for l in 2..=w {
                powers[k][l] = mulmod(powers[k][l - 1], pt[k], p);
            }
        }
        for (i, m) in cols.iter().enumerate() {
            let mut v = 1;
            for k in 0..3 {
                if m[k] != 0 {
                    v = mulmod(v, powers[k][m[k] as usize], p);
                }
            }
            a[i][j] = v;
        }
    }
    a
}

struct Pivot {
    pos: usize,
    values: Vec<u64>,
    repr: Vec<u64>,
}

fn axpy(dst: &mut [u64], src: &[u64], f: u64, p: u64) {
    for (a, &b) in dst.iter_mut().zip(src) {
        if b != 0 {
            *a = addmod(*a, mulmod(f, b, p), p);
        }
    }
}

pub fn eliminate(cols: &[Exp], matrix: Vec<Vec<u64>>, p: u64) -> (Vec<Poly>, usize) {
    let mut pivots: Vec<Pivot> = Vec::new();
    let mut standard: Vec<Exp> = Vec::new();
    let mut out: Vec<Poly> = Vec::new();
    let mut visited = 0;
    for (&m, mut v) in cols.iter().zip(matrix) {
        if out.iter().any(|f| divides(&f[0].0, &m)) {
            continue;
        }
        visited += 1;
        // At every step v evaluates m plus the indicated combination of
        // previously selected monomials. The coefficient of m stays 1.
        let mut a = vec![0; standard.len() + 1];
        a[standard.len()] = 1;
        for pivot in &pivots {
            let c = v[pivot.pos];
            if c == 0 {
                continue;
            }
            let neg = addmod(0, p - c, p);
            v[pivot.pos] = 0;
            axpy(
                &mut v[pivot.pos + 1..],
                &pivot.values[pivot.pos + 1..],
                neg,
                p,
            );
            axpy(&mut a, &pivot.repr, neg, p);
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
                repr: a,
            });
            standard.push(m);
        } else {
            let mut f = vec![(m.to_vec(), 1)];
            for (&e, &b) in standard.iter().zip(&a).rev() {
                if b != 0 {
                    f.push((e.to_vec(), b));
                }
            }
            out.push(f);
        }
    }
    // Every tail is supported on standard monomials. No final polynomial
    // division or extra field arithmetic is necessary.
    assert_eq!(pivots.len(), pivots.first().map_or(0, |r| r.values.len()));
    (out, visited)
}
