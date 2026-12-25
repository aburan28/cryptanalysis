//! Exact quadratic-displacement identity and explicit triple-lookup cost gate.
use std::collections::HashSet;

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
enum Point {
    O,
    P(u64, u64),
}
#[derive(Clone, Copy)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    n: usize,
}
#[derive(Default)]
struct Ops {
    m: u64,
    s: u64,
    a: u64,
    i: u64,
    leg: u64,
    sqrt: u64,
    reject: u64,
    ga: u64,
}
fn addf(x: u64, y: u64, p: u64, o: &mut Ops) -> u64 {
    o.a += 1;
    (x + y) % p
}
fn subf(x: u64, y: u64, p: u64, o: &mut Ops) -> u64 {
    o.a += 1;
    (x + p - y) % p
}
fn mulf(x: u64, y: u64, p: u64, o: &mut Ops) -> u64 {
    o.m += 1;
    x * y % p
}
fn sqrf(x: u64, p: u64, o: &mut Ops) -> u64 {
    o.s += 1;
    x * x % p
}
fn pow(mut x: u64, mut e: u64, p: u64, o: &mut Ops) -> u64 {
    let mut z = 1;
    while e > 0 {
        if e & 1 != 0 {
            z = mulf(z, x, p, o);
        }
        e >>= 1;
        if e > 0 {
            x = sqrf(x, p, o);
        }
    }
    z
}
fn inv(x: u64, p: u64, o: &mut Ops) -> u64 {
    assert_ne!(x, 0);
    o.i += 1;
    pow(x, p - 2, p, o)
}
fn point_at_x(c: Curve, x: u64, o: &mut Ops) -> Option<Point> {
    let x2 = sqrf(x, c.p, o);
    let x3 = mulf(x2, x, c.p, o);
    let ax = mulf(c.a, x, c.p, o);
    let v = addf(addf(x3, ax, c.p, o), c.b, c.p, o);
    if v == 0 {
        return Some(Point::P(x, 0));
    }
    o.leg += 1;
    if pow(v, (c.p - 1) / 2, c.p, o) != 1 {
        return None;
    }
    o.sqrt += 1;
    let mut y = pow(v, (c.p + 1) / 4, c.p, o);
    assert_eq!(sqrf(y, c.p, o), v);
    if y & 1 != 0 {
        y = c.p - y;
    }
    Some(Point::P(x, y))
}
fn ec_add(c: Curve, q: Point, z: Point, o: &mut Ops) -> Point {
    o.ga += 1;
    match (q, z) {
        (Point::O, v) | (v, Point::O) => v,
        (Point::P(x, y), Point::P(u, v)) => {
            if x == u && (y + v) % c.p == 0 {
                return Point::O;
            }
            let slope = if x == u {
                let x2 = sqrf(x, c.p, o);
                let num = addf(mulf(3, x2, c.p, o), c.a, c.p, o);
                let den = mulf(2, y, c.p, o);
                mulf(num, inv(den, c.p, o), c.p, o)
            } else {
                let num = subf(v, y, c.p, o);
                let den = subf(u, x, c.p, o);
                mulf(num, inv(den, c.p, o), c.p, o)
            };
            let xx = subf(subf(sqrf(slope, c.p, o), x, c.p, o), u, c.p, o);
            let yy = subf(mulf(slope, subf(x, xx, c.p, o), c.p, o), y, c.p, o);
            Point::P(xx, yy)
        }
    }
}
fn scalar(c: Curve, mut k: u64, mut q: Point, o: &mut Ops) -> Point {
    let mut z = Point::O;
    while k > 0 {
        if k & 1 != 0 {
            z = ec_add(c, z, q, o)
        }
        k >>= 1;
        if k > 0 {
            q = ec_add(c, q, q, o)
        }
    }
    z
}
fn row_factors(c: Curve, point: Point, o: &mut Ops) -> [u64; 4] {
    let Point::P(x, y) = point else { panic!("base point at infinity") };
    let x2 = sqrf(x, c.p, o);
    [
        addf(x2, c.a, c.p, o),
        x,
        addf(mulf(c.a, x, c.p, o), (2 * c.b) % c.p, c.p, o),
        subf(0, mulf(2, y, c.p, o), c.p, o),
    ]
}
fn displacement_num(row: [u64; 4], col: Point, c: Curve, o: &mut Ops) -> u64 {
    let Point::P(x, y) = col else { panic!("column at infinity") };
    let x2 = sqrf(x, c.p, o);
    let mut z = mulf(row[0], x, c.p, o);
    z = addf(z, mulf(row[1], x2, c.p, o), c.p, o);
    z = addf(z, row[2], c.p, o);
    addf(z, mulf(row[3], y, c.p, o), c.p, o)
}
fn matrix_rank(mut a: Vec<Vec<u64>>, p: u64, o: &mut Ops) -> usize {
    let n = a.len();
    let mut rank = 0;
    for col in 0..n {
        let Some(pivot) = (rank..n).find(|&i| a[i][col] != 0) else {
            continue;
        };
        a.swap(rank, pivot);
        let scale = inv(a[rank][col], p, o);
        for j in col..n {
            a[rank][j] = mulf(a[rank][j], scale, p, o)
        }
        for i in rank + 1..n {
            let factor = a[i][col];
            if factor == 0 {
                continue;
            }
            for j in col..n {
                a[i][j] = subf(a[i][j], mulf(factor, a[rank][j], p, o), p, o)
            }
        }
        rank += 1;
        if rank == n {
            break;
        }
    }
    rank
}
fn run(c: Curve) {
    let mut base_ops = Ops::default();
    let mut found = Vec::new();
    for x in 0..c.p / 3 {
        if found.len() == c.n + 1 {
            break;
        }
        match point_at_x(c, x, &mut base_ops) {
            Some(q) => found.push(q),
            None => base_ops.reject += 1,
        }
    }
    assert_eq!(found.len(), c.n + 1);
    let g = found.remove(0);
    let mut membership_ops = Ops::default();
    assert_eq!(scalar(c, c.r, g, &mut membership_ops), Point::O);
    let base = found;
    let mut kernel_ops = Ops::default();
    let mut matrix = vec![vec![0u64; c.n]; c.n];
    for i in 0..c.n {
        for j in 0..c.n {
            let s = ec_add(c, base[i], base[j], &mut kernel_ops);
            matrix[i][j] = match s {
                Point::O => panic!("frozen base has an opposite pair"),
                Point::P(x, _) => x,
            }
        }
    }
    let k00 = matrix[0][0];
    let k01 = matrix[0][1];
    let mut factor_ops = Ops::default();
    let rows: Vec<_> = base.iter().map(|&q| row_factors(c, q, &mut factor_ops)).collect();
    let mut reconstruct_ops = Ops::default();
    let mut verify_ops = Ops::default();
    let mut identity_failures = 0u64;
    let mut diagonal_zeroes = 0u64;
    for i in 0..c.n {
        for j in 0..c.n {
            let value = displacement_num(rows[i], base[j], c, &mut reconstruct_ops);
            if i == j {
                if value == 0 { diagonal_zeroes += 1 } else { identity_failures += 1 }
                continue;
            }
            let (Point::P(xi, _), Point::P(xj, _)) = (base[i], base[j]) else { unreachable!() };
            assert_ne!(xi, xj);
            let dx = subf(xi, xj, c.p, &mut verify_ops);
            let lhs = mulf(sqrf(dx, c.p, &mut verify_ops), matrix[i][j], c.p, &mut verify_ops);
            if lhs != value { identity_failures += 1 }
        }
    }
    assert_eq!(identity_failures, 0);
    assert_eq!(diagonal_zeroes as usize, c.n);
    let mut pair_ops = Ops::default();
    let mut pairs = vec![vec![Point::O; c.n]; c.n];
    for i in 0..c.n {
        for j in i + 1..c.n {
            pairs[i][j] = ec_add(c, base[i], base[j], &mut pair_ops);
        }
    }
    let mut triple_ops = Ops::default();
    let mut triple_count = 0u64;
    for i in 0..c.n {
        for j in i + 1..c.n {
            for k in j + 1..c.n {
                let _triple = ec_add(c, pairs[i][j], base[k], &mut triple_ops);
                triple_count += 1;
            }
        }
    }
    let mut rank_ops = Ops::default();
    let rank = matrix_rank(matrix, c.p, &mut rank_ops);
    let mut sum_ops = Ops::default();
    let mut support = HashSet::new();
    let mut words = 0u64;
    for a in 0..c.n {
        for b in a + 1..c.n {
            for d in b + 1..c.n {
                for e in d + 1..c.n {
                    for f in e + 1..c.n {
                        for h in f + 1..c.n {
                            let ids = [a, b, d, e, f, h];
                            let mut s = Point::O;
                            for &i in &ids {
                                s = ec_add(c, s, base[i], &mut sum_ops)
                            }
                            support.insert(s);
                            words += 1
                        }
                    }
                }
            }
        }
    }
    println!("{{\"p\":{},\"r\":{},\"n\":{},\"rank\":{},\"k00\":{},\"k01\":{},\"matrix_entries\":{},\"six_words\":{},\"support\":{},\"base_rejected\":{},\"base_legendre\":{},\"base_sqrt\":{},\"base_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"kernel_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{},\"ga\":{}}},\"rank_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"sum_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{},\"ga\":{}}},\"retained_records\":{}}}",c.p,c.r,c.n,rank,k00,k01,c.n*c.n,words,support.len(),base_ops.reject,base_ops.leg,base_ops.sqrt,base_ops.m,base_ops.s,base_ops.a,base_ops.i,kernel_ops.m,kernel_ops.s,kernel_ops.a,kernel_ops.i,kernel_ops.ga,rank_ops.m,rank_ops.s,rank_ops.a,rank_ops.i,sum_ops.m,sum_ops.s,sum_ops.a,sum_ops.i,sum_ops.ga,c.n*c.n+support.len());
    println!("{{\"kind\":\"displacement\",\"p\":{},\"r\":{},\"n\":{},\"identity_failures\":{},\"diagonal_zeroes\":{},\"triple_entries\":{},\"scan_floor_n_rows\":{:.3},\"factor_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"reconstruct_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"pair_setup_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"triple_trial_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}}}}",
        c.p,c.r,c.n,identity_failures,diagonal_zeroes,triple_count,
        (c.n as f64)*(triple_count as f64)*(c.r as f64)/(support.len() as f64),
        factor_ops.m,factor_ops.s,factor_ops.a,factor_ops.i,
        reconstruct_ops.m,reconstruct_ops.s,reconstruct_ops.a,reconstruct_ops.i,
        pair_ops.m,pair_ops.s,pair_ops.a,pair_ops.i,
        triple_ops.m,triple_ops.s,triple_ops.a,triple_ops.i);
}
fn main() {
    for c in [
        Curve {
            p: 4099,
            a: 3368,
            b: 1303,
            r: 4073,
            n: 20,
        },
        Curve {
            p: 65519,
            a: 35217,
            b: 65113,
            r: 65831,
            n: 24,
        },
        Curve {
            p: 131071,
            a: 35095,
            b: 108302,
            r: 131009,
            n: 28,
        },
        Curve {
            p: 524287,
            a: 45093,
            b: 323012,
            r: 524497,
            n: 30,
        },
    ] {
        run(c)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exceptional_branches() {
        let c = Curve {
            p: 4099,
            a: 3368,
            b: 1303,
            r: 4073,
            n: 20,
        };
        let mut o = Ops::default();
        let q = (0..c.p).find_map(|x| point_at_x(c, x, &mut o)).unwrap();
        let neg = match q {
            Point::P(x, y) => Point::P(x, (c.p - y) % c.p),
            Point::O => unreachable!(),
        };
        assert_eq!(ec_add(c, q, Point::O, &mut o), q);
        assert_eq!(ec_add(c, q, neg, &mut o), Point::O);
        assert_eq!(ec_add(c, q, q, &mut o), scalar(c, 2, q, &mut o));
        let c2 = Curve {
            p: 4099,
            a: 1,
            b: 0,
            r: 0,
            n: 0,
        };
        assert_eq!(ec_add(c2, Point::P(0, 0), Point::P(0, 0), &mut o), Point::O);
    }
}
