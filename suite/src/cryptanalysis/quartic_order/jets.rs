//! Local equations at the rational bitangent.
use super::{
    basis, geometry, one, reduce,
    restriction::families,
    translation::{coord, lines},
    triples::{det, extend},
    unit, z, Curve, Row, Space, N,
};
type S = [N; 4];
fn constant(x: N) -> S {
    [x, z(), z(), z()]
}
fn add(a: &S, b: &S, p: &N) -> S {
    std::array::from_fn(|i| (&a[i] + &b[i]) % p)
}
fn sub(a: &S, b: &S, p: &N) -> S {
    std::array::from_fn(|i| (&a[i] + p - &b[i]) % p)
}
fn mul(a: &S, b: &S, p: &N) -> S {
    std::array::from_fn(|i| (0..=i).map(|j| &a[j] * &b[i - j]).sum::<N>() % p)
}
fn pow(a: &S, n: usize, p: &N) -> S {
    (0..n).fold(constant(one()), |r, _| mul(&r, a, p))
}
fn inv(a: &S, p: &N) -> S {
    let mut b = constant(a[0].modinv(p).unwrap());
    for i in 1..4 {
        b[i] = (p - &mul(a, &b, p)[i]) * &b[0] % p;
    }
    assert_eq!(mul(a, &b, p), constant(one()));
    b
}
fn eval(c: &Curve, x: &S, y: &S) -> S {
    let p = &c.p;
    c.terms.iter().fold(constant(z()), |r, (i, j, k)| {
        add(
            &r,
            &mul(
                &constant(k.clone()),
                &mul(&pow(x, *i, p), &pow(y, *j, p), p),
                p,
            ),
            p,
        )
    })
}
fn local(c: &Curve, a: &N, b: &N, dx: bool) -> (S, S) {
    let p = &c.p;
    let mut x = constant(a.clone());
    let mut y = constant(b.clone());
    let dep = if dx { &mut y } else { &mut x };
    dep[1] = one();
    let scale = eval(c, &x, &y)[1].modinv(p).unwrap();
    x[1] = if dx { one() } else { z() };
    y[1] = if dx { z() } else { one() };
    for i in 1..4 {
        let d = (p - &eval(c, &x, &y)[i]) * &scale % p;
        if dx {
            y[i] = d;
        } else {
            x[i] = d;
        }
    }
    assert_eq!(eval(c, &x, &y), constant(z()));
    (x, y)
}
fn entries(c: &Curve, u: &[Space], h: &Space, y0: &N, x: &S, y: &S) -> Vec<[S; 4]> {
    let p = &c.p;
    let line = sub(y, &constant(y0.clone()), p);
    let form = |d, v: &Row| {
        basis(d)
            .iter()
            .zip(v)
            .fold(constant(z()), |s, (&(i, j), k)| {
                add(
                    &s,
                    &mul(
                        &constant(k.clone()),
                        &mul(&pow(x, i, p), &pow(y, j, p), p),
                        p,
                    ),
                    p,
                )
            })
    };
    let mut out = vec![[
        line.clone(),
        mul(&line, x, p),
        mul(&line, y, p),
        constant(one()),
    ]];
    for (v, w) in u.iter().zip(h) {
        let f = form(3, &v[0]);
        let g = form(3, &v[1]);
        out.push([
            mul(&line, &f, p),
            mul(&line, &g, p),
            form(4, w),
            pow(&inv(&f, p), 2, p),
        ]);
    }
    out
}
fn product(a: &[S; 4], b: &[S; 4], c: &[S; 4], p: &N) -> S {
    let mut d = constant(z());
    for i in 0..3 {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        let t = sub(&mul(&b[j], &c[k], p), &mul(&b[k], &c[j], p), p);
        d = add(&d, &mul(&a[i], &t, p), p);
    }
    mul(&pow(&d, 3, p), &mul(&mul(&a[3], &b[3], p), &c[3], p), p)
}
fn jets(c: &Curve, points: &[(S, S); 3], y0: &N) -> Space {
    let p = &c.p;
    let u = families(p);
    let h: Space = u
        .iter()
        .map(|v| extend(c, v, &points[2].0[0], y0))
        .collect();
    let t = points.each_ref().map(|(x, y)| entries(c, &u, &h, y0, x, y));
    let mut equations = vec![];
    for (i, j) in basis(3) {
        let mut row: Row = basis(3)
            .iter()
            .map(|&(a, b)| N::from(i.pow(a as u32) * j.pow(b as u32)))
            .collect();
        let scale = |r: &[S; 4], k: usize| {
            r.each_ref()
                .map(|v| std::array::from_fn(|n| (&v[n] * k.pow(n as u32)) % p))
        };
        for l in 0..27 {
            row.extend(product(
                &t[0][l],
                &scale(&t[1][l], i),
                &scale(&t[2][l], j),
                p,
            ));
        }
        equations.push(row);
    }
    let (r, piv) = reduce(equations, p);
    assert_eq!(piv, (0..10).collect::<Vec<_>>());
    (0..27)
        .map(|l| {
            let mut v = vec![];
            for n in 0..4 {
                for (k, (i, j)) in basis(3).into_iter().enumerate() {
                    let x = &r[k][10 + 4 * l + n];
                    if i + j <= n {
                        v.push(x.clone());
                    } else {
                        assert_eq!(x, &z());
                    }
                }
            }
            v
        })
        .collect()
}
fn combine(v: &Row, t: &Space, p: &N) -> Row {
    (0..20)
        .map(|j| v.iter().zip(t).map(|(x, r)| x * &r[j]).sum::<N>() % p)
        .collect()
}
fn order(v: &Row) -> usize {
    [1, 4, 10, 20]
        .into_iter()
        .position(|n| v[..n].iter().any(|x| x != &z()))
        .unwrap_or(4)
}
/// Evaluate all quotient sections through degree three.
///
/// # Panics
/// On invalid local coordinates, failed interpolation or mutation controls.
pub fn replay() {
    let (c, [a, b]) = geometry(false);
    let p = &c.p;
    let (x, y) = coord(
        include_str!("../../../../research/p224_quotient_20261213/triples.txt")
            .lines()
            .next()
            .unwrap(),
    );
    let pts = [
        local(&c, &z(), &a, false),
        local(&c, &z(), &b, false),
        local(&c, &x, &y, false),
    ];
    let m = pts
        .each_ref()
        .map(|(x, y)| vec![one(), x[0].clone(), y[0].clone()]);
    assert_ne!(det(&m[0], &m[1], &m[2], p), z());
    let t = jets(&c, &pts, &y);
    assert_eq!(order(&t[0]), 3);
    assert_eq!(combine(&unit(27, 0), &t, p), t[0]);
    for (i, v) in lines().iter().enumerate() {
        let r = combine(v, &t, p);
        let n = order(&r);
        println!("character={i} order={n}");
        if n > 0 {
            println!("jet={r:?}");
            let mut bad = v.clone();
            bad[1] = (&bad[1] + one()) % p;
            assert_eq!(order(&combine(&bad, &t, p)), 0);
        }
    }
}
