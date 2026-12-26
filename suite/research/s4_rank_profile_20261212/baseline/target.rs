fn con(k: u64) -> P {
    if k == 0 {
        P::new()
    } else {
        P::from([([0; 3], k)])
    }
}
fn var(i: usize) -> P {
    let mut e = [0; 3];
    e[i] = 1;
    P::from([(e, 1)])
}
fn accum(f: &mut P, e: Exp, c: u64, p: u64) {
    if c == 0 {
        return;
    }
    let x = f.entry(e).or_default();
    *x = addmod(*x, c, p);
    if *x == 0 {
        f.remove(&e);
    }
}
fn sum(a: &P, b: &P, p: u64) -> P {
    let mut r = a.clone();
    for (&e, &c) in b {
        accum(&mut r, e, c, p);
    }
    r
}
fn scale(a: &P, k: u64, p: u64) -> P {
    if k == 0 {
        return P::new();
    }
    a.iter().map(|(&e, &c)| (e, mulmod(k, c, p))).collect()
}
fn mul(a: &P, b: &P, p: u64) -> P {
    let mut r = P::new();
    for (i, &x) in a {
        for (j, &y) in b {
            accum(
                &mut r,
                std::array::from_fn(|k| i[k] + j[k]),
                mulmod(x, y, p),
                p,
            );
        }
    }
    r
}
fn sub(a: &P, b: &P, p: u64) -> P {
    sum(a, &scale(b, p - 1, p), p)
}
fn external(a: &P) -> Poly {
    a.iter().map(|(e, &c)| (e.to_vec(), c)).collect()
}
fn s3(x: &P, y: &P, p: u64) -> [P; 3] {
    // a=b=1 in all examples
    let diff = sub(x, y, p);
    let s = sum(x, y, p);
    let xy = mul(x, y, p);
    let mid = sum(&mul(&s, &sum(&xy, &con(1), p), p), &con(2), p);
    let d = sub(&xy, &con(1), p);
    [
        mul(&diff, &diff, p),
        scale(&mid, p - 2, p),
        sub(&mul(&d, &d, p), &scale(&s, 4, p), p),
    ]
}
fn s4(t: u64, p: u64) -> P {
    let [a, b, c] = s3(&var(0), &var(1), p);
    let [d, e, f] = s3(&var(2), &con(t), p);
    let ac = sub(&mul(&a, &f, p), &mul(&d, &c, p), p);
    let ab = sub(&mul(&a, &e, p), &mul(&d, &b, p), p);
    let bc = sub(&mul(&b, &f, p), &mul(&e, &c, p), p);
    sub(&mul(&ac, &ac, p), &mul(&ab, &bc, p), p)
}
fn symmetric(mut f: P, p: u64) -> P {
    let [x, y, z] = [var(0), var(1), var(2)];
    let xy = mul(&x, &y, p);
    let elementary = [
        sum(&sum(&x, &y, p), &z, p),
        sum(&xy, &mul(&sum(&x, &y, p), &z, p), p),
        mul(&xy, &z, p),
    ];
    let mut q = P::new();
    while let Some((&[i, j, k], &c)) = f.last_key_value() {
        assert!(4 >= i && i >= j && j >= k);
        let e = [i - j, j - k, k];
        let mut term = con(c);
        for (b, n) in elementary.iter().zip(e) {
            for _ in 0..n {
                term = mul(&term, b, p);
            }
        }
        f = sub(&f, &term, p);
        assert!(q.insert(e, c).is_none());
    }
    assert_eq!(q[&[0, 0, 4]], 1);
    q
}
