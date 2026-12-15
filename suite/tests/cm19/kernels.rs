// Fixed points from integer presentations, independent of the residual sum.
use num_bigint::BigInt as Z;

type Order = [i64; 2];
fn mul([a, b]: Order, [c, d]: Order) -> Order {
    [a * c - 7 * b * d, a * d + b * c - 3 * b * d]
}
fn add([a, b]: Order, [c, d]: Order) -> Order {
    [a + c, b + d]
}
fn gcd(mut x: Z, mut y: Z) -> Z {
    while y != Z::from(0) {
        (x, y) = (y.clone(), x % y);
    }
    Z::from(x.magnitude().clone())
}
fn ideal_index(elements: &[Order]) -> Z {
    let generators: Vec<_> = elements.iter().flat_map(|&z| [z, mul(z, [0, 1])]).collect();
    let mut index = Z::from(0);
    for (i, &[a, b]) in generators.iter().enumerate() {
        for &[c, d] in &generators[..i] {
            index = gcd(index, Z::from(a) * d - Z::from(b) * c);
        }
    }
    index
}
type Pair = [Z; 2];
fn pi([a, b]: &Pair) -> Pair {
    [-b * 7, a - b * 3]
}
fn scalar_count(x: Order, z: &Pair) -> Z {
    let x = x.map(Z::from);
    let generators = [x.clone(), pi(&x), z.clone(), pi(z)];
    let mut index = Z::from(0);
    for (i, [a, b]) in generators.iter().enumerate() {
        for [c, d] in &generators[..i] {
            index = gcd(index, a * d - b * c);
        }
    }
    index
}
type Column = [Z; 4];
fn wedge(x: &Column, y: &Column, i: usize, j: usize) -> Z {
    &x[i] * &y[j] - &x[j] * &y[i]
}
fn det4(a: &Column, b: &Column, c: &Column, d: &Column) -> Z {
    wedge(a, b, 0, 1) * wedge(c, d, 2, 3) - wedge(a, b, 0, 2) * wedge(c, d, 1, 3)
        + wedge(a, b, 0, 3) * wedge(c, d, 1, 2)
        + wedge(a, b, 1, 2) * wedge(c, d, 0, 3)
        - wedge(a, b, 1, 3) * wedge(c, d, 0, 2)
        + wedge(a, b, 2, 3) * wedge(c, d, 0, 1)
}
fn matrix_count([a, b, c, d]: [Order; 4], z: &Pair) -> Z {
    let zero = [Z::from(0), Z::from(0)];
    let mut cols = Vec::new();
    for (x, y) in [
        (a.map(Z::from), c.map(Z::from)),
        (b.map(Z::from), d.map(Z::from)),
        (z.clone(), zero.clone()),
        (zero, z.clone()),
    ] {
        let [u, v] = pi(&x);
        let [w, t] = pi(&y);
        let [i, j] = x;
        let [k, l] = y;
        cols.push([i, j, k, l]);
        cols.push([u, v, w, t]);
    }
    let mut index = Z::from(0);
    for i in 0..5 {
        for j in i + 1..6 {
            for k in j + 1..7 {
                for l in k + 1..8 {
                    index = gcd(index, det4(&cols[i], &cols[j], &cols[k], &cols[l]));
                }
            }
        }
    }
    index
}

#[test]
fn cm19_smith_kernel() {
    let u = [4535, 388];
    let delta = [-1, 1];
    let trace = mul(delta, u);
    let fields: Vec<_> = (1..=12)
        .chain([22, 33, 44, 55, 110])
        .map(|n| {
            let mut z = [Z::from(1), Z::from(0)];
            for _ in 0..n {
                z = pi(&z);
            }
            z[0] -= 1;
            (n, z)
        })
        .collect();
    for k in 1..11 {
        let residue = 2 * k % 11;
        let sign = if residue > 5 { -1 } else { 1 };
        let i = residue.min(11 - residue) as usize;
        let alpha = mul(
            [sign, 0],
            [[0, 0], [1, 0], [2, 0], [2, 1], [3, 1], [4, 1]][i],
        );
        let m = ideal_index(&[alpha]);
        let mut changes = vec![([0, 0], [0, 0])];
        if i > 1 {
            let reps = if i == 2 {
                vec![[0, 0], [1, 0], [0, 1], [1, 1]]
            } else {
                (0..[0, 1, 4, 5, 7, 11][i]).map(|x| [x, 0]).collect()
            };
            changes.extend(reps.into_iter().map(|y| (delta, mul(delta, y))));
            assert_eq!(Z::from(changes.len() - 1), m);
        }
        let mut rows = Vec::new();
        for (x, y) in changes {
            let b = add(mul([11, 0], alpha), mul([2, 0], x));
            let d = add(mul([-60, 0], alpha), mul([-11, 0], x));
            let a = add([2, 0], mul(b, y));
            let c = add([-11, 0], mul(d, y));
            let reduced = [a, mul(b, delta), c, mul(d, delta)];
            assert_eq!(ideal_index(&reduced), Z::from(1));
            assert_eq!(add(mul(a, d), mul([-1, 0], mul(b, c))), alpha);
            let matrix = reduced.map(|z| mul(z, u));
            let mut full = None;
            let mut counts = Vec::new();
            for (n, z) in &fields {
                let expected = scalar_count(u, z) * scalar_count(mul(trace, alpha), z);
                let observed = matrix_count(matrix, z);
                assert_eq!(observed, expected);
                if observed == &m * 11 * Z::from(16_341_293u64).pow(2) && full.is_none() {
                    full = Some(*n);
                }
                counts.push(observed.to_string());
            }
            assert_eq!(full, Some([0, 11, 33, 44, 33, 110][i]));
            rows.push(counts);
        }
        assert!(rows.iter().all(|x| x == &rows[0]));
        println!(
            "{}",
            serde_json::json!({"k":k,"alpha":alpha,"kernels":rows.len(),"counts":rows[0]})
        );
    }
}
