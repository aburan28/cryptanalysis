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

type Vector = [Order; 2];
fn conj([a, b]: Order) -> Order {
    [a - 3 * b, -b]
}
fn norm(x: Order) -> i64 {
    mul(conj(x), x)[0]
}
fn inner(mixed: bool, [x, y]: Vector, [p, q]: Vector) -> Order {
    let [u, v] = if mixed {
        [
            add(mul([3, 0], p), mul([2, 1], q)),
            add(mul([-1, -1], p), mul([2, 0], q)),
        ]
    } else {
        [p, q]
    };
    add(mul(conj(x), u), mul(conj(y), v))
}

fn shell(mixed: bool, level: i64) -> Vec<Vector> {
    // The second completion is 2H = N(2y+conj(w)x)+N(x).
    let disk = |n: i64| {
        let width = (4 * n / 19).isqrt();
        let bound = ((4 * n).isqrt() + 3 * width) / 2;
        (-bound..=bound)
            .flat_map(|a| (-width..=width).map(move |b| [a, b]))
            .filter(|&z| norm(z) <= n)
            .collect::<Vec<_>>()
    };
    let mut out = Vec::new();
    let ys = disk(if mixed { 3 * level } else { level });
    for x in disk(if mixed { 2 * level } else { level }) {
        for &y in &ys {
            let h = inner(mixed, [x, y], [x, y]);
            if mixed {
                assert_eq!(
                    3 * h[0],
                    norm(add(mul([3, 0], x), mul([2, 1], y))) + norm(y)
                );
            }
            if h == [level, 0] {
                out.push([x, y]);
            }
        }
    }
    out
}

#[test]
fn cm19_polarized_minima() {
    let residue = |[a, b]: Order| (a + b).rem_euclid(11);
    let lifted = |[a, b]: Order| (a + 23 * b).rem_euclid(121);
    for source in [false, true] {
        for target in [false, true] {
            let (l, r, cross) = if source {
                (33, 22, [22, 11])
            } else {
                (11, 11, [0, 0])
            };
            let left = shell(target, l);
            let right = shell(target, r);
            let mut all = 0;
            let mut first = 0;
            let mut accepted = [0; 11];
            for &[a, c] in &left {
                for &[b, d] in &right {
                    if inner(target, [a, c], [b, d]) != cross {
                        continue;
                    }
                    assert_eq!(inner(target, [b, d], [a, c]), conj(cross));
                    let determinant = add(mul(a, d), mul([-1, 0], mul(b, c)));
                    assert_eq!(norm(determinant), 121);
                    all += 1;
                    if [a, c].map(residue) != [2, 2] {
                        continue;
                    }
                    first += 1;
                    for k in [3, 8] {
                        if [b, d].map(lifted) != [0, 22 * k % 121] {
                            continue;
                        }
                        assert_eq!(determinant, if k == 3 { [11, 0] } else { [-11, 0] });
                        accepted[k as usize] += 1;
                        println!("{}", serde_json::json!({"k":k,"matrix":[a,b,c,d]}));
                    }
                }
            }
            println!(
                "{}",
                serde_json::json!({"source_mixed":source,"target_mixed":target,"shells":[left.len(),right.len()],"all":all,"first":first,"accepted":accepted})
            );
        }
    }
}

fn norm_buckets(bound: i64) -> Vec<Vec<Order>> {
    let width = (4 * bound / 19).isqrt();
    let mut buckets = vec![Vec::new(); bound as usize + 1];
    for b in -width..=width {
        let span = (4 * bound - 19 * b * b).isqrt();
        for z in -span..=span {
            if (z + 3 * b) % 2 != 0 {
                continue;
            }
            let x = [(z + 3 * b) / 2, b];
            buckets[norm(x) as usize].push(x);
        }
    }
    buckets
}
fn completed_shell(norms: &[Vec<Order>], mixed: bool, level: i64) -> Vec<Vector> {
    let total = (if mixed { 3 * level } else { level }) as usize;
    let mut vectors = Vec::new();
    for (i, ys) in norms[..=total].iter().enumerate() {
        for &y in ys {
            for &z in &norms[total - i] {
                let x = if mixed {
                    let t = add(z, mul([-2, -1], y));
                    if t.iter().any(|a| a % 3 != 0) {
                        continue;
                    }
                    t.map(|a| a / 3)
                } else {
                    z
                };
                assert_eq!(inner(mixed, [x, y], [x, y]), [level, 0]);
                vectors.push([x, y]);
            }
        }
    }
    vectors
}
#[test]
fn cm19_higher_polarized() {
    shell_table(1210, false);
}
fn shell_table(limit: i64, separable: bool) -> Vec<[i64; 11]> {
    let mut rows = Vec::new();
    let norms = norm_buckets(limit * 9);
    let residue = |[a, b]: Order| (a + b).rem_euclid(11);
    let lift = |[a, b]: Order| (a + 23 * b).rem_euclid(121);
    for src in [false, true] {
        for dst in [false, true] {
            let mut first = [0; 11];
            let mut last = 0;
            for h in (11..=limit).step_by(11) {
                last = h;
                let (l, r, cross) = if src {
                    (3 * h, 2 * h, [2 * h, h])
                } else {
                    (h, h, [0, 0])
                };
                let mut left = completed_shell(&norms, dst, l);
                let mut right = completed_shell(&norms, dst, r);
                if h == 11 {
                    for (v, n) in [(&mut left, l), (&mut right, r)] {
                        let mut old = shell(dst, n);
                        old.sort();
                        v.sort();
                        assert_eq!(*v, old);
                    }
                }
                left.retain(|v| v.map(residue) == [2, 2]);
                if h == 11 {
                    assert!(left
                        .iter()
                        .all(|&v| right.iter().all(|&w| inner(dst, v, w) != cross)));
                }
                for [b, d] in right {
                    if lift(b) != 0 || residue(d) != 0 || lift(d) == 0 {
                        continue;
                    }
                    let k = lift(d) / 11 * 6 % 11;
                    if first[k as usize] != 0 {
                        continue;
                    }
                    for &[a, c] in &left {
                        if inner(dst, [a, c], [b, d]) != cross {
                            continue;
                        }
                        let det = add(mul(a, d), mul([-1, 0], mul(b, c)));
                        assert_eq!(norm(det), h * h);
                        assert_eq!(lift(det), 44 * k % 121);
                        if separable && det[0] % 7 == 0 {
                            continue;
                        }
                        first[k as usize] = h;
                        println!(
                            "{}",
                            serde_json::json!({"src":src,"dst":dst,"k":k,"h":h,"witness":[a,b,c,d]})
                        );
                        break;
                    }
                }
                if !first[1..].contains(&0) {
                    break;
                }
            }
            println!(
                "{}",
                serde_json::json!({"src":src,"dst":dst,"last":last,"first":&first[1..]})
            );
            rows.push(first);
        }
    }
    rows
}

fn determinant_shell(h: i64) -> Vec<Order> {
    let mut values = Vec::new();
    let width = (4 * h * h / 19).isqrt();
    for y in -width..=width {
        let n = 4 * h * h - 19 * y * y;
        let z = n.isqrt();
        if z * z == n && (z + 3 * y) % 2 == 0 {
            values.push([(3 * y + z) / 2, y]);
            if z != 0 {
                values.push([(3 * y - z) / 2, y]);
            }
        }
    }
    values
}

#[test]
fn cm19_reconstructed_columns() {
    reconstruct(false);
}

fn reconstruct(separable: bool) -> (Vec<[i64; 11]>, Option<[Order; 4]>) {
    let mut rows = Vec::new();
    let mut witness = None;
    let norms = norm_buckets(5500 * 6);
    let lift = |[a, b]: Order| (a + 23 * b).rem_euclid(121);
    for (src, dst, early) in [
        (false, false, [682, 880, 858, 781, 825]),
        (false, true, [770, 88, 110, 550, 550]),
        (true, false, [1012, 693, 858, 1155, 0]),
        (true, true, [77, 517, 935, 176, 220]),
    ] {
        let mut first = [0; 11];
        for h in (11..=5500).step_by(11) {
            let (l, r, t) = if src {
                (3 * h, 2 * h, [2 * h, h])
            } else {
                (h, h, [0, 0])
            };
            let total = if dst { 2 * l } else { l };
            let dets: Vec<_> = determinant_shell(h)
                .into_iter()
                .filter(|&z| lift(z) != 0 && (!separable || z[0] % 7 != 0))
                .collect();
            for i in 0..=total as usize {
                for &a in &norms[i] {
                    if lift(a) % 11 != 2 {
                        continue;
                    }
                    for &z in &norms[total as usize - i] {
                        let c = if dst {
                            let v = add(z, mul([1, 1], a));
                            if v.iter().any(|x| x % 2 != 0) {
                                continue;
                            }
                            v.map(|x| x / 2)
                        } else {
                            z
                        };
                        if lift(c) % 11 != 2 {
                            continue;
                        }
                        let v = [a, c];
                        assert_eq!(inner(dst, v, v), [l, 0]);
                        let f = inner(dst, v, [[1, 0], [0, 0]]);
                        let g = inner(dst, v, [[0, 0], [1, 0]]);
                        for &det in &dets {
                            let k = lift(det) / 11 * 3 % 11;
                            if first[k as usize] != 0 {
                                continue;
                            }
                            let lb = add(mul(t, a), mul(mul([-1, 0], g), det));
                            let ld = add(mul(t, c), mul(f, det));
                            if lb.iter().chain(&ld).any(|x| x % l != 0) {
                                continue;
                            }
                            let b = lb.map(|x| x / l);
                            let d = ld.map(|x| x / l);
                            if lift(b) != 0 || lift(d) != 22 * k % 121 {
                                continue;
                            }
                            assert_eq!(inner(dst, v, [b, d]), t);
                            assert_eq!(inner(dst, [b, d], [b, d]), [r, 0]);
                            assert_eq!(add(mul(a, d), mul([-1, 0], mul(b, c))), det);
                            assert_eq!(norm(det), h * h);
                            if src && dst && k == 1 {
                                witness = Some([a, b, c, d]);
                            }
                            first[k as usize] = h;
                            println!(
                                "{}",
                                serde_json::json!({"src":src,"dst":dst,"k":k,"h":h,"witness":[a,b,c,d]})
                            );
                        }
                    }
                }
            }
            if !first[1..].contains(&0) {
                break;
            }
        }
        println!(
            "{}",
            serde_json::json!({"src":src,"dst":dst,"first":&first[1..]})
        );
        rows.push(first);
        if separable {
            continue;
        }
        for k in 1..=10 {
            let expected = early[k.min(11 - k) - 1];
            if expected == 0 {
                assert!(first[k] == 0 || first[k] > 1210);
            } else {
                assert_eq!(first[k], expected);
            }
        }
    }
    (rows, witness)
}
#[test]
fn cm19_separable_polarized() {
    let (rows, witness) = reconstruct(true);
    let control = shell_table(2200, true);
    for (a, b) in rows.iter().zip(&control) {
        assert_eq!(a.map(|x| if x > 2200 { 0 } else { x }), *b);
    }
    let old = [[-5, -4], [0, 0], [1, 1], [-7, -4]];
    let new = witness.unwrap();
    for (h, [a, b, c, d], sep) in [(77, old, false), (rows[3][1], new, true)] {
        let det = add(mul(a, d), mul([-1, 0], mul(b, c)));
        assert_eq!(det[0] % 7 != 0, sep);
        assert_eq!(inner(true, [a, c], [a, c]), [3 * h, 0]);
        assert_eq!(inner(true, [a, c], [b, d]), [2 * h, h]);
        assert_eq!(inner(true, [b, d], [b, d]), [2 * h, 0]);
        assert_eq!([a, c].map(|[x, y]| (x + y).rem_euclid(11)), [2, 2]);
        assert_eq!([b, d].map(|[x, y]| (x + 23 * y).rem_euclid(121)), [0, 22]);
    }
    super::eleven::polarized_costs([old, new]);
}

#[derive(Clone, Copy, Debug)]
struct Transition {
    src: bool,
    dst: bool,
    entries: [Order; 4],
}

fn transitions_at(h: i64) -> Vec<Transition> {
    let mut out = Vec::new();
    for src in [false, true] {
        for dst in [false, true] {
            let (l, r, t) = if src {
                (3 * h, 2 * h, [2 * h, h])
            } else {
                (h, h, [0, 0])
            };
            let right = shell(dst, r);
            for [a, c] in shell(dst, l) {
                for &[b, d] in &right {
                    if inner(dst, [a, c], [b, d]) == t {
                        out.push(Transition {
                            src,
                            dst,
                            entries: [a, b, c, d],
                        });
                    }
                }
            }
        }
    }
    out
}

fn compose_order([a, b, c, d]: [Order; 4], [e, f, g, h]: [Order; 4]) -> [Order; 4] {
    [
        add(mul(a, e), mul(b, g)),
        add(mul(a, f), mul(b, h)),
        add(mul(c, e), mul(d, g)),
        add(mul(c, f), mul(d, h)),
    ]
}
fn residue_matrix(entries: [Order; 4]) -> [i64; 4] {
    entries.map(|[a, b]| (a + 23 * b).rem_euclid(121))
}

#[test]
fn cm19_polar_chains() {
    use std::collections::BTreeMap;
    let mut steps = transitions_at(3);
    let n = steps.len();
    assert!(steps
        .iter()
        .any(|s| !s.src && s.dst && s.entries == [[1, 0], [-2, -1], [0, 0], [3, 0]]));
    steps.extend(transitions_at(11));
    assert_eq!(steps.len() - n, 156);
    let mut states = BTreeMap::new();
    for (index, t) in steps.iter().enumerate().skip(n) {
        states
            .entry((t.src, t.dst, residue_matrix(t.entries)))
            .or_insert_with(|| vec![index]);
    }
    let mut found = [false; 11];
    println!("{}", serde_json::json!({"cubic":n,"bridge":steps.len()-n}));
    for depth in 0..=6 {
        for (&(src, dst, [a, b, c, d]), path) in &states {
            if !(src && dst && a % 11 == 2 && c % 11 == 2 && b == 0 && d != 0 && d % 11 == 0) {
                continue;
            }
            let k = (d / 11 * 6 % 11) as usize;
            if std::mem::replace(&mut found[k], true) {
                continue;
            }
            let mut form = true;
            let mut m = [[1, 0], [0, 0], [0, 0], [1, 0]];
            for &i in path {
                assert_eq!(form, steps[i].src);
                form = steps[i].dst;
                m = compose_order(steps[i].entries, m);
            }
            assert!(form);
            assert_eq!(path.len(), depth + 1);
            assert_eq!(path.iter().filter(|&&i| i >= n).count(), 1);
            assert_eq!(residue_matrix(m), [a, b, c, d]);
            let [p, q, r, s] = m;
            let h = 11 * 3i64.pow(depth as u32);
            assert_eq!(inner(true, [p, r], [p, r]), [3 * h, 0]);
            assert_eq!(inner(true, [q, s], [q, s]), [2 * h, 0]);
            assert_eq!(inner(true, [p, r], [q, s]), [2 * h, h]);
            println!(
                "{}",
                serde_json::json!({"depth":depth,"k":k,"indices":path,"matrix":m,"h":h})
            );
        }
        println!(
            "{}",
            serde_json::json!({"depth":depth,"complete":states.len(),"found":&found[1..]})
        );
        if depth == 6 || found[1..].iter().all(|&b| b) {
            break;
        }
        let mut next = BTreeMap::new();
        for ((src, dst, m), path) in states {
            let lifted = m.map(|a| [a, 0]);
            for (i, t) in steps[..n].iter().enumerate() {
                if t.src == dst {
                    let a = residue_matrix(compose_order(t.entries, lifted));
                    next.entry((src, t.dst, a)).or_insert_with(|| {
                        let mut p = path.clone();
                        p.push(i);
                        p
                    });
                }
                if t.dst == src {
                    let a = residue_matrix(compose_order(lifted, t.entries));
                    next.entry((t.src, dst, a)).or_insert_with(|| {
                        let mut p = vec![i];
                        p.extend_from_slice(&path);
                        p
                    });
                }
                if next.len() >= 200000 {
                    println!(
                        "{}",
                        serde_json::json!({"partial_depth":depth+1,"cap":next.len()})
                    );
                    return;
                }
            }
        }
        states = next;
    }
}

type Layer = std::collections::BTreeMap<(bool, [i64; 4]), ([i64; 4], Vec<usize>)>;
fn grow(
    layer: &Layer,
    out: &mut Layer,
    steps: &[Transition],
    indices: std::ops::Range<usize>,
    passed: bool,
) {
    for (&(form, _), (matrix, path)) in layer {
        let lifted = matrix.map(|x| [x, 0]);
        for i in indices.clone() {
            let t = steps[i];
            if t.src != form {
                continue;
            }
            let m @ [a, b, c, d] = residue_matrix(compose_order(t.entries, lifted));
            let key = if passed {
                if b % 11 != 0 || d % 11 != 0 {
                    continue;
                }
                [a % 11, b, c % 11, d]
            } else {
                let det = (a * d - b * c).rem_euclid(11);
                assert_ne!(det, 0);
                [det, b, 0, d]
            };
            out.entry((t.dst, key)).or_insert_with(|| {
                let mut word = path.clone();
                word.push(i);
                (m, word)
            });
        }
    }
}

fn replay_polar(steps: &[Transition], path: &[usize], n: usize, k: i64) {
    let mut m = [[1, 0], [0, 0], [0, 0], [1, 0]];
    let mut form = true;
    let mut count = 0;
    for &i in path {
        let t = steps[i];
        assert_eq!(form, t.src);
        form = t.dst;
        m = compose_order(t.entries, m);
        count += usize::from(i >= n);
    }
    assert!(form);
    assert_eq!(count, 1);
    let depth = path.len() - 1;
    let scale = 3i64.pow(depth as u32);
    assert!([scale % 11, 11 - scale % 11].contains(&(4 * k % 11)));
    let h = 11 * scale;
    let [a, b, c, d] = m;
    assert_eq!(inner(true, [a, c], [a, c]), [3 * h, 0]);
    assert_eq!(inner(true, [b, d], [b, d]), [2 * h, 0]);
    assert_eq!(inner(true, [a, c], [b, d]), [2 * h, h]);
    let [a, b, c, d] = residue_matrix(m);
    assert_eq!([a % 11, b, c % 11, d], [2, 0, 2, 22 * k % 121]);
    println!(
        "{}",
        serde_json::json!({"k":k,"depth":depth,"steps":path,"matrix":m})
    );
}

#[test]
fn cm19_shortest_polar() {
    let mut steps = transitions_at(3);
    let n = steps.len();
    steps.extend(transitions_at(11));
    let mut before = Layer::from([((true, [1, 0, 0, 1]), ([1, 0, 0, 1], vec![]))]);
    let mut after = Layer::new();
    let mut first = [None; 10];
    for depth in 0..=16 {
        grow(&before, &mut after, &steps, n..steps.len(), true);
        for k in 1..11i64 {
            let state = after.get(&(true, [2, 0, 2, 22 * k % 121]));
            if depth <= 6 {
                assert_eq!(state.is_some(), depth == 6 && [2, 9].contains(&k));
            }
            let cell = &mut first[k as usize - 1];
            if let Some((_, path)) = state {
                if cell.is_none() {
                    *cell = Some(depth);
                    replay_polar(&steps, path, n, k);
                }
            }
        }
        println!(
            "{}",
            serde_json::json!({"depth":depth,"before":before.len(),"after":after.len(),"first":first})
        );
        if first.iter().all(Option::is_some) || depth == 16 {
            break;
        }
        let mut a = Layer::new();
        let mut b = Layer::new();
        grow(&before, &mut a, &steps, 0..n, false);
        grow(&after, &mut b, &steps, 0..n, true);
        before = a;
        after = b;
    }
}

type Block = [Order; 4];
const ONE: Block = [[1, 0], [0, 0], [0, 0], [1, 0]];
const GRAM: Block = [[3, 0], [2, 1], [-1, -1], [2, 0]];
const INVERSE: Block = [[2, 0], [-2, -1], [1, 1], [3, 0]];
fn adjoint(t: Transition) -> Block {
    let [a, b, c, d] = t.entries;
    compose_order(
        if t.src { INVERSE } else { ONE },
        compose_order([a, c, b, d].map(conj), if t.dst { GRAM } else { ONE }),
    )
}
fn mod_three(x: Order) -> Order {
    x.map(|v| v.rem_euclid(3))
}
fn zero_three(m: Block) -> bool {
    m.map(mod_three) == [[0, 0]; 4]
}
fn image_three([a, b, c, d]: Block, [x, y]: Vector) -> Vector {
    [add(mul(a, x), mul(b, y)), add(mul(c, x), mul(d, y))].map(mod_three)
}

#[test]
fn cm19_cubic_division() {
    use std::collections::BTreeSet;
    let cubic = transitions_at(3);
    assert_eq!(compose_order(GRAM, INVERSE), ONE);
    let field: Vec<_> = (0..9).map(|n| [n % 3, n / 3]).collect();
    let vectors: Vec<_> = field
        .iter()
        .flat_map(|&x| field.iter().map(move |&y| [x, y]))
        .collect();
    for src in [false, true] {
        let isotropic: BTreeSet<_> = vectors
            .iter()
            .filter(|&&v| mod_three(inner(src, v, v)) == [0, 0])
            .copied()
            .collect();
        let mut lines = BTreeSet::new();
        let mut divisors = Vec::new();
        for &t in cubic.iter().filter(|t| t.src == src) {
            let adj = adjoint(t);
            assert_eq!(compose_order(t.entries, adj), ONE.map(|z| mul(z, [3, 0])));
            assert_eq!(compose_order(adj, t.entries), ONE.map(|z| mul(z, [3, 0])));
            let image: BTreeSet<_> = vectors.iter().map(|&v| image_three(adj, v)).collect();
            let kernel: BTreeSet<_> = vectors
                .iter()
                .filter(|&&v| image_three(t.entries, v) == [[0, 0]; 2])
                .copied()
                .collect();
            assert_eq!(image, kernel);
            assert_eq!(image.len(), 9);
            assert!(image.is_subset(&isotropic));
            lines.insert(image);
            divisors.push(adj);
        }
        let covered: BTreeSet<_> = lines.iter().flatten().copied().collect();
        println!(
            "{}",
            serde_json::json!({"mixed":src,"lines":lines.len(),"isotropic":isotropic.len(),"covered":covered.len(),"steps":divisors.len()})
        );
        assert_eq!(covered, isotropic);
        assert_eq!(lines.len(), 4);
        for dst in [false, true] {
            let mut count = 0;
            for &[a, c] in &vectors {
                for &[b, d] in &vectors {
                    let entries = [a, b, c, d];
                    let adj = adjoint(Transition { src, dst, entries });
                    if zero_three(compose_order(entries, adj))
                        && zero_three(compose_order(adj, entries))
                    {
                        assert!(divisors
                            .iter()
                            .any(|&t| zero_three(compose_order(entries, t))));
                        count += 1;
                    }
                }
            }
            println!(
                "{}",
                serde_json::json!({"src":src,"dst":dst,"eligible":count})
            );
        }
    }

    let n = cubic.len();
    let mut steps = cubic;
    steps.extend(transitions_at(11));
    let mut before = Layer::from([((true, [1, 0, 0, 1]), ([1, 0, 0, 1], vec![]))]);
    let mut first = [0; 10];
    for depth in 0..=10 {
        let mut last = Layer::new();
        grow(&before, &mut last, &steps, n..steps.len(), true);
        for k in 1..11i64 {
            if let Some((_, path)) = last.get(&(true, [2, 0, 2, 22 * k % 121])) {
                let i = k as usize - 1;
                if first[i] == 0 {
                    assert!(depth > 0);
                    first[i] = depth;
                    replay_polar(&steps, path, n, k);
                }
            }
        }
        if depth < 10 {
            let mut next = Layer::new();
            grow(&before, &mut next, &steps, 0..n, false);
            before = next;
        }
    }
    assert_eq!(first, [9, 6, 10, 8, 7, 7, 8, 10, 6, 9]);
}

#[test]
fn cm19_polar_saturation() {
    let mut steps = transitions_at(3);
    let n = steps.len();
    for dst in [false, true] {
        assert!(steps.iter().any(|t| t.dst == dst));
    }
    steps.extend(transitions_at(11));
    let mut before = Layer::from([((true, [1, 0, 0, 1]), ([1, 0, 0, 1], vec![]))]);
    let mut flexible = Layer::new();
    let mut full = None;
    for depth in 0..=12 {
        let mut last = Layer::new();
        grow(&before, &mut last, &steps, n..steps.len(), true);
        if depth <= 8 {
            flexible.extend(last.clone());
            assert!(last.keys().eq(flexible.keys()));
        }
        let det = 3i64.pow(depth) % 11;
        let mut counts = [[0; 3]; 2];
        for &(dst, [a, b, c, d]) in last.keys() {
            let determinant = (a * (d / 11) - c * (b / 11)).rem_euclid(11);
            let index = [0, det, 11 - det]
                .iter()
                .position(|&x| x == determinant)
                .unwrap();
            counts[usize::from(dst)][index] += 1;
        }
        let complete = counts.iter().all(|row| row[1..] == [1320, 1320]);
        if full.is_some() {
            assert!(complete);
        }
        if complete && full.is_none() {
            full = Some(depth);
        }
        let mut achieved = Vec::new();
        for k in 1..11 {
            let hit = last.contains_key(&(true, [2, 0, 2, 22 * k % 121]));
            assert_eq!(hit, depth >= 6 && [det, 11 - det].contains(&(4 * k % 11)));
            if hit {
                achieved.push(k);
            }
        }
        println!(
            "{}",
            serde_json::json!({"depth":depth,"singular_plus_minus":counts,"targets":achieved,"first_full":full})
        );
        if depth < 12 {
            let mut next = Layer::new();
            grow(&before, &mut next, &steps, 0..n, false);
            before = next;
        }
        if depth < 8 {
            let mut next = Layer::new();
            grow(&flexible, &mut next, &steps, 0..n, true);
            flexible = next;
        }
    }
}

#[test]
fn cm19_polarized_points() {
    let mut all = transitions_at(3);
    let n = all.len();
    all.extend(transitions_at(11));
    let path = [21, 5, 30, 13, 33, 23, 0, 17, 7, 167];
    replay_polar(&all, &path, n, 1);
    let steps = path.map(|i| all[i].entries);
    let mut m = ONE;
    let prefixes = steps.map(|t| {
        m = compose_order(t, m);
        residue_matrix(m)
    });
    assert_eq!(m, [[369, -147], [330, 33], [462, 123], [513, 147]]);
    super::eleven::measure_polar_chain(&steps, m, &prefixes);
}

// The image of any nonzero rank-one product equals that of its last
// factor. Label it by the least nonzero vector in the image.
fn line_label(m: Block) -> Vector {
    let [a, b, c, d] = m.map(mod_three);
    let [x, y] = if [a, c] == [[0, 0]; 2] {
        [b, d]
    } else {
        [a, c]
    };
    (1..9)
        .map(|n| {
            let s = [n % 3, n / 3];
            [mod_three(mul(s, x)), mod_three(mul(s, y))]
        })
        .min()
        .unwrap()
}

fn three_content(mut a: Block) -> usize {
    assert_ne!(a, [[0, 0]; 4]);
    let mut v = 0;
    while zero_three(a) {
        a = a.map(|x| x.map(|y| y / 3));
        v += 1;
    }
    v
}

#[test]
fn cm19_primitive_polar() {
    use std::collections::BTreeMap;
    let mut steps = transitions_at(3);
    let n = steps.len();
    steps.extend(transitions_at(11));
    let previous = BM_WORDS;
    for &(k, word) in previous {
        replay_polar(&steps, word, n, k);
        let matrix = word
            .iter()
            .fold(ONE, |m, &i| compose_order(steps[i].entries, m));
        println!(
            "{}",
            serde_json::json!({"previous_k":k,"content":three_content(matrix)})
        );
    }
    let zero = [[0, 0]; 2];
    let mut layers = BTreeMap::from([(
        zero,
        Layer::from([((true, [1, 0, 0, 1]), ([1, 0, 0, 1], vec![]))]),
    )]);
    let mut first = [0; 10];
    for depth in 0..=12 {
        let mut last = Layer::new();
        for layer in layers.values() {
            grow(layer, &mut last, &steps, n..steps.len(), true);
        }
        for k in 1..11i64 {
            let slot = &mut first[k as usize - 1];
            if let Some((_, word)) = last.get(&(true, [2, 0, 2, 22 * k % 121])) {
                if *slot == 0 {
                    assert!(depth >= 6);
                    *slot = depth;
                    replay_polar(&steps, word, n, k);
                    let matrix = word
                        .iter()
                        .fold(ONE, |m, &i| compose_order(steps[i].entries, m));
                    assert_eq!(three_content(matrix), 0);
                }
            }
        }
        let size: usize = layers.values().map(Layer::len).sum();
        println!(
            "{}",
            serde_json::json!({"depth":depth,"states":size,"first":first})
        );
        if !first.contains(&0) || depth == 12 {
            break;
        }
        let mut next = BTreeMap::new();
        for (label, layer) in &layers {
            for (i, t) in steps[..n].iter().enumerate() {
                if depth != 0 && image_three(t.entries, *label) == zero {
                    continue;
                }
                let target = line_label(t.entries);
                assert_ne!(target, zero);
                grow(
                    layer,
                    next.entry(target).or_default(),
                    &steps,
                    i..i + 1,
                    false,
                );
            }
        }
        layers = next;
    }
    for (v, expected) in first.into_iter().zip([9, 6, 10, 8, 7, 7, 8, 10, 6, 9]) {
        assert!(v == 0 || v >= expected);
    }
}

const BM_WORDS: &[(i64, &[usize])] = &[
    (2, &[21, 9, 36, 33, 16, 11, 181]),
    (9, &[21, 9, 36, 33, 16, 11, 180]),
    (5, &[23, 10, 32, 16, 1, 31, 10, 181]),
    (6, &[23, 10, 32, 16, 1, 31, 10, 180]),
    (4, &[21, 9, 36, 29, 1, 38, 30, 0, 180]),
    (7, &[21, 9, 36, 29, 1, 38, 30, 0, 181]),
    (1, &[21, 5, 30, 13, 33, 23, 0, 17, 7, 167]),
    (10, &[21, 5, 30, 13, 33, 23, 0, 17, 7, 166]),
    (3, &[38, 19, 9, 37, 23, 1, 36, 39, 16, 1, 167]),
    (8, &[38, 19, 9, 37, 23, 1, 36, 39, 16, 1, 166]),
];

#[test]
fn cm19_geometric_counts() {
    assert_eq!(canonical_matrices().len(), 260);
}

fn canonical_matrices() -> std::collections::BTreeSet<(u32, i64, Block)> {
    use std::collections::{BTreeMap, BTreeSet};
    let mut steps = transitions_at(3);
    let mut canonical = BTreeMap::new();
    for &t in &steps {
        canonical
            .entry((t.src, line_label(adjoint(t))))
            .or_insert(t);
    }
    assert_eq!(canonical.len(), 8);
    let last = transitions_at(11);
    steps.extend_from_slice(&last);
    let mut prefix = vec![(true, ONE)];
    let mut counts = BTreeMap::new();
    let mut accepted = BTreeSet::new();
    let mut minima = [None; 10];
    for depth in 0..=10u32 {
        let size = if depth == 0 {
            1
        } else {
            4 * 3usize.pow(depth - 1)
        };
        assert_eq!(prefix.len(), size);
        let mut unique = Vec::new();
        for &(form, v) in &prefix {
            for step in last.iter().filter(|t| t.src == form && t.dst) {
                let product = compose_order(step.entries, v);
                assert!(!zero_three(product));
                unique.push(product);
                let [x, y, z, w] = residue_matrix(product);
                if y != 0 || x % 11 != z % 11 || w == 0 || w % 11 != 0 {
                    continue;
                }
                for j in 0..=(10 - depth) / 2 {
                    let factor = 3i64.pow(j);
                    if factor * x % 11 != 2 {
                        continue;
                    }
                    let k = w / 11 * factor * 6 % 11;
                    let n = depth + 2 * j;
                    let m @ [a, b, c, d] = product.map(|t| mul([factor, 0], t));
                    assert_eq!(three_content(m), j as usize);
                    let h = 11 * 3i64.pow(n);
                    let det = add(mul(a, d), mul([-1, 0], mul(b, c)));
                    assert_eq!(norm(det), h * h);
                    assert_eq!(inner(true, [a, c], [a, c]), [3 * h, 0]);
                    assert_eq!(inner(true, [b, d], [b, d]), [2 * h, 0]);
                    assert_eq!(inner(true, [a, c], [b, d]), [2 * h, h]);
                    assert!(accepted.insert((n, k, m)));
                    *counts.entry((n, k, j)).or_insert(0usize) += 1;
                    if j == 0 {
                        minima[k as usize - 1].get_or_insert(depth);
                    }
                }
            }
        }
        unique.sort_unstable();
        assert!(unique.windows(2).all(|x| x[0] != x[1]));
        println!(
            "{}",
            serde_json::json!({"depth":depth,"prefixes":size,"primitive_matrices":unique.len()})
        );
        if depth < 10 {
            let mut next = Vec::new();
            for (form, v) in prefix {
                for t in canonical.values().filter(|t| t.src == form) {
                    let m = compose_order(t.entries, v);
                    if !zero_three(m) {
                        next.push((t.dst, m));
                    }
                }
            }
            prefix = next;
        }
    }
    for &(k, word) in BM_WORDS {
        let m = word
            .iter()
            .fold(ONE, |v, &i| compose_order(steps[i].entries, v));
        assert!(accepted.contains(&((word.len() - 1) as u32, k, m)));
    }
    assert_eq!(minima, [9, 6, 10, 8, 7, 7, 8, 10, 6, 9].map(Some));
    println!("(depth, k, exponent) counts {counts:?}");
    accepted
}

#[test]
fn cm19_mixed_reflection() {
    let reflection = [[1, 0], [0, 0], [1, 1], [-1, 0]];
    let isometries: Vec<_> = transitions_at(1)
        .into_iter()
        .filter(|t| t.src && t.dst)
        .map(|t| t.entries)
        .collect();
    assert!(isometries.contains(&reflection));
    assert_eq!(compose_order(reflection, reflection), ONE);
    let rational = |m: Block| m.map(|[a, b]| (a + b).rem_euclid(11));
    assert_eq!(rational(reflection), [1, 0, 2, 10]);
    let trivial: Vec<_> = isometries
        .iter()
        .filter(|&&m| rational(m) == [1, 0, 0, 1])
        .collect();
    assert_eq!(trivial, vec![&ONE]);
    let all = canonical_matrices();
    let mut pairs = 0;
    let mut same = 0;
    let mut per_depth = [0; 5];
    for (i, &(depth, k, m)) in all.iter().enumerate() {
        let h = 11 * 3i64.pow(depth);
        let content = 3i64.pow(three_content(m) as u32);
        assert_eq!(ideal_index(&m), Z::from(content * content));
        let [a, b, c, d] = m;
        let det = add(mul(a, d), mul([-1, 0], mul(b, c)));
        assert!(det == [h, 0] || det == [-h, 0]);
        assert_eq!(h % (content * content), 0);
        let reflected = compose_order(reflection, m);
        assert!(all.contains(&(depth, 11 - k, reflected)));
        let adj = adjoint(Transition {
            src: true,
            dst: true,
            entries: m,
        });
        for &(n, l, other) in all.iter().take(i) {
            if depth != n {
                continue;
            }
            pairs += 1;
            let quotient = compose_order(other, adj);
            let integral = quotient.iter().flatten().all(|v| v % h == 0);
            assert_eq!(integral, l == 11 - k && other == reflected);
            if integral {
                assert_eq!(quotient.map(|x| x.map(|v| v / h)), reflection);
                same += 1;
                per_depth[(depth - 6) as usize] += 1;
            }
        }
    }
    assert_eq!(2 * same, all.len());
    println!(
        "{}",
        serde_json::json!({"isometries":isometries.len(),"matrices":all.len(),"pairs":pairs,"same":same,"kernels":per_depth})
    );
}

fn common_index([a, b, c, d]: Block, [e, f, g, h]: Block) -> Z {
    let mut cols = Vec::new();
    for [x, y] in [[a, b], [c, d], [e, f], [g, h]] {
        for v in [[1, 0], [0, 1]] {
            let [u, w] = mul(x, v);
            let [r, s] = mul(y, v);
            cols.push([u, w, r, s].map(Z::from));
        }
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
fn canonical_path(mut matrix: Block, depth: u32, cubics: &[Transition]) -> Vec<usize> {
    let mut src = true;
    let mut path = Vec::new();
    for _ in 0..depth {
        let (i, &step) = cubics
            .iter()
            .enumerate()
            .find(|(_, t)| t.src == src && zero_three(compose_order(matrix, adjoint(**t))))
            .unwrap();
        let quotient = compose_order(matrix, adjoint(step)).map(|x| x.map(|a| a / 3));
        assert_eq!(compose_order(quotient, step.entries), matrix);
        assert!(!zero_three(quotient));
        path.push(i);
        src = step.dst;
        matrix = quotient;
    }
    let adj = adjoint(Transition {
        src,
        dst: true,
        entries: matrix,
    });
    assert_eq!(compose_order(adj, matrix), ONE.map(|x| mul([11, 0], x)));
    path
}

#[test]
fn cm19_kernel_prefixes() {
    let cubics = transitions_at(3);
    let matrices = canonical_matrices();
    for depth in 6..=10 {
        let selected: Vec<_> = matrices
            .iter()
            .filter(|&&(n, k, m)| depth == n && k <= 5 && !zero_three(m))
            .map(|&(_, _, m)| (m, canonical_path(m, depth, &cubics)))
            .collect();
        assert_eq!(selected.len(), [2, 4, 8, 16, 86][(depth - 6) as usize]);
        let mut histogram = vec![0; depth as usize + 1];
        for (i, (a, u)) in selected.iter().enumerate() {
            assert_eq!(common_index(*a, ONE.map(|x| mul(x, [11, 0]))), Z::from(121));
            for (b, v) in &selected[..i] {
                let l = u.iter().zip(v).take_while(|(p, q)| p == q).count();
                let index = common_index(*a, *b);
                assert_eq!(index, Z::from(121) * Z::from(9).pow(l as u32));
                histogram[l] += 1;
            }
        }
        println!(
            "{}",
            serde_json::json!({"depth":depth,"primitive":selected.len(),"pairs_by_prefix":histogram})
        );
        assert_eq!(histogram[depth as usize], 0);
    }
}

fn three_valuation(mut x: Order) -> u32 {
    if x == [0, 0] {
        return u32::MAX;
    }
    let mut v = 0;
    while mod_three(x) == [0, 0] {
        x = x.map(|y| y / 3);
        v += 1;
    }
    v
}
fn smith_three(rows: &[Vector]) -> [u32; 2] {
    let a = rows
        .iter()
        .flatten()
        .copied()
        .map(three_valuation)
        .min()
        .unwrap();
    let mut d = u32::MAX;
    for (i, &[x, y]) in rows.iter().enumerate() {
        for &[z, w] in &rows[..i] {
            d = d.min(three_valuation(add(mul(x, w), mul([-1, 0], mul(y, z)))));
        }
    }
    assert!(d < u32::MAX && 2 * a <= d);
    [a, d - a]
}

#[test]
fn cm19_content_intersections() {
    let cubics = transitions_at(3);
    let mut selected = Vec::new();
    for (depth, k, m) in canonical_matrices() {
        if k > 5 {
            continue;
        }
        let i = three_content(m) as u32;
        let reduced = m.map(|x| x.map(|y| y / 3i64.pow(i)));
        let path = canonical_path(reduced, depth - 2 * i, &cubics);
        let [a, b, c, d] = m;
        let rows = [[a, b], [c, d]];
        assert_eq!(smith_three(&rows), [i, depth - i]);
        selected.push((m, path, rows, depth, i));
    }
    assert_eq!(selected.len(), 130);
    let mut histogram = [0; 11];
    let mut max_common = 0;
    for (index, (a, u, r, n, i)) in selected.iter().enumerate() {
        for (b, v, s, m, j) in &selected[..index] {
            let l = u.iter().zip(v).take_while(|(x, y)| x == y).count() as u32;
            let predicted = (*n).min(*m).min(i + j + l);
            assert_eq!(
                common_index(*a, *b),
                Z::from(121) * Z::from(9).pow(predicted)
            );
            let together = smith_three(&[r[0], r[1], s[0], s[1]]);
            assert_eq!(together[0] + together[1], predicted);
            let level = (1..=10)
                .find(|&t| {
                    let length = |[x, y]: [u32; 2]| x.min(t) + y.min(t);
                    let both = length(together);
                    length([*i, n - i]) != both || length([*j, m - j]) != both
                })
                .unwrap();
            assert_eq!(level, if i == j { i + l + 1 } else { (*i).min(*j) + 1 });
            histogram[level as usize] += 1;
            max_common = max_common.max(l);
        }
    }
    assert_eq!(histogram.iter().sum::<usize>(), 8385);
    let mut degrees = Vec::new();
    for level in 1..=10 {
        let modulus = 3i64.pow(level);
        let mut v = [1, 0];
        let expected = 4 * 3i64.pow(level - 1);
        for n in 1..=expected {
            v = mul([0, 1], v).map(|x| x.rem_euclid(modulus));
            assert_eq!(v == [1, 0], n == expected);
        }
        degrees.push(expected);
    }
    println!(
        "{}",
        serde_json::json!({"level_counts":histogram,"extension":degrees,"longest_prefix":max_common})
    );
}

fn residue_action([a, b, c, d]: Block, [x, y]: Vector, modulus: i64) -> Vector {
    [add(mul(a, x), mul(b, y)), add(mul(c, x), mul(d, y))].map(|v| v.map(|u| u.rem_euclid(modulus)))
}

fn generators(m: Block, modulus: i64) -> [Vector; 3] {
    let mut r = m;
    while zero_three(r) {
        r = r.map(|x| x.map(|y| y / 3));
    }
    let [a, b, c, d] = r;
    let [p, q] = if [a, b].map(mod_three) == [[0, 0]; 2] {
        [c, d]
    } else {
        [a, b]
    };
    let mut basis = [[[1, 0], [0, 0]], [[0, 0], [1, 0]], [q.map(|v| -v), p]];
    for v in &mut basis {
        while residue_action(m, *v, modulus) != [[0, 0]; 2] {
            *v = v.map(|x| x.map(|y| 3 * y));
        }
        *v = v.map(|x| x.map(|y| y.rem_euclid(modulus)));
        assert_eq!(residue_action(m, *v, modulus), [[0, 0]; 2]);
    }
    basis
}

#[test]
fn cm19_separating_inputs() {
    use std::collections::BTreeSet;
    let matrices: Vec<_> = canonical_matrices()
        .into_iter()
        .filter_map(|(_, k, m)| (k <= 5).then_some(m))
        .collect();
    assert_eq!(matrices.len(), 130);
    let mut seen = BTreeSet::new();
    for s in 1..=8 {
        let modulus = 3i64.pow(s);
        let actions: BTreeSet<_> = matrices
            .iter()
            .map(|m| m.map(|x| x.map(|y| y.rem_euclid(modulus))))
            .collect();
        let basis: Vec<_> = matrices.iter().map(|&m| generators(m, modulus)).collect();
        let mut classes = 0;
        let mut new = 0;
        for (i, &a) in matrices.iter().enumerate() {
            let mut unique = true;
            for (j, &b) in matrices[..i].iter().enumerate() {
                let test = |v| residue_action(a, v, modulus) == [[0, 0]; 2];
                let other = |v| residue_action(b, v, modulus) == [[0, 0]; 2];
                let witness = basis[i]
                    .iter()
                    .find(|&&v| !other(v))
                    .or_else(|| basis[j].iter().find(|&&v| !test(v)));
                if let Some(&v) = witness {
                    assert_ne!(test(v), other(v));
                    if seen.insert((i, j)) {
                        new += 1;
                        if s == 8 {
                            println!(
                                "{}",
                                serde_json::json!({"matrices":[a,b],"input":v,"outputs":[residue_action(a,v,modulus),residue_action(b,v,modulus)]})
                            );
                        }
                    }
                } else {
                    assert!(!seen.contains(&(i, j)));
                    unique = false;
                }
            }
            classes += usize::from(unique);
        }
        println!(
            "{}",
            serde_json::json!({"level":s,"actions":actions.len(),"kernels":classes,"new":new})
        );
        assert_eq!(new, [6668, 1110, 395, 138, 54, 16, 2, 2][s as usize - 1]);
    }
    assert_eq!(seen.len(), 8385);
}

fn quadratic_action_table() -> Vec<super::elliptic_a::EK> {
    use super::elliptic_a::valid;
    use super::field49_a::{BASE, K};
    BASE.validate();
    let mut points = vec![None];
    for x in 0..49 {
        for y in 0..49 {
            let p = Some((K([x % 7, x / 7]), K([y % 7, y / 7])));
            if valid(BASE, p) {
                points.push(p);
            }
        }
    }
    assert_eq!(points.len(), 55);
    points
}

fn axis_fingerprint(m: Block, points: &[super::elliptic_a::EK]) -> Vec<u8> {
    use super::elliptic_a::{add, EK};
    use super::field49_a::BASE;
    let mut data = Vec::new();
    for &p in points {
        let pi: EK = p.map(|(x, y)| (BASE.conjugate(x), BASE.conjugate(y)));
        let multiples = |x| {
            let mut v = vec![None];
            for i in 1..55 {
                v.push(add(BASE, v[i - 1], x));
            }
            assert_eq!(add(BASE, v[54], x), None);
            v
        };
        let a = multiples(p);
        let b = multiples(pi);
        for [x, y] in m {
            let out = add(
                BASE,
                a[x.rem_euclid(55) as usize],
                b[y.rem_euclid(55) as usize],
            );
            data.push(points.iter().position(|&z| z == out).unwrap() as u8);
        }
    }
    data
}

#[test]
fn cm19_action_fields() {
    use std::collections::BTreeSet;
    let all = canonical_matrices();
    let points = quadratic_action_table();
    for factor in [[1, 0], [4535, 388]] {
        let matrices: Vec<_> = all
            .iter()
            .filter(|(_, k, _)| *k <= 5)
            .map(|(_, _, m)| m.map(|x| mul(x, factor)))
            .collect();
        let mut seen = BTreeSet::new();
        let mut first = None;
        let mut p = [1, 0];
        for n in 1..=12 {
            p = mul([0, 1], p);
            let z = add(p, [-1, 0]);
            let m = norm(z);
            let classes: Vec<_> = matrices
                .iter()
                .map(|v| v.map(|x| mul(x, conj(z)).map(|a| a.rem_euclid(m))))
                .collect();
            let size = classes.iter().collect::<BTreeSet<_>>().len();
            let fingerprints = if n == 2 {
                Some(
                    matrices
                        .iter()
                        .map(|&x| axis_fingerprint(x, &points))
                        .collect::<Vec<_>>(),
                )
            } else {
                None
            };
            let mut new = 0;
            for i in 0..classes.len() {
                for j in 0..i {
                    let equal = classes[i] == classes[j];
                    if let Some(fp) = &fingerprints {
                        assert_eq!(fp[i] == fp[j], equal);
                    }
                    if !equal && seen.insert((i, j)) {
                        new += 1;
                    }
                }
            }
            if size == 130 && first.is_none() {
                first = Some(n);
            }
            println!(
                "{}",
                serde_json::json!({"factor":factor,"field":n,"actions":size,"new_pairs":new,"first":first})
            );
        }
    }
}

#[test]
fn cm19_action_domains() {
    use std::collections::{BTreeMap, BTreeSet};
    let mut by_k = BTreeMap::<_, BTreeSet<_>>::new();
    let mut actions = Vec::new();
    for (_, k, m) in canonical_matrices() {
        if k > 5 {
            continue;
        }
        let [a, b, c, d] = residue_matrix(m.map(|x| mul(x, [4535, 388])));
        assert_eq!([a % 11, b, c % 11, d], [1, 0, 1, 11 * k]);
        let v = [(a - 1) / 11, (c - 1) / 11, k];
        by_k.entry(k).or_default().insert(v);
        actions.push(v);
    }
    let evaluate = |[a, c, k]: [i64; 3], w, q| [(a * w) % 11, (c * w + k * q) % 11];
    for stable in [false, true] {
        let width = if stable { 1 } else { 11 };
        let mut classes = BTreeSet::new();
        for &v in &actions {
            classes.insert([evaluate(v, width - 1, 0), evaluate(v, 0, 1)]);
        }
        assert_eq!(classes.len(), if stable { 5 } else { 96 });
        let mut ranks = [0; 3];
        for (i, &[a, c, k]) in actions.iter().enumerate() {
            for &[x, y, j] in &actions[..i] {
                let rank = if !stable && a != x && k != j {
                    2
                } else if k != j || (!stable && (a != x || c != y)) {
                    1
                } else {
                    0
                };
                let mut hits = 0;
                for w in 0..width {
                    for q in 0..11 {
                        hits += usize::from(evaluate([a, c, k], w, q) == evaluate([x, y, j], w, q));
                    }
                }
                assert_eq!(hits * 11usize.pow(rank), width as usize * 11);
                ranks[rank as usize] += 1;
            }
        }
        let mut best = (0, 0, 0);
        for w in 0..width {
            for q in 0..11 {
                let size = actions
                    .iter()
                    .map(|&v| evaluate(v, w, q))
                    .collect::<BTreeSet<_>>()
                    .len();
                if size > best.0 {
                    best = (size, w, q);
                }
            }
        }
        let counts: Vec<_> = by_k
            .iter()
            .map(|(&k, v)| (k, if stable { 1 } else { v.len() }))
            .collect();
        let probes = if best.0 == classes.len() {
            vec![(best.1, best.2)]
        } else {
            vec![(1, 0), (0, 1)]
        };
        assert_eq!(
            actions
                .iter()
                .map(|&v| probes
                    .iter()
                    .map(|&(w, q)| evaluate(v, w, q))
                    .collect::<Vec<_>>())
                .collect::<BTreeSet<_>>()
                .len(),
            classes.len()
        );
        println!(
            "{}",
            serde_json::json!({"stable":stable,"actions":classes.len(),"by_k":counts,"pair_ranks":ranks,"best":best,"probes":probes})
        );
    }
}

#[test]
fn cm19_action_cost() {
    let cases: Vec<_> = canonical_matrices()
        .into_iter()
        .filter(|(_, k, _)| *k <= 5)
        .map(|(_, k, m)| (k, m, residue_matrix(m)))
        .collect();
    assert_eq!(cases.len(), 130);
    super::eleven::measure_complete_actions(&cases);
}

type LiftSet = std::collections::BTreeMap<(bool, [i64; 4]), Vec<usize>>;

fn prod121([a, b, c, d]: [i64; 4], [x, y, z, w]: [i64; 4]) -> [i64; 4] {
    [a * x + b * z, a * y + b * w, c * x + d * z, c * y + d * w].map(|n| n.rem_euclid(121))
}

fn extend_lifts(layer: &LiftSet, steps: &[Transition], early: bool) -> LiftSet {
    let mut out = LiftSet::new();
    for (&(form, m), path) in layer {
        for (i, t) in steps.iter().enumerate() {
            let v = residue_matrix(t.entries);
            let key = if early && t.src == form {
                (t.dst, prod121(v, m))
            } else if !early && t.dst == form {
                (t.src, prod121(m, v))
            } else {
                continue;
            };
            out.entry(key).or_insert_with(|| {
                let mut word = path.clone();
                if early {
                    word.push(i);
                } else {
                    word.insert(0, i);
                }
                word
            });
        }
    }
    out
}

#[test]
fn cm19_full_lifts() {
    let mut steps = transitions_at(3);
    let n = steps.len();
    steps.extend(transitions_at(11));
    let mut early = LiftSet::from([((true, [1, 0, 0, 1]), vec![])]);
    let mut late = LiftSet::new();
    for (i, t) in steps.iter().enumerate().skip(n) {
        if t.dst {
            late.entry((t.src, residue_matrix(t.entries)))
                .or_insert(vec![i]);
        }
    }
    let mut first = [None; 10];
    for depth in 0..=15u32 {
        if depth % 2 == 1 {
            early = extend_lifts(&early, &steps[..n], true);
        } else if depth > 0 {
            late = extend_lifts(&late, &steps[..n], false);
        }
        let mut hits = Vec::new();
        let h = 3_i64.pow(depth) % 11;
        for k in 1..=10i64 {
            if ![h, 11 - h].contains(&(4 * k % 11)) {
                continue;
            }
            let want = [2, 0, 2, 22 * k % 121];
            for (&(form, m @ [a, b, c, d]), path) in &early {
                let det = a * d - b * c;
                let u = (1..121).find(|j| (j * det).rem_euclid(121) == 1).unwrap();
                let inv = [d, -b, -c, a].map(|v| (v * u).rem_euclid(121));
                assert_eq!(prod121(inv, m), [1, 0, 0, 1]);
                if let Some(rest) = late.get(&(form, prod121(want, inv))) {
                    let mut word = path.clone();
                    word.extend_from_slice(rest);
                    assert_eq!(word.len(), depth as usize + 1);
                    replay_polar(&steps, &word, n, k);
                    let product = word
                        .iter()
                        .fold(ONE, |v, &i| compose_order(steps[i].entries, v));
                    assert_eq!(residue_matrix(product), want);
                    first[k as usize - 1].get_or_insert(depth);
                    hits.push(k);
                    break;
                }
            }
        }
        println!(
            "{}",
            serde_json::json!({"depth":depth,"early":early.len(),"late":late.len(),"hits":hits,"first":first})
        );
    }
}

fn peel_cubic(
    key: (bool, [i64; 4]),
    left: u32,
    steps: &[Transition],
    suffix: &LiftSet,
    seen: &mut std::collections::BTreeSet<(u32, bool, [i64; 4])>,
) -> Option<Vec<usize>> {
    let (form, target) = key;
    if !seen.insert((left, form, target)) {
        return None;
    }
    if left == 0 {
        return suffix.get(&key).cloned();
    }
    for (i, &t) in steps.iter().enumerate() {
        if t.src != form {
            continue;
        }
        let div = adjoint(t).map(|v| mul(v, [81, 0]));
        let next = residue_matrix(compose_order(target.map(|a| [a, 0]), div));
        if let Some(mut path) = peel_cubic((t.dst, next), left - 1, steps, suffix, seen) {
            path.insert(0, i);
            return Some(path);
        }
    }
    None
}

#[test]
fn cm19_lift_period() {
    let earlier = canonical_matrices();
    for &(_, k, m) in &earlier {
        assert_ne!(residue_matrix(m), [2, 0, 2, 22 * k % 121]);
    }
    assert_eq!(earlier.len(), 260);
    let mut steps = transitions_at(3);
    let n = steps.len();
    for &t in &steps {
        assert_eq!(
            compose_order(t.entries, adjoint(t)),
            ONE.map(|v| mul([3, 0], v))
        );
        assert!(steps
            .iter()
            .any(|v| v.src == t.dst && v.dst == t.src && v.entries == adjoint(t)));
    }
    assert_eq!(3_i64.pow(5) % 121, 1);
    steps.extend(transitions_at(11));
    let mut suffix = LiftSet::new();
    for (i, t) in steps.iter().enumerate().skip(n) {
        if t.dst {
            suffix.insert((t.src, residue_matrix(t.entries)), vec![i]);
        }
    }
    for _ in 0..4 {
        let mut prev = LiftSet::new();
        for ((form, m), p) in suffix {
            for (i, t) in steps[..n].iter().enumerate() {
                if t.dst != form {
                    continue;
                }
                let product = residue_matrix(compose_order(m.map(|a| [a, 0]), t.entries));
                prev.entry((t.src, product)).or_insert_with(|| {
                    let mut path = vec![i];
                    path.extend_from_slice(&p);
                    path
                });
            }
        }
        suffix = prev;
    }
    for depth in 11..=20u32 {
        let h = 3_i64.pow(depth) % 11;
        for k in 1..11 {
            if ![h, 11 - h].contains(&(4 * k % 11)) {
                continue;
            }
            let target = [2, 0, 2, 22 * k % 121];
            let mut seen = std::collections::BTreeSet::new();
            let word =
                peel_cubic((true, target), depth - 4, &steps[..n], &suffix, &mut seen).unwrap();
            assert_eq!(word.len(), depth as usize + 1);
            let m = word
                .iter()
                .fold(ONE, |v, &i| compose_order(steps[i].entries, v));
            assert_eq!(residue_matrix(m), target);
            replay_polar(&steps, &word, n, k);
            println!(
                "{}",
                serde_json::json!({"depth":depth,"k":k,"visited":seen.len(),"suffix":suffix.len()})
            );
        }
    }
}

#[test]
fn cm19_full_word_cost() {
    replay_full_paths(false);
}

#[test]
fn cm19_matched_chains() {
    replay_full_paths(true);
}

fn replay_full_paths(matched: bool) {
    let mut all = transitions_at(3);
    let n = all.len();
    all.extend(transitions_at(11));
    let words: &[(i64, &[usize])] = &[
        (2, &[34, 30, 1, 17, 6, 25, 10, 34, 20, 3, 34, 167]),
        (9, &[29, 14, 17, 0, 17, 5, 36, 38, 38, 18, 0, 167]),
        (5, &[29, 8, 33, 23, 6, 37, 29, 10, 23, 9, 18, 0, 167]),
        (6, &[32, 16, 3, 39, 34, 23, 1, 25, 8, 20, 4, 34, 167]),
        (4, &[25, 10, 38, 39, 20, 5, 25, 11, 20, 3, 32, 19, 13, 167]),
        (7, &[29, 2, 35, 18, 10, 38, 16, 8, 28, 14, 35, 19, 13, 167]),
        (
            1,
            &[25, 10, 25, 6, 28, 1, 31, 11, 24, 11, 32, 16, 4, 34, 167],
        ),
        (
            10,
            &[25, 4, 25, 6, 38, 39, 24, 8, 38, 33, 25, 5, 25, 13, 167],
        ),
        (
            3,
            &[
                32, 18, 13, 35, 33, 16, 11, 17, 12, 29, 3, 38, 21, 4, 36, 167,
            ],
        ),
        (
            8,
            &[
                25, 4, 38, 23, 11, 35, 38, 31, 12, 33, 24, 8, 37, 34, 34, 167,
            ],
        ),
    ];
    assert_eq!(words.len(), 10);
    for &(k, path) in words {
        replay_polar(&all, path, n, k);
        let steps: Vec<_> = path.iter().map(|&i| all[i].entries).collect();
        let mut m = ONE;
        let prefixes: Vec<_> = steps
            .iter()
            .map(|&v| {
                m = compose_order(v, m);
                residue_matrix(m)
            })
            .collect();
        assert_eq!(residue_matrix(m), [2, 0, 2, 22 * k % 121]);
        if matched {
            super::eleven::matched_chains(k, &steps, m);
        } else {
            super::eleven::measure_full_word(k, &steps, m, &prefixes);
        }
    }
}

fn cubic_candidates(n: &[u8], g: &[u8], r: &[u8]) -> Vec<(Order, Order)> {
    use super::divisor_a::H;
    use super::poly_d::{addp, bezout, derivative, divrem, pow, scale, subp, times};
    assert_eq!(bezout(&H, &derivative(&H)).0, vec![1]);
    let cubic = [6, 2, 0, 1];
    assert_eq!(bezout(&cubic, &derivative(&cubic)).0, vec![1]);
    let pull = |n: &[u8], d: &[u8], r: &[u8], s: &[u8], degree: usize| {
        assert_eq!(bezout(n, d).0, vec![1]);
        assert_eq!(n.len().max(d.len()), degree + 1);
        let rhs = addp(
            &pow(n, 3),
            &addp(&scale(&times(n, &pow(d, 2)), 2), &scale(&pow(d, 3), 6)),
        );
        assert_eq!(
            times(&times(&H, &pow(r, 2)), &pow(d, 3)),
            times(&rhs, &pow(s, 2))
        );
        let num = times(
            s,
            &subp(&times(&derivative(n), d), &times(n, &derivative(d))),
        );
        let (v, rem) = divrem(&num, &times(&pow(d, 2), r));
        assert!(rem.is_empty() && !v.is_empty() && v.len() <= 2);
        v
    };
    let one = pull(&[5, 0, 3], &[1], &[1], &[1], 2);
    let two = pull(&[1], &[0, 0, 1], &[1], &[0, 0, 0, 1], 2);
    let h = pull(n, g, r, &pow(g, 2), 3);
    assert_eq!(one, vec![0, 6]);
    assert_eq!(two, vec![5]);
    let trace = |sign: u8, base: &[u8]| {
        let conjugate = vec![sign * h[0] % 7, (7 - sign) * h[1] % 7];
        let sum = addp(&h, &conjugate);
        let hits: Vec<_> = (0..7).filter(|&i| scale(base, i) == sum).collect();
        assert_eq!(hits.len(), 1);
        i64::from(hits[0])
    };
    let residues = [trace(6, &one), trace(1, &two)];
    let mut disk = Vec::new();
    for b in -1..=1 {
        for a in -4..=4 {
            let z = [a, b];
            if norm(z) <= 6 {
                disk.push(z);
            }
        }
    }
    let mut pairs = Vec::new();
    for &x in &disk {
        for &y in &disk {
            if norm(x) + norm(y) == 6 && [x[0], y[0]].map(|z| z.rem_euclid(7)) == residues {
                pairs.push((x, y));
            }
        }
    }
    println!(
        "{}",
        serde_json::json!({"one":one,"two":two,"h":h,"traces":residues,"disk":disk,"pairs":pairs})
    );
    pairs
}

#[test]
fn cm19_trace_pairings() {
    let pairs = cubic_candidates(&[3, 1, 5, 1], &[1, 4, 1, 6], &[2, 1, 0, 2]);
    assert_eq!(pairs, vec![([1, 0], [2, 1])]);
}

#[test]
fn cm19_second_row() {
    use super::divisor_a::H;
    use super::elliptic_a::{add as add_ext, add_base, mul_base};
    use super::field49_a::{BASE, K};
    use super::field_d::{inv, mul as mult};
    use super::poly_d::evaluate;
    let n = [5, 0, 0, 6];
    let g = [1, 3, 1, 1];
    let r = [1, 6, 1, 2];
    let mut candidates = cubic_candidates(&n, &g, &r);
    assert_eq!(candidates.len(), 2);
    let point = Some((1, 3));
    let fibre = [1, 6].map(|z| {
        assert_eq!(evaluate(&H, z), mult(3, 3));
        assert_eq!(evaluate(&[5, 0, 3], z), 1);
        let a = inv(evaluate(&g, z));
        Some((
            mult(evaluate(&n, z), a),
            mult(mult(3, evaluate(&r, z)), mult(a, a)),
        ))
    });
    BASE.validate();
    assert_eq!(g[3], 1);
    let infinity = [1, 6].map(|sign| {
        let w = K([0, sign]);
        assert_eq!(BASE.mul(w, w), BASE.base(H[6]));
        Some((BASE.base(n[3]), BASE.scale(w, r[3])))
    });
    assert_eq!(add_ext(BASE, infinity[0], infinity[1]), None);
    let image = add_base(fibre[0], fibre[1]);
    candidates.retain(|&([a, b], _)| mul_base(point, (a + b).rem_euclid(11) as usize) == image);
    let w = [2, 1];
    let minus_b = mul([-1, 0], conj(w));
    let other = add([6, 0], mul(minus_b, w));
    println!(
        "{}",
        serde_json::json!({"fibre":fibre,"sum":image,"remaining":candidates})
    );
    assert_eq!(candidates, vec![(minus_b, other)]);
}

fn orientation(v: Vector) -> Vector {
    v.max(v.map(|[a, b]| [-a, -b]))
}

#[test]
fn cm19_low_covers() {
    use std::collections::BTreeSet;
    let named = [
        [[2, 0], [1, 1]],
        [[0, 0], [1, 0]],
        [[1, 0], [0, 0]],
        [[-2, -1], [3, 0]],
    ];
    let mut vectors = Vec::new();
    let mut disk = Vec::new();
    for b in -1..=1 {
        for a in -4..=4 {
            if norm([a, b]) <= 6 {
                disk.push([a, b]);
            }
        }
    }
    let direction = |v: Vector| {
        let [a, b] = v.map(|[x, y]| (x + y).rem_euclid(11));
        assert_ne!([a, b], [0, 0]);
        if a == 0 {
            [0, 1]
        } else {
            [1, (1..11).find(|i| a * i % 11 == 1).unwrap() * b % 11]
        }
    };
    for h in 1..=3 {
        let mut split = BTreeSet::new();
        for &x in &disk {
            for &y in &disk {
                if norm(x) + norm(y) != 2 * h {
                    continue;
                }
                let [a, b] = add(y, mul([1, 1], x));
                if a % 2 == 0 && b % 2 == 0 {
                    split.insert([x, [a / 2, b / 2]]);
                }
            }
        }
        assert_eq!(split, shell(true, h).into_iter().collect());
        let mut push = BTreeSet::new();
        let mut pull = BTreeSet::new();
        for v in split.into_iter().map(orientation).collect::<BTreeSet<_>>() {
            let dual = [
                inner(true, v, [[1, 0], [0, 0]]),
                inner(true, v, [[0, 0], [1, 0]]),
            ];
            let name = named.iter().position(|&w| orientation(w) == v);
            push.insert(direction(dual));
            pull.insert(direction(v));
            println!(
                "{}",
                serde_json::json!({"index":vectors.len(),"degree":h,"vector":v,"named":name,"pull":direction(v),"push":direction(dual)})
            );
            vectors.push(v);
        }
        println!(
            "{}",
            serde_json::json!({"degree":h,"pull":pull,"push":push})
        );
    }
    for v in named {
        assert!(vectors.contains(&orientation(v)));
    }
    let mut bases = Vec::new();
    let mut orthogonal = Vec::new();
    for (i, &v @ [a, c]) in vectors.iter().enumerate() {
        for (j, &w @ [b, d]) in vectors[..i].iter().enumerate() {
            let x = inner(true, v, w);
            let degree = norm(add(mul(a, d), mul([-1, 0], mul(c, b))));
            assert_eq!(
                degree + norm(x),
                inner(true, v, v)[0] * inner(true, w, w)[0]
            );
            if degree == 1 {
                bases.push((j, i));
            }
            if x == [0, 0] {
                orthogonal.push((j, i));
            }
        }
    }
    println!(
        "{}",
        serde_json::json!({"bases":bases,"orthogonal":orthogonal})
    );
}

fn cover_line(v: Vector) -> Option<i64> {
    let [a, b] = v.map(|[x, y]| (x + y).rem_euclid(11));
    if a == 0 {
        return (b != 0).then_some(11);
    }
    (0..11).find(|i| a * i % 11 == b)
}

#[test]
fn cm19_cover_minima() {
    use std::collections::{BTreeMap, BTreeSet};
    let mut disk = Vec::new();
    for b in -3..=3 {
        for a in -13..=13 {
            if norm([a, b]) <= 60 {
                disk.push([a, b]);
            }
        }
    }
    let mut pool = Vec::new();
    let mut minima = BTreeMap::new();
    for h in 1..=30 {
        let mut split = BTreeSet::new();
        for &x in &disk {
            for &y in &disk {
                if norm(x) + norm(y) != 2 * h {
                    continue;
                }
                let [a, b] = add(y, mul([1, 1], x));
                if a % 2 == 0 && b % 2 == 0 {
                    split.insert([x, [a / 2, b / 2]]);
                }
            }
        }
        assert_eq!(split, shell(true, h).into_iter().collect());
        for v in split.into_iter().map(orientation).collect::<BTreeSet<_>>() {
            let primitive = ideal_index(&v) == Z::from(1);
            if primitive {
                pool.push((h, v));
            }
            let dual = [
                inner(true, v, [[1, 0], [0, 0]]),
                inner(true, v, [[0, 0], [1, 0]]),
            ];
            for (push, t) in [(false, v), (true, dual)] {
                let Some(line) = cover_line(t) else {
                    assert!(!primitive);
                    continue;
                };
                for require in [false, true] {
                    if require && !primitive {
                        continue;
                    }
                    let (degree, choices) = minima
                        .entry((push, line, require))
                        .or_insert((h, Vec::new()));
                    if *degree == h {
                        choices.push(v);
                    }
                }
            }
        }
    }
    for ((push, line, require), (h, choices)) in &minima {
        let mut partners = Vec::new();
        for &[a, c] in choices {
            let found = pool
                .iter()
                .find(|(_, [b, d])| norm(add(mul(a, *d), mul([-1, 0], mul(c, *b)))) == 1);
            partners.push(found);
        }
        println!(
            "{}",
            serde_json::json!({"push":push,"slope":line,"primitive":require,"degree":h,"choices":choices,"partners":partners})
        );
    }
    println!(
        "{}",
        serde_json::json!({"classes":minima.len(),"pool":pool.len()})
    );
}

fn cover_dual(v: Vector) -> Vector {
    [
        inner(true, v, [[1, 0], [0, 0]]),
        inner(true, v, [[0, 0], [1, 0]]),
    ]
}

fn rotate([x, y]: Vector) -> Vector {
    [mul([-1, 0], y), x]
}

#[test]
fn cm19_joint_covers() {
    let mut minima = [[0; 12]; 12];
    let mut counts = [[0; 12]; 12];
    let mut incidence = [0; 7];
    let mut total = 0;
    for h in 1..=66 {
        let layer: std::collections::BTreeSet<_> =
            shell(true, h).into_iter().map(orientation).collect();
        for &v in &layer {
            if ideal_index(&v) != Z::from(1) {
                continue;
            }
            let row = cover_dual(v);
            let w = rotate(row);
            assert_eq!(cover_dual(w), rotate(v));
            assert_eq!(rotate(cover_dual(w)), v.map(|[a, b]| [-a, -b]));
            assert_eq!(inner(true, w, w), [h, 0]);
            assert_eq!(inner(true, v, w), [0, 0]);
            assert!(layer.contains(&orientation(w)));
            assert_eq!(ideal_index(&w), Z::from(1));
            let i = cover_line(v).unwrap() as usize;
            let j = cover_line(row).unwrap() as usize;
            let incident = cover_line(w) == Some(i as i64);
            assert_eq!(incident, h % 11 == 0);
            if incident {
                incidence[h as usize / 11] += 1;
            }
            if minima[i][j] == 0 {
                minima[i][j] = h;
            }
            if minima[i][j] == h {
                counts[i][j] += 1;
            }
            total += 1;
        }
    }
    let perp = |i: usize| {
        cover_line(rotate(if i == 11 {
            [[0, 0], [1, 0]]
        } else {
            [[1, 0], [i as i64, 0]]
        }))
        .unwrap() as usize
    };
    for i in 0..12 {
        for j in 0..12 {
            assert_eq!(minima[i][j], minima[perp(j)][perp(i)]);
            assert_eq!(counts[i][j], counts[perp(j)][perp(i)]);
        }
        println!(
            "{}",
            serde_json::json!({"pull":i,"degrees":minima[i],"multiplicities":counts[i]})
        );
    }
    println!(
        "{}",
        serde_json::json!({"total":total,"incident_by_multiple":incidence,"unreached":minima.iter().flatten().filter(|&&h|h==0).count()})
    );
}

fn shear(v: Vector, r: Vector) -> Block {
    std::array::from_fn(|i| add(ONE[i], mul(v[i / 2], r[i % 2])))
}

fn on_plane(m: Block) -> [i64; 4] {
    m.map(|[a, b]| (a + b).rem_euclid(11))
}

fn plane_product(x: [i64; 4], y: [i64; 4]) -> [i64; 4] {
    prod121(x, y).map(|a| a % 11)
}

#[test]
fn cm19_incident_chains() {
    use std::collections::{BTreeMap, BTreeSet};
    let id = on_plane(ONE);
    let mut letters = BTreeMap::new();
    let mut lines = BTreeSet::new();
    for h in [11, 22, 33] {
        for v in shell(true, h) {
            if v != orientation(v) || ideal_index(&v) != Z::from(1) {
                continue;
            }
            let row = cover_dual(v);
            let m @ [a, b, c, d] = shear(v, row);
            assert_eq!(add(mul(a, d), mul([-1, 0], mul(b, c))), [h + 1, 0]);
            let image = on_plane(m);
            assert_ne!(image, id);
            let mut power = id;
            for i in 1..=11 {
                power = plane_product(image, power);
                assert_eq!(power == id, i == 11);
            }
            lines.insert(cover_line(v).unwrap());
            let scalar = (1..11)
                .find(|&t| on_plane(shear(v, rotate(v).map(|x| mul([t, 0], x)))) == image)
                .unwrap();
            let [e, f, g, j] = shear(v, rotate(v).map(|x| mul([scalar, 0], x)));
            assert_eq!(add(mul(e, j), mul([-1, 0], mul(f, g))), [1, 0]);
            letters.entry(image).or_insert((h, v, scalar));
        }
        for inverse in [false, true] {
            let mut alphabet: BTreeSet<_> = letters.keys().copied().collect();
            if inverse {
                for &[a, b, c, d] in letters.keys() {
                    alphabet.insert([d, (-b).rem_euclid(11), (-c).rem_euclid(11), a]);
                }
            }
            let mut reached = BTreeSet::from([id]);
            let mut layer = vec![id];
            let mut profile = Vec::new();
            let mut orbit = BTreeSet::new();
            while !layer.is_empty() {
                let mut next = Vec::new();
                for x in &layer {
                    orbit.insert(cover_line([[x[0], 0], [x[2], 0]]).unwrap());
                    for &y in &alphabet {
                        let z @ [a, b, c, d] = plane_product(y, *x);
                        assert_eq!((a * d - b * c).rem_euclid(11), 1);
                        if reached.insert(z) {
                            next.push(z);
                        }
                    }
                }
                profile.push((layer.len(), orbit.len()));
                layer = next;
            }
            println!(
                "{}",
                serde_json::json!({"h":h,"inverse":inverse,"letters":alphabet.len(),"lines":lines,"profile":profile,"size":reached.len()})
            );
            assert_eq!(reached.len(), 1320);
        }
    }
    println!(
        "{}",
        serde_json::json!({"witnesses":letters.into_iter().collect::<Vec<_>>()})
    );
}

type Plane = [i64; 4];

fn degree_eleven_letters() -> std::collections::BTreeMap<Plane, (Plane, Plane)> {
    let mut letters = std::collections::BTreeMap::new();
    let s = [1, 0, 9, 2];
    let inv = [1, 0, 1, 6];
    assert_eq!(plane_product(s, inv), [1, 0, 0, 1]);
    for v in shell(true, 11) {
        if v != orientation(v) || ideal_index(&v) != Z::from(1) {
            continue;
        }
        let r = cover_dual(v);
        let [x, y] = v.map(|[a, b]| (a + b).rem_euclid(11));
        let [a, b] = r.map(|[a, b]| (a + b).rem_euclid(11));
        let col = plane_product(s, [x, 0, y, 0]);
        let row = plane_product([a, b, 0, 0], inv);
        let matrix = on_plane(shear(v, r));
        let [a, b, c, d] = plane_product(plane_product(s, matrix), inv);
        assert_eq!(
            plane_product(col, row),
            [a - 1, b, c, d - 1].map(|n| n.rem_euclid(11))
        );
        letters.insert(matrix, (col, row));
    }
    assert_eq!(letters.len(), 6);
    letters
}

fn diameter_word(alphabet: &[Plane]) -> Vec<Plane> {
    use std::collections::{BTreeSet, VecDeque};
    let id = [1, 0, 0, 1];
    let mut reached = BTreeSet::from([id]);
    let mut todo = VecDeque::from([(id, Vec::new())]);
    while let Some((m, path)) = todo.pop_front() {
        if path.len() == 6 {
            return path;
        }
        for &t in alphabet {
            let z = plane_product(t, m);
            if reached.insert(z) {
                let mut p = path.clone();
                p.push(t);
                todo.push_back((z, p));
            }
        }
    }
    panic!("missing sixth layer");
}

type Inputs = [super::elliptic_a::EP; 2];

fn centered(p: super::elliptic_a::EP, n: i64) -> super::elliptic_a::EP {
    use super::elliptic_a::add_base;
    let n = n.rem_euclid(11);
    if n == 0 {
        return None;
    }
    let q = if n > 5 {
        p.map(|(x, y)| (x, super::field_d::sub(0, y)))
    } else {
        p
    };
    let k = n.min(11 - n);
    let mut out = q;
    for i in (0..k.ilog2()).rev() {
        out = add_base(out, out);
        if (k >> i) & 1 != 0 {
            out = add_base(out, q);
        }
    }
    out
}

fn eval_plane([a, b, c, d]: Plane, [x, y]: Inputs) -> Inputs {
    use super::elliptic_a::add_base;
    let row = |u, v| add_base(centered(x, u), centered(y, v));
    [row(a, b), row(c, d)]
}

#[test]
fn cm19_class_word_cost() {
    use super::divisor_a::{cantor, gamma, pull1, pull2, push, Div};
    use super::elliptic_a::{add_base, points};
    use super::field_d::{counts, reset};
    use std::collections::BTreeMap;
    let letters = degree_eleven_letters();
    let alphabet: Vec<_> = letters.keys().copied().collect();
    let mut words: Vec<_> = alphabet.iter().map(|&v| vec![v]).collect();
    words.push(diameter_word(&alphabet));
    let extract = |d: &Div| {
        let (p, q) = push(d).pair;
        [p, q]
    };
    let recover = |[p, q]: Inputs| cantor(&pull1(centered(p, 6)), &pull2(centered(q, 6)));
    let correction = |[x, y]: Inputs, ([a, _, b, _], [c, d, _, _]): (Plane, Plane)| {
        let p = add_base(centered(x, c), centered(y, d));
        [centered(p, a), centered(p, b)]
    };
    reset();
    let mut classes = BTreeMap::new();
    let pts = points();
    for &p in &pts {
        for &q in &pts {
            classes.insert([p, q], cantor(&gamma(p), &pull2(q)));
        }
    }
    assert_eq!(classes.len(), 121);
    let setup = counts();
    for word in words {
        let factors: Vec<_> = word.iter().map(|m| letters[m]).collect();
        let m = word.iter().fold([1, 0, 0, 1], |v, &t| plane_product(t, v));
        let direct = plane_product(plane_product([1, 0, 9, 2], m), [1, 0, 1, 6]);
        let mut verified = [0; 3];
        let mut totals = [[0; 3]; 3];
        let sum = |dest: &mut [u64; 3], cost: [u64; 3]| {
            for (x, y) in dest.iter_mut().zip(cost) {
                *x += y;
            }
        };
        for (&v, input) in &classes {
            reset();
            let mut cursor = v;
            let mut div = input.clone();
            for (&t, &factor) in word.iter().zip(&factors) {
                cursor = eval_plane(t, cursor);
                div = cantor(&div, &recover(correction(extract(&div), factor)));
                assert_eq!(div, classes[&cursor]);
            }
            assert_eq!(cursor, eval_plane(m, v));
            sum(&mut verified, counts());
            let execute = |arm| match arm {
                0 => factors.iter().fold(input.clone(), |z, &factor| {
                    cantor(&z, &recover(correction(extract(&z), factor)))
                }),
                1 => recover(factors.iter().fold(extract(input), |z, &factor| {
                    let [p, q] = correction(z, factor);
                    [add_base(z[0], p), add_base(z[1], q)]
                })),
                _ => recover(eval_plane(direct, extract(input))),
            };
            for (arm, total) in totals.iter_mut().enumerate() {
                reset();
                assert_eq!(execute(arm), div);
                let cost = counts();
                reset();
                assert_eq!(execute(arm), div);
                assert_eq!(cost, counts());
                sum(total, cost);
            }
        }
        println!(
            "{}",
            serde_json::json!({"word":word,"split_matrix":direct,"setup":setup,"verified":verified,"totals":totals})
        );
    }
}

type Program = Vec<(i64, i64)>;
fn signed_code(a: i64, b: i64) -> i64 {
    let p = a.rem_euclid(11) * 11 + b.rem_euclid(11);
    let n = (-a).rem_euclid(11) * 11 + (-b).rem_euclid(11);
    if p < n {
        p
    } else {
        -n
    }
}
fn unpack(x: i64) -> [i64; 2] {
    [x / 11, x % 11]
}
fn bit(x: i64) -> u64 {
    let [a, b] = unpack(x.abs());
    assert!((a == 0 && (1..=5).contains(&b)) || (1..=5).contains(&a));
    1 << if a == 0 { b - 1 } else { 5 + (a - 1) * 11 + b }
}
fn sum_code(x: i64, y: i64) -> i64 {
    let [a, b] = unpack(x);
    let [c, d] = unpack(y);
    signed_code(a + c, b + d)
}
fn rows_mask([a, b, c, d]: Plane) -> u64 {
    bit(signed_code(a, b)) | bit(signed_code(c, d))
}

fn shared_programs() -> std::collections::BTreeMap<Plane, Program> {
    use std::collections::{BTreeMap, BTreeSet};
    let mut goals = BTreeMap::<_, Vec<_>>::new();
    for i in 0i64..14641 {
        let m @ [a, b, c, d] = [i / 1331, i / 121 % 11, i / 11 % 11, i % 11];
        if (a * d - b * c).rem_euclid(11) == 1 {
            goals.entry(rows_mask(m)).or_default().push(m);
        }
    }
    let mut output = BTreeMap::new();
    let root = bit(11) | bit(1);
    let mut level = vec![(root, vec![11, 1], Program::new())];
    let mut visited = 1;
    for depth in 0..=6 {
        for (mask, values, path) in &level {
            let added = *values.last().unwrap();
            for &v in &values[..values.len() - 1] {
                if let Some(group) = goals.remove(&(bit(v) | bit(added))) {
                    let mut replay = root;
                    for &(x, y) in path {
                        assert_ne!(replay & bit(x), 0);
                        assert_ne!(replay & bit(y), 0);
                        let z = bit(sum_code(x, y));
                        assert_eq!(replay & z, 0);
                        replay |= z;
                    }
                    assert_eq!(replay, *mask);
                    for m in group {
                        assert_eq!(rows_mask(m) & replay, rows_mask(m));
                        output.insert(m, path.clone());
                    }
                }
            }
        }
        println!(
            "{}",
            serde_json::json!({"depth":depth,"states":level.len(),"visited":visited,"covered":output.len()})
        );
        if goals.is_empty() || depth == 6 {
            break;
        }
        let mut seen = BTreeSet::new();
        let mut next = Vec::new();
        for (mask, values, path) in level {
            for (i, &x) in values.iter().enumerate() {
                for &v in &values[..=i] {
                    for y in [v, -v] {
                        let z = sum_code(x, y);
                        if z == 0 || mask & bit(z) != 0 {
                            continue;
                        }
                        let new = mask | bit(z);
                        if !seen.insert(new) {
                            continue;
                        }
                        visited += 1;
                        assert!(visited <= 2_000_000);
                        let mut p = path.clone();
                        p.push((x, y));
                        let mut w = values.clone();
                        w.push(z.abs());
                        next.push((new, w, p));
                    }
                }
            }
        }
        level = next;
    }
    output
}

const CH_MATRICES: [Plane; 7] = [
    [1, 0, 4, 1],
    [1, 0, 7, 1],
    [4, 6, 4, 9],
    [4, 5, 7, 9],
    [9, 6, 4, 4],
    [9, 5, 7, 4],
    [8, 6, 7, 4],
];
#[test]
fn cm19_shared_programs() {
    let programs = shared_programs();
    for m in CH_MATRICES {
        println!(
            "{}",
            serde_json::json!({"matrix":m,"program":programs.get(&m)})
        );
    }
}

fn eval_shared(m: Plane, program: &Program, p: Inputs) -> Inputs {
    use super::elliptic_a::add_base;
    let mut slots = [None; 66];
    slots[11] = p[0];
    slots[1] = p[1];
    let sign = |p: super::elliptic_a::EP, n: i64| {
        if n < 0 {
            p.map(|(x, y)| (x, super::field_d::sub(0, y)))
        } else {
            p
        }
    };
    for &(a, b) in program {
        let r = add_base(
            sign(slots[a.unsigned_abs() as usize], a),
            sign(slots[b.unsigned_abs() as usize], b),
        );
        let z = sum_code(a, b);
        slots[z.unsigned_abs() as usize] = sign(r, z);
    }
    let [a, b, c, d] = m;
    [signed_code(a, b), signed_code(c, d)].map(|i| sign(slots[i.unsigned_abs() as usize], i))
}

#[test]
fn cm19_shared_cost() {
    use super::divisor_a::{cantor, gamma, pull1, pull2, push, Div};
    use super::elliptic_a::points;
    use super::field_d::{counts, reset};
    let programs = shared_programs();
    assert_eq!(programs.len(), 1320);
    let pts = points();
    let mut stats = [[0; 3]; 7];
    for (&m, path) in &programs {
        let mut costs = [0; 2];
        for &x in &pts {
            for &y in &pts {
                reset();
                let result = eval_shared(m, path, [x, y]);
                costs[0] += counts()[1];
                reset();
                assert_eq!(eval_plane(m, [x, y]), result);
                costs[1] += counts()[1];
            }
        }
        let index = if costs[0] < costs[1] {
            0
        } else if costs[0] == costs[1] {
            1
        } else {
            2
        };
        stats[path.len()][index] += 1;
    }
    println!("{}", serde_json::json!({"win_tie_loss":stats}));
    reset();
    let pts = points();
    let mut inputs = Vec::new();
    for &x in &pts {
        for &y in &pts {
            inputs.push(cantor(&gamma(x), &pull2(y)));
        }
    }
    let setup = counts();
    let reference = [799657, 799767, 921227, 921227, 921227, 921227, 938827];
    for (m, expected) in CH_MATRICES.into_iter().zip(reference) {
        let run = |d: &Div, shared| {
            let (x, y) = push(d).pair;
            let [p, q] = if shared {
                eval_shared(m, &programs[&m], [x, y])
            } else {
                eval_plane(m, [x, y])
            };
            cantor(&pull1(centered(p, 6)), &pull2(centered(q, 6)))
        };
        let mut totals = [[0; 3]; 2];
        for d in &inputs {
            let mut outputs = Vec::new();
            for (arm, total) in totals.iter_mut().enumerate() {
                reset();
                let result = run(d, arm == 1);
                let cost = counts();
                reset();
                assert_eq!(result, run(d, arm == 1));
                assert_eq!(cost, counts());
                outputs.push(result);
                for (v, a) in total.iter_mut().zip(cost) {
                    *v += a;
                }
            }
            assert_eq!(outputs[0], outputs[1]);
        }
        assert_eq!(totals[0][1], expected);
        println!(
            "{}",
            serde_json::json!({"matrix":m,"setup":setup,"direct_shared":totals})
        );
    }
}

fn scalar_control(m: Plane, inputs: Inputs, route: usize) -> Inputs {
    use super::elliptic_a::{add_base, EP};
    fn prefix(memory: &mut [Option<EP>; 11], k: usize, alternate: bool) -> EP {
        if let Some(v) = memory[k] {
            return v;
        }
        let out = if k > 5 {
            prefix(memory, 11 - k, alternate).map(|(x, y)| (x, super::field_d::sub(0, y)))
        } else {
            let (a, b) = match k {
                2 => (1, 1),
                3 => (2, 1),
                4 => (2, 2),
                5 if alternate => (3, 2),
                5 => (4, 1),
                _ => unreachable!(),
            };
            add_base(prefix(memory, a, alternate), prefix(memory, b, alternate))
        };
        memory[k] = Some(out);
        out
    }
    let mut cache = [[None; 11]; 2];
    cache[0][1] = Some(inputs[0]);
    cache[1][1] = Some(inputs[1]);
    std::array::from_fn(|i| {
        let a = m[2 * i];
        let b = m[2 * i + 1];
        let mut term = |j: usize, n: i64| {
            if route == 0 {
                centered(inputs[j], n)
            } else {
                prefix(&mut cache[j], n as usize, (route - 1) & (1 << j) != 0)
            }
        };
        if a == 0 {
            term(1, b)
        } else if b == 0 {
            term(0, a)
        } else {
            add_base(term(0, a), term(1, b))
        }
    })
}

#[test]
fn cm19_scalar_controls() {
    use super::divisor_a::{cantor, gamma, pull1, pull2, push};
    use super::elliptic_a::points;
    use super::field_d::{counts, reset};
    let pts = points();
    let mut conversion = 0;
    for &x in &pts {
        for &y in &pts {
            let d = cantor(&gamma(x), &pull2(y));
            reset();
            let (p, q) = push(&d).pair;
            assert_eq!(cantor(&pull1(centered(p, 6)), &pull2(centered(q, 6))), d);
            conversion += counts()[1];
        }
    }
    let mut stats = [[[0; 3]; 7]; 2];
    let programs = shared_programs();
    assert_eq!(programs.len(), 1320);
    let mut losses = Vec::new();
    for (m, path) in programs {
        let mut totals = [0; 6];
        for &x in &pts {
            for &y in &pts {
                reset();
                let target = eval_shared(m, &path, [x, y]);
                totals[5] += counts()[1];
                for (route, total) in totals[..5].iter_mut().enumerate() {
                    reset();
                    assert_eq!(scalar_control(m, [x, y], route), target);
                    *total += counts()[1];
                }
            }
        }
        let cached = *totals[1..5].iter().min().unwrap();
        for (record, c) in stats.iter_mut().zip([totals[0], cached]) {
            let bucket = if totals[5] < c {
                0
            } else if totals[5] == c {
                1
            } else {
                2
            };
            record[path.len()][bucket] += 1;
        }
        if cached < totals[5] {
            losses.push((totals[5] - cached, m));
        }
        if let Some(i) = CH_MATRICES.iter().position(|&v| v == m) {
            let classes = [totals[0], cached, totals[5]].map(|n| n + conversion);
            assert_eq!(
                classes[2],
                [793297, 793517, 843497, 843277, 846117, 846337, 822397][i]
            );
            println!(
                "{}",
                serde_json::json!({"matrix":m,"split":totals,"classes":classes})
            );
        }
    }
    println!(
        "{}",
        serde_json::json!({"conversion":conversion,"independent_cached":stats,"max_loss":losses.iter().max()})
    );
}

fn sign_plan(m: Plane, path: &Program, flags: usize) -> (Program, [i64; 2], u32) {
    let mut live = [bit(11) | bit(1), 0];
    let mut changes = 0;
    let mut steps = Vec::new();
    let request = |x: i64, live: &mut [u64; 2], changes: &mut u32| {
        let slot = usize::from(x < 0);
        if live[slot] & bit(x) == 0 {
            assert_ne!(live[1 - slot] & bit(x), 0);
            *changes += 1;
            live[slot] |= bit(x);
        }
    };
    for (i, &(a, b)) in path.iter().enumerate() {
        let sign = if flags & (1 << i) == 0 { 1 } else { -1 };
        let (x, y) = (sign * a, sign * b);
        request(x, &mut live, &mut changes);
        request(y, &mut live, &mut changes);
        steps.push((x, y));
        let z = sum_code(x, y);
        live[usize::from(z < 0)] |= bit(z);
    }
    let [a, b, c, d] = m;
    let rows = [signed_code(a, b), signed_code(c, d)];
    for x in rows {
        request(x, &mut live, &mut changes);
    }
    (steps, rows, changes)
}

fn scheduled(p: Inputs, plan: &(Program, [i64; 2], u32)) -> Inputs {
    use super::elliptic_a::{add_base, EP};
    let mut slots = [None; 132];
    let index = |a: i64| a.unsigned_abs() as usize + 66 * usize::from(a < 0);
    slots[index(11)] = Some(p[0]);
    slots[index(1)] = Some(p[1]);
    let fetch = |x: i64, slots: &mut [Option<EP>; 132]| {
        if let Some(q) = slots[index(x)] {
            return q;
        }
        let q = slots[index(-x)]
            .unwrap()
            .map(|(x, y)| (x, super::field_d::sub(0, y)));
        slots[index(x)] = Some(q);
        q
    };
    for &(a, b) in &plan.0 {
        let r = add_base(fetch(a, &mut slots), fetch(b, &mut slots));
        slots[index(sum_code(a, b))] = Some(r);
    }
    plan.1.map(|x| fetch(x, &mut slots))
}

#[test]
fn cm19_sign_plan() {
    use super::elliptic_a::points;
    use super::field_d::{counts, reset};
    let pts = points();
    let mut stats = [[0; 3]; 7];
    let mut changes = std::collections::BTreeMap::new();
    let mut losses = Vec::new();
    let mut prior = [0; 3];
    for (m, path) in shared_programs() {
        let best = (0..1 << path.len())
            .map(|flags| sign_plan(m, &path, flags))
            .min_by_key(|t| t.2)
            .unwrap();
        let old = sign_plan(m, &path, 0);
        let mut cost = [0u64; 7];
        for &x in &pts {
            for &y in &pts {
                let p = [x, y];
                reset();
                let z = scheduled(p, &best);
                cost[0] += counts()[1];
                reset();
                assert_eq!(scheduled(p, &old), z);
                cost[1] += counts()[1];
                reset();
                assert_eq!(eval_shared(m, &path, p), z);
                cost[2] += counts()[1];
                for (i, total) in cost[3..].iter_mut().enumerate() {
                    reset();
                    assert_eq!(scalar_control(m, p, i + 1), z);
                    *total += counts()[1];
                }
            }
        }
        assert_eq!(cost[1] - cost[0], 110 * u64::from(old.2 - best.2));
        assert!(cost[2] >= cost[0]);
        let cached = *cost[3..].iter().min().unwrap();
        let bucket = |c| {
            if c < cached {
                0
            } else if c == cached {
                1
            } else {
                2
            }
        };
        stats[path.len()][bucket(cost[0])] += 1;
        prior[bucket(cost[2])] += 1;
        *changes
            .entry((bucket(cost[2]), bucket(cost[0])))
            .or_insert(0) += 1;
        if cost[0] > cached {
            losses.push((cost[0] - cached, m));
        }
        if CH_MATRICES.contains(&m) {
            println!(
                "{}",
                serde_json::json!({"m":m,"best":best,"cost":cost,"cached":cached})
            );
        }
    }
    assert_eq!(prior, [1144, 88, 88]);
    println!(
        "{}",
        serde_json::json!({"stats":stats,"changes":changes.into_iter().collect::<Vec<_>>(),"worst":losses.iter().max()})
    );
}

type SignedPlan = (Program, [i64; 2], u32);
struct WeightedSearch {
    weights: [u64; 3],
    best: Vec<(u64, SignedPlan)>,
    targets: [u64; 7],
    visited: [usize; 7],
    tested: [usize; 7],
}

impl WeightedSearch {
    fn run(&mut self, values: &mut Vec<i64>, path: &mut Program, mask: u64, sinks: u64, cost: u64) {
        let depth = path.len();
        self.visited[depth] += 1;
        let min = *self.weights.iter().min().unwrap();
        let mut extend = false;
        for (i, &m) in CH_MATRICES.iter().enumerate() {
            let missing = (self.targets[i] & !mask).count_ones();
            if missing == 0 {
                if sinks & !self.targets[i] == 0 && cost < self.best[i].0 {
                    self.tested[i] += 1;
                    for flags in 0..1 << depth {
                        let plan = sign_plan(m, path, flags);
                        let value = cost + 110 * u64::from(plan.2);
                        if value < self.best[i].0 {
                            self.best[i] = (value, plan);
                        }
                    }
                }
            } else if cost + min * u64::from(missing) < self.best[i].0 {
                extend = true;
            }
        }
        if !extend {
            return;
        }
        assert!(depth < 6);
        for i in 0..values.len() {
            let x = values[i];
            for j in 0..=i {
                let y = values[j];
                let [a, b] = unpack(x);
                let [c, d] = unpack(y);
                let index = if i == j {
                    1
                } else if (a * d - b * c) % 11 == 0 {
                    2
                } else {
                    0
                };
                for v in [y, -y] {
                    let z = sum_code(x, v).abs();
                    if z == 0 || mask & bit(z) != 0 {
                        continue;
                    }
                    values.push(z);
                    path.push((x, v));
                    self.run(
                        values,
                        path,
                        mask | bit(z),
                        (sinks & !(bit(x) | bit(y))) | bit(z),
                        cost + self.weights[index],
                    );
                    path.pop();
                    values.pop();
                }
            }
        }
    }
}

#[test]
fn cm19_weighted_programs() {
    use super::elliptic_a::{add_base, mul_base, points};
    use super::field_d::{counts, reset};
    let pts = points();
    let measure = |s: usize| {
        let mut total = 0;
        for &x in &pts {
            for &y in &pts {
                let t = if s == 0 { y } else { mul_base(x, s) };
                reset();
                let _ = add_base(x, t);
                total += counts()[1];
            }
        }
        total
    };
    let weights = [measure(0), measure(1), measure(2)];
    for s in 3..=9 {
        assert_eq!(measure(s), weights[2]);
    }
    let programs = shared_programs();
    let replay = |m, plan: &SignedPlan| {
        let mut total = 0;
        for &x in &pts {
            for &y in &pts {
                let target = eval_plane(m, [x, y]);
                reset();
                assert_eq!(scheduled([x, y], plan), target);
                total += counts()[1];
            }
        }
        total
    };
    let mut best = Vec::new();
    for m in CH_MATRICES {
        let path = &programs[&m];
        let plan = (0..1 << path.len())
            .map(|s| sign_plan(m, path, s))
            .min_by_key(|x| x.2)
            .unwrap();
        let total = replay(m, &plan);
        assert!(total < 7 * weights.iter().min().unwrap());
        best.push((total, plan));
    }
    let before: Vec<_> = best.iter().map(|t| t.0).collect();
    let mut state = WeightedSearch {
        weights,
        best,
        targets: CH_MATRICES.map(rows_mask),
        visited: [0; 7],
        tested: [0; 7],
    };
    state.run(&mut vec![11, 1], &mut Vec::new(), bit(11) | bit(1), 0, 0);
    println!(
        "{}",
        serde_json::json!({"weights":weights,"before":before,"visited":state.visited,"tested":state.tested})
    );
    for (m, (total, plan)) in CH_MATRICES.into_iter().zip(state.best) {
        assert_eq!(replay(m, &plan), total);
        println!("{}", serde_json::json!({"m":m,"optimal":total,"plan":plan}));
    }
}

type Digits11 = [i64; 11];
fn frobenius_value(d: Digits11) -> Order {
    d.into_iter()
        .rev()
        .fold([0, 0], |v, n| add(mul([0, 1], v), [n, 0]))
}
fn signed_weight(d: Digits11) -> i64 {
    d.iter().map(|x| x.abs()).sum()
}

#[test]
fn cm19_sparse_projection() {
    use std::collections::BTreeMap;
    let delta = [-1, 1];
    let trace = frobenius_value([1; 11]);
    let z = mul(delta, trace);
    let modulus = norm(z);
    assert_eq!(modulus, 121 * 16_341_293);
    let rho = [9070, 776];
    assert_eq!(mul(delta, rho), mul([2, 0], trace));
    let key = |v| mul(v, conj(z)).map(|x| x.rem_euclid(modulus));
    let mut half = BTreeMap::from([([0, 0], [0; 11])]);
    let mut layer = vec![[0; 11]];
    for _ in 0..6 {
        let mut next = Vec::new();
        for v in layer {
            for i in 0..11 {
                for t in [-1, 1] {
                    let mut d = v;
                    d[i] += t;
                    if let std::collections::btree_map::Entry::Vacant(e) =
                        half.entry(key(frobenius_value(d)))
                    {
                        e.insert(d);
                        next.push(d);
                    }
                }
            }
        }
        layer = next;
        println!(
            "{}",
            serde_json::json!({"half":half.len(),"layer":layer.len()})
        );
    }
    let mut goals = std::collections::BTreeSet::new();
    for j in 0..11 {
        let target = add(rho, mul([j, 0], trace));
        assert!(goals.insert(key(target)));
        let mut best = None;
        for (&x, &d) in &half {
            let [a, b] = key(target);
            let r = [
                (a - x[0]).rem_euclid(modulus),
                (b - x[1]).rem_euclid(modulus),
            ];
            if let Some(other) = half.get(&r) {
                let v: Digits11 = std::array::from_fn(|i| d[i] + other[i]);
                let cand = (signed_weight(v), v);
                if best.is_none_or(|w| cand < w) {
                    best = Some(cand);
                }
            }
        }
        if let Some((_, d)) = best {
            let value = frobenius_value(d);
            let diff = add(value, mul([-1, 0], target));
            let quotient = mul(diff, conj(z)).map(|x| x / modulus);
            assert_eq!(mul(z, quotient), diff);
            assert_eq!(key(mul(delta, value)), key(mul([2, 0], trace)));
            assert_eq!(d.iter().sum::<i64>().rem_euclid(11), 1);
        }
        println!("{}", serde_json::json!({"lift":j,"best":best}));
    }
}

const RHO_SEED: Digits11 = [1, 5, 5, 3, 1, -1, -3, -5, -7, -9, -11];

fn carry_search(
    i: usize,
    remaining: i64,
    bound: i64,
    c: &mut Digits11,
    d: &mut Digits11,
    hits: &mut Vec<Digits11>,
) {
    if i == 11 {
        hits.push(*d);
        return;
    }
    let base = RHO_SEED[i] + 3 * c[(i + 10) % 11] + c[(i + 9) % 11];
    let lo = if i >= 9 {
        c[i]
    } else {
        (-bound).max(-(remaining + base).div_euclid(7))
    };
    let hi = if i >= 9 {
        c[i]
    } else {
        bound.min((remaining - base).div_euclid(7))
    };
    for t in lo..=hi {
        c[i] = t;
        d[i] = base + 7 * t;
        let left = remaining - d[i].abs();
        if left >= 0 {
            carry_search(i + 1, left, bound, c, d, hits);
        }
    }
}

fn minimum_lift_digits() -> Vec<Digits11> {
    use std::collections::BTreeSet;
    let trace = frobenius_value([1; 11]);
    let rho = [9070, 776];
    assert_eq!(frobenius_value(RHO_SEED), add(rho, mul([-11, 0], trace)));
    let z = mul([-1, 1], trace);
    let mut hits = Vec::new();
    for budget in 12..=30i64 {
        let bound = (budget + 11) / 3;
        let mut c = [0; 11];
        for x in -bound..=bound {
            for y in -bound..=bound {
                c[9] = x;
                c[10] = y;
                carry_search(0, budget, bound, &mut c, &mut [0; 11], &mut hits);
            }
        }
        println!(
            "{}",
            serde_json::json!({"budget":budget,"bound":bound,"hits":hits.len()})
        );
        if !hits.is_empty() {
            assert!(budget > 12);
            let mut distinct = BTreeSet::new();
            for &v in &hits {
                assert_eq!(signed_weight(v), budget);
                for i in 0..11 {
                    let mut rotated = v;
                    rotated.rotate_right(i);
                    assert!(distinct.insert(rotated));
                    let diff = add(
                        frobenius_value(rotated),
                        add([-9070, -776], mul([-(((2 * i) % 11) as i64), 0], trace)),
                    );
                    let q = mul(diff, conj(z)).map(|x| x / norm(z));
                    assert_eq!(mul(q, z), diff);
                }
            }
            break;
        }
    }
    hits
}

#[test]
fn cm19_cyclic_carries() {
    let hits = minimum_lift_digits();
    let mut summary = std::collections::BTreeMap::new();
    for v in &hits {
        let support = v.iter().filter(|&&x| x != 0).count();
        let height = v.iter().map(|x| x.abs()).max().unwrap();
        *summary.entry((support, height)).or_insert(0) += 1;
    }
    println!(
        "{}",
        serde_json::json!({"summary":summary.into_iter().collect::<Vec<_>>(),"first":hits.first(),"last":hits.last()})
    );
}

const K_ORDER: i64 = 16_341_293;
type ShiftStep = (usize, usize, i64);

fn shift_scalars() -> [i64; 11] {
    let lambda = (0..K_ORDER)
        .find(|x| (4535 + 388 * x) % K_ORDER == 0)
        .unwrap();
    assert_eq!((lambda * lambda + 3 * lambda + 7) % K_ORDER, 0);
    let mut p = 1;
    let powers = std::array::from_fn(|_| {
        let t = p;
        p = p * lambda % K_ORDER;
        t
    });
    assert_eq!(p, 1);
    assert_ne!(lambda, 1);
    powers
}

fn expand_shifts(steps: &[ShiftStep]) -> Digits11 {
    let mut seed = [0; 11];
    seed[0] = 1;
    let mut stack = vec![seed];
    for &(j, k, s) in steps {
        let mut t = stack[j];
        t.rotate_right(k);
        let v = stack.last().unwrap();
        stack.push(std::array::from_fn(|i| v[i] + s * t[i]));
    }
    *stack.last().unwrap()
}

fn which_lift(d: Digits11) -> usize {
    let trace = frobenius_value([1; 11]);
    let z = mul([-1, 1], trace);
    let diff = add(frobenius_value(d), [-9070, -776]);
    (0..11)
        .find(|&j| {
            let v = add(diff, mul([-(j as i64), 0], trace));
            mul(v, conj(z)).iter().all(|a| a % norm(z) == 0)
        })
        .unwrap()
}

struct FiveSearch {
    powers: [i64; 11],
    stack: [[i64; 2]; 6],
    steps: [ShiftStep; 5],
    counts: [u64; 6],
    hits: [u64; 11],
}
impl FiveSearch {
    fn visit(&mut self, i: usize) {
        self.counts[i] += 1;
        let [a, b] = self.stack[i];
        if i == 5 {
            if a == 0 && matches!(b, 1 | 10) {
                let sign = if b == 1 { 1 } else { -1 };
                let d = expand_shifts(&self.steps).map(|x| x * sign);
                let lift = which_lift(d);
                assert!(signed_weight(d) >= 17);
                if self.hits[lift] == 0 {
                    println!(
                        "{}",
                        serde_json::json!({"steps":self.steps,"sign":sign,"digits":d,"lift":lift})
                    );
                }
                self.hits[lift] += 1;
            }
            return;
        }
        for j in 0..=i {
            let [x, y] = self.stack[j];
            for k in 0..if i == j { 6 } else { 11 } {
                let t = x * self.powers[k] % K_ORDER;
                for s in [1, -1] {
                    if i == j && k == 0 && s < 0 {
                        continue;
                    }
                    self.stack[i + 1] =
                        [(a + s * t).rem_euclid(K_ORDER), (b + s * y).rem_euclid(11)];
                    self.steps[i] = (j, k, s);
                    self.visit(i + 1);
                }
            }
        }
    }
}

#[test]
fn cm19_five_shifts() {
    let powers = shift_scalars();
    let mut search = FiveSearch {
        powers,
        stack: [[1, 1]; 6],
        steps: [(0, 0, 1); 5],
        counts: [0; 6],
        hits: [0; 11],
    };
    let v = minimum_lift_digits()[0];
    assert_eq!(
        v.iter().zip(powers).map(|(x, t)| x * t).sum::<i64>() % K_ORDER,
        0
    );
    assert_eq!(v.iter().sum::<i64>().rem_euclid(11), 1);
    assert_eq!(which_lift(v), 0);
    search.visit(0);
    println!(
        "{}",
        serde_json::json!({"powers":powers,"counts":search.counts,"hits":search.hits})
    );
}

fn signed_orbits(lambda: i64) -> Vec<i32> {
    let mut orbit = vec![0; K_ORDER as usize];
    for a in 1..K_ORDER {
        if orbit[a as usize] != 0 {
            continue;
        }
        let mut x = a;
        for _ in 0..11 {
            assert_eq!(orbit[x as usize], 0);
            assert_eq!(orbit[(K_ORDER - x) as usize], 0);
            orbit[x as usize] = a as i32;
            orbit[(K_ORDER - x) as usize] = -(a as i32);
            x = x * lambda % K_ORDER;
        }
        assert_eq!(x, a);
    }
    for a in 1..K_ORDER {
        assert_ne!(orbit[a as usize], 0);
        assert_eq!(orbit[a as usize], orbit[(a * lambda % K_ORDER) as usize]);
        assert_eq!(orbit[a as usize], -orbit[(K_ORDER - a) as usize]);
    }
    orbit
}

struct SixSearch {
    orbit: Vec<i32>,
    powers: [i64; 11],
    stack: [[i64; 2]; 6],
    labels: [i32; 6],
    steps: [(usize, usize, usize, i64); 6],
    counts: [u64; 6],
    hits: [u64; 11],
}

impl SixSearch {
    fn finish(&mut self) {
        let [a, b] = self.stack[5];
        let label = self.labels[5];
        for j in 0..=5 {
            if label.abs() != self.labels[j].abs() {
                continue;
            }
            let [x, y] = self.stack[j];
            for s in [1, -1] {
                let total = (b + s * y).rem_euclid(11);
                if !matches!(total, 1 | 10) {
                    continue;
                }
                for k in 0..if j == 5 { 6 } else { 11 } {
                    if (a + s * x * self.powers[k]) % K_ORDER != 0 {
                        continue;
                    }
                    self.steps[5] = (5, j, k, s);
                    let mut values = [[0; 11]; 7];
                    values[0][0] = 1;
                    for (i, &(l, r, t, sign)) in self.steps.iter().enumerate() {
                        let mut v = values[r];
                        v.rotate_right(t);
                        values[i + 1] = std::array::from_fn(|u| values[l][u] + sign * v[u]);
                    }
                    let sign = if total == 1 { 1 } else { -1 };
                    let digits = values[6].map(|v| v * sign);
                    let lift = which_lift(digits);
                    if self.hits[lift] == 0 {
                        println!(
                            "{}",
                            serde_json::json!({"steps":self.steps,"sign":sign,"digits":digits,"lift":lift})
                        );
                    }
                    self.hits[lift] += 1;
                }
            }
        }
    }
    fn visit(&mut self, i: usize) {
        self.counts[i] += 1;
        if i == 5 {
            self.finish();
            return;
        }
        for l in (if i == 4 { 4 } else { 0 })..=i {
            let [a, b] = self.stack[l];
            for j in 0..=l {
                let [x, y] = self.stack[j];
                for k in 0..if l == j { 6 } else { 11 } {
                    let p = x * self.powers[k] % K_ORDER;
                    for s in [1, -1] {
                        if l == j && k == 0 && s < 0 {
                            continue;
                        }
                        let z = (a + s * p).rem_euclid(K_ORDER);
                        self.stack[i + 1] = [z, (b + s * y).rem_euclid(11)];
                        self.labels[i + 1] = self.orbit[z as usize];
                        self.steps[i] = (l, j, k, s);
                        self.visit(i + 1);
                    }
                }
            }
        }
    }
}

#[test]
fn cm19_six_shifts() {
    let powers = shift_scalars();
    let mut search = SixSearch {
        orbit: signed_orbits(powers[1]),
        powers,
        stack: [[1, 1]; 6],
        labels: [1; 6],
        steps: [(0, 0, 0, 1); 6],
        counts: [0; 6],
        hits: [0; 11],
    };
    search.visit(0);
    let mut expected = 1;
    for (count, mul) in search.counts.into_iter().zip([1, 11, 44, 99, 176, 99]) {
        expected *= mul;
        assert_eq!(count, expected);
    }
    println!(
        "{}",
        serde_json::json!({"counts":search.counts,"hits":search.hits})
    );
}

fn shift_step(i: usize, t: usize) -> ShiftStep {
    if t == 22 * i {
        return (i, 0, 1);
    }
    if t > 22 * i {
        return (i, 1 + (t - 22 * i - 1) / 2, if t % 2 == 1 { 1 } else { -1 });
    }
    (
        t / 22,
        (t % 22) / 2,
        if t.is_multiple_of(2) { 1 } else { -1 },
    )
}

fn seven_witnesses(limit: usize, cap: usize) -> Vec<(usize, usize, [ShiftStep; 7], i64)> {
    let powers = shift_scalars();
    let orbit = signed_orbits(powers[1]);
    let mut hits = Vec::new();
    let mut index = 0;
    let mut steps = [(0, 0, 1); 7];
    let mut values = [[1, 1]; 7];
    let mut labels = [1; 7];
    let mut tested = 0u64;
    'outer: for _ in 0..limit {
        let mut code = index;
        for i in 0..5 {
            let radix = 11 * (2 * i + 1);
            let (j, k, s) = shift_step(i, code % radix);
            code /= radix;
            steps[i] = (j, k, s);
            let [a, b] = values[i];
            let [x, y] = values[j];
            values[i + 1] = [
                (a + s * x * powers[k]).rem_euclid(K_ORDER),
                (b + s * y).rem_euclid(11),
            ];
            labels[i + 1] = orbit[values[i + 1][0] as usize];
        }
        let [a, b] = values[5];
        for t in 0..121 {
            tested += 1;
            let (j, k, s) = shift_step(5, t);
            let [x, y] = values[j];
            let q = (a + s * x * powers[k]).rem_euclid(K_ORDER);
            let r = (b + s * y).rem_euclid(11);
            let label = orbit[q as usize];
            values[6] = [q, r];
            labels[6] = label;
            steps[5] = (j, k, s);
            for h in 0..=6 {
                if label.abs() != labels[h].abs() {
                    continue;
                }
                let [u, v] = values[h];
                for f in [1, -1] {
                    let scalar = (r + f * v).rem_euclid(11);
                    if !matches!(scalar, 1 | 10) {
                        continue;
                    }
                    for (l, &power) in powers.iter().enumerate().take(if h == 6 { 6 } else { 11 }) {
                        if (q + f * u * power) % K_ORDER != 0 {
                            continue;
                        }
                        steps[6] = (h, l, f);
                        let sign = if scalar == 1 { 1 } else { -1 };
                        let d = expand_shifts(&steps).map(|x| x * sign);
                        assert!(signed_weight(d) >= 17);
                        let lift = which_lift(d);
                        assert_eq!(d.iter().sum::<i64>().rem_euclid(11), 1);
                        let shifts = steps.iter().map(|t| t.1).sum();
                        let negatives =
                            steps.iter().filter(|t| t.2 < 0).count() + usize::from(sign < 0);
                        println!(
                            "{}",
                            serde_json::json!({"index":index,"steps":steps,"sign":sign,"digits":d,"lift":lift,"shifts":shifts,"negatives":negatives})
                        );
                        hits.push((shifts, negatives, steps, sign));
                        if hits.len() == cap {
                            break 'outer;
                        }
                    }
                }
            }
        }
        index = (index + 104729) % 152193195;
    }
    hits.sort();
    println!(
        "{}",
        serde_json::json!({"tested":tested,"hits":hits.len(),"first":hits.first()})
    );
    hits
}

#[test]
fn cm19_seven_shifts() {
    seven_witnesses(3_000_000, 32);
}

#[test]
fn cm19_seven_points() {
    super::eleven::replay_seven();
}

const PROJECTION_WORD: [ShiftStep; 7] = [
    (0, 3, 1),
    (1, 2, -1),
    (1, 0, 1),
    (0, 1, -1),
    (3, 2, -1),
    (4, 1, -1),
    (5, 2, -1),
];
type Rotations = [usize; 8];

fn shift_needs(word: &[ShiftStep; 7], r: Rotations) -> Rotations {
    let mut needs = [0; 8];
    for (i, &(j, k, _)) in word.iter().enumerate() {
        let left = (11 + r[i + 1] - r[i]) % 11;
        let right = (11 + r[i + 1] + k - r[j]) % 11;
        needs[i] = needs[i].max(left);
        needs[j] = needs[j].max(right);
    }
    needs
}

fn rotated_digits(word: &[ShiftStep; 7], r: Rotations) -> Digits11 {
    let mut table = [[0; 11]; 8];
    table[0][0] = 1;
    for (i, &(j, k, s)) in word.iter().enumerate() {
        let mut x = table[i];
        let mut y = table[j];
        x.rotate_right((11 + r[i + 1] - r[i]) % 11);
        y.rotate_right((11 + r[i + 1] + k - r[j]) % 11);
        table[i + 1] = std::array::from_fn(|t| x[t] + s * y[t]);
    }
    table[7].map(|x| -x)
}

#[test]
fn cm19_rotate_seven() {
    let mut costs = [[usize::MAX; 11]; 2];
    let mut ways = [[0u64; 11]; 2];
    let mut first = [[[0usize; 8]; 11]; 2];
    for code in 0..11usize.pow(7) {
        let mut index = code;
        let mut r = [0; 8];
        for i in &mut r[1..] {
            *i = index % 11;
            index /= 11;
        }
        let needs = shift_needs(&PROJECTION_WORD, r);
        let total = needs.iter().sum::<usize>();
        let t = r[7];
        for initial in 0..=1 {
            let cost = total - initial.min(needs[0]);
            if cost < costs[initial][t] {
                costs[initial][t] = cost;
                ways[initial][t] = 0;
                first[initial][t] = r;
            }
            if cost == costs[initial][t] {
                ways[initial][t] += 1;
            }
        }
    }
    for i in 0..2 {
        for (t, &r) in first[i].iter().enumerate() {
            let d = rotated_digits(&PROJECTION_WORD, r);
            let mut expected = expand_shifts(&PROJECTION_WORD).map(|a| -a);
            expected.rotate_right(t);
            assert_eq!(d, expected);
            assert_eq!(which_lift(d), 2 * t % 11);
            let needs = shift_needs(&PROJECTION_WORD, r);
            println!(
                "{}",
                serde_json::json!({"given":i,"rotation":t,"shifts":costs[i][t],"count":ways[i][t],"r":r,"needs":needs})
            );
        }
    }
}

struct TraceBounds {
    powers: [i64; 11],
    values: [[i64; 2]; 5],
    path: [(usize, usize, usize, i64); 4],
    layers: [usize; 5],
    hits: [usize; 5],
}
impl TraceBounds {
    fn walk(&mut self, i: usize) {
        self.layers[i] += 1;
        let [x, y] = self.values[i];
        if x == 0 && y % 11 == 0 && y != 0 {
            self.hits[i] += 1;
            if self.hits[i] == 1 {
                println!(
                    "{}",
                    serde_json::json!({"depth":i,"word":&self.path[..i],"scalar":y})
                );
            }
        }
        if i == 4 {
            return;
        }
        for l in 0..=i {
            let [a, b] = self.values[l];
            for j in 0..=l {
                let [c, d] = self.values[j];
                for k in 0..if l == j { 6 } else { 11 } {
                    let q = self.powers[k] * c % K_ORDER;
                    let r = 23_i64.pow(k as u32) % 121;
                    for sign in [1, -1] {
                        if l == j && k == 0 && sign < 0 {
                            continue;
                        }
                        self.values[i + 1] = [
                            (a + sign * q).rem_euclid(K_ORDER),
                            (b + sign * d * r).rem_euclid(121),
                        ];
                        self.path[i] = (l, j, k, sign);
                        self.walk(i + 1);
                    }
                }
            }
        }
    }
}

#[test]
fn cm19_trace_bounds() {
    let mut b = TraceBounds {
        powers: shift_scalars(),
        values: [[1, 1]; 5],
        path: [(0, 0, 0, 1); 4],
        layers: [0; 5],
        hits: [0; 5],
    };
    let trace = |x: i64, m: i64| (0..11).fold(0, |a, _| (a * x + 1) % m);
    assert_eq!(trace(b.powers[1], K_ORDER), 0);
    assert_eq!(trace(23, 121), 11);
    b.walk(0);
    assert_eq!(b.layers, [1, 11, 484, 47916, 8433216]);
    println!("{}", serde_json::json!({"layers":b.layers,"hits":b.hits}));
}

type TraceWord = [(usize, usize, usize, i64); 5];
fn trace_digits(word: TraceWord) -> Digits11 {
    let mut d = [[0; 11]; 6];
    d[0][0] = 1;
    for (i, (a, b, k, s)) in word.into_iter().enumerate() {
        let mut y = d[b];
        y.rotate_right(k);
        d[i + 1] = std::array::from_fn(|j| d[a][j] + s * y[j]);
    }
    d[5]
}
fn trace_shift_cost(word: TraceWord, r: [usize; 6]) -> usize {
    let mut uses = [0; 5];
    for (i, (a, b, k, _)) in word.into_iter().enumerate() {
        uses[a] = uses[a].max((11 + r[i + 1] - r[a]) % 11);
        uses[b] = uses[b].max((11 + r[i + 1] + k - r[b]) % 11);
    }
    uses.into_iter().sum()
}
struct TraceSchedules {
    records: Vec<TraceWord>,
    powers: [i64; 11],
    word: TraceWord,
    stack: [[i64; 2]; 6],
    accepted: [usize; 11],
    best: (usize, TraceWord, [usize; 6]),
    tested: usize,
}
impl TraceSchedules {
    fn record(&mut self) {
        let v = trace_digits(self.word);
        let d = frobenius_value(v);
        let t = frobenius_value([1; 11]);
        let div = mul(d, conj(t)).map(|x| x / norm(t));
        assert_eq!(mul(div, t), d);
        assert_ne!((div[0] + div[1]).rem_euclid(11), 0);
        let span = (0..11)
            .map(|i| {
                let mut u = v;
                u.rotate_right(i);
                u.iter().rposition(|&x| x != 0).unwrap()
            })
            .min()
            .unwrap();
        if self.accepted[span] == 0 {
            println!(
                "{}",
                serde_json::json!({"span":span,"vector":v,"word":self.word})
            );
        }
        self.accepted[span] += 1;
        self.records.push(self.word);
        if span >= self.best.0 {
            return;
        }
        for mut index in 0..11usize.pow(5) {
            let mut r = [0; 6];
            for x in &mut r[1..] {
                *x = index % 11;
                index /= 11;
            }
            let cost = trace_shift_cost(self.word, r);
            assert!(cost >= span);
            if cost < self.best.0 {
                self.best = (cost, self.word, r);
                if cost == span {
                    return;
                }
            }
        }
    }
    fn visit(&mut self, i: usize) {
        if i == 5 {
            self.tested += 1;
            let [x, y] = self.stack[i];
            if x == 0 && y != 0 && y % 11 == 0 {
                self.record();
            }
            return;
        }
        for a in (if i == 4 { 4 } else { 0 })..=i {
            let [x, y] = self.stack[a];
            for b in 0..=a {
                let [u, v] = self.stack[b];
                for k in 0..if a == b { 6 } else { 11 } {
                    let p = u * self.powers[k] % K_ORDER;
                    let q = v * (1 + 22 * k as i64) % 121;
                    for s in [1, -1] {
                        if a == b && k == 0 && s < 0 {
                            continue;
                        }
                        self.stack[i + 1] =
                            [(x + s * p).rem_euclid(K_ORDER), (y + s * q).rem_euclid(121)];
                        self.word[i] = (a, b, k, s);
                        self.visit(i + 1);
                    }
                }
            }
        }
    }
}

#[test]
fn cm19_trace_schedules() {
    let candidate = [
        (0, 0, 1, 1),
        (1, 1, 2, 1),
        (0, 2, 1, 1),
        (3, 3, 5, 1),
        (0, 4, 1, 1),
    ];
    assert_eq!(trace_digits(candidate), [1; 11]);
    assert_eq!(trace_shift_cost(candidate, [0; 6]), 10);
    let mut s = TraceSchedules {
        records: Vec::new(),
        powers: shift_scalars(),
        word: candidate,
        stack: [[1, 1]; 6],
        accepted: [0; 11],
        best: (10, candidate, [0; 6]),
        tested: 0,
    };
    s.visit(0);
    assert_eq!(s.tested, 8_433_216 * 99);
    println!(
        "{}",
        serde_json::json!({"spans":s.accepted,"tested":s.tested,"best":s.best})
    );
}

type ReducedMap = [i64; 2];
fn canonical_stable([a, b]: ReducedMap, powers: &[i64; 11]) -> ReducedMap {
    powers
        .iter()
        .flat_map(|p| [1, -1].map(|s| [(s * p * a).rem_euclid(K_ORDER), (s * b).rem_euclid(11)]))
        .min()
        .unwrap()
}
fn apply_stable(
    [a, b]: ReducedMap,
    [c, d]: ReducedMap,
    k: usize,
    s: i64,
    powers: &[i64; 11],
) -> ReducedMap {
    [
        (a + s * c * powers[k]).rem_euclid(K_ORDER),
        (b + s * d).rem_euclid(11),
    ]
}

fn comparison_words() -> Vec<TraceWord> {
    let mut search = TraceSchedules {
        powers: shift_scalars(),
        word: [(0, 0, 0, 0); 5],
        stack: [[1, 1]; 6],
        accepted: [0; 11],
        best: (10, [(0, 0, 0, 0); 5], [0; 6]),
        tested: 0,
        records: Vec::new(),
    };
    search.visit(0);
    assert_eq!(search.records.len(), 1530);
    search.records
}

fn trace_catalog() -> std::collections::BTreeMap<Vec<ReducedMap>, TraceWord> {
    let powers = shift_scalars();
    let mut catalog = std::collections::BTreeMap::new();
    let mut self_count = 0;
    let mut exceptional = 0;
    for w in comparison_words() {
        self_count += usize::from(w[4].0 == w[4].1);
        let mut values = [[1, 1]; 6];
        for (i, (a, b, k, s)) in w.into_iter().enumerate() {
            values[i + 1] = apply_stable(values[a], values[b], k, s, &powers);
        }
        assert_eq!(values[5], [0, 0]);
        let mut key: Vec<_> = values[..5]
            .iter()
            .map(|&v| canonical_stable(v, &powers))
            .collect();
        exceptional += usize::from(!key[..4].contains(&key[4]));
        key.sort_unstable();
        key.dedup();
        catalog.entry(key).or_insert(w);
    }
    println!(
        "{}",
        serde_json::json!({"self":self_count,"exceptional":exceptional})
    );
    catalog
}

#[test]
fn cm19_admission_catalog() {
    let powers = shift_scalars();
    let catalog = trace_catalog();
    let mut target = vec![[1, 1]];
    for (j, k, s) in PROJECTION_WORD {
        target.push(apply_stable(
            *target.last().unwrap(),
            target[j],
            k,
            s,
            &powers,
        ));
    }
    let labels: Vec<_> = target
        .iter()
        .map(|&v| canonical_stable(v, &powers))
        .collect();
    let mut hist = std::collections::BTreeMap::new();
    for maps in catalog.keys() {
        let shared = labels[1..].iter().filter(|v| maps.contains(v)).count();
        *hist.entry((maps.len(), shared)).or_insert(0) += 1;
    }
    println!(
        "{}",
        serde_json::json!({"catalog":catalog.len(),"groups":hist.into_iter().collect::<Vec<_>>(),"projection":labels})
    );
}

type FourTail = [(usize, usize, usize, i64); 4];
struct TailSearch {
    orbit: Vec<i32>,
    powers: [i64; 11],
    stack: [ReducedMap; 7],
    labels: [i32; 7],
    steps: FourTail,
    counts: [u64; 4],
    hits: u64,
    first: Option<(FourTail, i64)>,
}
impl TailSearch {
    fn finish(&mut self) {
        let [a, b] = self.stack[6];
        let label = self.labels[6];
        for j in 0..=6 {
            if label.abs() != self.labels[j].abs() {
                continue;
            }
            let [x, y] = self.stack[j];
            for s in [1, -1] {
                let sign: i64 = match (b + s * y).rem_euclid(11) {
                    1 => 1,
                    10 => -1,
                    _ => continue,
                };
                for k in 0..if j == 6 { 6 } else { 11 } {
                    if (a + s * x * self.powers[k]) % K_ORDER != 0 {
                        continue;
                    }
                    self.steps[3] = (6, j, k, s);
                    let mut replay = [[0; 2]; 8];
                    replay[..4].copy_from_slice(&self.stack[..4]);
                    for (i, (l, r, t, u)) in self.steps.into_iter().enumerate() {
                        replay[i + 4] = apply_stable(replay[l], replay[r], t, u, &self.powers);
                    }
                    assert_eq!(replay[7], [0, sign.rem_euclid(11i64)]);
                    self.hits += 1;
                    self.first.get_or_insert((self.steps, sign));
                }
            }
        }
    }
    fn visit(&mut self, i: usize) {
        self.counts[i - 3] += 1;
        if i == 6 {
            self.finish();
            return;
        }
        for l in (if i == 5 { 5 } else { 0 })..=i {
            let [a, b] = self.stack[l];
            for j in 0..=l {
                let [x, y] = self.stack[j];
                for k in 0..if l == j { 6 } else { 11 } {
                    let p = x * self.powers[k] % K_ORDER;
                    for s in [1, -1] {
                        if l == j && k == 0 && s < 0 {
                            continue;
                        }
                        let z = (a + s * p).rem_euclid(K_ORDER);
                        self.stack[i + 1] = [z, (b + s * y).rem_euclid(11)];
                        self.labels[i + 1] = self.orbit[z as usize];
                        self.steps[i - 3] = (l, j, k, s);
                        self.visit(i + 1);
                    }
                }
            }
        }
    }
}

#[test]
fn cm19_tail_four() {
    let powers = shift_scalars();
    let mut search = TailSearch {
        orbit: signed_orbits(powers[1]),
        powers,
        stack: [[0; 2]; 7],
        labels: [0; 7],
        steps: [(0, 0, 0, 0); 4],
        counts: [0; 4],
        hits: 0,
        first: None,
    };
    let mut sets = 0;
    for (key, word) in trace_catalog() {
        search.stack[..4].copy_from_slice(&key);
        for (i, m) in key.iter().enumerate() {
            search.labels[i] = search.orbit[m[0] as usize];
        }
        search.visit(3);
        if let Some((tail, sign)) = search.first.take() {
            sets += 1;
            println!(
                "{}",
                serde_json::json!({"key":key,"word":word,"tail":tail,"sign":sign})
            );
        }
    }
    let mut expected = 140;
    for (count, mul) in search.counts.into_iter().zip([1, 176, 275, 121]) {
        expected *= mul;
        assert_eq!(count, expected);
    }
    println!(
        "{}",
        serde_json::json!({"counts":search.counts,"hits":search.hits,"sets":sets})
    );
}

#[test]
fn cm19_tail_five_sample() {
    let powers = shift_scalars();
    let orbit = signed_orbits(powers[1]);
    let mut stream = 19u64;
    let mut sampled = 0u64;
    let mut tested = 0u64;
    let mut steps = [(0, 0, 1); 5];
    let mut values = [[0; 2]; 9];
    let mut labels = [0; 8];
    for (key, word) in trace_catalog() {
        values[..4].copy_from_slice(&key);
        for i in 0..4 {
            labels[i] = orbit[values[i][0] as usize];
        }
        for _ in 0..16384 {
            sampled += 1;
            for i in 3..6 {
                stream ^= stream << 13;
                stream ^= stream >> 7;
                stream ^= stream << 17;
                let (j, k, s) = shift_step(i, (stream % (22 * i + 11) as u64) as usize);
                steps[i - 3] = (j, k, s);
                values[i + 1] = apply_stable(values[i], values[j], k, s, &powers);
                labels[i + 1] = orbit[values[i + 1][0] as usize];
            }
            let mut found = None;
            for t in 0..143 {
                tested += 1;
                let (j, k, s) = shift_step(6, t);
                steps[3] = (j, k, s);
                values[7] = apply_stable(values[6], values[j], k, s, &powers);
                labels[7] = orbit[values[7][0] as usize];
                for h in 0..8 {
                    if labels[h].abs() != labels[7].abs() {
                        continue;
                    }
                    for u in [1, -1] {
                        if !matches!((values[7][1] + u * values[h][1]).rem_euclid(11), 1 | 10) {
                            continue;
                        }
                        for f in 0..if h == 7 { 6 } else { 11 } {
                            values[8] = apply_stable(values[7], values[h], f, u, &powers);
                            if values[8][0] != 0 {
                                continue;
                            }
                            steps[4] = (h, f, u);
                            let sign = if values[8][1] == 1 { 1 } else { -1 };
                            let mut check = key.clone();
                            for (r, b, c) in steps {
                                let last = *check.last().unwrap();
                                let mut x = check[r][0];
                                for _ in 0..b {
                                    x = x * powers[1] % K_ORDER;
                                }
                                check.push([
                                    (last[0] + c * x).rem_euclid(K_ORDER),
                                    (last[1] + c * check[r][1]).rem_euclid(11),
                                ]);
                            }
                            assert_eq!(check, values);
                            found.get_or_insert((steps, sign, values));
                        }
                    }
                }
            }
            if let Some((tail, sign, replay)) = found {
                println!(
                    "{}",
                    serde_json::json!({"key":key,"word":word,"tail":tail,"sign":sign,"values":replay,"sampled":sampled,"tested":tested})
                );
                return;
            }
        }
    }
    assert_eq!(sampled, 140 * 16384);
    assert_eq!(tested, sampled * 143);
    println!(
        "{}",
        serde_json::json!({"hit":false,"sampled":sampled,"tested":tested})
    );
}

type PairOp = (usize, usize, usize, i64);

fn pair_ops(i: usize) -> Vec<PairOp> {
    (0..(22 * i + 11))
        .map(|t| {
            let (j, k, s) = shift_step(i, t);
            (i, j, k, s)
        })
        .collect()
}

fn pair_value(values: &[ReducedMap], (i, j, k, s): PairOp, powers: &[i64; 11]) -> ReducedMap {
    apply_stable(values[i], values[j], k, s, powers)
}

fn pair_label([x, y]: ReducedMap, orbit: &[i32]) -> (usize, u16, u16) {
    let id = orbit[x as usize];
    let r = if id < 0 { (11 - y) % 11 } else { y };
    let mut mask = 1u16 << r;
    if id == 0 {
        mask |= 1u16 << ((11 - r) % 11);
    }
    let targets = (1u16 << ((r + 1) % 11)) | (1u16 << ((r + 10) % 11));
    (id.unsigned_abs() as usize, mask, targets)
}

fn tree_endpoint(
    values: &[ReducedMap],
    ops: &[PairOp],
    powers: &[i64; 11],
) -> (PairOp, PairOp, usize, i64, i64) {
    let last = *ops.last().unwrap();
    let u = pair_value(values, last, powers);
    for &op in ops {
        let v = pair_value(values, op, powers);
        for k in 0..11 {
            for s in [1, -1] {
                let [x, y] = apply_stable(u, v, k, s, powers);
                if x == 0 && matches!(y, 1 | 10) {
                    return (last, op, k, s, if y == 1 { 1 } else { -1 });
                }
            }
        }
    }
    panic!("unreplayable pair match")
}

fn scan_trees(catalog: std::collections::BTreeMap<Vec<ReducedMap>, TraceWord>, all: bool) {
    let powers = shift_scalars();
    let orbit = signed_orbits(powers[1]);
    let mut masks = vec![0u16; K_ORDER as usize];
    let ops: Vec<_> = (0..6).flat_map(pair_ops).collect();
    assert_eq!(ops.len(), 396);
    let mut values = [[0; 2]; 6];
    let mut ids = [0; 396];
    let mut old = [0; 396];
    let mut prefixes = 0u64;
    let mut tested = 0u64;
    let mut hits = 0;
    let n = catalog.len();
    for (key, word) in catalog {
        let start = tested;
        let mut found = false;
        values[..4].copy_from_slice(&key);
        'first: for a in 0..176 {
            values[4] = pair_value(&values, ops[a], &powers);
            for b in 0..275 {
                let v = pair_value(&values, ops[b], &powers);
                let (id, mask, _) = pair_label(v, &orbit);
                ids[b] = id;
                old[b] = masks[id];
                masks[id] |= mask;
            }
            for b in a + 1..275 {
                values[5] = pair_value(&values, ops[b], &powers);
                prefixes += 1;
                for t in 275..396 {
                    tested += 1;
                    let w = pair_value(&values, ops[t], &powers);
                    let (id, mask, targets) = pair_label(w, &orbit);
                    ids[t] = id;
                    old[t] = masks[id];
                    masks[id] |= mask;
                    if masks[id] & targets != 0 {
                        let hit = tree_endpoint(&values, &ops[..=t], &powers);
                        println!(
                            "{}",
                            serde_json::json!({"key":key,"word":word,"prefix":[ops[a],ops[b]],"values":values,"hit":hit,"prefixes":prefixes,"tested":tested})
                        );
                        if !all {
                            return;
                        }
                        hits += 1;
                        for index in (0..=t).rev() {
                            masks[ids[index]] = old[index];
                        }
                        found = true;
                        break 'first;
                    }
                }
                for t in (275..396).rev() {
                    masks[ids[t]] = old[t];
                }
            }
            for t in (0..275).rev() {
                masks[ids[t]] = old[t];
            }
        }
        if !found {
            assert_eq!(tested - start, (176 * 175 / 2 + 176 * 99) * 121);
        }
    }
    assert!(masks.iter().all(|&x| x == 0));
    println!(
        "{}",
        serde_json::json!({"keys":n,"prefixes":prefixes,"tested":tested,"hits":hits})
    );
    assert!(all, "DB control missed");
}

#[test]
fn cm19_tail_tree() {
    scan_trees(trace_catalog(), false);
}

fn ten_keys() -> std::collections::BTreeMap<Vec<ReducedMap>, TraceWord> {
    let powers = shift_scalars();
    let mut catalog = std::collections::BTreeMap::new();
    let mut words = 0;
    let mut schedules = 0;
    for w in comparison_words() {
        let mut count = 0;
        for code in 0..11usize.pow(5) {
            let mut r = [0; 6];
            r[1..].copy_from_slice(&rotations_five(code));
            let cost = trace_shift_cost(w, r);
            assert!(cost >= 10);
            count += usize::from(cost == 10);
        }
        if count == 0 {
            continue;
        }
        schedules += count;
        words += 1;
        let mut v = [[1; 2]; 5];
        for (i, &op) in w[..4].iter().enumerate() {
            v[i + 1] = pair_value(&v, op, &powers);
        }
        let mut key: Vec<_> = v.map(|x| canonical_stable(x, &powers)).to_vec();
        key.sort_unstable();
        key.dedup();
        assert_eq!(key.len(), 4);
        catalog.entry(key).or_insert(w);
    }
    assert!(!catalog.is_empty());
    println!(
        "{}",
        serde_json::json!({"words":words,"schedules":schedules,"ten_keys":catalog.len()})
    );
    catalog
}
#[test]
fn cm19_tree_ten() {
    scan_trees(ten_keys(), true);
}

const TREE_KEY: [ReducedMap; 4] = [[1, 1], [38899, 5], [249318, 3], [1221577, 9]];
type Wire = (usize, usize, i64);
type Oriented = [(Wire, Wire); 5];
fn rotations_five(mut i: usize) -> [usize; 5] {
    std::array::from_fn(|_| {
        let j = i % 11;
        i /= 11;
        j
    })
}
fn rotate_wire((i, k, s): Wire, r: usize, base: usize) -> Wire {
    (i, (11 + k + r - base) % 11, s)
}
fn digit_sum(d: &[Digits11], (l, r): (Wire, Wire)) -> Digits11 {
    let term = |(i, k, s): Wire, j: usize| s * d[i][(11 + j - k) % 11];
    std::array::from_fn(|j| term(l, j) + term(r, j))
}

fn materialize_tail(program: TraceWord, sources: &[Vec<Wire>; 4]) -> Vec<Oriented> {
    let mut paths = vec![[((0, 0, 0), (0, 0, 0)); 5]];
    let wires = |j: usize, k: usize, s: i64| -> Vec<Wire> {
        if j < 4 {
            sources[j]
                .iter()
                .map(|&(i, t, u)| (i, t + k, s * u))
                .collect()
        } else {
            vec![(j + 1, k, s)]
        }
    };
    for (i, (l, r, k, s)) in program.into_iter().enumerate() {
        let mut next = Vec::new();
        for a in wires(l, 0, 1) {
            for b in wires(r, k, s) {
                for mut path in paths.iter().copied() {
                    path[i] = (a, b);
                    next.push(path);
                }
            }
        }
        paths = next;
    }
    paths
}

fn schedule_tree(key: [ReducedMap; 4], program: TraceWord) -> (usize, usize) {
    let powers = shift_scalars();
    let mut words = 0;
    let mut min = usize::MAX;
    let mut choices = Vec::new();
    for w in comparison_words() {
        let mut maps = [[1, 1]; 5];
        for (i, &op) in w[..4].iter().enumerate() {
            maps[i + 1] = pair_value(&maps, op, &powers);
        }
        let mut sources: [Vec<Wire>; 4] = std::array::from_fn(|_| Vec::new());
        for (i, &v) in maps.iter().enumerate() {
            for (k, &p) in powers.iter().enumerate() {
                for s in [1, -1] {
                    let z = [
                        (s * p * v[0]).rem_euclid(K_ORDER),
                        (s * v[1]).rem_euclid(11),
                    ];
                    if let Some(index) = key.iter().position(|&v| z == v) {
                        sources[index].push((i, k, s));
                    }
                }
            }
        }
        if sources.iter().any(Vec::is_empty) {
            continue;
        }
        assert_eq!(sources.iter().map(Vec::len).sum::<usize>(), 5);
        words += 1;
        for code in 0..11usize.pow(5) {
            let mut r = [0; 6];
            r[1..].copy_from_slice(&rotations_five(code));
            let cost = trace_shift_cost(w, r);
            if cost < min {
                min = cost;
                choices.clear();
            }
            if cost == min {
                choices.push((w, r, sources.clone()));
            }
        }
    }
    let mut best = usize::MAX;
    let mut record = None;
    let mut tested = 0u64;
    for (w, r, sources) in &choices {
        let guard: Oriented = std::array::from_fn(|i| {
            let (a, b, k, s) = w[i];
            (
                rotate_wire((a, 0, 1), r[i + 1], r[a]),
                rotate_wire((b, k, s), r[i + 1], r[b]),
            )
        });
        let mut cached = [0usize; 9];
        for (a, b) in guard {
            for (i, k, _) in [a, b] {
                cached[i] = cached[i].max(k);
            }
        }
        assert_eq!(cached.iter().sum::<usize>(), min);
        for raw in materialize_tail(program, sources) {
            for code in 0..11usize.pow(5) {
                tested += 1;
                let q = rotations_five(code);
                let mut used = cached;
                let mut tail = raw;
                for (i, (l, rhs)) in tail.iter_mut().enumerate() {
                    for wire in [l, rhs] {
                        let j = wire.0;
                        let base = if j < 5 { r[j] } else { q[j - 5] };
                        *wire = rotate_wire(*wire, q[i], base);
                        used[j] = used[j].max(wire.1);
                    }
                }
                let extra = used.iter().sum::<usize>() - min;
                if extra < best {
                    best = extra;
                    record = Some((guard, tail, cached, used));
                }
            }
        }
    }
    let (guard, tail, cached, used) = record.unwrap();
    let mut d = [[0; 11]; 10];
    d[0][0] = 1;
    for (i, &op) in guard[..4].iter().enumerate() {
        d[i + 1] = digit_sum(&d, op);
    }
    let check = digit_sum(&d, guard[4]);
    let t = frobenius_value([1; 11]);
    let z = frobenius_value(check);
    let factor = mul(z, conj(t)).map(|x| x / norm(t));
    assert_eq!(mul(factor, t), z);
    assert_ne!((factor[0] + factor[1]).rem_euclid(11), 0);
    for (i, op) in tail.into_iter().enumerate() {
        d[i + 5] = digit_sum(&d, op);
    }
    let lift = which_lift(d[9]);
    println!(
        "{}",
        serde_json::json!({"words":words,"choices":choices.len(),"tested":tested,"min":min,"extra":best,"guard":guard,"tail":tail,"cached":cached,"used":used,"check":check,"digits":d[9],"lift":lift})
    );
    (min, best)
}

#[test]
fn cm19_tree_schedule() {
    assert_eq!(
        schedule_tree(
            TREE_KEY,
            [
                (2, 1, 8, 1),
                (4, 3, 7, 1),
                (5, 5, 2, 1),
                (5, 1, 2, 1),
                (6, 7, 9, -1)
            ]
        ),
        (13, 7)
    );
}

#[test]
fn cm19_ten_schedules() {
    for (key, program) in [
        (
            [[1, 1], [138165, 3], [424188, 5], [1221577, 9]],
            [
                (2, 1, 4, -1),
                (4, 1, 4, -1),
                (5, 4, 1, -1),
                (5, 1, 4, -1),
                (6, 7, 9, -1),
            ],
        ),
        (
            [[1, 1], [544896, 6], [627927, 7], [637797, 2]],
            [
                (1, 0, 4, -1),
                (4, 1, 1, -1),
                (5, 4, 4, -1),
                (5, 4, 4, 1),
                (6, 7, 4, -1),
            ],
        ),
    ] {
        println!("{}", serde_json::json!({"key":key,"program":program}));
        assert_eq!(schedule_tree(key, program).0, 10);
    }
}

#[test]
fn cm19_primary_idempotent() {
    let mut digits = expand_shifts(&PROJECTION_WORD).map(|v| -v);
    digits.rotate_right(3);
    assert_eq!(which_lift(digits), 6);
    let lambda = shift_scalars()[1];
    let trace = frobenius_value([1; 11]);
    let modulus = mul([-1, 1], trace);
    let mut keep = Vec::new();
    let mut actions = Vec::new();
    for j in 0..11 {
        let lift = add([9070, 776], mul([j, 0], trace));
        let on_k = (lift[0] + lambda * lift[1]).rem_euclid(K_ORDER);
        assert_eq!(on_k, 0);
        let u = (lift[0] + 23 * lift[1]).rem_euclid(121);
        actions.push(u);
        let square = mul(lift, lift);
        let diff = add(square, [-lift[0], -lift[1]]);
        let integral = mul(diff, conj(modulus))
            .iter()
            .all(|v| v % norm(modulus) == 0);
        for i in 0..121 {
            let y = u * i % 121;
            let z = (i - y).rem_euclid(121);
            assert_eq!((y + z) % 121, i);
            if j == 6 {
                assert_eq!((y, z), (i, 0));
            }
        }
        assert_eq!(integral, (0..121).all(|i| u * u * i % 121 == u * i % 121));
        if integral {
            keep.push(j);
        }
    }
    assert_eq!(keep, [6]);
    println!(
        "{}",
        serde_json::json!({"digits":digits,"actions":actions,"idempotent":keep})
    );
    super::eleven::primary_panels();
}

fn centered_mod(x: i64, n: i64) -> i64 {
    (x + n / 2).rem_euclid(n) - n / 2
}

fn two_term_minimum(y: i64, t: i64, n: i64) -> (i64, i64, i64) {
    let mut best = (y.abs(), y, 0);
    let mut k = 1;
    while k < best.0 {
        for b in [k, -k] {
            let a = centered_mod(y - b * t, n);
            best = best.min((a.abs() + k, a, b));
        }
        k += 1;
    }
    best
}

#[test]
fn cm19_two_conjugate_split() {
    let n = 121 * K_ORDER;
    let small = shift_scalars();
    let lambda = (0..121)
        .map(|k| small[1] + k * K_ORDER)
        .find(|x| x % 121 == 23)
        .unwrap();
    assert_eq!((lambda * lambda + 3 * lambda + 7) % n, 0);
    let mut z = 1;
    let powers: [i64; 11] = std::array::from_fn(|_| {
        let t = z;
        z = z * lambda % n;
        t
    });
    assert_eq!(z, 1);
    let mut bounds = Vec::new();
    for target in [K_ORDER, 1 - K_ORDER] {
        let mut row = Vec::new();
        for i in 0..11 {
            let y = centered_mod(target * powers[(11 - i) % 11], n);
            for j in i + 1..11 {
                let (w, a, b) = two_term_minimum(y, powers[j - i], n);
                assert_eq!((a * powers[i] + b * powers[j] - target).rem_euclid(n), 0);
                assert_eq!(
                    (a * small[i] + b * small[j] - target).rem_euclid(K_ORDER),
                    0
                );
                let primary = |k: usize| (0..k).fold(1i64, |x, _| 23 * x % 121);
                assert_eq!(
                    (a * primary(i) + b * primary(j) - target).rem_euclid(121),
                    0
                );
                row.push((w, i, j, a, b));
            }
        }
        assert_eq!(row.len(), 55);
        row.sort_unstable();
        let bound = (row[0].0 - 1).ilog2() + 1;
        bounds.push(bound);
        println!(
            "{}",
            serde_json::json!({"lambda":lambda,"target":target,"bound":bound,"pairs":row})
        );
    }
    println!(
        "{}",
        serde_json::json!({"joint":bounds.iter().min().unwrap()+1})
    );
}

struct ComplementSearch {
    powers: [i64; 11],
    allowed: Vec<[u32; 121]>,
    filter: Vec<bool>,
    stack: [ReducedMap; 6],
    word: [PairOp; 6],
    counts: [u64; 6],
    hits: u64,
}
impl ComplementSearch {
    fn verify(&mut self, x: i64) {
        for (r, &u) in self.powers.iter().enumerate() {
            let sign = if u == x {
                1
            } else if K_ORDER - u == x {
                -1
            } else {
                continue;
            };
            let mut values = [[0; 11]; 7];
            values[0][0] = 1;
            for (i, (l, j, k, s)) in self.word.into_iter().enumerate() {
                values[i + 1] = digit_sum(&values, ((l, 0, 1), (j, k, s)));
            }
            let mut primary = values[6].map(|v| -sign * v);
            primary.rotate_left(r);
            primary[0] += 1;
            assert_eq!(which_lift(primary), 6);
            if self.hits == 0 {
                println!(
                    "{}",
                    serde_json::json!({"word":self.word,"sign":sign,"rotate_left":r,"primary":primary})
                );
            }
            self.hits += 1;
            return;
        }
    }
    fn finish(&mut self) {
        let [a, b] = self.stack[5];
        for j in 0..6 {
            let [x, y] = self.stack[j];
            let mut mask = self.allowed[b as usize][y as usize];
            if j == 5 {
                mask &= (1 << 12) - 1;
            }
            while mask != 0 {
                let v = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                let k = v / 2;
                let s = if v.is_multiple_of(2) { 1 } else { -1 };
                let z = (a + s * x * self.powers[k]).rem_euclid(K_ORDER);
                if self.filter[z as usize & 65535] {
                    self.word[5] = (5, j, k, s);
                    self.verify(z);
                }
            }
        }
    }
    fn visit(&mut self, i: usize, finish: &mut impl FnMut(&mut Self)) {
        self.counts[i] += 1;
        if i == 5 {
            finish(self);
            return;
        }
        for l in (if i == 4 { 4 } else { 0 })..=i {
            let [a, b] = self.stack[l];
            for j in 0..=l {
                let [x, y] = self.stack[j];
                for k in 0..if l == j { 6 } else { 11 } {
                    let p = x * self.powers[k] % K_ORDER;
                    let q = y * (1 + 22 * k as i64) % 121;
                    for s in [1, -1] {
                        if l == j && k == 0 && s < 0 {
                            continue;
                        }
                        self.stack[i + 1] =
                            [(a + s * p).rem_euclid(K_ORDER), (b + s * q).rem_euclid(121)];
                        self.word[i] = (l, j, k, s);
                        self.visit(i + 1, finish);
                    }
                }
            }
        }
    }
}
#[test]
fn cm19_complement_six() {
    let powers = shift_scalars();
    let mut filter = vec![false; 65536];
    for &x in &powers {
        for y in [x, K_ORDER - x] {
            filter[y as usize & 65535] = true;
        }
    }
    let mut allowed = vec![[0u32; 121]; 121];
    for (b, row) in allowed.iter_mut().enumerate() {
        for (y, bits) in row.iter_mut().enumerate() {
            let mut q = y;
            for k in 0..11 {
                assert_eq!(q, y * (1 + 22 * k) % 121);
                if (b + q).is_multiple_of(121) {
                    *bits |= 1 << (2 * k);
                }
                if b == q {
                    *bits |= 1 << (2 * k + 1);
                }
                q = q * 23 % 121;
            }
        }
    }
    let mut search = ComplementSearch {
        powers,
        allowed,
        filter,
        stack: [[1, 1]; 6],
        word: [(0, 0, 0, 0); 6],
        counts: [0; 6],
        hits: 0,
    };
    search.visit(0, &mut ComplementSearch::finish);
    assert_eq!(search.counts, [1, 11, 484, 47916, 8433216, 834888384]);
    println!(
        "{}",
        serde_json::json!({"counts":search.counts,"hits":search.hits})
    );
}

#[test]
fn cm19_split_rotations() {
    let hits = seven_witnesses(3_000_000, 32);
    assert_eq!(hits.len(), 18);
    let mut costs = Vec::new();
    for (idx, (_, _, steps, sign)) in hits.into_iter().enumerate() {
        let digits = expand_shifts(&steps).map(|v| sign * v);
        let lift = which_lift(digits);
        let target = (0..11).find(|&k| (lift + 2 * k) % 11 == 6).unwrap();
        let mut best = usize::MAX;
        let mut first = [0; 8];
        let mut ways = 0u64;
        for mut code in 0..11usize.pow(7) {
            let mut r = [0; 8];
            for x in &mut r[1..] {
                *x = code % 11;
                code /= 11;
            }
            let cost = shift_needs(&steps, r).iter().sum::<usize>() + (11 + target - r[7]) % 11;
            if cost < best {
                best = cost;
                first = r;
                ways = 0;
            }
            if cost == best {
                ways += 1;
            }
        }
        let end = (11 + target - first[7]) % 11;
        let mut d = rotated_digits(&steps, first).map(|x| -sign * x);
        d.rotate_right(end);
        let mut direct = digits;
        direct.rotate_right(target);
        assert_eq!(direct, d);
        assert_eq!(which_lift(d), 6);
        println!(
            "{}",
            serde_json::json!({"idx":idx,"steps":steps,"sign":sign,"lift":lift,"target":target,"r":first,"needs":shift_needs(&steps,first),"end":end,"cost":best,"ways":ways,"digits":d})
        );
        costs.push(best);
    }
    let min = *costs.iter().min().unwrap();
    let ties = costs.iter().filter(|&&x| x == min).count();
    println!(
        "{}",
        serde_json::json!({"min":min,"ties":ties,"costs":costs})
    );
}

fn trace_scalar(d: Digits11) -> usize {
    let v = frobenius_value(d);
    let t = frobenius_value([1; 11]);
    let factor = mul(v, conj(t)).map(|x| x / norm(t));
    assert_eq!(mul(factor, t), v);
    let scalar = (factor[0] + factor[1]).rem_euclid(11);
    let mut y = 0i64;
    for c in d.into_iter().rev() {
        y = (23 * y + c).rem_euclid(121);
    }
    assert_eq!(y, 11 * scalar);
    assert_ne!(scalar, 0);
    scalar as usize
}

#[test]
fn cm19_trace_five_classes() {
    let mut counts = [0u64; 11];
    let mut best = [usize::MAX; 6];
    let mut witness = [None; 6];
    for w in comparison_words() {
        let k = trace_scalar(trace_digits(w));
        counts[k] += 1;
        let h = k.min(11 - k);
        if best[h] == 10 {
            continue;
        }
        for code in 0..11usize.pow(5) {
            let mut r = [0; 6];
            r[1..].copy_from_slice(&rotations_five(code));
            let cost = trace_shift_cost(w, r);
            assert!(cost >= 10);
            if cost < best[h] {
                best[h] = cost;
                witness[h] = Some((k, cost, w, r));
                if cost == 10 {
                    break;
                }
            }
        }
    }
    println!("{}", serde_json::json!({"counts":counts,"witness":witness}));
}

#[test]
fn cm19_trace_six_classes() {
    let powers = shift_scalars();
    let orbit = signed_orbits(powers[1]);
    let mut search = ComplementSearch {
        powers,
        allowed: Vec::new(),
        filter: Vec::new(),
        stack: [[1, 1]; 6],
        word: [(0, 0, 0, 0); 6],
        counts: [0; 6],
        hits: 0,
    };
    let mut counts = [0u64; 11];
    search.visit(0, &mut |path| {
        let [x, y] = path.stack[5];
        let label = orbit[x as usize].abs();
        for j in 0..6 {
            let [u, v] = path.stack[j];
            if orbit[u as usize].abs() != label {
                continue;
            }
            for s in [1, -1] {
                if (y + s * v) % 11 != 0 {
                    continue;
                }
                for (k, &p) in powers.iter().enumerate().take(if j == 5 { 6 } else { 11 }) {
                    let primary = (y + s * v * (1 + 22 * k as i64)).rem_euclid(121);
                    if primary == 0 || (x + s * u * p) % K_ORDER != 0 {
                        continue;
                    }
                    let h = (primary / 11) as usize;
                    if counts[h] == 0 {
                        path.word[5] = (5, j, k, s);
                        let mut d = [[0; 11]; 7];
                        d[0][0] = 1;
                        for (i, (l, r, t, sign)) in path.word.into_iter().enumerate() {
                            d[i + 1] = digit_sum(&d, ((l, 0, 1), (r, t, sign)));
                        }
                        assert_eq!(trace_scalar(d[6]), h);
                        println!(
                            "{}",
                            serde_json::json!({"k":h,"digits":d[6],"word":path.word})
                        );
                    }
                    counts[h] += 1;
                }
            }
        }
    });
    assert_eq!(search.counts, [1, 11, 484, 47916, 8433216, 834888384]);
    println!(
        "{}",
        serde_json::json!({"prefixes":search.counts,"counts":counts})
    );
}

fn primary_product([a, b, c, d]: [i64; 4], [e, f, g, h]: [i64; 4]) -> [i64; 4] {
    [a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h].map(|x| x.rem_euclid(121))
}
fn transfer_matrix(k: i64) -> [i64; 4] {
    [56, 0, 56, 11 * k]
}
fn linked_transfers(k: i64, l: i64, m: [i64; 4]) -> [i64; 4] {
    primary_product(transfer_matrix(l), primary_product(m, transfer_matrix(k)))
}
#[test]
fn cm19_two_transfers() {
    let mut classes = [0u64; 2];
    let mut products = std::collections::BTreeSet::new();
    let mut checked = 0u64;
    for code in 0..14641i64 {
        let [a, b, c, d] = std::array::from_fn(|i| code / 11i64.pow(i as u32) % 11);
        if (a * d - b * c) % 11 == 0 {
            continue;
        }
        let rational = (a + b) % 11 == 0;
        classes[usize::from(rational)] += 1;
        for w in 0..11 {
            let s = a + 11 * w + b;
            let t = c + d;
            for k in 1..11 {
                for l in 1..11 {
                    let m = linked_transfers(k, l, [a + 11 * w, b, c, d]);
                    let [p, q, r, u] = m;
                    assert_eq!(
                        m,
                        [
                            56 * 56 * s,
                            11 * k * b,
                            56 * 56 * s + 11 * l * t,
                            11 * k * b
                        ]
                        .map(|x| x % 121)
                    );
                    if rational {
                        assert!(m.iter().all(|x| x % 11 == 0));
                        assert_ne!(((p / 11) * (u / 11) - (q / 11) * (r / 11)) % 11, 0);
                    } else {
                        assert_ne!(p % 11, 0);
                        assert_eq!((p * u - q * r) % 121, 0);
                    }
                    products.insert(m);
                    checked += 1;
                }
            }
        }
    }
    assert_eq!(classes, [12100, 1100]);
    let mut inputs = 0u64;
    for k in 1..11 {
        for l in 1..11 {
            for swap in [false, true] {
                let bridge = if swap { [-1, 1, 1, 0] } else { [1, 0, 0, 1] };
                let [a, b, c, d] = linked_transfers(k, l, bridge);
                let mut image = std::collections::BTreeSet::new();
                let mut kernel = 0;
                for x in 0..121 {
                    for y in 0..121 {
                        let out = [(a * x + b * y) % 121, (c * x + d * y) % 121];
                        let expected = if swap {
                            [11 * k * y, 11 * k * y + 11 * l * x]
                        } else {
                            [56 * 56 * x, (56 * 56 + 11 * l) * x]
                        };
                        assert_eq!(out, expected.map(|v| v % 121));
                        assert_eq!(
                            out == [0, 0],
                            if swap {
                                x % 11 == 0 && y % 11 == 0
                            } else {
                                x == 0
                            }
                        );
                        kernel += usize::from(out == [0, 0]);
                        image.insert(out);
                        inputs += 1;
                    }
                }
                assert_eq!((image.len(), kernel), (121, 121));
            }
        }
    }
    println!(
        "{}",
        serde_json::json!({"classes":classes,"checked":checked,"distinct":products.len(),"inputs":inputs})
    );
}

fn bridge_check(m: Block, h: i64) -> bool {
    let [a, b, c, d] = m;
    assert_eq!(inner(true, [a, c], [a, c]), [3 * h, 0]);
    assert_eq!(inner(true, [a, c], [b, d]), [2 * h, h]);
    assert_eq!(inner(true, [b, d], [b, d]), [2 * h, 0]);
    let det = add(mul(a, d), mul([-1, 0], mul(b, c)));
    assert_eq!(norm(det), h * h);
    let [x, y, z, w] = residue_matrix(m);
    assert_ne!((x * w - y * z) % 11, 0);
    det[0] % 7 != 0
}

#[test]
fn cm19_mixed_bridges() {
    use std::collections::BTreeMap;
    for h in 1..=10 {
        let mut counts = [[0u64; 2]; 3];
        let mut first = [[None; 2]; 2];
        for step in transitions_at(h).into_iter().filter(|t| t.src && t.dst) {
            let m = step.entries;
            let sep = usize::from(bridge_check(m, h));
            counts[0][sep] += 1;
            let [a, b, _, _] = residue_matrix(m);
            for (i, n) in [11, 121].into_iter().enumerate() {
                if (a + b) % n == 0 {
                    counts[i + 1][sep] += 1;
                    first[i][sep].get_or_insert(m);
                }
            }
        }
        println!(
            "{}",
            serde_json::json!({"h":h,"counts":counts,"first":first})
        );
    }
    let cubics = transitions_at(3);
    let mut layer = BTreeMap::from([((true, 1i64, 1i64), Vec::<usize>::new())]);
    let mut found = [false; 2];
    for depth in 1..=6 {
        let mut next = BTreeMap::new();
        for ((form, x, y), path) in layer {
            for (j, t) in cubics.iter().enumerate().filter(|(_, t)| t.src == form) {
                let [a, b, c, d] = residue_matrix(t.entries);
                let key = (t.dst, (a * x + b * y) % 121, (c * x + d * y) % 121);
                next.entry(key).or_insert_with(|| {
                    let mut trace = path.clone();
                    trace.push(j);
                    trace
                });
            }
        }
        layer = next;
        println!(
            "{}",
            serde_json::json!({"depth":depth,"states":layer.len()})
        );
        for (i, n) in [11, 121].into_iter().enumerate() {
            if found[i] {
                continue;
            }
            if let Some((&(_, x, y), path)) =
                layer.iter().find(|((form, x, _), _)| *form && x % n == 0)
            {
                let mut m = ONE;
                let mut src = true;
                for &j in path {
                    let t = cubics[j];
                    assert_eq!(src, t.src);
                    src = t.dst;
                    m = compose_order(t.entries, m);
                }
                assert!(src && bridge_check(m, 3i64.pow(depth)));
                let [a, b, c, d] = residue_matrix(m);
                assert_eq!(((a + b) % 121, (c + d) % 121), (x, y));
                found[i] = true;
                println!(
                    "{}",
                    serde_json::json!({"modulus":n,"path":path,"matrix":m,"residues":[a,b,c,d],"image":[x,y]})
                );
            }
        }
        if found == [true, true] {
            break;
        }
    }
    println!("{}", serde_json::json!({"found":found}));
}

#[test]
fn cm19_polar_trace_pair() {
    let mut all = transitions_at(3);
    let n = all.len();
    all.extend(transitions_at(11));
    let left = [34, 30, 1, 17, 6, 25, 10, 34, 20, 3, 34, 167];
    let middle = [25, 4, 34, 31, 6];
    let right = [29, 8, 33, 23, 6, 37, 29, 10, 23, 9, 18, 0, 167];
    replay_polar(&all, &left, n, 2);
    replay_polar(&all, &right, n, 5);
    let paths: [&[usize]; 3] = [&left, &middle, &right];
    let blocks = paths.map(|path| {
        let mut form = true;
        let mut m = ONE;
        let steps: Vec<_> = path
            .iter()
            .map(|&j| {
                let t = all[j];
                assert_eq!(form, t.src);
                form = t.dst;
                m = compose_order(t.entries, m);
                t.entries
            })
            .collect();
        assert!(form);
        (steps, m)
    });
    assert!(bridge_check(blocks[1].1, 243));
    assert_eq!(residue_matrix(blocks[0].1), [2, 0, 2, 44]);
    assert_eq!(residue_matrix(blocks[2].1), [2, 0, 2, 110]);
    assert_eq!(
        linked_transfers(2, 5, residue_matrix(blocks[1].1)),
        [0, 11, 11, 11]
    );
    super::eleven::polar_trace_pair(&blocks);
}

fn minimum_depth(v: i64) -> u32 {
    [0, 14, 11, 15, 13, 12, 12, 13, 15, 11, 14][v as usize]
}
fn invertible_digit(v: i64) -> i64 {
    (1..11).find(|u| u * v % 11 == 1).unwrap()
}
fn verify_mixed(m: Block, h: i64) {
    let adj = [conj(m[0]), conj(m[2]), conj(m[1]), conj(m[3])];
    let g = [[3, 0], [2, 1], [-1, -1], [2, 0]];
    assert_eq!(
        compose_order(compose_order(adj, g), m),
        g.map(|x| x.map(|v| v * h))
    );
}
#[test]
fn cm19_bridge_minimum() {
    let norms = norm_buckets(9 * 729);
    let mut counts = [0u64; 2];
    let mut first = [None; 2];
    let mut best = [None; 2];
    let mut tested = 0u64;
    for h in 1..=729 {
        let mut bins: [Vec<Vector>; 121] = std::array::from_fn(|_| Vec::new());
        for [b, d] in completed_shell(&norms, true, 2 * h) {
            let u = (b[0] + 23 * b[1]).rem_euclid(121);
            if u % 11 != 0 {
                bins[u as usize].push([b, d]);
            }
        }
        for [a, c] in completed_shell(&norms, true, 3 * h) {
            let key = (-a[0] - 23 * a[1]).rem_euclid(121);
            for &[b, d] in &bins[key as usize] {
                tested += 1;
                let t = (c[0] + c[1] + d[0] + d[1]).rem_euclid(11);
                if t == 0 || inner(true, [a, c], [b, d]) != [2 * h, h] {
                    continue;
                }
                let m = [a, b, c, d];
                let sep = bridge_check(m, h);
                verify_mixed(m, h);
                let k = invertible_digit(key);
                let l = invertible_digit(t);
                assert_eq!(linked_transfers(k, l, residue_matrix(m)), [0, 11, 11, 11]);
                let score = h * 3i64.pow(minimum_depth(k) + minimum_depth(l) - 22);
                for i in 0..=usize::from(sep) {
                    counts[i] += 1;
                    let candidate = (score, h, k, l, m);
                    first[i].get_or_insert(candidate);
                    if best[i].is_none_or(|v| candidate < v) {
                        best[i] = Some(candidate);
                    }
                }
            }
        }
    }
    for entry in best.into_iter().flatten() {
        assert!(entry.0 <= 729);
    }
    assert!(best.iter().all(Option::is_some));
    println!(
        "{}",
        serde_json::json!({"tested":tested,"counts":counts,"first":first,"best":best})
    );
}

#[test]
fn cm19_direct_trace_minimum() {
    let norms = norm_buckets(9 * 729);
    let trace = frobenius_value([1; 11]);
    assert_eq!(norm(trace), 11 * K_ORDER);
    let mut first = [None; 2];
    let mut counts = [0u64; 2];
    let mut tested = 0u64;
    let reduction = |[a, b]: Order| (a + b).rem_euclid(11);
    for h in 1..=729 {
        let right: Vec<_> = completed_shell(&norms, true, 2 * h)
            .into_iter()
            .filter(|&[b, d]| reduction(b) == 1 && reduction(d) == 1)
            .collect();
        for [a, c] in completed_shell(&norms, true, 3 * h) {
            if reduction(a) != 0 || reduction(c) != 1 {
                continue;
            }
            for &[b, d] in &right {
                tested += 1;
                if inner(true, [a, c], [b, d]) != [2 * h, h] {
                    continue;
                }
                let m = [a, b, c, d];
                let sep = bridge_check(m, h);
                verify_mixed(m, h);
                let full = m.map(|v| mul(v, trace));
                verify_mixed(full, h * norm(trace));
                assert_eq!(residue_matrix(full), [0, 11, 11, 11]);
                let lambda = 12_424_425;
                for [x, y] in full {
                    assert_eq!((x + lambda * y) % K_ORDER, 0);
                }
                let det = add(mul(full[0], full[3]), mul([-1, 0], mul(full[1], full[2])));
                assert_eq!(det[0] % 7 != 0, sep);
                for i in 0..=usize::from(sep) {
                    counts[i] += 1;
                    first[i].get_or_insert((h, m, full, det));
                }
            }
        }
    }
    println!(
        "{}",
        serde_json::json!({"tested":tested,"counts":counts,"first":first})
    );
}

const SHORT_BRIDGE: Block = [[2, 0], [-2, 0], [3, 0], [3, 0]];
const TRACE_MINIMA: [Block; 2] = [
    [[1, -1], [0, 1], [10, 2], [0, 1]],
    [[-12, 1], [-16, -5], [-15, -6], [6, -5]],
];

#[test]
fn cm19_independent_trace_matrices() {
    let mut direct = [i64::MAX; 2];
    let mut bridge = [i64::MAX; 2];
    let mut score = [i64::MAX; 2];
    let mut seen = [false; 3];
    let mut count = 0u64;
    visit_mixed(67, |h, m, det| {
        count += 1;
        let [p, q, r, s] = residue_matrix(m);
        let sep = usize::from(det[0] % 7 != 0);
        for j in 0..=sep {
            if [p % 11, q % 11, r % 11, s % 11] == [0, 1, 1, 1] {
                direct[j] = direct[j].min(h);
            }
            if (p + q) % 121 == 0 && q % 11 != 0 && (r + s) % 11 != 0 {
                let k = invertible_digit(q);
                let l = invertible_digit(r + s);
                bridge[j] = bridge[j].min(h);
                score[j] = score[j].min(h * 3i64.pow(minimum_depth(k) + minimum_depth(l) - 22));
            }
        }
        for (v, t) in [SHORT_BRIDGE, TRACE_MINIMA[0], TRACE_MINIMA[1]]
            .into_iter()
            .enumerate()
        {
            seen[v] |= m == t;
        }
    });
    assert_eq!(seen, [true; 3]);
    assert_eq!((bridge, score, direct), ([12; 2], [36; 2], [21, 67]));
    let t = Z::from(norm(frobenius_value([1; 11])));
    let outer = Z::from(36) * Z::from(3).pow(22) * &t * &t;
    let one = direct.map(|v| (Z::from(v) * &t).to_string());
    println!(
        "{}",
        serde_json::json!({"checked":count,"direct":direct,"score":score,"outer_multiplier":outer.to_string(),"direct_multipliers":one,"common_ratio_numerator":(&outer/&t).to_string()})
    );
}

#[test]
fn cm19_minimum_pair_cost() {
    let mut all = transitions_at(3);
    let n = all.len();
    all.extend(transitions_at(11));
    let paths: &[(i64, &[usize])] = &[
        (5, &[29, 8, 33, 23, 6, 37, 29, 10, 23, 9, 18, 0, 167]),
        (2, &[34, 30, 1, 17, 6, 25, 10, 34, 20, 3, 34, 167]),
    ];
    let mut blocks = Vec::new();
    for &(k, path) in paths {
        replay_polar(&all, path, n, k);
        let steps: Vec<_> = path.iter().map(|&j| all[j].entries).collect();
        let m = steps.iter().fold(ONE, |m, &v| compose_order(v, m));
        assert_eq!(residue_matrix(m), [2, 0, 2, 22 * k % 121]);
        blocks.push((steps, m));
    }
    let trace = frobenius_value([1; 11]);
    let full = TRACE_MINIMA.map(|m| m.map(|v| mul(trace, v)));
    super::eleven::minimum_pair_cost(&blocks, SHORT_BRIDGE, TRACE_MINIMA, full);
}

const TRACE_RESIDUE: [i64; 4] = [0, 1, 1, 1];
fn trace_digit(m: Block) -> [i64; 4] {
    m.map(|[x, y]| (x + y).rem_euclid(11))
}
fn trace_winners(h: i64) -> std::collections::BTreeSet<Block> {
    let norms = norm_buckets(9 * h);
    let right: Vec<_> = completed_shell(&norms, true, 2 * h)
        .into_iter()
        .filter(|v| v.iter().all(|[a, b]| (a + b).rem_euclid(11) == 1))
        .collect();
    let mut out = std::collections::BTreeSet::new();
    for [a, c] in completed_shell(&norms, true, 3 * h) {
        for &[b, d] in &right {
            let m = [a, b, c, d];
            if trace_digit(m) == TRACE_RESIDUE && inner(true, [a, c], [b, d]) == [2 * h, h] {
                verify_mixed(m, h);
                assert!(out.insert(m));
            }
        }
    }
    out
}
#[test]
fn cm19_factor_trace() {
    use std::collections::BTreeSet;
    let winners = trace_winners(21);
    let prime = trace_winners(67);
    assert!(!winners.is_empty() && !prime.is_empty());
    assert!(winners.iter().all(|&m| !bridge_check(m, 21)));
    assert!(prime.iter().all(|&m| bridge_check(m, 67)));
    let mut union = BTreeSet::new();
    for first in [3, 7] {
        let left = transitions_at(21 / first);
        let right = transitions_at(first);
        for via in [false, true] {
            let mut paths = 0;
            let mut products = BTreeSet::new();
            for r in right.iter().filter(|t| t.src && t.dst == via) {
                for l in left.iter().filter(|t| t.src == via && t.dst) {
                    let m = compose_order(l.entries, r.entries);
                    verify_mixed(m, 21);
                    if trace_digit(m) == TRACE_RESIDUE {
                        assert!(!bridge_check(m, 21));
                        assert!(winners.contains(&m));
                        products.insert(m);
                        union.insert(m);
                        paths += 1;
                    }
                }
            }
            println!(
                "{}",
                serde_json::json!({"first":first,"mixed":via,"paths":paths,"products":products})
            );
        }
    }
    println!(
        "{}",
        serde_json::json!({"minimum":winners,"prime":prime,"missing":winners.difference(&union).collect::<Vec<_>>() })
    );
}

#[test]
fn cm19_cubic_trace() {
    use std::collections::{BTreeSet, VecDeque};
    let all = transitions_at(3);
    let start = (true, trace_digit(ONE));
    let mut seen = BTreeSet::from([start]);
    let mut queue = VecDeque::from([(start, Vec::<usize>::new())]);
    let mut layers = [0usize; 21];
    let mut capped = false;
    let mut winner = None;
    while let Some(((form, res), word)) = queue.pop_front() {
        layers[word.len()] += 1;
        if form && res == TRACE_RESIDUE {
            let mut m = ONE;
            let mut current = true;
            for &i in &word {
                assert_eq!(current, all[i].src);
                current = all[i].dst;
                m = compose_order(all[i].entries, m);
            }
            assert!(current);
            let h = 3i64.pow(word.len() as u32);
            verify_mixed(m, h);
            assert_eq!(trace_digit(m), res);
            let [a, b, c, d] = m;
            let det = add(mul(a, d), mul([-1, 0], mul(b, c)));
            assert!(det == [h, 0] || det == [-h, 0]);
            assert_ne!(det[0] % 7, 0);
            winner = Some((word, m, h, det));
            break;
        }
        for (i, t) in all.iter().enumerate().filter(|(_, t)| t.src == form) {
            let next = (
                t.dst,
                primary_product(trace_digit(t.entries), res).map(|x| x % 11),
            );
            if word.len() == 20 {
                capped |= !seen.contains(&next);
            } else if seen.insert(next) {
                let mut path = word.clone();
                path.push(i);
                queue.push_back((next, path));
            }
        }
    }
    println!(
        "{}",
        serde_json::json!({"dequeued":layers,"seen":seen.len(),"capped":capped,"winner":winner})
    );
}

fn split_transition(
    m: Block,
    h: i64,
    t: Transition,
    k: i64,
    first: bool,
) -> Option<(Block, Block)> {
    let scaled = if first {
        compose_order(m, adjoint(t))
    } else {
        compose_order(adjoint(t), m)
    };
    if scaled.iter().flatten().any(|v| v % k != 0) {
        return None;
    }
    let rest = scaled.map(|x| x.map(|v| v / k));
    let other = Transition {
        src: if first { t.dst } else { true },
        dst: if first { true } else { t.src },
        entries: rest,
    };
    let (r, l) = if first { (t, other) } else { (other, t) };
    assert!(r.src && r.dst == l.src && l.dst);
    assert_eq!(compose_order(l.entries, r.entries), m);
    for (step, v) in [(t, k), (other, h / k)] {
        let [a, b, c, d] = step.entries;
        assert_eq!(
            compose_order(adjoint(step), step.entries),
            ONE.map(|z| z.map(|x| x * v))
        );
        let det = add(mul(a, d), mul(b, c).map(|x| -x));
        assert_ne!(det[0] % 7, 0);
    }
    Some((r.entries, l.entries))
}
#[test]
fn cm19_separable_chain() {
    use std::collections::BTreeMap;
    let mut factors = BTreeMap::new();
    let mut minima = [None; 2];
    let mut tested = 0;
    for h in 68i64..=729 {
        let divisors: Vec<_> = (2..=h.isqrt()).filter(|v| h % v == 0).collect();
        if divisors.is_empty() {
            continue;
        }
        for m in trace_winners(h) {
            if !bridge_check(m, h) {
                continue;
            }
            for &k in &divisors {
                let small = factors.entry(k).or_insert_with(|| transitions_at(k));
                for &t in small.iter() {
                    for first in [true, false] {
                        if !(if first { t.src } else { t.dst }) || (!first && k * k == h) {
                            continue;
                        }
                        let via = if first { t.dst } else { t.src };
                        tested += 1;
                        if let Some((r, l)) = split_transition(m, h, t, k, first) {
                            let first_multiplier = if first { k } else { h / k };
                            minima[usize::from(via)].get_or_insert((h, first_multiplier, r, l));
                        }
                    }
                }
            }
        }
        if minima.iter().all(Option::is_some) {
            break;
        }
    }
    println!(
        "{}",
        serde_json::json!({"divisions":tested,"split_mixed":minima})
    );
}

fn visit_mixed(limit: i64, mut visit: impl FnMut(i64, Block, Order)) {
    let norms = norm_buckets(6 * limit);
    for h in 1..=limit {
        let dets = determinant_shell(h);
        for i in 0..=6 * h {
            for &a in &norms[i as usize] {
                for &z in &norms[(6 * h - i) as usize] {
                    let v = add(z, mul([1, 1], a));
                    if v.iter().any(|x| x % 2 != 0) {
                        continue;
                    }
                    let c = v.map(|x| x / 2);
                    let left = [a, c];
                    assert_eq!(inner(true, left, left), [3 * h, 0]);
                    let f = inner(true, left, [[1, 0], [0, 0]]);
                    let g = inner(true, left, [[0, 0], [1, 0]]);
                    for &det in &dets {
                        let lb = add(mul([2 * h, h], a), mul(g, det.map(|x| -x)));
                        let ld = add(mul([2 * h, h], c), mul(f, det));
                        if lb.iter().chain(&ld).any(|x| x % (3 * h) != 0) {
                            continue;
                        }
                        let b = lb.map(|x| x / (3 * h));
                        let d = ld.map(|x| x / (3 * h));
                        let m = [a, b, c, d];
                        assert_eq!(add(mul(a, d), mul(b, c).map(|x| -x)), det);
                        verify_mixed(m, h);
                        visit(h, m, det);
                    }
                }
            }
        }
    }
}

#[test]
fn cm19_join_trace() {
    use std::collections::{BTreeMap, BTreeSet};
    let mut targets = BTreeMap::<i64, BTreeSet<Block>>::new();
    let mut checked = 0;
    visit_mixed(153, |h, m, det| {
        checked += 1;
        if (det[0] % 7 != 0 || h == 21)
            && (2..=h.isqrt()).any(|k| h % k == 0)
            && residue_matrix(m).map(|v| v % 11) == TRACE_RESIDUE
        {
            assert!(targets.entry(h).or_default().insert(m));
        }
    });
    let mut minima = [None; 2];
    let mut shells = BTreeMap::new();
    for (h, eligible) in targets {
        let mut union = BTreeSet::new();
        for k in (2..h).filter(|k| h % k == 0) {
            for v in [k, h / k] {
                shells.entry(v).or_insert_with(|| transitions_at(v));
            }
            for via in [false, true] {
                let mut products = BTreeSet::new();
                let mut paths = 0;
                for r in shells[&k].iter().filter(|t| t.src && t.dst == via) {
                    for l in shells[&(h / k)].iter().filter(|t| t.src == via && t.dst) {
                        let m = compose_order(l.entries, r.entries);
                        if trace_digit(m) == TRACE_RESIDUE && (h == 21 || bridge_check(m, h)) {
                            verify_mixed(m, h);
                            assert!(eligible.contains(&m));
                            products.insert(m);
                            union.insert(m);
                            paths += 1;
                            if h != 21 {
                                minima[usize::from(via)].get_or_insert(h);
                            }
                        }
                    }
                }
                println!(
                    "{}",
                    serde_json::json!({"h":h,"first":k,"mixed":via,"paths":paths,"products":products.len()})
                );
            }
        }
        println!(
            "{}",
            serde_json::json!({"h":h,"eligible":eligible,"distinct":union.len()})
        );
    }
    println!("{}", serde_json::json!({"checked":checked,"minima":minima}));
    assert_eq!(minima, [Some(153); 2]);
}

#[test]
fn cm19_proper_paths() {
    let cubic = transitions_at(3);
    let paths = [
        vec![
            [[3, 4], [-6, -1], [10, 2], [5, 4]],
            [[-2, -1], [-1, 0], [2, 0], [-1, -1]],
        ],
        vec![
            [[-2, 1], [-4, -1], [-5, -2], [2, -1]],
            [[-1, 6], [-16, -2], [-25, -7], [1, -6]],
        ],
        [16, 4, 16, 1, 36].map(|i| cubic[i].entries).to_vec(),
    ];
    let products = std::array::from_fn(|i| {
        let m = paths[i].iter().fold(ONE, |v, &step| compose_order(step, v));
        assert_eq!(trace_digit(m), TRACE_RESIDUE);
        assert!(bridge_check(m, [153, 153, 243][i]));
        m
    });
    super::eleven::proper_path_cost(&paths, products);
}

#[test]
fn cm19_trace_centralizer() {
    use std::collections::BTreeSet;
    let m = TRACE_MINIMA[0];
    let adj = adjoint(Transition {
        src: true,
        dst: true,
        entries: m,
    });
    assert_eq!(std::array::from_fn(|i| add(adj[i], m[i])), ONE);
    assert_eq!(compose_order(adj, m), ONE.map(|v| mul([21, 0], v)));
    let mut predicted = BTreeSet::new();
    let mut rows = Vec::new();
    for b in 1i64..=5 {
        for a in (-22i64..=22).step_by(11) {
            if (2..=b).any(|v| a % v == 0 && b % v == 0) {
                continue;
            }
            let q = a * a + a * b + 21 * b * b;
            for &gamma in norm_buckets(729 / q).iter().flatten() {
                if ((gamma[0] + gamma[1]) * b).rem_euclid(11) != 1 {
                    continue;
                }
                let h = norm(gamma) * q;
                let x = std::array::from_fn(|i| {
                    mul(gamma, add(mul([a, 0], ONE[i]), mul([b, 0], m[i])))
                });
                verify_mixed(x, h);
                let sep = bridge_check(x, h);
                assert_eq!(sep, gamma[0] % 7 != 0 && q % 7 != 0);
                assert_eq!(trace_digit(x), TRACE_RESIDUE);
                assert!(predicted.insert((h, x)));
                rows.push((h, a, b, gamma, sep));
            }
        }
    }
    let mut seen = BTreeSet::new();
    let mut total = 0;
    for h in 1..=729 {
        for x in trace_winners(h) {
            total += 1;
            if compose_order(m, x) == compose_order(x, m) {
                seen.insert((h, x));
            }
        }
    }
    assert_eq!(total, 85);
    assert_eq!(seen, predicted);
    let id = trace_digit(ONE);
    let mut state = id;
    let mut powers = Vec::new();
    for n in 1..=10 {
        state = primary_product(TRACE_RESIDUE, state).map(|v| v % 11);
        assert_eq!(state == id, n == 10);
        powers.push(state);
    }
    let full = TRACE_RESIDUE.map(|v| v * 11);
    assert_eq!(primary_product(full, full), [0; 4]);
    rows.sort();
    println!(
        "{}",
        serde_json::json!({"rows":rows,"powers":powers,"total":total})
    );
}

const CYCLIC_SIZE: i64 = 121 * K_ORDER;
const FULL_FROBENIUS: i64 = 1_973_379_585;
fn full_action(m: Block) -> [i64; 4] {
    m.map(|[x, y]| {
        (i128::from(x) + i128::from(y) * i128::from(FULL_FROBENIUS))
            .rem_euclid(i128::from(CYCLIC_SIZE)) as i64
    })
}
fn presentation_index([a, b, c, d]: [i64; 4]) -> Z {
    let n = Z::from(CYCLIC_SIZE);
    let det = Z::from(a) * d - Z::from(b) * c;
    [a, b, c, d]
        .into_iter()
        .fold(gcd(det, &n * &n), |g, x| gcd(g, &n * x))
}
fn residual_kernel(m: Block) -> i64 {
    let action = full_action(m);
    assert_eq!(residue_matrix(m), action.map(|v| v % 121));
    let [p, q, r, s] = trace_digit(m);
    assert_ne!((p * s - r * q) % 11, 0);
    let mut size = 1;
    for prime in [23, 710491] {
        let [a, b, c, d] = m.map(|[x, y]| (x + 12_424_425 * y).rem_euclid(prime));
        assert_eq!([a, b, c, d], action.map(|v| v % prime));
        if (a * d - b * c) % prime == 0 {
            size *= prime;
            if [a, b, c, d] == [0; 4] {
                size *= prime;
            }
        }
    }
    assert_eq!(presentation_index(action), Z::from(size));
    size
}
#[test]
fn cm19_reversible_residuals() {
    let mut types = std::collections::BTreeMap::new();
    let mut exceptional = Vec::new();
    let trace = frobenius_value([1; 11]);
    assert_eq!(FULL_FROBENIUS % 121, 23);
    assert_eq!(FULL_FROBENIUS % K_ORDER, 12_424_425);
    let mut total = 0;
    for h in 1..=729 {
        for m in trace_winners(h) {
            total += 1;
            let size = residual_kernel(m);
            let sep = bridge_check(m, h);
            let coprime = gcd(Z::from(h), Z::from(CYCLIC_SIZE)) == Z::from(1);
            assert!(!coprime || size == 1);
            *types.entry((size, sep, coprime)).or_insert(0usize) += 1;
            if !coprime {
                exceptional.push((h, size, m));
            }
            let full = m.map(|x| mul(x, trace));
            assert_eq!(
                presentation_index(full_action(full)),
                Z::from(11 * K_ORDER).pow(2)
            );
        }
    }
    assert_eq!(total, 85);
    println!(
        "{}",
        serde_json::json!({"kernel_sep_coprime":types.into_iter().collect::<Vec<_>>(),"exceptional":exceptional})
    );
}

#[test]
fn cm19_reversible_powers() {
    let mut direct = ONE;
    let mut literal = ONE;
    let mut targets = std::collections::BTreeMap::new();
    let mut minima = [[None; 2]; 10];
    for i in 0..10 {
        direct = compose_order(TRACE_RESIDUE.map(|x| [x, 0]), direct);
        literal = compose_order(TRACE_MINIMA[0], literal);
        assert_eq!(trace_digit(direct), trace_digit(literal));
        assert_eq!(residual_kernel(direct), 1);
        assert_eq!(residual_kernel(literal), 1);
        verify_mixed(literal, 21i64.pow(i + 1));
        assert!(targets.insert(trace_digit(direct), i as usize).is_none());
    }
    let mut checked = 0;
    visit_mixed(729, |h, m, det| {
        checked += 1;
        if let Some(&i) = targets.get(&trace_digit(m)) {
            if residual_kernel(m) != 1 {
                return;
            }
            let sep = bridge_check(m, h);
            assert_eq!(sep, det[0] % 7 != 0);
            for slot in minima[i].iter_mut().take(1 + usize::from(sep)) {
                slot.get_or_insert((h, m));
            }
        }
    });
    for (i, row) in minima.into_iter().enumerate() {
        println!("{}", serde_json::json!({"power":i+1,"minima":row}));
    }
    println!("{}", serde_json::json!({"checked":checked}));
}

#[test]
fn cm19_non_coprime() {
    use std::collections::BTreeSet;
    let mut predicted = BTreeSet::new();
    let mut observed = BTreeSet::new();
    let mut minima = [[None; 2]; 2];
    for (index, (p, g)) in [(11i64, [-4, -1]), (23, [1, 2])].into_iter().enumerate() {
        assert_eq!(norm(g), p);
        let lambda = FULL_FROBENIUS % p;
        let bar = (-3 - lambda).rem_euclid(p);
        assert_ne!((g[0] + lambda * g[1]) % p, 0);
        assert_eq!((g[0] + bar * g[1]) % p, 0);
        visit_mixed(924 / p, |k, r, _| {
            let m = r.map(|v| mul(g, v));
            if trace_digit(m) == TRACE_RESIDUE && residual_kernel(m) == 1 {
                predicted.insert((p, k * p, m));
            }
        });
        for h in (p..=924).step_by(p as usize) {
            for m in trace_winners(h) {
                if residual_kernel(m) != 1 {
                    continue;
                }
                assert!(m.iter().all(|[x, y]| (x + y * bar) % p == 0));
                observed.insert((p, h, m));
                let [a, b, c, d] = m;
                let [x, y] = add(mul(a, d), mul(b, c).map(|v| -v));
                let scalar = (i128::from(x) + i128::from(y) * i128::from(FULL_FROBENIUS))
                    .rem_euclid(i128::from(CYCLIC_SIZE)) as i64;
                let sep = bridge_check(m, h);
                for slot in minima[index].iter_mut().take(1 + usize::from(sep)) {
                    slot.get_or_insert((h, m, scalar));
                }
            }
        }
    }
    assert_eq!(predicted, observed);
    assert!(!observed.is_empty());
    println!(
        "{}",
        serde_json::json!({"minima":minima,"matches":observed.len()})
    );
}

fn rational_power(n: usize) -> [i64; 4] {
    (0..n).fold(trace_digit(ONE), |v, _| {
        primary_product(TRACE_RESIDUE, v).map(|x| x % 11)
    })
}
fn minimal_returns(n: usize) -> [Vec<Block>; 2] {
    let mut result = [Vec::new(), Vec::new()];
    let norms = norm_buckets(9 * 131);
    let target = rational_power(n);
    for h in 1..=131 {
        let needed = result.each_ref().map(Vec::is_empty);
        if !needed[1] {
            break;
        }
        let right: Vec<_> = completed_shell(&norms, true, 2 * h)
            .into_iter()
            .filter(|[b, d]| {
                (b[0] + b[1]).rem_euclid(11) == target[1]
                    && (d[0] + d[1]).rem_euclid(11) == target[3]
            })
            .collect();
        for [a, c] in completed_shell(&norms, true, 3 * h) {
            for &[b, d] in &right {
                let m = [a, b, c, d];
                if trace_digit(m) != target
                    || inner(true, [a, c], [b, d]) != [2 * h, h]
                    || residual_kernel(m) != 1
                {
                    continue;
                }
                verify_mixed(m, h);
                let sep = bridge_check(m, h);
                for j in 0..=usize::from(sep) {
                    if needed[j] {
                        result[j].push(m);
                    }
                }
            }
        }
    }
    assert!(result.iter().all(|v| !v.is_empty()));
    result
}
#[test]
fn cm19_exact_returns() {
    let lifts: [_; 10] = std::array::from_fn(minimal_returns);
    let mut signs = std::collections::BTreeSet::new();
    let mut f = 1;
    for _ in 0..11 {
        signs.extend([f, CYCLIC_SIZE - f]);
        f = f * FULL_FROBENIUS % CYCLIC_SIZE;
    }
    assert_eq!(f, 1);
    for (i, classes) in lifts.iter().enumerate() {
        for (j, choices) in classes.iter().enumerate() {
            let inverse = &lifts[(10 - i) % 10][j];
            let mut scalars = Vec::new();
            let mut exact = 0;
            for &m in choices {
                let [a, b, c, d] = m;
                let s = if i % 2 == 0 { 1 } else { -1 };
                let dual = [
                    mul([s, 0], d),
                    mul([-s, 0], b),
                    mul([-s, 0], c),
                    mul([s, 0], a),
                ];
                assert!(inverse.contains(&dual));
                let product = compose_order(dual, m);
                assert_eq!(product, ONE.map(|x| mul(x, product[0])));
                let scalar = full_action(product)[0];
                scalars.push((scalar, signs.contains(&scalar)));
                for &q in inverse {
                    let r = compose_order(q, m);
                    assert_eq!(full_action(r) == full_action(ONE), r == ONE);
                    exact += usize::from(r == ONE);
                }
            }
            let [a, _, c, _] = choices[0];
            let h = inner(true, [a, c], [a, c])[0] / 3;
            println!(
                "{}",
                serde_json::json!({"power":i,"separable":j,"h":h,"scalars":scalars,"exact":exact})
            );
        }
    }
}

fn group_annihilator() -> Order {
    let alpha = add((0..11).fold([1, 0], |a, _| mul(a, [0, 1])), [-1, 0]);
    assert_eq!(norm(alpha), CYCLIC_SIZE);
    assert_eq!(ideal_index(&[alpha, conj(alpha)]), Z::from(1));
    alpha
}
#[test]
fn cm19_scalar_rigidity() {
    let alpha = group_annihilator();
    let limit = 2_000_000_000i64;
    assert!(3 * (limit.isqrt() + 2).pow(2) < 4 * CYCLIC_SIZE);
    let norms = norm_buckets(9);
    let columns = |k| {
        (0..=k)
            .flat_map(|v| completed_shell(&norms, true, v))
            .collect::<Vec<_>>()
    };
    let left = columns(3);
    let right = columns(2);
    let mut hits = Vec::new();
    for &[a, c] in &left {
        for &[b, d] in &right {
            let p = std::array::from_fn(|i| add(ONE[i], mul(alpha, [a, b, c, d][i])));
            let [x, y, z, w] = p;
            let [hh, zero] = inner(true, [x, z], [x, z]);
            assert_eq!(zero, 0);
            if hh % 3 != 0 || hh <= 3 || hh > 3 * limit {
                continue;
            }
            let h = hh / 3;
            if inner(true, [y, w], [y, w]) != [2 * h, 0]
                || inner(true, [x, z], [y, w]) != [2 * h, h]
            {
                continue;
            }
            verify_mixed(p, h);
            assert_eq!(full_action(p), full_action(ONE));
            assert_eq!(p, ONE.map(|v| mul(v, x)));
            hits.push((h, x, x[0] % 7 != 0));
        }
    }
    hits.sort();
    assert!(hits.iter().any(|x| x.2));
    println!(
        "{}",
        serde_json::json!({"alpha":alpha,"columns":[left.len(),right.len()],"hits":hits})
    );
}

fn ordinary_adjugate([a, b, c, d]: Block) -> Block {
    [d, b.map(|v| -v), c.map(|v| -v), a]
}
fn exact_scalar_return(m: Block, h: i64) -> (i64, Order, Block, bool) {
    let alpha = group_annihilator();
    let adj = ordinary_adjugate(m);
    let det = compose_order(m, adj)[0];
    assert!(det == [h, 0] || det == [-h, 0]);
    let mut best = None;
    for &z in norm_buckets(4 * h * h).iter().flatten() {
        let lambda = add([1, 0], mul(alpha, z));
        let total = norm(lambda);
        let scaled = adj.map(|v| mul(v, lambda));
        if scaled.iter().flatten().any(|x| x % h != 0) {
            continue;
        }
        let back = scaled.map(|x| x.map(|v| v / det[0]));
        assert_eq!(total % h, 0);
        let value = total / h;
        verify_mixed(back, value);
        let p = ONE.map(|v| mul(v, lambda));
        assert_eq!(compose_order(back, m), p);
        assert_eq!(compose_order(m, back), p);
        assert_eq!(full_action(p), full_action(ONE));
        let sep = compose_order(back, ordinary_adjugate(back))[0][0] % 7 != 0;
        let candidate = (value, lambda, back, sep);
        if best.is_none_or(|b| candidate < b) {
            best = Some(candidate);
        }
    }
    let winner = best.unwrap();
    let total = winner.0 * h;
    assert!(total < (2 * h - 1).pow(2) * CYCLIC_SIZE);
    assert!(36 * total < CYCLIC_SIZE.pow(2));
    winner
}
#[test]
fn cm19_least_exact_return() {
    for i in 1..10 {
        for (j, choices) in minimal_returns(i).iter().enumerate() {
            assert_eq!(choices.len(), 1);
            let m = choices[0];
            let h = inner(true, [m[0], m[2]], [m[0], m[2]])[0] / 3;
            let (k, lambda, back, sep) = exact_scalar_return(m, h);
            assert_eq!(trace_digit(back), rational_power(10 - i));
            assert_eq!(residual_kernel(back), 1);
            println!(
                "{}",
                serde_json::json!({"power":i,"filter":j,"h":h,"k":k,"scalar":lambda,"sep":sep,"back":back})
            );
        }
    }
}

const JOINT_LIMIT: i64 = 21 * 49_338_331_035;
fn exact_order_division(x: Order, y: Order) -> Option<Order> {
    let n = norm(y);
    let v = mul(x, conj(y));
    (v[0] % n == 0 && v[1] % n == 0).then(|| v.map(|a| a / n))
}
fn square_divisors(mut n: i64) -> Vec<i64> {
    let mut out = vec![1];
    let mut p = 2;
    while p * p <= n {
        let length = out.len();
        let mut f = 1;
        while n % (p * p) == 0 {
            f *= p;
            n /= p * p;
            for i in 0..length {
                out.push(out[i] * f);
            }
        }
        if n % p == 0 {
            n /= p;
        }
        p += if p == 2 { 1 } else { 2 };
    }
    out
}
fn joint_candidates(limit: i64, separable: bool) -> Vec<(i64, Order, i64, Order)> {
    let alpha = group_annihilator();
    assert!(36 * limit < CYCLIC_SIZE.pow(2));
    let mut rows = Vec::new();
    let cutoff = (limit.isqrt() + 2).pow(2) / CYCLIC_SIZE;
    for &z in norm_buckets(cutoff).iter().flatten() {
        let lambda = add([1, 0], mul(alpha, z));
        let total = norm(lambda);
        if total > limit || (separable && lambda[0] % 7 == 0) {
            continue;
        }
        assert_eq!(full_action(ONE.map(|x| mul(x, lambda))), full_action(ONE));
        for h in square_divisors(total) {
            assert_eq!(total % (h * h), 0);
            for d in determinant_shell(h) {
                if exact_order_division(lambda, d).is_some() {
                    rows.push((total, lambda, h, d));
                }
            }
        }
    }
    rows.sort();
    rows
}
#[test]
fn cm19_joint_candidates() {
    let rows = joint_candidates(JOINT_LIMIT, false);
    let mut counts = std::collections::BTreeMap::new();
    for &(total, lambda, h, d) in &rows {
        *counts.entry(h).or_insert(0usize) += 1;
        assert_eq!(norm(d), h * h);
        assert_eq!(mul(exact_order_division(lambda, d).unwrap(), d), lambda);
        assert_eq!(norm(lambda), total);
    }
    assert!(rows.iter().any(|&(t, _, h, _)| t == JOINT_LIMIT && h == 21));
    println!(
        "{}",
        serde_json::json!({"counts":counts,"rows":rows.len(),"limit":JOINT_LIMIT})
    );
}

fn primitive_at(u: i64, d: Order) -> Vec<Block> {
    let norms = norm_buckets(9 * u);
    let mut out = Vec::new();
    for [a, c] in completed_shell(&norms, true, 3 * u) {
        let s = (c[0] + c[1]).rem_euclid(11);
        if s == 0 || (a[0] + a[1]) % 11 != 0 {
            continue;
        }
        let f = inner(true, [a, c], [[1, 0], [0, 0]]);
        let g = inner(true, [a, c], [[0, 0], [1, 0]]);
        let x = add(mul([2 * u, u], a), mul(g, d).map(|v| -v));
        let y = add(mul([2 * u, u], c), mul(f, d));
        if x.iter().chain(&y).any(|v| v % (3 * u) != 0) {
            continue;
        }
        let m = [a, x.map(|v| v / (3 * u)), c, y.map(|v| v / (3 * u))];
        if trace_digit(m) != [0, s, s, s] || ideal_index(&m) != Z::from(1) {
            continue;
        }
        verify_mixed(m, u);
        assert_eq!(compose_order(m, ordinary_adjugate(m))[0], d);
        out.push(m);
    }
    out
}
fn content_choices(r: Order) -> std::collections::BTreeSet<Order> {
    let mut out = std::collections::BTreeSet::new();
    for &v in norm_buckets(norm(r).isqrt()).iter().skip(1).flatten() {
        if let Some(q) = exact_order_division(r, v) {
            out.extend([v, q]);
        }
    }
    out
}
fn differential_unit(m: Block) -> bool {
    compose_order(m, ordinary_adjugate(m))[0][0] % 7 != 0
}
#[test]
fn cm19_joint_exact() {
    optimize_joint(JOINT_LIMIT, false);
}
fn optimize_joint(limit: i64, separable: bool) {
    use std::collections::{BTreeMap, BTreeSet};
    let mut cache = BTreeMap::new();
    let mut best = limit;
    let mut solutions = BTreeSet::new();
    let mut tested = 0;
    for (total, lambda, u, d) in joint_candidates(limit, separable) {
        if total > best {
            break;
        }
        let primitives = cache.entry((u, d)).or_insert_with(|| primitive_at(u, d));
        if primitives.is_empty() {
            continue;
        }
        let r = exact_order_division(lambda, d).unwrap();
        let divisors = content_choices(r);
        for &m in primitives.iter() {
            for &gamma in &divisors {
                tested += 1;
                let a = m.map(|x| mul(x, gamma));
                if trace_digit(a) != TRACE_RESIDUE {
                    continue;
                }
                let eta = exact_order_division(r, gamma).unwrap();
                let b = ordinary_adjugate(m).map(|x| mul(x, eta));
                let h = u * norm(gamma);
                let k = u * norm(eta);
                assert_eq!(total, h * k);
                verify_mixed(a, h);
                verify_mixed(b, k);
                let p = ONE.map(|x| mul(x, lambda));
                assert_eq!(compose_order(b, a), p);
                assert_eq!(compose_order(a, b), p);
                assert_eq!(full_action(p), full_action(ONE));
                assert_eq!(residual_kernel(a), 1);
                assert_eq!(residual_kernel(b), 1);
                assert_eq!(trace_digit(b), rational_power(9));
                assert_eq!(
                    differential_unit(a) && differential_unit(b),
                    lambda[0] % 7 != 0
                );
                assert!(!separable || lambda[0] % 7 != 0);
                best = total;
                solutions.insert((
                    h.max(k),
                    h,
                    k,
                    u,
                    lambda,
                    a,
                    b,
                    differential_unit(a),
                    differential_unit(b),
                ));
            }
        }
    }
    let first = solutions.first().unwrap();
    println!(
        "{}",
        serde_json::json!({"best":best,"tested":tested,"ties":solutions.len(),"first":first,"shells":cache.len(),"separable":solutions.iter().filter(|v|v.7&&v.8).count()})
    );
}

fn direct_disk(bound: i64, mut accept: impl FnMut(Order)) {
    let width = (4 * bound / 19).isqrt();
    let span = (4 * bound).isqrt();
    for y in -width..=width {
        for x in (3 * y - span) / 2 - 1..=(3 * y + span) / 2 + 1 {
            if norm([x, y]) <= bound {
                accept([x, y]);
            }
        }
    }
}
fn reverse_shell(u: i64, delta: Order) -> Vec<Block> {
    let buckets = norm_buckets(4 * u);
    let mut found = Vec::new();
    for i in 0..=4 * u {
        for &b in &buckets[i as usize] {
            let s = (b[0] + b[1]).rem_euclid(11);
            if s == 0 || (delta[0] + delta[1] + s * s) % 11 != 0 {
                continue;
            }
            for &v in &buckets[(4 * u - i) as usize] {
                let twice = add(v, mul([1, 1], b));
                if twice.iter().any(|x| x % 2 != 0) {
                    continue;
                }
                let d = twice.map(|x| x / 2);
                if (d[0] + d[1]).rem_euclid(11) != s {
                    continue;
                }
                let f = inner(true, [b, d], [[1, 0], [0, 0]]);
                let g = inner(true, [b, d], [[0, 0], [1, 0]]);
                let x = add(mul([-u, -u], b), mul(g, delta));
                let y = add(mul([-u, -u], d), mul(f, delta).map(|z| -z));
                if x.iter().chain(&y).any(|v| v % (2 * u) != 0) {
                    continue;
                }
                let m = [x.map(|v| v / (2 * u)), b, y.map(|v| v / (2 * u)), d];
                if trace_digit(m) != [0, s, s, s] || ideal_index(&m) != Z::from(1) {
                    continue;
                }
                verify_mixed(m, u);
                assert_eq!(compose_order(m, ordinary_adjugate(m))[0], delta);
                found.push(m);
            }
        }
    }
    found
}
fn reverse_contents(r: Order) -> std::collections::BTreeSet<Order> {
    let mut found = std::collections::BTreeSet::new();
    direct_disk(norm(r).isqrt(), |x| {
        if x == [0, 0] {
            return;
        }
        let [a, b] = x;
        let [c, d] = r;
        let n = norm(x);
        let p = (a - 3 * b) * c + 7 * b * d;
        let q = a * d - b * c;
        if p % n == 0 && q % n == 0 {
            let y = [p / n, q / n];
            assert_eq!(mul(x, y), r);
            found.extend([x, y]);
        }
    });
    found
}
type RoundPair = (i64, i64, Block, Block);
fn reverse_winners() -> std::collections::BTreeSet<RoundPair> {
    reverse_bound(JOINT_LIMIT, false)
}
const SEP_BOUND: i64 = 2_525_004_763_200;
fn reverse_bound(limit: i64, sep: bool) -> std::collections::BTreeSet<RoundPair> {
    use std::collections::{BTreeMap, BTreeSet};
    let alpha = group_annihilator();
    let mut cache = BTreeMap::new();
    let mut found = BTreeSet::new();
    let mut checked = 0;
    direct_disk((limit.isqrt() + 2).pow(2) / CYCLIC_SIZE + 1, |z| {
        let lambda = add([1, 0], mul(alpha, z));
        let total = norm(lambda);
        if total > limit || (sep && lambda[0] % 7 == 0) {
            return;
        }
        for u in 1..=total.isqrt() {
            if total % (u * u) != 0 {
                continue;
            }
            for delta in determinant_shell(u) {
                let Some(r) = exact_order_division(lambda, delta) else {
                    continue;
                };
                checked += 1;
                let shell = cache
                    .entry((u, delta))
                    .or_insert_with(|| reverse_shell(u, delta));
                for &m in shell.iter() {
                    for gamma in reverse_contents(r) {
                        let a = m.map(|x| mul(gamma, x));
                        if trace_digit(a) != TRACE_RESIDUE {
                            continue;
                        }
                        let eta = exact_order_division(r, gamma).unwrap();
                        let b = ordinary_adjugate(m).map(|x| mul(eta, x));
                        let h = norm(gamma) * u;
                        let k = norm(eta) * u;
                        assert_eq!(h * k, limit);
                        assert!(!sep || (differential_unit(a) && differential_unit(b)));
                        verify_mixed(a, h);
                        verify_mixed(b, k);
                        let product = compose_order(a, b);
                        assert_eq!(product, compose_order(b, a));
                        assert_eq!(product, ONE.map(|v| mul(v, lambda)));
                        assert_eq!(full_action(product), full_action(ONE));
                        assert_eq!(residual_kernel(a), 1);
                        assert_eq!(residual_kernel(b), 1);
                        found.insert((h, k, a, b));
                    }
                }
            }
        }
    });
    if !sep {
        assert_eq!(checked, 2842);
    } else {
        println!("separable candidates {checked}");
    }
    assert_eq!(found.len(), if sep { 2 } else { 8 });
    found
}
#[test]
fn cm19_reverse_winners() {
    let pairs = reverse_winners();
    assert_eq!(pairs.iter().map(|v| v.0.max(v.1)).min(), Some(74_192_979));
    println!("{}", serde_json::json!({"pairs":pairs}));
}

#[test]
fn cm19_exact_round_cost() {
    let scalar = |m| {
        full_action(m).map(|v| {
            [
                if v > CYCLIC_SIZE / 2 {
                    v - CYCLIC_SIZE
                } else {
                    v
                },
                0,
            ]
        })
    };
    let cases: Vec<_> = reverse_winners()
        .into_iter()
        .map(|(_, _, a, b)| [[a, b], [scalar(a), scalar(b)]])
        .collect();
    super::eleven::exact_return_cost(&cases);
}

#[test]
fn cm19_separable_joint() {
    optimize_joint(67 * 124_982_786_709, true);
}

#[test]
fn cm19_reverse_separable() {
    let pairs = reverse_bound(SEP_BOUND, true);
    assert_eq!(pairs.iter().map(|v| v.0.max(v.1)).min(), Some(223_847_940));
    println!("{}", serde_json::json!({"pairs":pairs}));
}

fn nearest_entry(x: Order, alpha: Order) -> Order {
    let mut best = (norm(x), x);
    direct_disk(4 * norm(x) / norm(alpha), |z| {
        let y = add(x, mul(alpha, z));
        best = best.min((norm(y), y));
    });
    assert!(exact_order_division(add(best.1, x.map(|v| -v)), alpha).is_some());
    best.1
}
fn minimum_norm_loop(a: Block, b: Block) -> [Block; 2] {
    let alpha = group_annihilator();
    [a, b].map(|m| {
        let reduced = m.map(|x| nearest_entry(x, alpha));
        assert_eq!(full_action(m), full_action(reduced));
        reduced
    })
}
#[test]
fn cm19_reduced_return_cost() {
    let cases: Vec<_> = reverse_winners()
        .into_iter()
        .chain(reverse_bound(SEP_BOUND, true))
        .map(|(h, k, a, b)| {
            let reduced = minimum_norm_loop(a, b);
            let product = compose_order(reduced[1], reduced[0]);
            assert_eq!(full_action(product), full_action(ONE));
            let changed = [a, b]
                .iter()
                .flatten()
                .zip(reduced.iter().flatten())
                .filter(|(x, y)| x != y)
                .count();
            println!(
                "{}",
                serde_json::json!({"h":h,"k":k,"changed":changed,"reduced":reduced})
            );
            [[a, b], reduced]
        })
        .collect();
    super::eleven::exact_return_cost(&cases);
}

fn content_root(m: Block) -> Order {
    let size = i64::try_from(ideal_index(&m)).unwrap();
    let mut root = None;
    let width = (4 * size / 19).isqrt();
    for y in -width..=width {
        let t = 4 * size - 19 * y * y;
        let z = t.isqrt();
        if z * z != t || (3 * y + z) % 2 != 0 {
            continue;
        }
        for sign in [-1, 1] {
            let gamma = [(3 * y + sign * z) / 2, y];
            if m.iter().all(|&v| exact_order_division(v, gamma).is_some()) {
                root = Some(gamma);
            }
        }
    }
    root.unwrap()
}
fn relation_class(a: Block, b: Block) -> bool {
    let x = full_action(a);
    let y = full_action(b);
    let minors = (0..4).all(|i| (0..i).all(|j| (x[i] * y[j] - x[j] * y[i]) % CYCLIC_SIZE == 0));
    let [p, q, r, s] = full_action(compose_order(a, ordinary_adjugate(b)));
    let scalar = p == s && q == 0 && r == 0 && gcd(Z::from(p), Z::from(CYCLIC_SIZE)) == Z::from(1);
    assert_eq!(minors, scalar);
    scalar
}
#[test]
fn cm19_relation_classes() {
    let direct = TRACE_RESIDUE.map(|x| [x, 0]);
    let mut reps = vec![direct];
    let mut rows = Vec::new();
    for (h, _, a, _) in reverse_winners()
        .into_iter()
        .chain(reverse_bound(SEP_BOUND, true))
    {
        let g = content_root(a);
        let m = a.map(|x| exact_order_division(x, g).unwrap());
        let u = h / norm(g);
        assert_eq!(ideal_index(&m), Z::from(1));
        verify_mixed(m, u);
        assert_eq!(residual_kernel(m), 1);
        assert!(relation_class(m, a));
        let id = reps
            .iter()
            .position(|&b| relation_class(a, b))
            .unwrap_or_else(|| {
                reps.push(a);
                reps.len() - 1
            });
        rows.push((h, id, u, g, m, trace_digit(m)));
    }
    println!(
        "{}",
        serde_json::json!({"classes_including_integer":reps.len(),"rows":rows})
    );
}

const PRIMITIVE_SIXTY: Block = [[7, 4], [2, 2], [-5, -2], [2, 2]];
fn signed_return(m: Block) -> Block {
    ordinary_adjugate(m).map(|v| v.map(|x| -x))
}
#[test]
fn cm19_relation_return() {
    let a = TRACE_MINIMA[0];
    let p = PRIMITIVE_SIXTY;
    assert_eq!(ideal_index(&p), Z::from(1));
    verify_mixed(p, 60);
    assert_eq!(trace_digit(p), [0, 4, 4, 4]);
    for (m, h, t) in [(a, 21, -21), (p.map(|v| mul([3, 0], v)), 540, 540)] {
        let back = signed_return(m);
        verify_mixed(m, h);
        verify_mixed(back, h);
        assert_eq!(residual_kernel(m), 1);
        assert_eq!(residual_kernel(back), 1);
        assert_eq!(trace_digit(m), TRACE_RESIDUE);
        assert_eq!(trace_digit(back), rational_power(9));
        let product = compose_order(back, m);
        assert_eq!(product, ONE.map(|x| mul(x, [t, 0])));
        assert_eq!(t.rem_euclid(11), 1);
        assert_eq!(gcd(Z::from(t), Z::from(CYCLIC_SIZE)), Z::from(1));
        assert!(relation_class(product, ONE));
    }
    let k = (1..21).find(|v| (v * CYCLIC_SIZE - 1) % 21 == 0).unwrap();
    let correction = (k * CYCLIC_SIZE - 1) / 21;
    assert_eq!((-21 * correction).rem_euclid(CYCLIC_SIZE), 1);
    println!("{}", serde_json::json!({"correction":correction}));
    super::eleven::relation_return_cost(a, signed_return(a), correction);
}

fn normalized_contents(m: Block, u: i64, limit: i64) -> std::collections::BTreeSet<(i64, Block)> {
    let mut out = std::collections::BTreeSet::new();
    direct_disk(limit / u, |g| {
        let x = m.map(|v| mul(v, g));
        if trace_digit(x) == TRACE_RESIDUE && residual_kernel(x) == 1 {
            let h = norm(g) * u;
            verify_mixed(x, h);
            out.insert((h, x));
        }
    });
    out
}
#[test]
fn cm19_rigid_relations() {
    let classes = [(TRACE_MINIMA[0], 21), (PRIMITIVE_SIXTY, 60)];
    let mut seen = classes.map(|_| std::collections::BTreeSet::new());
    visit_mixed(540, |h, m, _| {
        if trace_digit(m) != TRACE_RESIDUE || residual_kernel(m) != 1 {
            return;
        }
        for (i, (p, _)) in classes.iter().enumerate() {
            if relation_class(m, *p) {
                seen[i].insert((h, m));
            }
        }
    });
    for (i, (p, u)) in classes.into_iter().enumerate() {
        assert_eq!(ideal_index(&p), Z::from(1));
        let predicted = normalized_contents(p, u, 540);
        assert_eq!(seen[i], predicted);
        let floor = (CYCLIC_SIZE.pow(2) - 1) / (36 * u) + 1;
        let sep = predicted
            .iter()
            .filter_map(|&(h, x)| differential_unit(x).then_some(h))
            .min();
        println!(
            "{}",
            serde_json::json!({"primitive":u,"count":predicted.len(),"escape_bound":floor,"first":predicted.first(),"separable":sep})
        );
    }
}

fn least_relation_lifts(m: Block, u: i64) -> Vec<Block> {
    let contents = normalized_contents(m, u, 540);
    let h = contents.first().unwrap().0;
    let mut shell = Vec::new();
    for n in 1..=h {
        for a in trace_winners(n) {
            if residual_kernel(a) == 1 && relation_class(a, m) {
                assert_eq!(n, h);
                shell.push(a);
            }
        }
    }
    assert_eq!(
        shell,
        contents
            .iter()
            .filter_map(|&(k, a)| (k == h).then_some(a))
            .collect::<Vec<_>>()
    );
    shell
}
#[test]
fn cm19_least_relation_loops() {
    for (m, u) in [(TRACE_MINIMA[0], 21), (PRIMITIVE_SIXTY, 60)] {
        let lifts = least_relation_lifts(m, u);
        assert!(!lifts.is_empty());
        for &a in &lifts {
            let h = inner(true, [a[0], a[2]], [a[0], a[2]])[0] / 3;
            for &r in &lifts {
                let b = signed_return(r);
                verify_mixed(b, h);
                assert_eq!(signed_return(b), r);
                assert_eq!(trace_digit(b), rational_power(9));
                let product = compose_order(b, a);
                assert_eq!(compose_order(a, b), product);
                assert!(relation_class(product, ONE));
                assert_eq!(product, ONE.map(|v| mul(v, product[0])));
                let scalar = full_action(product)[0];
                assert_eq!(scalar % 11, 1);
                let mut t = 1;
                let mut signed = None;
                for i in 0..11 {
                    if scalar == t || scalar == CYCLIC_SIZE - t {
                        signed = Some((i, scalar == t));
                    }
                    t = t * FULL_FROBENIUS % CYCLIC_SIZE;
                }
                println!(
                    "{}",
                    serde_json::json!({"primitive":u,"h":h,"total":h*h,"scalar":scalar,"signed":signed,"identity":scalar==1,"entry":product[0],"forward":a,"back":b})
                );
            }
        }
    }
}

#[test]
fn cm19_correction_cost() {
    let unsigned = 1_883_139_479;
    let centered = [unsigned - CYCLIC_SIZE, 0];
    let nearest = nearest_entry(centered, group_annihilator());
    let options = [[unsigned, 0], centered, nearest];
    for x in options {
        let m = ONE.map(|v| mul(v, x));
        assert_eq!(full_action(m), [unsigned, 0, 0, unsigned]);
        assert_eq!(full_action(m.map(|v| mul(v, [-21, 0]))), full_action(ONE));
    }
    println!("{}", serde_json::json!({"options":options}));
    super::eleven::correction_cost(options);
}

type Augment = [[i64; 10]; 10];
fn augment(sigma: [usize; 11]) -> Augment {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| i64::from(sigma[j] == i) - i64::from(sigma[10] == i))
    })
}
fn rotate_eleven() -> [usize; 11] {
    std::array::from_fn(|i| (i + 1) % 11)
}
fn trace_kernel_polynomial() -> [i128; 21] {
    let shift = augment(rotate_eleven());
    let f: [[i128; 20]; 20] = std::array::from_fn(|i| {
        std::array::from_fn(|j| i128::from(shift[i / 2][j / 2]) * [[0, -7], [1, -3]][i % 2][j % 2])
    });
    let mut power: [[i128; 20]; 20] =
        std::array::from_fn(|i| std::array::from_fn(|j| i128::from(i == j)));
    let mut traces = [0i128; 21];
    let mut c = [0i128; 21];
    c[0] = 1;
    for k in 1..=20 {
        power = std::array::from_fn(|i| {
            std::array::from_fn(|j| (0..20).map(|t| power[i][t] * f[t][j]).sum())
        });
        traces[k] = (0..20).map(|i| power[i][i]).sum();
        let sum: i128 = (1..=k).map(|i| traces[i] * c[k - i]).sum();
        assert_eq!(sum % k as i128, 0);
        c[k] = -sum / k as i128;
    }
    c
}
#[test]
fn cm19_prime_descent() {
    let c = trace_kernel_polynomial();
    let mut t = [0i128; 12];
    t[0] = 2;
    t[1] = -3;
    for i in 2..=11 {
        t[i] = -3 * t[i - 1] - 7 * t[i - 2];
    }
    let mut full = [0i128; 23];
    full[0] = 1;
    full[11] = -t[11];
    full[22] = 7i128.pow(11);
    let mut rem = full;
    for i in 0..=20 {
        assert_eq!(rem[i], c[i]);
        rem[i + 1] -= 3 * c[i];
        rem[i + 2] -= 7 * c[i];
    }
    assert_eq!(&rem[21..], &[0, 0]);
    assert_eq!(full.iter().sum::<i128>(), i128::from(CYCLIC_SIZE));
    assert_eq!(c.iter().sum::<i128>(), i128::from(11 * K_ORDER));
    let trace = frobenius_value([1; 11]);
    assert_eq!(full_action(ONE.map(|x| mul(x, trace)))[0] % 121, 11);
    assert_eq!(full_action(ONE.map(|x| mul(x, trace)))[0] % K_ORDER, 0);
    assert_eq!(norm(trace), 11 * K_ORDER);
    assert_eq!(
        gcd(Z::from(CYCLIC_SIZE), Z::from(FULL_FROBENIUS - 1)),
        Z::from(11)
    );
    println!(
        "{}",
        serde_json::json!({"descending":c,"power_trace":t[11],"order":norm(trace),"trace":trace})
    );
}

fn augmentation_product(a: Augment, b: Augment) -> Augment {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..10).map(|k| a[i][k] * b[k][j]).sum()))
}
fn gram_permutation(s: [usize; 11]) {
    let a = augment(s);
    let g = std::array::from_fn(|i| std::array::from_fn(|j| 1 + i64::from(i == j)));
    let at = std::array::from_fn(|i| std::array::from_fn(|j| a[j][i]));
    assert_eq!(augmentation_product(at, augmentation_product(g, a)), g);
    for row in a {
        assert_eq!(row.iter().sum::<i64>().rem_euclid(11), 1);
    }
}
#[test]
fn cm19_principal_lines() {
    for i in 0..10 {
        let mut s = std::array::from_fn(|j| j);
        s.swap(i, i + 1);
        gram_permutation(s);
    }
    let g: Augment = std::array::from_fn(|i| std::array::from_fn(|j| 1 + i64::from(i == j)));
    let inverse = std::array::from_fn(|i| std::array::from_fn(|j| 11 * i64::from(i == j) - 1));
    let scaled = augmentation_product(g, inverse);
    assert_eq!(
        scaled,
        std::array::from_fn(|i| std::array::from_fn(|j| 11 * i64::from(i == j)))
    );
    let mut stable = Vec::new();
    let mut covered = std::collections::BTreeSet::new();
    for [x, y] in (0..11).map(|k| [1, k]).chain([[0, 1]]) {
        let mut line: Vec<[i64; 2]> = Vec::new();
        for k in 0..11 {
            let v = [x * k % 11, y * k % 11];
            if k > 0 {
                assert!(covered.insert(v));
            }
            for &[p, q] in &line {
                assert_eq!((p * v[1] - q * v[0]) % 11, 0);
            }
            line.push(v);
        }
        let f = |[a, b]: [i64; 2]| [a, 7 * b % 11];
        if line.contains(&f([x, y])) {
            let fixed = line.iter().filter(|&&v| f(v) == v).count();
            stable.push(([x, y], fixed));
        }
    }
    assert_eq!(covered.len(), 120);
    assert_eq!(stable, vec![([1, 0], 11), ([0, 1], 1)]);
    assert_ne!(K_ORDER % 11, 0);
    println!(
        "{}",
        serde_json::json!({"stable":stable,"covered":covered.len(),"generators":10})
    );
}

fn augmentation_power(m: Augment, n: usize) -> Augment {
    (0..n).fold(augment(std::array::from_fn(|i| i)), |p, _| {
        augmentation_product(m, p)
    })
}
#[test]
fn cm19_tame_branch() {
    let s = rotate_eleven();
    let t = std::array::from_fn(|i| 3 * i % 11);
    gram_permutation(s);
    gram_permutation(t);
    let (a, b) = (augment(s), augment(t));
    let id = augmentation_power(a, 0);
    for (m, n) in [(a, 11), (b, 5)] {
        assert_ne!(m, id);
        assert_eq!(augmentation_power(m, n), id);
    }
    assert_eq!(
        augmentation_product(b, a),
        augmentation_product(augmentation_power(a, 3), b)
    );
    let mut group = std::collections::BTreeSet::new();
    for i in 0..11 {
        for j in 0..5 {
            group.insert(augmentation_product(
                augmentation_power(a, i),
                augmentation_power(b, j),
            ));
        }
    }
    assert_eq!(group.len(), 55);
    let mut possibilities = Vec::new();
    for g in 0..=10i64 {
        for fixed in 0..=40 {
            if 2 * 10 - 2 == 11 * (2 * g - 2) + 10 * fixed {
                possibilities.push((g, fixed));
            }
        }
    }
    assert_eq!(possibilities, [(0, 4)]);
    let orbits: Vec<_> = (0..=2)
        .flat_map(|i| (0..=4).map(move |j| (i, j)))
        .filter(|(i, j)| i + 5 * j == 4)
        .collect();
    assert!(orbits.is_empty());
    println!(
        "{}",
        serde_json::json!({"group":group.len(),"quotient_fixed":possibilities,"fixed_orbit_options":orbits})
    );
}

#[test]
fn cm19_frobenius_tangents() {
    let mut orbit = Vec::new();
    let mut x = 1;
    while !orbit.contains(&x) {
        orbit.push(x);
        x = x * 7 % 11;
    }
    assert_eq!(x, 1);
    assert_eq!(orbit.len(), 10);
    let mut checked = 0;
    let mut fixed = Vec::new();
    for a in 1..=10 {
        for b in a..=10 {
            for c in b..=10 {
                for d in c..=10 {
                    let r = [a, b, c, d];
                    let mut t = r.map(|j| 7 * j % 11);
                    t.sort();
                    checked += 1;
                    if t == r {
                        fixed.push(r);
                    }
                }
            }
        }
    }
    assert_eq!(checked, 715);
    assert!(fixed.is_empty());
    println!(
        "{}",
        serde_json::json!({"orbit":orbit,"checked":checked,"fixed":fixed})
    );
}

fn lattice_volume(mut a: Vec<Vec<Z>>) -> Z {
    let n = a.len();
    let mut last = Z::from(1);
    for i in 0..n {
        let Some(p) = (i..n).find(|&j| a[j][i] != Z::from(0)) else {
            return Z::from(0);
        };
        a.swap(i, p);
        let row = a[i].clone();
        for r in a.iter_mut().skip(i + 1) {
            for j in i + 1..n {
                let v = &r[j] * &row[i] - &r[i] * &row[j];
                assert_eq!(&v % &last, Z::from(0));
                r[j] = v / &last;
            }
        }
        last = row[i].clone();
    }
    Z::from(last.magnitude().clone())
}
fn shift_coordinates(k: i64, x: Order) -> Vec<Z> {
    let j = k.rem_euclid(11);
    (0..10)
        .flat_map(|i| {
            if j == 10 {
                x.map(|v| Z::from(-v))
            } else if i == j {
                x.map(Z::from)
            } else {
                [Z::from(0), Z::from(0)]
            }
        })
        .collect()
}
fn power_coordinate(k: i64) -> Vec<Z> {
    let t = if k >= 0 { [0, 1] } else { [-3, -1] };
    shift_coordinates(k, (0..k.abs()).fold([1, 0], |x, _| mul(x, t)))
}
#[test]
fn cm19_shift_index() {
    let mut basis: Vec<_> = (-9..=10).map(power_coordinate).collect();
    let shift = shift_coordinates(1, [1, 0]);
    let volume = lattice_volume(basis.clone());
    assert_ne!(volume, Z::from(0));
    let mut v = volume.clone();
    for i in 0..20 {
        let old = std::mem::replace(&mut basis[i], shift.clone());
        v = gcd(v, lattice_volume(basis.clone()));
        basis[i] = old;
    }
    let index = &volume / &v;
    let [a, b] = (0..10).fold([1, 0], |x, _| mul(x, [-3, -1]));
    assert_eq!(index, Z::from(a.abs()));
    let c = trace_kernel_polynomial();
    let mut reduced = power_coordinate(10);
    for j in 1..=10 {
        let k = 10 - j;
        for sign in if k == 0 { &[1][..] } else { &[1, -1][..] } {
            let col = power_coordinate(k * sign);
            for (r, x) in reduced.iter_mut().zip(col) {
                *r += x * c[j as usize];
            }
        }
    }
    for ((r, f), s) in reduced.into_iter().zip(power_coordinate(1)).zip(shift) {
        assert_eq!(-r - f * b, s * a);
    }
    let primes: Vec<_> = (2..=a.abs())
        .filter(|p| a % p == 0 && (2..=p.isqrt()).all(|d| p % d != 0))
        .collect();
    println!(
        "{}",
        serde_json::json!({"volume":volume.to_string(),"index":index.to_string(),"coefficients":[a,b],"primes":primes})
    );
}

const EXCEPTIONAL: i64 = 19_183;
type TorsionVector = [i64; 20];
type TorsionMatrix = [TorsionVector; 20];
fn residue_l(v: i64) -> i64 {
    v.rem_euclid(EXCEPTIONAL)
}
fn inverse_l(x: i64) -> i64 {
    let mut y = 1;
    let mut z = residue_l(x);
    let mut n = EXCEPTIONAL - 2;
    while n > 0 {
        if n % 2 == 1 {
            y = residue_l(y * z);
        }
        z = residue_l(z * z);
        n /= 2;
    }
    assert_eq!(residue_l(x * y), 1);
    y
}
fn apply_l(m: &TorsionMatrix, v: TorsionVector) -> TorsionVector {
    m.map(|row| residue_l(row.into_iter().zip(v).map(|(x, y)| x * y).sum()))
}
fn frobenius_shift() -> (TorsionMatrix, TorsionMatrix) {
    let cycle = augment(rotate_eleven());
    let tensor = |t: [[i64; 2]; 2]| {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| residue_l(cycle[i / 2][j / 2] * t[i % 2][j % 2]))
        })
    };
    (tensor([[0, -7], [1, -3]]), tensor([[1, 0], [0, 1]]))
}
fn null_l(mut m: TorsionMatrix) -> Vec<TorsionVector> {
    let mut pivots = Vec::new();
    for j in 0..20 {
        let n = pivots.len();
        if let Some(i) = (n..20).find(|&i| m[i][j] != 0) {
            m.swap(n, i);
            let inv = inverse_l(m[n][j]);
            let row = m[n].map(|v| residue_l(v * inv));
            m[n] = row;
            for (k, r) in m.iter_mut().enumerate() {
                if k != n {
                    let a = r[j];
                    for (x, y) in r.iter_mut().zip(row) {
                        *x = residue_l(*x - a * y);
                    }
                }
            }
            pivots.push(j);
        }
    }
    (0..20)
        .filter(|i| !pivots.contains(i))
        .map(|j| {
            let mut v = [0; 20];
            v[j] = 1;
            for (i, &k) in pivots.iter().enumerate() {
                v[k] = residue_l(-m[i][j]);
            }
            v
        })
        .collect()
}
fn exceptional_roots() -> std::collections::BTreeMap<Order, usize> {
    let pi = [0, 1];
    assert!((0..EXCEPTIONAL).all(|x| residue_l(x * x + 3 * x + 7) != 0));
    let z = mul(pi, pi).map(|v| residue_l(v * inverse_l(7)));
    assert_ne!(z, [1, 0]);
    let mut power = [1, 0];
    let mut roots = std::collections::BTreeMap::new();
    for _ in 1..=10 {
        power = mul(power, z).map(residue_l);
        assert_ne!(power, [1, 0]);
        for e in [pi, conj(pi)] {
            *roots.entry(mul(power, e).map(residue_l)).or_default() += 1;
        }
    }
    assert_eq!(mul(power, z).map(residue_l), [1, 0]);
    roots
}
#[test]
fn cm19_exceptional_lines() {
    let (f, s) = frobenius_shift();
    let c = trace_kernel_polynomial();
    let linear: Vec<_> = (0..EXCEPTIONAL)
        .filter(|&x| c.iter().fold(0, |a, &b| residue_l(a * x + b as i64)) == 0)
        .collect();
    let roots = exceptional_roots();
    let predicted: Vec<_> = roots
        .keys()
        .filter_map(|&[x, y]| (y == 0).then_some(x))
        .collect();
    assert_eq!(predicted, linear);
    let mut lines = 0;
    let mut stable = 0;
    for &x in &linear {
        let mut m = f;
        for (i, row) in m.iter_mut().enumerate() {
            row[i] = residue_l(row[i] - x);
        }
        let v = null_l(m);
        assert_eq!(v.len(), roots[&[x, 0]]);
        assert_eq!(v.len(), 2);
        for t in 0..=EXCEPTIONAL {
            let p = if t == EXCEPTIONAL {
                v[1]
            } else {
                std::array::from_fn(|i| residue_l(v[0][i] + t * v[1][i]))
            };
            assert_eq!(apply_l(&f, p), p.map(|a| residue_l(a * x)));
            let q = apply_l(&s, p);
            let j = p.iter().position(|&a| a != 0).unwrap();
            let factor = residue_l(q[j] * inverse_l(p[j]));
            stable += usize::from(q == p.map(|a| residue_l(a * factor)));
            lines += 1;
        }
    }
    assert_eq!(gcd(Z::from(EXCEPTIONAL), Z::from(11 * K_ORDER)), Z::from(1));
    println!(
        "{}",
        serde_json::json!({"roots":roots.into_iter().collect::<Vec<_>>(),"linear":linear,"lines":lines,"stable":stable})
    );
}

fn trace_pairing(v: TorsionVector, w: TorsionVector) -> i64 {
    let mut z = 0;
    for i in 0..10 {
        for j in 0..10 {
            z += (1 + i64::from(i == j)) * (v[2 * i] * w[2 * j + 1] - v[2 * i + 1] * w[2 * j]);
        }
    }
    residue_l(z)
}
fn exceptional_blocks() -> Vec<(i64, Vec<TorsionVector>)> {
    let (f, _) = frobenius_shift();
    let mut blocks = Vec::new();
    for ([a, b], multiplicity) in exceptional_roots() {
        let c = conj([a, b]).map(residue_l);
        if [a, b] > c {
            continue;
        }
        let tr = residue_l(a + c[0]);
        assert_eq!(residue_l(norm([a, b])), 7);
        let m = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let square: i64 = (0..20).map(|k| f[i][k] * f[k][j]).sum();
                residue_l(square - tr * f[i][j] + 7 * i64::from(i == j))
            })
        });
        let block = null_l(m);
        assert_eq!(block.len(), multiplicity * if b == 0 { 1 } else { 2 });
        blocks.push((tr, block));
    }
    blocks
}
#[test]
fn cm19_exceptional_isotropy() {
    let (f, s) = frobenius_shift();
    let blocks = exceptional_blocks();
    let basis: Vec<_> = blocks
        .iter()
        .flat_map(|(t, v)| v.iter().map(|&x| (*t, x)))
        .collect();
    let columns: TorsionMatrix = std::array::from_fn(|i| basis[i].1);
    assert_eq!(basis.len(), 20);
    assert!(null_l(columns).is_empty());
    for &(t, x) in &basis {
        for &(u, y) in &basis {
            let b = trace_pairing(x, y);
            if t != u {
                assert_eq!(b, 0);
            }
            assert_eq!(
                trace_pairing(apply_l(&f, x), apply_l(&f, y)),
                residue_l(7 * b)
            );
            assert_eq!(trace_pairing(apply_l(&s, x), apply_l(&s, y)), b);
        }
    }
    let mut bound = 0;
    let mut summary = Vec::new();
    for (tr, v) in blocks {
        let linear = (0..EXCEPTIONAL).any(|x| residue_l(x * x - tr * x + 7) == 0);
        let degree = if linear { 1 } else { 2 };
        let cap = (v.len() / 2 / degree) * degree;
        bound += cap;
        let gram = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                if i < v.len() && j < v.len() {
                    trace_pairing(v[i], v[j])
                } else {
                    i64::from(i == j)
                }
            })
        });
        assert!(null_l(gram).is_empty());
        summary.push((tr, degree, v.len(), cap));
    }
    println!(
        "{}",
        serde_json::json!({"trace_degree_dimension_cap":summary,"bound":bound})
    );
}

type RealOrder = [i64; 10];
type RealEmb = [f64; 10];
fn real_unit(i: usize) -> RealOrder {
    std::array::from_fn(|j| i64::from(i == j))
}
fn expand_real(x: RealOrder) -> [Order; 11] {
    let mut c = [[0, 0]; 11];
    for i in 1..=5 {
        c[i] = [x[i - 1], x[i + 4]];
        c[11 - i] = conj(c[i]);
    }
    c
}
fn real_mul(x: RealOrder, y: RealOrder) -> RealOrder {
    let mut c = [[0, 0]; 11];
    let v = expand_real(y);
    for (i, p) in expand_real(x).into_iter().enumerate() {
        for (j, q) in v.into_iter().enumerate() {
            let k = (i + j) % 11;
            c[k] = add(c[k], mul(p, q));
        }
    }
    assert_eq!(c[0][1], 0);
    std::array::from_fn(|i| {
        if i < 5 {
            c[i + 1][0] - c[0][0]
        } else {
            c[i - 4][1]
        }
    })
}
fn real_trace(x: RealOrder) -> i64 {
    -2 * x[..5].iter().sum::<i64>() + 3 * x[5..].iter().sum::<i64>()
}
fn positive_det(m: Vec<Vec<Z>>) -> Z {
    positive_test(m).unwrap()
}
fn positive_test(mut m: Vec<Vec<Z>>) -> Option<Z> {
    let mut d = Z::from(1);
    for i in 0..m.len() {
        let row = m[i].clone();
        if row[i] <= Z::from(0) {
            return None;
        }
        for r in m.iter_mut().skip(i + 1) {
            for j in i + 1..row.len() {
                let v = &row[i] * &r[j] - &row[j] * &r[i];
                assert_eq!(&v % &d, Z::from(0));
                r[j] = v / &d;
            }
        }
        d = row[i].clone();
    }
    Some(d)
}
fn verify_positive(x: RealOrder) {
    let gram = |y| {
        positive_det(
            (0..10)
                .map(|i| {
                    (0..10)
                        .map(|j| {
                            Z::from(real_trace(real_mul(
                                y,
                                real_mul(real_unit(i), real_unit(j)),
                            )))
                        })
                        .collect()
                })
                .collect(),
        )
    };
    let one = std::array::from_fn(|i| if i < 5 { -1 } else { 0 });
    assert_eq!(real_mul(one, x), x);
    assert_eq!(gram(x), gram(one) * EXCEPTIONAL.pow(2));
    assert!(real_trace(real_mul(x, x)) <= 40_000);
}
fn real_places() -> [(i64, RealOrder); 10] {
    let pi = [0, 1];
    let z = mul(pi, pi).map(|x| residue_l(x * inverse_l(7)));
    let mut s = [1, 0];
    std::array::from_fn(|_| {
        s = mul(s, z).map(residue_l);
        let mut p = [1, 0];
        let mut row = [0; 10];
        for i in 0..5 {
            p = mul(p, s).map(residue_l);
            row[i] = residue_l(add(p, conj(p))[0]);
            let q = mul(pi, p);
            row[i + 5] = residue_l(add(q, conj(q))[0]);
        }
        (row[5], row)
    })
}
fn vanishes(x: RealOrder, y: RealOrder) -> bool {
    residue_l(x.into_iter().zip(y).map(|(p, q)| p * q).sum()) == 0
}
fn congruence_lattice(mut p: RealOrder, mut q: RealOrder) -> Augment {
    let i = p.iter().position(|&x| x != 0).unwrap();
    p = p.map(|x| residue_l(x * inverse_l(p[i])));
    q = std::array::from_fn(|k| residue_l(q[k] - q[i] * p[k]));
    let j = q.iter().position(|&x| x != 0).unwrap();
    q = q.map(|x| residue_l(x * inverse_l(q[j])));
    p = std::array::from_fn(|k| residue_l(p[k] - p[j] * q[k]));
    std::array::from_fn(|k| {
        let mut v = real_unit(k);
        if k == i || k == j {
            v[k] = EXCEPTIONAL;
        } else {
            v[i] = -p[k];
            v[j] = -q[k];
        }
        v
    })
}
fn real_dot(x: RealEmb, y: RealEmb) -> f64 {
    x.into_iter().zip(y).map(|(p, q)| p * q).sum()
}
fn orthogonal(b: &Augment, emb: &[RealEmb; 10]) -> ([RealEmb; 10], RealEmb) {
    let mut w = [[0.; 10]; 10];
    let mut mu = [[0.; 10]; 10];
    let mut sq = [0.; 10];
    for (i, row) in b.iter().enumerate() {
        let mut v = emb.map(|r| real_dot(row.map(|x| x as f64), r));
        for j in 0..i {
            mu[i][j] = real_dot(v, w[j]) / sq[j];
            v = std::array::from_fn(|k| v[k] - mu[i][j] * w[j][k]);
        }
        w[i] = v;
        sq[i] = real_dot(v, v);
    }
    (mu, sq)
}
fn reduce_real(b: &mut Augment, emb: &[RealEmb; 10]) {
    let mut i = 1;
    while i < 10 {
        for j in (0..i).rev() {
            let q = orthogonal(b, emb).0[i][j].round() as i64;
            b[i] = std::array::from_fn(|k| b[i][k] - q * b[j][k]);
        }
        let (mu, sq) = orthogonal(b, emb);
        if sq[i] >= (0.95 - mu[i][i - 1].powi(2)) * sq[i - 1] {
            i += 1;
        } else {
            b.swap(i, i - 1);
            i = (i - 1).max(1);
        }
    }
}
struct PositiveSearch {
    b: Augment,
    emb: [RealEmb; 10],
    mu: [RealEmb; 10],
    sq: RealEmb,
    tried: usize,
}
impl PositiveSearch {
    fn visit(&mut self, n: usize, mut c: RealOrder, bound: f64) -> Option<RealOrder> {
        if n == 0 {
            self.tried += 1;
            let x: RealOrder = std::array::from_fn(|k| (0..10).map(|i| c[i] * self.b[i][k]).sum());
            let mut prod = 1.;
            for &r in &self.emb {
                let value = real_dot(x.map(|v| v as f64), r);
                if value <= 0. {
                    return None;
                }
                prod *= value;
            }
            return ((prod - EXCEPTIONAL.pow(2) as f64).abs() < 0.1).then_some(x);
        }
        let i = n - 1;
        let center: f64 = (n..10).map(|j| -self.mu[j][i] * c[j] as f64).sum();
        let radius = (bound / self.sq[i]).sqrt();
        let lo = (center - radius).ceil() as i64;
        let hi = (center + radius).floor() as i64;
        let mut vals: Vec<_> = (lo..=hi).collect();
        vals.sort_by_key(|v| v.abs());
        for v in vals {
            if self.tried >= 500_000 {
                break;
            }
            c[i] = v;
            let rem = bound - self.sq[i] * (v as f64 - center).powi(2);
            if rem >= 0. {
                if let Some(hit) = self.visit(i, c, rem) {
                    return Some(hit);
                }
            }
        }
        None
    }
}
#[test]
fn cm19_positive_multiplier() {
    let emb = std::array::from_fn(|j| {
        std::array::from_fn(|i| {
            let angle = std::f64::consts::TAU * ((j + 1) * (1 + i % 5)) as f64 / 11.;
            if i < 5 {
                2. * angle.cos()
            } else {
                -3. * angle.cos() - 19f64.sqrt() * angle.sin()
            }
        })
    });
    for (t, block) in exceptional_blocks() {
        if block.len() != 4 {
            continue;
        }
        let places = real_places();
        let rows: Vec<_> = places.iter().filter(|v| v.0 == t).collect();
        assert_eq!(rows.len(), 2);
        let mut b = congruence_lattice(rows[0].1, rows[1].1);
        reduce_real(&mut b, &emb);
        let (mu, sq) = orthogonal(&b, &emb);
        let mut search = PositiveSearch {
            b,
            emb,
            mu,
            sq,
            tried: 0,
        };
        let hit = search.visit(10, [0; 10], 40000.);
        if let Some(x) = hit {
            verify_positive(x);
            for (tag, r) in places {
                assert_eq!(vanishes(x, r), tag == t);
            }
        }
        println!(
            "{}",
            serde_json::json!({"trace":t,"tried":search.tried,"hit":hit})
        );
    }
}

fn geometric_operator(x: RealOrder) -> TorsionMatrix {
    let s = augment(rotate_eleven());
    let mut m = [[0; 20]; 20];
    for (k, [a, b]) in expand_real(x).into_iter().enumerate() {
        let action = augmentation_power(s, k);
        let scalar = [[a, -7 * b], [b, a - 3 * b]];
        for (i, row) in m.iter_mut().enumerate() {
            for (j, v) in row.iter_mut().enumerate() {
                *v += action[i / 2][j / 2] * scalar[i % 2][j % 2];
            }
        }
    }
    m
}
fn geometric_gram() -> TorsionMatrix {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| (1 + i64::from(i / 2 == j / 2)) * [[2, -3], [-3, 14]][i % 2][j % 2])
    })
}
fn positive_geometric(x: RealOrder) -> TorsionMatrix {
    let m = geometric_operator(x);
    let g = geometric_gram();
    let h: TorsionMatrix =
        std::array::from_fn(|i| std::array::from_fn(|j| (0..20).map(|k| g[i][k] * m[k][j]).sum()));
    assert_eq!(h, std::array::from_fn(|i| std::array::from_fn(|j| h[j][i])));
    let det = |a: TorsionMatrix| positive_det(a.map(|row| row.map(Z::from).to_vec()).to_vec());
    assert_eq!(det(h), det(g) * Z::from(EXCEPTIONAL).pow(4));
    m.map(|row| row.map(residue_l))
}
const REAL_WITNESS: RealOrder = [-15, -15, -13, -13, -19, 0, -1, 0, 2, -2];
fn exceptional_components(m: &TorsionMatrix) -> Vec<(Order, Vec<TorsionVector>)> {
    let (f, s) = frobenius_shift();
    let pi = [0, 1];
    let z = mul(pi, pi).map(|x| residue_l(x * inverse_l(7)));
    let mut power = [1, 0];
    let mut out = Vec::new();
    for _ in 0..10 {
        power = mul(power, z).map(residue_l);
        let [x, y] = mul(pi, power).map(residue_l);
        if residue_l(2 * x - 3 * y) != 10230 {
            continue;
        }
        let b = residue_l(power[1] * inverse_l(y));
        let a = residue_l(power[0] - b * x);
        let diff = std::array::from_fn(|i| {
            std::array::from_fn(|j| residue_l(s[i][j] - a * i64::from(i == j) - b * f[i][j]))
        });
        let v = null_l(diff);
        assert_eq!(v.len(), 2);
        for &p in &v {
            assert_eq!(apply_l(m, p), [0; 20]);
            let q = apply_l(&f, p);
            assert_eq!(
                apply_l(&f, q),
                std::array::from_fn(|i| residue_l(10230 * q[i] - 7 * p[i]))
            );
        }
        out.push(([a, b], v));
    }
    assert_eq!(out.len(), 2);
    assert_ne!(out[0].0, out[1].0);
    out
}
#[test]
fn cm19_positive_quotient() {
    let m = positive_geometric(REAL_WITNESS);
    let kernel = null_l(m);
    assert_eq!(kernel.len(), 4);
    let parts = exceptional_components(&m);
    assert!((0..EXCEPTIONAL).all(|x| residue_l(x * x - 10230 * x + 7) != 0));
    let mut squares = vec![0i64; EXCEPTIONAL as usize];
    for x in 0..EXCEPTIONAL {
        squares[residue_l(x * x) as usize] += 1;
    }
    let count: i64 = (0..EXCEPTIONAL)
        .map(|y| squares[residue_l(4 + (10230i64.pow(2) - 28) * y * y) as usize])
        .sum();
    assert_eq!(count, EXCEPTIONAL + 1);
    assert_eq!(gcd(Z::from(EXCEPTIONAL), Z::from(11 * K_ORDER)), Z::from(1));
    println!(
        "{}",
        serde_json::json!({"shift_coefficients":[parts[0].0,parts[1].0],"dimension":kernel.len(),"norm_one":count,"degree":EXCEPTIONAL.pow(2)})
    );
}

fn fh_order(a: i64) -> i64 {
    let mut x = 1;
    for k in 1..=10 {
        x = x * a % 11;
        if x == 1 {
            return k;
        }
    }
    panic!()
}
fn elliptic_roots(p: i64) -> Vec<i64> {
    (0..p).filter(|x| (x * x + 3 * x + 7) % p == 0).collect()
}
#[test]
fn cm19_degree_parity() {
    let squares: std::collections::BTreeSet<_> = (1..19).map(|i| i * i % 19).collect();
    let s = EXCEPTIONAL % 19;
    assert!(!squares.contains(&s));
    assert_eq!(fh_order(19), 10);
    assert_eq!(EXCEPTIONAL % 11, 10);
    assert_eq!(elliptic_roots(7), [0, 4]);
    assert_eq!(elliptic_roots(11), [1, 7]);
    assert!(elliptic_roots(EXCEPTIONAL).is_empty());
    let mut quotient = std::collections::BTreeSet::new();
    let mut inertia_11 = std::collections::BTreeSet::new();
    let mut inertia_19 = std::collections::BTreeSet::new();
    for e in [-1, 1] {
        for i in 1..=10 {
            let representative = if e == 1 { i } else { 11 - i };
            quotient.insert(representative);
            if e == 1 {
                inertia_11.insert(representative);
            }
            if i == 1 {
                inertia_19.insert(representative);
            }
        }
    }
    assert_eq!(
        (quotient.len(), inertia_11.len(), inertia_19.len()),
        (10, 10, 2)
    );
    let mut checked = 0;
    for p in 2..=997i64 {
        if p != 19 && (2..=p.isqrt()).all(|i| p % i != 0) {
            assert_eq!(!elliptic_roots(p).is_empty(), squares.contains(&(p % 19)));
            checked += 1;
        }
    }
    println!(
        "{}",
        serde_json::json!({"squares":squares,"ell_mod_19":s,"order_19":fh_order(19),"checked":checked,"inertia":[inertia_11.len(),inertia_19.len()]})
    );
}

fn induced_form(m: &TorsionMatrix, x: TorsionVector, y: TorsionVector) -> i64 {
    let q = m.map(|row| {
        let value: i64 = row.into_iter().zip(x).map(|(a, b)| a * b).sum();
        assert_eq!(value % EXCEPTIONAL, 0);
        residue_l(value / EXCEPTIONAL)
    });
    trace_pairing(q, y.map(residue_l))
}
#[test]
fn cm19_explicit_plane() {
    verify_plane_graphs(geometric_operator(REAL_WITNESS));
}
fn verify_plane_graphs(raw: TorsionMatrix) {
    let (f, s) = frobenius_shift();
    let m = raw.map(|r| r.map(residue_l));
    let components = exceptional_components(&m);
    let x = components[0].1[0];
    let y = components[1].1[0];
    let fx = apply_l(&f, x);
    let fy = apply_l(&f, y);
    let pair = |a, b| induced_form(&raw, a, b);
    let basis = [x, fx, y, fy];
    for p in basis {
        assert_eq!(pair(p, p), 0);
        for q in basis {
            let v = pair(p, q);
            assert_eq!(residue_l(v + pair(q, p)), 0);
            assert_eq!(pair(apply_l(&f, p), apply_l(&f, q)), residue_l(7 * v));
            assert_eq!(pair(apply_l(&s, p), apply_l(&s, q)), v);
            for i in 0..20 {
                let mut z = p;
                z[i] += EXCEPTIONAL;
                assert_eq!(pair(z, q), v);
                assert_eq!(pair(q, z), residue_l(-v));
            }
        }
    }
    for p in [x, fx] {
        for q in [y, fy] {
            assert_eq!(pair(p, q), 0);
        }
    }
    let (c, d) = (pair(x, fx), pair(y, fy));
    assert_ne!(c, 0);
    let target = residue_l(-c * inverse_l(d));
    let mut squares = vec![Vec::new(); EXCEPTIONAL as usize];
    for a in 0..EXCEPTIONAL {
        squares[residue_l(a * a) as usize].push(a);
    }
    let mut count = 0;
    let mut first = None;
    for b in 0..EXCEPTIONAL {
        let disc = residue_l(4 * target + (10230i64.pow(2) - 28) * b * b);
        for &r in &squares[disc as usize] {
            let a = residue_l((r - 10230 * b) * inverse_l(2));
            assert_eq!(residue_l(a * a + 10230 * a * b + 7 * b * b), target);
            let v = std::array::from_fn(|i| residue_l(x[i] + a * y[i] + b * fy[i]));
            let w = apply_l(&f, v);
            assert_eq!(apply_l(&m, v), [0; 20]);
            assert_eq!(apply_l(&m, w), [0; 20]);
            assert_eq!(
                apply_l(&f, w),
                std::array::from_fn(|i| residue_l(10230 * w[i] - 7 * v[i]))
            );
            assert!(v
                .iter()
                .enumerate()
                .any(|(i, &z)| (0..i).any(|j| residue_l(z * w[j] - v[j] * w[i]) != 0)));
            assert_eq!(pair(v, w), 0);
            let sv = apply_l(&s, v);
            let obstruction = [pair(sv, v), pair(sv, w)];
            assert_ne!(obstruction, [0, 0]);
            first.get_or_insert((a, b, v, w, obstruction));
            count += 1;
        }
    }
    assert_eq!(count, EXCEPTIONAL + 1);
    println!(
        "{}",
        serde_json::json!({"coefficients":[c,d],"target":target,"count":count,"first":first})
    );
}

fn extension_product([a, b]: Order, [c, d]: Order) -> Order {
    [
        residue_l(a * c - 7 * b * d),
        residue_l(a * d + b * c + 10230 * b * d),
    ]
}
fn extension_norm([a, b]: Order) -> i64 {
    residue_l(a * a + 10230 * a * b + 7 * b * b)
}
fn graph_parameters(target: i64) -> std::collections::BTreeSet<Order> {
    let mut squares = vec![Vec::new(); EXCEPTIONAL as usize];
    for i in 0..EXCEPTIONAL {
        squares[residue_l(i * i) as usize].push(i);
    }
    let mut out = std::collections::BTreeSet::new();
    for b in 0..EXCEPTIONAL {
        let disc = residue_l(4 * target + (10230i64.pow(2) - 28) * b * b);
        for &r in &squares[disc as usize] {
            let w = [residue_l((r - 10230 * b) * inverse_l(2)), b];
            assert_eq!(extension_norm(w), target);
            assert!(out.insert(w));
        }
    }
    out
}
#[test]
fn cm19_rational_classes() {
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let [a, b] = parts[0].0;
    let factor = extension_product([residue_l(a + 10230 * b), residue_l(-b)], parts[1].0);
    assert_eq!(extension_norm(factor), 1);
    let mut remaining = graph_parameters(13946);
    let mut reps = Vec::new();
    while let Some(&w) = remaining.first() {
        reps.push(w);
        let mut t = w;
        for _ in 0..11 {
            assert!(remaining.remove(&t));
            t = extension_product(factor, t);
        }
        assert_eq!(t, w);
    }
    assert_eq!(reps.len() * 11, 19184);
    let orders: Vec<_> = (1..=209i64)
        .filter(|d| 209 % d == 0)
        .map(|n| {
            (
                n,
                (1..=n)
                    .filter(|k| gcd(Z::from(n), Z::from(*k)) == Z::from(1))
                    .count(),
            )
        })
        .collect();
    println!(
        "{}",
        serde_json::json!({"ratio":factor,"orbit_count":reps.len(),"first":reps[0],"odd_orders_totients":orders})
    );
}

fn elliptic_pi_l(v: TorsionVector) -> TorsionVector {
    std::array::from_fn(|i| {
        if i % 2 == 0 {
            residue_l(-7 * v[i + 1])
        } else {
            residue_l(v[i - 1] - 3 * v[i])
        }
    })
}
#[test]
fn cm19_elliptic_planes() {
    let (f, s) = frobenius_shift();
    let m = positive_geometric(REAL_WITNESS);
    let parts = exceptional_components(&m);
    let x = parts[0].1[0];
    let y = parts[1].1[0];
    let fy = apply_l(&f, y);
    let mut histogram = [0usize; 5];
    for [a, b] in graph_parameters(13946) {
        let v = std::array::from_fn(|i| residue_l(x[i] + a * y[i] + b * fy[i]));
        let w = apply_l(&f, v);
        assert_eq!(elliptic_pi_l(apply_l(&s, v)), w);
        let cols = [v, w, elliptic_pi_l(v), elliptic_pi_l(w)];
        let matrix = std::array::from_fn(|i| if i < 4 { cols[i] } else { [0; 20] });
        let rank = 20 - null_l(matrix).len();
        histogram[rank] += 1;
    }
    let t = add(group_annihilator(), [1, 0]);
    assert_eq!(t, [-13629, -19183]);
    let orbit_options: Vec<_> = (1..=10).filter(|n| 11 % n == 0).collect();
    assert_eq!(orbit_options, [1]);
    println!(
        "{}",
        serde_json::json!({"span_ranks":histogram,"frobenius_eleven":t,"possible_orbits":orbit_options})
    );
}

fn binary_remainder(mut x: u64, d: u64) -> u64 {
    while x != 0 && x.ilog2() >= d.ilog2() {
        x ^= d << (x.ilog2() - d.ilog2());
    }
    x
}
fn binary_coprime(mut x: u64, mut y: u64) -> bool {
    while y != 0 {
        (x, y) = (y, binary_remainder(x, y));
    }
    x == 1
}
fn branch_cycles(n: u32, limit: u32, p: u64, target: u64) -> (usize, usize) {
    if n == 0 {
        return (1, usize::from(p == target));
    }
    let mut result = (0, 0);
    for k in 1..=limit.min(n) {
        let (a, b) = branch_cycles(n - k, k, p ^ (p << k), target);
        result.0 += a;
        result.1 += b;
    }
    result
}
#[test]
fn cm19_branch_cycles() {
    let p = trace_kernel_polynomial()
        .into_iter()
        .fold(0u64, |v, x| (v << 1) | (x & 1) as u64);
    assert_eq!(p ^ (p << 1) ^ (p << 2), 1 | (1 << 11) | (1 << 22));
    assert_eq!(binary_remainder((1 << 33) | 1, p), 0);
    for k in 1..33 {
        assert!(binary_coprime(p, (1 << k) | 1));
    }
    let counts = branch_cycles(22, 22, 1, p ^ (p << 2));
    assert_eq!(counts, (1002, 0));

    println!(
        "{}",
        serde_json::json!({"binary":format!("{p:b}"),"order":33,"partitions":counts.0,"matches":counts.1})
    );
}

fn ternary_signatures(n: i64, limit: i64, left: i64, hits: &mut usize) {
    if left == 0 {
        *hits += 1;
        return;
    }
    if left < 2 * n / 3 {
        return;
    }
    let mut e = 3;
    while e <= limit {
        ternary_signatures(n, e, left - (n - n / e), hits);
        e *= 3;
    }
}
#[test]
fn cm19_curve_symmetries() {
    let mut primes = Vec::new();
    let mut powers = Vec::new();
    for p in 2..=756i64 {
        if (2..=p.isqrt()).any(|d| p % d == 0) || p == 11 {
            continue;
        }
        if p == 7 {
            assert_eq!(fh_order(7), 10);
            continue;
        }
        let mut possible = false;
        for g in 0..=10 {
            let rem = 18 - p * (2 * g - 2);
            if rem >= 0 && rem % (p - 1) == 0 {
                possible = true;
            }
        }
        if !possible {
            continue;
        }
        primes.push(p);
        let mut n = p;
        while n <= 756 {
            if n % 11 == 1 {
                powers.push(n);
            }
            n *= p;
        }
    }
    assert_eq!(powers, [243]);
    let mut hits = 0;
    for g in 0..=10 {
        ternary_signatures(243, 243, 18 - 243 * (2 * g - 2), &mut hits);
    }
    assert_eq!(hits, 0);
    println!(
        "{}",
        serde_json::json!({"tame_primes":primes,"sylow":powers,"signatures":hits,"wild_max":9*7/5})
    );
}

#[test]
fn cm19_automorphism_dimensions() {
    let degrees: Vec<_> = (1..=10).filter(|n| 11 % n == 0).collect();
    assert_eq!(degrees, [1]);
    let mut possible = Vec::new();
    for d in 1..=10 {
        if (1usize << d) % 11 == 1 {
            possible.push((d, 1usize << d));
        }
    }
    assert_eq!(possible, [(10, 1024)]);
    let mut remaining: std::collections::BTreeSet<u64> = (1..1024).collect();
    let mut orbits = Vec::new();
    while let Some(&v) = remaining.first() {
        let mut t = v;
        let mut orbit = Vec::new();
        while remaining.remove(&t) {
            orbit.push(t);
            t = binary_remainder(t << 1, 2047);
        }
        assert_eq!(t, v);
        assert_eq!(orbit.len(), 11);
        orbits.push(orbit);
    }
    let dimension = augment(rotate_eleven()).len();
    assert!(possible[0].1 > dimension * dimension);
    println!(
        "{}",
        serde_json::json!({"character_orbit_sizes":degrees,"two_ranks":possible,"nonzero_orbits":orbits.len(),"endomorphism_bound":dimension*dimension})
    );
}

const TRACE_SIZE: i64 = 11 * K_ORDER;
fn trace_power(mut x: i64, mut n: i64, m: i64) -> i64 {
    let mut y = 1;
    x = x.rem_euclid(m);
    while n > 0 {
        if n % 2 == 1 {
            y = y * x % m;
        }
        x = x * x % m;
        n /= 2;
    }
    y
}
fn dual_reduction() -> (Order, i64) {
    let mut value = [0, 0];
    for (i, v) in expand_real(REAL_WITNESS).into_iter().enumerate() {
        let p = (0..(11 - i) % 11).fold([1, 0], |z, _| mul(z, [0, 1]));
        value = add(value, mul(p, v));
    }
    let b = full_action(ONE.map(|x| mul(value, x)))[0] % TRACE_SIZE;
    let matrix = geometric_operator(REAL_WITNESS);
    let l = FULL_FROBENIUS % TRACE_SIZE;
    assert_eq!(trace_power(l, 11, TRACE_SIZE), 1);
    let tuple: [i64; 11] = std::array::from_fn(|i| trace_power(l, i as i64, TRACE_SIZE));
    assert_eq!(tuple.iter().sum::<i64>() % TRACE_SIZE, 0);
    for i in 0..10 {
        let row = &matrix[2 * i];
        let low = &matrix[2 * i + 1];
        let sum: i64 = (0..10)
            .map(|j| {
                let coeff = (row[2 * j] + low[2 * j] * l).rem_euclid(TRACE_SIZE);
                coeff * tuple[j] % TRACE_SIZE
            })
            .sum();
        assert_eq!(sum % TRACE_SIZE, b * tuple[i] % TRACE_SIZE);
    }
    (value, b)
}
fn dual_period(b: i64) -> (i64, i64) {
    let mut period = 1;
    for p in [11, 23, 710491] {
        let mut y = b % p;
        let mut k = 1;
        while y != 1 && k < p {
            y = y * b % p;
            k += 1;
        }
        assert_eq!(y, 1);
        period = period * k / i64::try_from(gcd(Z::from(period), Z::from(k))).unwrap();
    }
    assert_eq!(trace_power(b, period, TRACE_SIZE), 1);
    for v in (2..=period.isqrt()).filter(|v| period % v == 0) {
        assert_ne!(trace_power(b, period / v, TRACE_SIZE), 1);
        assert_ne!(trace_power(b, v, TRACE_SIZE), 1);
    }
    let inv = trace_power(b, period - 1, TRACE_SIZE);
    assert_eq!(b * inv % TRACE_SIZE, 1);
    (period, inv)
}
#[test]
fn cm19_dual_descent() {
    let (entry, b) = dual_reduction();
    let (period, inv) = dual_period(b);
    let factors = [11, 23, 710491].map(|p| (p, b % p, inv % p));
    println!(
        "{}",
        serde_json::json!({"entry":entry,"action":b,"period":period,"inverse":inv,"factors":factors})
    );
}

fn small_representative(s: i64) -> Order {
    let t = frobenius_value([1; 11]);
    let start = [
        if s > TRACE_SIZE / 2 {
            s - TRACE_SIZE
        } else {
            s
        },
        0,
    ];
    let q = mul(start, conj(t)).map(|x| -x / norm(t));
    let reduced = add(start, mul(q, t));
    nearest_entry(reduced, t)
}
fn source_scalar(x: Order) -> i64 {
    full_action(ONE.map(|v| mul(v, x)))[0] % TRACE_SIZE
}
#[test]
fn cm19_source_minima() {
    let (literal, b) = dual_reduction();
    let inv = dual_period(b).1;
    let trace = frobenius_value([1; 11]);
    let [forward,back]=[b,inv].map(|s|{
        let x=small_representative(s);
        assert_eq!(source_scalar(x),s);
        let h=norm(x);
        let mut hits=Vec::new();
        let width=(4*h/19).isqrt();
        for y in -width..=width{
            let span=(4*h-19*y*y).isqrt();
            let residue=(s-FULL_FROBENIUS*y).rem_euclid(TRACE_SIZE);
            assert!(span+3*width<TRACE_SIZE);
            for a in [residue,residue-TRACE_SIZE]{
                if (2*a-3*y).abs()<=span{hits.push([a,y]);}
            }
        }
        assert!(hits.contains(&x));
        assert!(hits.iter().all(|&v|norm(v)==h));
        let integer=if s>TRACE_SIZE/2{s-TRACE_SIZE}else{s};
        println!("{}",serde_json::json!({"scalar":s,"center":integer,"norm":h,"hits":hits,"full":full_action(ONE.map(|v|mul(v,x)))[0]}));
        x
    });
    let product = mul(forward, back);
    assert_eq!(source_scalar(product), 1);
    let division = exact_order_division(add(product, [-1, 0]), trace).unwrap();
    println!(
        "{}",
        serde_json::json!({"product":product,"quotient":division,"literal_full":full_action(ONE.map(|x|mul(x,literal)))[0],"product_full":full_action(ONE.map(|x|mul(x,product)))[0]})
    );
}

#[test]
fn cm19_dual_source_cost() {
    let (entry, b) = dual_reduction();
    let inv = dual_period(b).1;
    let options = [
        [[b, 0], [inv - TRACE_SIZE, 0]],
        [entry, small_representative(inv)],
        [small_representative(b), small_representative(inv)],
    ];
    for [x, y] in options {
        assert_eq!(source_scalar(x), b);
        assert_eq!(source_scalar(y), inv);
    }
    super::eleven::quotient_source_cost(&options);
}

type Cyclo = [Order; 11];
fn cyclo_product(a: Cyclo, b: Cyclo) -> Cyclo {
    let mut v = [[0, 0]; 11];
    for (i, p) in a.iter().enumerate() {
        for (j, q) in b.iter().enumerate() {
            v[(i + j) % 11] = add(v[(i + j) % 11], mul(*p, *q));
        }
    }
    let minus = v[10].map(|z| -z);
    v.map(|x| add(x, minus))
}
fn cyclo_bar(a: Cyclo) -> Cyclo {
    std::array::from_fn(|i| conj(a[(11 - i) % 11]))
}
fn cyclo_evaluate(a: Cyclo) -> i64 {
    let s = trace_power(FULL_FROBENIUS, 10, TRACE_SIZE);
    a.into_iter()
        .enumerate()
        .map(|(i, v)| source_scalar(v) * trace_power(s, i as i64, TRACE_SIZE) % TRACE_SIZE)
        .sum::<i64>()
        % TRACE_SIZE
}
fn short_unit(n: i64, step: i64) -> Cyclo {
    let mut z = [[0, 0]; 11];
    for j in -(n / 2)..=n / 2 {
        z[(j * step).rem_euclid(11) as usize][0] += 1;
    }
    z
}
fn correcting_units() -> (Cyclo, Cyclo) {
    let one = short_unit(1, 1);
    let mut gauss = [[0, 0]; 11];
    for (i, slot) in gauss.iter_mut().enumerate().skip(1) {
        *slot = [
            if (1..11).any(|j| j * j % 11 == i) {
                1
            } else {
                -1
            },
            0,
        ];
    }
    assert_eq!(cyclo_product(gauss, gauss), one.map(|v| mul(v, [-11, 0])));
    let mut u = gauss.map(|v| mul(v, [46, 0]));
    u[0] = [105, 70];
    let mut v = u;
    v[0] = [-105, -70];
    let v = v.map(|x| x.map(|w| -w));
    assert_eq!(cyclo_product(u, v), one);
    assert_eq!(cyclo_bar(u), u.map(|x| x.map(|w| -w)));
    let a = cyclo_product(u, short_unit(5, 1));
    let b = cyclo_product(v, short_unit(9, 5));
    assert_eq!(cyclo_product(a, b), one);
    (a, b)
}
#[test]
fn cm19_fix_rational() {
    let (a, b) = correcting_units();
    let scalar = cyclo_evaluate(a);
    assert_eq!(scalar * cyclo_evaluate(b) % TRACE_SIZE, 1);
    let n = cyclo_product(a, cyclo_bar(a));
    let value = cyclo_evaluate(n);
    assert_eq!(value, scalar * cyclo_evaluate(cyclo_bar(a)) % TRACE_SIZE);
    let shifted = value * dual_reduction().1 % TRACE_SIZE;
    let (period, inv) = dual_period(shifted);
    assert_eq!(shifted % 11, 1);
    assert!((1..11).all(|j| 7 * j * j % 11 != 1));
    let lift = small_representative(shifted);
    assert_eq!(source_scalar(lift), shifted);
    println!(
        "{}",
        serde_json::json!({"unit":scalar,"norm":value,"adjusted":shifted,"period":period,"inverse":inv,"lift":lift})
    );
}

fn real_coordinates(x: Cyclo) -> RealOrder {
    let normalized = cyclo_product(x, short_unit(1, 1));
    let v = normalized.map(|z| add(z, normalized[0].map(|w| -w)));
    let r = std::array::from_fn(|i| v[i % 5 + 1][i / 5]);
    assert_eq!(expand_real(r), v);
    r
}
fn real_form(x: RealOrder) -> Vec<Vec<Z>> {
    (0..10)
        .map(|i| {
            (0..10)
                .map(|j| {
                    Z::from(real_trace(real_mul(
                        x,
                        real_mul(real_unit(i), real_unit(j)),
                    )))
                })
                .collect()
        })
        .collect()
}
fn principal_trial(mask: usize) -> (RealOrder, RealOrder) {
    let (a, b) = correcting_units();
    let mut u = cyclo_product(a, short_unit(9, 5));
    let mut v = cyclo_product(b, short_unit(5, 1));
    for (i, n) in [3, 5, 7, 9].into_iter().enumerate() {
        if mask & (1 << i) != 0 {
            let k = (1..22).step_by(2).find(|x| n * x % 11 == 1).unwrap();
            u = cyclo_product(u, short_unit(n, 1));
            v = cyclo_product(v, short_unit(k, n));
        }
    }
    assert_eq!(cyclo_product(u, v), short_unit(1, 1));
    let mut delta = [[0, 0]; 11];
    delta[1] = [1, 0];
    delta[10] = [-1, 0];
    let mut inverse = [[0, 0]; 11];
    for k in 0..11i64 {
        inverse[(-2 * k - 1).rem_euclid(11) as usize] = [-k, 0];
    }
    let sign = if mask < 16 { 1 } else { -1 };
    let m = real_coordinates(cyclo_product(u, delta)).map(|x| x * sign);
    let back = real_coordinates(cyclo_product(v, inverse)).map(|x| x * sign);
    assert_eq!(
        real_mul(m, back),
        std::array::from_fn(|i| if i < 5 { -11 } else { 0 })
    );
    (m, back)
}
fn integral_polarization(back: RealOrder) -> TorsionMatrix {
    let op = geometric_operator(back);
    let mut p = [[0; 20]; 20];
    for (i, row) in p.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            let v = op[i][j] + (0..10).map(|k| op[2 * k + i % 2][j]).sum::<i64>();
            assert_eq!(v % 11, 0);
            *x = v / 11;
        }
    }
    let weighted: TorsionMatrix = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if i % 2 == 0 {
                2 * p[i][j] - 3 * p[i + 1][j]
            } else {
                14 * p[i][j] - 3 * p[i - 1][j]
            }
        })
    });
    assert_eq!(
        weighted,
        std::array::from_fn(|i| std::array::from_fn(|j| weighted[j][i]))
    );
    let det = positive_det(weighted.map(|row| row.map(Z::from).to_vec()).to_vec());
    assert_eq!(det, Z::from(19).pow(10));
    p
}
#[test]
fn cm19_principal_trace_kernel() {
    let one = std::array::from_fn(|i| if i < 5 { -1 } else { 0 });
    let expected = positive_det(real_form(one)) * 11;
    let mut hits = Vec::new();
    for mask in 0..32 {
        let (x, y) = principal_trial(mask);
        let form = real_form(x);
        assert_eq!(lattice_volume(form.clone()), expected);
        if positive_test(form).is_some() {
            let p = integral_polarization(y);
            let op = geometric_operator(x);
            for (i, row) in p.iter().enumerate() {
                for (j, _) in op[0].iter().enumerate() {
                    let value: i64 = (0..20).map(|k| row[k] * op[k][j]).sum();
                    assert_eq!(value, i64::from(i % 2 == j % 2) + i64::from(i == j));
                }
            }
            hits.push((mask, x, y));
        }
    }
    println!("{}", serde_json::json!({"hits":hits}));
}

#[test]
fn cm19_direct_planes() {
    let (z, q) = principal_trial(23);
    assert!(positive_test(real_form(z)).is_some());
    integral_polarization(q);
    let raw = geometric_operator(real_mul(q, REAL_WITNESS));
    assert_eq!(null_l(raw.map(|r| r.map(residue_l))).len(), 4);
    verify_plane_graphs(raw);
    let roots: Vec<_> = elliptic_roots(11);
    assert_eq!(roots, [1, 7]);
    let mut possible = Vec::new();
    for root in roots {
        for sign in [-1i64, 1] {
            let value = (sign * (root - 1)).rem_euclid(11);
            if value != 0 {
                possible.push(value);
            }
        }
    }
    assert!(possible.iter().all(|&x| x != 1));
    for x in 1..11 {
        assert_eq!(trace_power(x, 10, 11), 1);
    }
    let (_, action) = dual_reduction();
    assert_eq!(action, 67_722_959);
    assert_eq!(gcd(Z::from(action), Z::from(TRACE_SIZE)), Z::from(1));
    println!(
        "{}",
        serde_json::json!({"other_prime_residues":possible,"degree":EXCEPTIONAL.pow(2),"action":action})
    );
}

#[test]
fn cm19_prime_class_order() {
    let g = [-4, -1];
    assert_eq!(mul(g, conj(g)), [11, 0]);
    let u = [105, 70];
    assert_eq!(add(mul(u, u), [11 * 46 * 46, 0]), [1, 0]);
    assert!(norm(u) < 153 * 153 && 11 * 46 * 46 < 153 * 153);
    assert!(306_i64.pow(2) * 11 < 33_i64.pow(4));
    let mut av = Vec::new();
    let mut bv = Vec::new();
    direct_disk(66 * 66, |x| av.push(x));
    direct_disk(20 * 20, |x| bv.push(x));
    assert_eq!(
        av.len(),
        norm_buckets(4356).iter().map(Vec::len).sum::<usize>()
    );
    assert_eq!(
        bv.len(),
        norm_buckets(400).iter().map(Vec::len).sum::<usize>()
    );
    for (gen, root) in [(g, 1), (conj(g), 7)] {
        let residue = (gen[0] + root * gen[1]).rem_euclid(11);
        let allowed: Vec<_> = (1..=10)
            .filter(|&k| matches!(trace_power(residue, k, 11), 1 | 10))
            .collect();
        assert_eq!(allowed, [5, 10]);
        let mut hits = Vec::new();
        let mut checked = 0;
        for &a in &av {
            for &b in &bv {
                if (a[0] - b[0]) % 2 != 0 || (a[1] - b[1]) % 2 != 0 {
                    continue;
                }
                checked += 1;
                let z = add(mul(a, a), mul([11, 0], mul(b, b)));
                for sign in [-1, 1] {
                    if z == mul([sign * 4, 0], gen) {
                        assert_eq!(norm(z), 176);
                        hits.push((a, b, sign));
                    }
                }
            }
        }
        let t = [5, 2];
        let (a, b) = (mul(g, conj(t)), t);
        let (a, b) = if root == 1 {
            (a, b)
        } else {
            (conj(a), conj(b))
        };
        assert!(hits.contains(&(a.map(|z| 2 * z), b.map(|z| 2 * z), -1)));
        assert_eq!(norm(a) + 11 * norm(b), 506);
        assert_eq!(
            add(mul(b, conj(a)), mul(a, conj(b)).map(|z| -z)),
            [105, 70].map(|z| if root == 1 { -z } else { z })
        );
        println!(
            "{}",
            serde_json::json!({"generator":gen,"residue":residue,"allowed":allowed,"disks":[av.len(),bv.len()],"pairs":checked,"hits":hits,"period":if hits.is_empty(){10}else{5}})
        );
    }
}

fn period_map() -> Cyclo {
    let one = short_unit(1, 1);
    let (a, _) = correcting_units();
    let u = cyclo_product(a, short_unit(9, 5));
    let mut gauss = std::array::from_fn(|i| {
        [
            if i == 0 {
                0
            } else if (1..11).any(|j| j * j % 11 == i) {
                1
            } else {
                -1
            },
            0,
        ]
    });
    let t = [5, 2];
    let mut theta = gauss.map(|v| mul(t, v));
    theta[0] = mul([-4, -1], conj(t));
    gauss = cyclo_product(one, gauss);
    assert_eq!(
        cyclo_product(theta, cyclo_bar(theta)),
        cyclo_product(u, gauss).map(|v| v.map(|x| -x))
    );
    let e = [3, 5, 7, 9]
        .into_iter()
        .fold(u, |x, k| cyclo_product(x, short_unit(k, 1)));
    let z = cyclo_product(theta, cyclo_product(e, e));
    let (delta, _) = principal_trial(23);
    let fifth = (0..5).fold(one, |x, _| cyclo_product(x, expand_real(delta)));
    assert_eq!(cyclo_product(z, cyclo_bar(z)), fifth);
    z
}
#[test]
fn cm19_principal_period() {
    let z = period_map();
    let scalar = cyclo_evaluate(z).rem_euclid(TRACE_SIZE);
    assert_eq!(gcd(Z::from(scalar), Z::from(TRACE_SIZE)), Z::from(1));
    assert_eq!(cyclo_evaluate(cyclo_bar(z)).rem_euclid(11), 0);
    let (delta, q) = principal_trial(23);
    let op = geometric_operator(delta);
    let mut raw = geometric_operator(real_mul(q, REAL_WITNESS));
    let modulus = EXCEPTIONAL.pow(2);
    for j in 0..=5 {
        println!(
            "{}",
            serde_json::json!({"step":j,"degree":11_i64.pow(j),"closure":scalar})
        );
        assert_eq!(null_l(raw.map(|r| r.map(residue_l))).len(), 4);
        verify_plane_graphs(raw);
        raw = std::array::from_fn(|i| {
            std::array::from_fn(|k| {
                (0..20)
                    .map(|h| raw[i][h] * op[h][k])
                    .sum::<i64>()
                    .rem_euclid(modulus)
            })
        });
        if j == 0 {
            assert_eq!(
                raw,
                geometric_operator(REAL_WITNESS).map(|r| r.map(|v| (11 * v).rem_euclid(modulus)))
            );
        }
    }
}

fn graph_ratio(x: Cyclo, parts: &[(Order, Vec<TorsionVector>)]) -> Order {
    let at = |s: Order| {
        let pi = extension_product([0, 1], [residue_l(s[0] + 10230 * s[1]), residue_l(-s[1])]);
        assert_eq!(extension_norm(s), 1);
        assert_eq!(extension_norm(pi), 7);
        x.into_iter().rev().fold([0, 0], |v, [a, b]| {
            add(extension_product(v, s), add([a, 0], pi.map(|z| z * b))).map(residue_l)
        })
    };
    let [a, b] = at(parts[0].0);
    let inv = inverse_l(extension_norm([a, b]));
    let inverse = [residue_l((a + 10230 * b) * inv), residue_l(-b * inv)];
    assert_eq!(extension_product(inverse, [a, b]), [1, 0]);
    extension_product(at(parts[1].0), inverse)
}
const FAMILY_NORMS: [i64; 6] = [4745, 13946, 11165, 1160, 18307, 13362];
fn transport_unit() -> (usize, Cyclo) {
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let ratio = |x| graph_ratio(x, &parts);
    let step = residue_l(13946 * inverse_l(4745));
    assert_ne!(step, 1);
    for w in FAMILY_NORMS.windows(2) {
        assert_eq!(residue_l(w[0] * step), w[1]);
    }
    assert_eq!(
        ratio(expand_real(principal_trial(23).0)),
        [inverse_l(step), 0]
    );
    assert_eq!(residue_l(extension_norm(ratio(period_map())) * 13362), 4745);
    let (a, _) = correcting_units();
    let units = [
        short_unit(3, 1),
        short_unit(5, 1),
        short_unit(7, 1),
        short_unit(9, 1),
        cyclo_product(a, short_unit(9, 5)),
    ];
    let generators = units.map(|x| {
        let [a, b] = ratio(x);
        assert_eq!(b, 0);
        a
    });
    let mut paths = std::collections::BTreeMap::from([(1i64, Vec::<usize>::new())]);
    let mut queue = std::collections::VecDeque::from([1]);
    while let Some(v) = queue.pop_front() {
        let p = paths[&v].clone();
        for (i, &g) in generators.iter().enumerate() {
            let next = residue_l(v * g);
            paths.entry(next).or_insert_with(|| {
                queue.push_back(next);
                let mut q = p.clone();
                q.push(i);
                q
            });
        }
    }
    for j in 1..=2 {
        let target = trace_power(step, j, EXCEPTIONAL);
        let roots: Vec<_> = (1..EXCEPTIONAL)
            .filter(|v| residue_l(v * v) == target)
            .collect();
        let options: Vec<_> = roots.iter().filter_map(|v| paths.get(v)).collect();
        println!(
            "{}",
            serde_json::json!({"steps":j,"generators":generators,"size":paths.len(),"roots":roots,"paths":options,"wrap":ratio(period_map())})
        );
        if let Some(p) = options.iter().min_by_key(|p| p.len()) {
            let unit = p
                .iter()
                .fold(short_unit(1, 1), |x, &i| cyclo_product(x, units[i]));
            assert_eq!(extension_norm(ratio(unit)), target);
            return (j as usize, unit);
        }
        assert!(roots.is_empty());
    }
    unreachable!()
}
#[test]
fn cm19_graph_transport() {
    let (j, unit) = transport_unit();
    let scalar = cyclo_evaluate(unit).rem_euclid(TRACE_SIZE);
    assert_eq!(gcd(Z::from(scalar), Z::from(TRACE_SIZE)), Z::from(1));
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let r = graph_ratio(unit, &parts);
    let wrap = graph_ratio(period_map(), &parts);
    for k in 0..5 {
        let factor = if k + j >= 5 {
            extension_product(r, wrap)
        } else {
            r
        };
        let mut next = graph_parameters(FAMILY_NORMS[(k + j) % 5]);
        for w in graph_parameters(FAMILY_NORMS[k]) {
            assert!(next.remove(&extension_product(w, factor)));
        }
        assert!(next.is_empty());
    }
    println!(
        "{}",
        serde_json::json!({"step":j,"scalar":scalar,"unit":unit,"factor":r})
    );
}

fn orbit_power(x: Order, mut k: i64) -> Order {
    let mut b = x;
    let mut r = [1, 0];
    while k > 0 {
        if k % 2 == 1 {
            r = extension_product(r, b);
        }
        b = extension_product(b, b);
        k /= 2;
    }
    r
}
#[test]
fn cm19_transport_cycles() {
    let (j, unit) = transport_unit();
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let step = graph_ratio(unit, &parts);
    let wrap = graph_ratio(period_map(), &parts);
    let mut shift = [[0, 0]; 11];
    shift[1] = [1, 0];
    let rho = graph_ratio(shift, &parts);
    let r = extension_product(orbit_power(step, 5), orbit_power(wrap, j as i64));
    assert_eq!(extension_norm(r), 1);
    let mut rem = graph_parameters(4745);
    let mut counts = std::collections::BTreeMap::new();
    while let Some(&w) = rem.first() {
        let mut v = w;
        let mut n = 0;
        loop {
            assert!(rem.remove(&v));
            n += 1;
            v = extension_product(v, r);
            if v == w {
                break;
            }
        }
        *counts.entry(n).or_insert(0) += 1;
    }
    let order = (1..=19184).find(|&k| orbit_power(r, k) == [1, 0]).unwrap();
    assert_eq!(counts.len(), 1);
    assert_eq!(counts[&order] * order, 19184);
    let (classes, offset) = (1..=order)
        .find_map(|k| {
            (0..11)
                .find(|&i| orbit_power(r, k) == orbit_power(rho, i))
                .map(|i| (k, i))
        })
        .unwrap();

    let m = TRACE_SIZE;
    let val = |x| cyclo_evaluate(x).rem_euclid(m);
    let b = trace_power(val(unit), 5, m) * trace_power(val(period_map()), j as i64, m) % m;
    let exact = trace_power(b, order, m);
    let corrected = trace_power(b, classes, m) * trace_power(val(shift), 11 - offset, m) % m;
    assert_eq!(trace_power(corrected, order / classes, m), exact);
    assert_eq!(order % classes, 0);
    assert_eq!(1744 % classes, 0);
    let (p, _) = dual_period(b);
    let (q, _) = dual_period(exact);
    let (h, _) = dual_period(corrected);
    println!(
        "{}",
        serde_json::json!({"return_ratio":r,"cycles":counts,"graph_steps":5*order,"class_steps":5*classes,"shift":offset,"five_action":b,"five_period":p,"exact_action":exact,"exact_period":q,"corrected":corrected,"corrected_period":h,"joint_steps":5*order*q,"joint_corrected":5*classes*h})
    );
}

#[test]
fn cm19_underlying_classes() {
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let mut s = [[0, 0]; 11];
    s[1] = [1, 0];
    let rho = graph_ratio(s, &parts);
    let flip = [EXCEPTIONAL - 1, 0];
    let mut first = None;
    let mut total = 0;
    let (f, _) = frobenius_shift();
    let x = parts[0].1[0];
    let y = parts[1].1[0];
    let fy = apply_l(&f, y);
    for &target in &FAMILY_NORMS[..5] {
        let mut remaining = graph_parameters(target);
        for &[a, b] in &remaining {
            let w = [a, b];
            let v = std::array::from_fn(|i| residue_l(x[i] + a * y[i] + b * fy[i]));
            let fv = apply_l(&f, v);
            let cols = [v, fv, elliptic_pi_l(v), elliptic_pi_l(fv)];
            let matrix = std::array::from_fn(|i| if i < 4 { cols[i] } else { [0; 20] });
            assert_eq!(null_l(matrix).len(), 16);
            let base = *first.get_or_insert(w);
            let inv = inverse_l(target);
            let r = extension_product(
                base,
                [residue_l((a + 10230 * b) * inv), residue_l(-b * inv)],
            );
            assert_eq!(extension_product(w, r), base);
            assert_ne!(extension_norm(r), 0);
        }
        let mut count = 0;
        while let Some(&w) = remaining.first() {
            let mut t = w;
            for _ in 0..11 {
                assert!(remaining.remove(&t));
                assert!(remaining.remove(&extension_product(t, flip)));
                t = extension_product(t, rho);
            }
            assert_eq!(t, w);
            count += 1;
        }
        assert_eq!(count, 872);
        total += count;
    }
    assert_eq!(total, 4360);
    println!(
        "{}",
        serde_json::json!({"rational":total,"geometric_base":first,"rank_four":95920})
    );
}

const TRANSPORT_MODULI: [i64; 4] = [EXCEPTIONAL, 11, 23, 710491];
type Transport = [i64; 4];
fn transport_power(x: Transport, k: i64) -> Transport {
    std::array::from_fn(|i| trace_power(x[i], k, TRANSPORT_MODULI[i]))
}
fn transport_product(x: Transport, y: Transport) -> Transport {
    std::array::from_fn(|i| x[i] * y[i] % TRANSPORT_MODULI[i])
}
#[test]
fn cm19_joint_transport_image() {
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let (a, _) = correcting_units();
    let minus = short_unit(1, 1).map(|x| x.map(|v| -v));
    let units = [
        short_unit(3, 1),
        short_unit(5, 1),
        short_unit(7, 1),
        short_unit(9, 1),
        cyclo_product(a, short_unit(9, 5)),
        minus,
    ];
    let vectors = units.map(|x| {
        let [r, b] = graph_ratio(x, &parts);
        assert_eq!(b, 0);
        let mut v = TRANSPORT_MODULI.map(|m| cyclo_evaluate(x).rem_euclid(m));
        v[0] = r;
        v
    });
    let mut exponent = 1;
    let mut size = 1;
    for m in TRANSPORT_MODULI {
        exponent =
            exponent * (m - 1) / i64::try_from(gcd(Z::from(exponent), Z::from(m - 1))).unwrap();
        size *= m - 1;
    }
    let mut wrap = TRANSPORT_MODULI.map(|m| trace_power(cyclo_evaluate(period_map()), m - 2, m));
    wrap[0] = 12732;
    let goals = [[12732, 1, 1, 1], wrap];
    println!(
        "{}",
        serde_json::json!({"vectors":vectors,"goals":goals,"order":size,"exponent":exponent})
    );
    let mut witnesses = [[0; 6]; 2];
    let mut hits = [true; 2];
    let mut n = exponent;
    let mut p = 2;
    let mut image = 1;
    while n > 1 {
        if n % p != 0 {
            p += 1;
            continue;
        }
        let mut q = 1;
        while n % p == 0 {
            q *= p;
            n /= p;
        }
        let e = exponent / q;
        let proj = e * (1..q).find(|v| e * v % q == 1).unwrap();
        let gens = vectors.map(|x| transport_power(x, proj));
        let mut paths = std::collections::BTreeMap::from([([1; 4], [0i64; 6])]);
        let mut todo = std::collections::VecDeque::from([[1; 4]]);
        while let Some(x) = todo.pop_front() {
            let path = paths[&x];
            for (i, &v) in gens.iter().enumerate() {
                let y = transport_product(x, v);
                paths.entry(y).or_insert_with(|| {
                    let mut next = path;
                    next[i] += 1;
                    todo.push_back(y);
                    next
                });
            }
        }
        image *= paths.len() as i64;
        let local = goals.map(|x| paths.get(&transport_power(x, proj)).copied());
        println!(
            "{}",
            serde_json::json!({"prime":p,"power":q,"size":paths.len(),"local":local})
        );
        for (i, option) in local.into_iter().enumerate() {
            if let Some(path) = option {
                for (v, t) in witnesses[i].iter_mut().zip(path) {
                    *v = (*v + proj * t) % exponent;
                }
            } else {
                hits[i] = false;
            }
        }
    }
    assert_eq!(size % image, 0);
    for (i, target) in goals.iter().enumerate() {
        let value = vectors
            .into_iter()
            .zip(witnesses[i])
            .fold([1; 4], |v, (x, k)| {
                transport_product(v, transport_power(x, k))
            });
        assert_eq!(value == *target, hits[i]);
    }
    println!(
        "{}",
        serde_json::json!({"index":size/image,"hits":hits,"partial_exponents":witnesses})
    );
}

fn mixed_unit(step: i64) -> (Cyclo, Cyclo) {
    let mut counts = [[0i64; 19]; 10];
    let square = |i: usize| (1..19).any(|j| j * j % 19 == i);
    let roots: Vec<_> = (1..19).filter(|&i| square(i)).collect();
    assert_eq!(roots.len(), 9);
    for mask in 0..512usize {
        let index = roots
            .iter()
            .enumerate()
            .filter(|(j, _)| mask & (1 << j) != 0)
            .map(|(_, x)| x)
            .sum::<usize>()
            % 19;
        let k = mask.count_ones() as usize;
        counts[k][index] += if k.is_multiple_of(2) { 1 } else { -1 };
    }
    let mut value = [[0, 0]; 11];
    for (k, row) in counts.iter().enumerate() {
        for i in 1..19 {
            assert_eq!(row[i], row[if square(i) { 1 } else { 2 }]);
        }
        let power = ((k as i64 - 10) * step).rem_euclid(11) as usize;
        value[power] = [row[0] + row[1] - 2 * row[2], row[1] - row[2]];
    }
    let one = short_unit(1, 1);
    let other = value.map(conj);
    let x = cyclo_product(one, value);

    assert_eq!(cyclo_product(one, cyclo_bar(x)), x.map(|v| v.map(|z| -z)));
    assert_eq!(
        cyclo_product(x, other),
        cyclo_product(one, short_unit(19, step))
    );
    let inverse = cyclo_product(other, short_unit(7, 19 * step));
    assert_eq!(cyclo_product(x, inverse), one);
    (x, inverse)
}
fn correction_basis() -> [(Cyclo, Cyclo); 9] {
    let (a, b) = correcting_units();
    std::array::from_fn(|k| match k {
        0..=3 => {
            let n = 3 + 2 * k as i64;
            let m = (1..22).step_by(2).find(|j| j * n % 11 == 1).unwrap();
            (short_unit(n, 1), short_unit(m, n))
        }
        4 => (
            cyclo_product(a, short_unit(9, 5)),
            cyclo_product(b, short_unit(5, 1)),
        ),
        _ => mixed_unit(k as i64 - 4),
    })
}
fn transport_vector(x: Cyclo, parts: &[(Order, Vec<TorsionVector>)]) -> Transport {
    let [r, b] = graph_ratio(x, parts);
    assert_eq!(b, 0);
    let mut out = TRANSPORT_MODULI.map(|m| cyclo_evaluate(x).rem_euclid(m));
    out[0] = r;
    out
}
#[test]
fn cm19_mixed_units() {
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    for (i, (x, y)) in correction_basis().into_iter().enumerate() {
        assert_eq!(cyclo_product(x, y), short_unit(1, 1));
        let v = transport_vector(x, &parts);
        assert_eq!(transport_product(v, transport_vector(y, &parts)), [1; 4]);
        for j in 1..4 {
            let m = TRANSPORT_MODULI[j];
            let pi = FULL_FROBENIUS.rem_euclid(m);
            let s = trace_power(pi, m - 2, m);
            let z = x
                .into_iter()
                .rev()
                .fold(0, |v, [a, b]| (v * s + a + b * pi).rem_euclid(m));
            assert_eq!(z, v[j]);
        }
        println!(
            "{}",
            serde_json::json!({"index":i,"unit":x,"inverse":y,"image":v})
        );
    }
}

fn correction_box<const N: usize>(
    basis: &[(Transport, Transport)],
    mut f: impl FnMut(Transport, [i64; N]),
) {
    assert_eq!(basis.len(), N);
    let mut word = [-15; N];
    let mut v = [1; 4];
    for &(_, inv) in basis {
        v = transport_product(v, transport_power(inv, 15));
    }
    let reset: [Transport; N] = std::array::from_fn(|i| transport_power(basis[i].1, 30));
    loop {
        f(v, word);
        let mut k = 0;
        while k < N && word[k] == 15 {
            word[k] = -15;
            v = transport_product(v, reset[k]);
            k += 1;
        }
        if k == N {
            break;
        }
        word[k] += 1;
        v = transport_product(v, basis[k].0);
    }
}
fn canonical_transport(mut v: Transport) -> (i64, bool) {
    let flip = v[1] > 5;
    if flip {
        for j in 1..4 {
            v[j] = TRANSPORT_MODULI[j] - v[j];
        }
    }
    let key = v
        .into_iter()
        .zip(TRANSPORT_MODULI)
        .fold(0, |a, (x, m)| a * m + x);
    (key, flip)
}
fn check_word(word: [i64; 9], negative: bool, target: Transport) {
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let basis = correction_basis();
    let mut v = if negative {
        [1, 10, 22, 710490]
    } else {
        [1; 4]
    };
    for ((x, y), k) in basis.into_iter().zip(word) {
        let a = if k < 0 { y } else { x };
        v = transport_product(v, transport_power(transport_vector(a, &parts), k.abs()));
    }
    assert_eq!(v, target);
    for (i, m) in TRANSPORT_MODULI.into_iter().enumerate() {
        let mut value = short_unit(1, 1);
        if negative {
            value[0][0] = -1;
        }
        for ((x, y), k) in basis.into_iter().zip(word) {
            for _ in 0..k.abs() {
                value = cyclo_product(value, if k < 0 { y } else { x })
                    .map(|p| p.map(|t| t.rem_euclid(m)));
            }
        }
        if i == 0 {
            assert_eq!(graph_ratio(value, &parts), [target[i], 0]);
        } else {
            let pi = FULL_FROBENIUS.rem_euclid(m);
            let s = trace_power(pi, m - 2, m);
            let got = value
                .into_iter()
                .rev()
                .fold(0, |a, [b, c]| (a * s + b + c * pi).rem_euclid(m));
            assert_eq!(got, target[i]);
        }
    }
}
#[test]
fn cm19_short_corrections() {
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let basis =
        correction_basis().map(|(x, y)| (transport_vector(x, &parts), transport_vector(y, &parts)));
    let mut table = std::collections::HashMap::with_capacity(31usize.pow(4));
    let mut entries = Vec::new();
    correction_box::<4>(&basis[..4], |v, w| {
        let (key, flip) = canonical_transport(v);
        let prev = table.insert(key, entries.len());
        entries.push((w, flip, prev));
    });
    let rest = basis[4..].iter().map(|&(v, t)| (t, v)).collect::<Vec<_>>();
    let goals = [[12732, 1, 1, 1], [12732, 3, 20, 670227]];
    let mut solutions = [Vec::new(), Vec::new()];
    let mut checked = 0;
    correction_box::<5>(&rest, |v, w| {
        checked += 1;
        for (i, target) in goals.iter().enumerate() {
            let (key, flip) = canonical_transport(transport_product(v, *target));
            let mut entry = table.get(&key).copied();
            while let Some(index) = entry {
                let (left, sign, prev) = entries[index];
                let mut word = [0; 9];
                word[..4].copy_from_slice(&left);
                word[4..].copy_from_slice(&w);
                let negative = sign != flip;
                check_word(word, negative, *target);
                solutions[i].push((
                    word.map(i64::abs).into_iter().max().unwrap(),
                    word.map(i64::abs).iter().sum::<i64>(),
                    word,
                    negative,
                ));
                entry = prev;
            }
        }
    });
    assert_eq!(checked, 31_i64.pow(5));
    assert_eq!(entries.len(), 31usize.pow(4));
    for s in &mut solutions {
        s.sort();
    }
    println!(
        "{}",
        serde_json::json!({"left":entries.len(),"keys":table.len(),"right":checked,"solutions":solutions})
    );
}

fn shared_coordinate() -> (Cyclo, Order, i64) {
    let t = [5, 2];
    let mut theta = std::array::from_fn(|i| {
        if (1..11).any(|j| j * j % 11 == i) {
            t
        } else {
            t.map(|z| -z)
        }
    });
    theta[0] = mul([-4, -1], conj(t));
    let x = cyclo_product(theta, expand_real(REAL_WITNESS));
    let mut value = [0, 0];
    for (i, v) in x.into_iter().enumerate() {
        let p = (0..(11 - i) % 11).fold([1, 0], |z, _| mul(z, [0, 1]));
        value = add(value, mul(p, v));
    }
    let b = source_scalar(value);
    assert_eq!(b, cyclo_evaluate(x).rem_euclid(TRACE_SIZE));
    assert_eq!(
        b,
        cyclo_evaluate(theta).rem_euclid(TRACE_SIZE) * dual_reduction().1 % TRACE_SIZE
    );
    assert_eq!(gcd(Z::from(b), Z::from(TRACE_SIZE)), Z::from(1));
    (x, value, b)
}
#[test]
fn cm19_shared_coordinate() {
    let (x, literal, b) = shared_coordinate();
    let s = augment(rotate_eleven());
    let mut m = [[0; 20]; 20];
    for (k, [a, c]) in x.into_iter().enumerate() {
        let power = augmentation_power(s, k);
        let v = [[a, -7 * c], [c, a - 3 * c]];
        for (i, row) in m.iter_mut().enumerate() {
            for (j, r) in row.iter_mut().enumerate() {
                *r += v[i % 2][j % 2] * power[i / 2][j / 2];
            }
        }
    }
    let degree = lattice_volume(m.map(|r| r.map(Z::from).to_vec()).to_vec());
    assert_eq!(degree, Z::from(11).pow(5) * Z::from(EXCEPTIONAL).pow(4));
    let kernel = null_l(m.map(|r| r.map(residue_l)));
    assert_eq!(kernel.len(), 4);
    for p in kernel {
        assert_eq!(apply_l(&geometric_operator(REAL_WITNESS), p), [0; 20]);
    }
    let orders = [2, 3, 5, 7].map(|p| (1..=10).find(|&k| trace_power(p, k, 11) == 1).unwrap());
    assert_eq!(orders, [10, 5, 5, 10]);
    let (period, inv) = dual_period(b);
    println!(
        "{}",
        serde_json::json!({"degree":degree.to_string(),"orders":orders,"literal":literal,"action":b,"inverse":inv,"period":period,"reduced":[small_representative(b),small_representative(inv)]})
    );
}

#[test]
fn cm19_shared_coordinate_cost() {
    let (_, literal, b) = shared_coordinate();
    let inv = dual_period(b).1;
    let center = |x| {
        [
            if x > TRACE_SIZE / 2 {
                x - TRACE_SIZE
            } else {
                x
            },
            0,
        ]
    };
    let options = [
        [center(b), center(inv)],
        [literal, small_representative(inv)],
        [small_representative(b), small_representative(inv)],
    ];
    for [x, y] in options {
        assert_eq!(source_scalar(x), b);
        assert_eq!(source_scalar(y), inv);
    }
    println!("{}", serde_json::json!({"options":options}));
    super::eleven::quotient_source_cost(&options);
}

type LiftResidues = [i64; 6];
const LIFT_MOD: [i64; 6] = [11, 11, 11, 11, EXCEPTIONAL, EXCEPTIONAL];
fn lift_add(a: LiftResidues, b: LiftResidues) -> LiftResidues {
    std::array::from_fn(|i| (a[i] + b[i]).rem_euclid(LIFT_MOD[i]))
}
fn lift_terms(
    powers: &[LiftResidues],
    index: usize,
    word: &mut [usize],
    sum: LiftResidues,
    visit: &mut impl FnMut(LiftResidues, &[usize]),
) {
    if index == word.len() {
        visit(sum, word);
        return;
    }
    let start = if index == 0 { 0 } else { word[index - 1] };
    for (i, &v) in powers.iter().enumerate().skip(start) {
        word[index] = i;
        lift_terms(powers, index + 1, word, lift_add(sum, v), visit);
    }
}
fn lift_search(powers: &[LiftResidues]) -> Option<(Vec<usize>, Vec<usize>)> {
    lift_range(powers, 0..=4)
}
fn lift_range(
    powers: &[LiftResidues],
    range: std::ops::RangeInclusive<usize>,
) -> Option<(Vec<usize>, Vec<usize>)> {
    for n in range {
        let mut neg = std::collections::HashMap::new();
        lift_terms(powers, 0, &mut vec![0; n], [0; 6], &mut |sum, w| {
            let key = (*w.last().unwrap_or(&0), w.to_vec());
            let value = neg.entry(sum).or_insert_with(|| key.clone());
            if key < *value {
                *value = key;
            }
        });
        let mut best = None;
        let mut matched = 0;
        lift_terms(powers, 0, &mut vec![0; n + 1], [0; 6], &mut |sum, w| {
            if let Some((d, z)) = neg.get(&sum) {
                matched += 1;
                let key = ((*d).max(w[n]), w.to_vec(), z.clone());
                if best.as_ref().is_none_or(|old| key < *old) {
                    best = Some(key);
                }
            }
        });
        println!(
            "{}",
            serde_json::json!({"weight":2*n+1,"negative_keys":neg.len(),"matched_positive":matched,"best":best})
        );
        if let Some((_, a, b)) = best {
            return Some((a, b));
        }
    }
    None
}
fn scalar_recovery() -> (Vec<usize>, Vec<usize>) {
    let [s, b] = orbit_power([0, 1], 11);
    assert_eq!(b, 0);
    let pi11 = (0..11).fold([1, 0], |x, _| mul(x, [0, 1]));
    assert_eq!(pi11, [-13629, -19183]);
    assert_eq!(s, residue_l(pi11[0]));
    assert_eq!((pi11[0] + 7 * pi11[1]).rem_euclid(11), 7);
    let powers: Vec<_> = (0..=32)
        .map(|j| {
            [
                trace_power(7, j, 11),
                0,
                0,
                0,
                trace_power(s, j, EXCEPTIONAL),
                0,
            ]
        })
        .collect();
    let (pos, neg) = lift_search(&powers).unwrap();
    assert_eq!(pos.len(), neg.len() + 1);
    for (r, m) in [(7, 11), (s, EXCEPTIONAL)] {
        let mut z = 0;
        for i in (0..=32).rev() {
            let count = |w: &[usize]| w.iter().filter(|&&j| i == j).count() as i64;
            z = (z * r + count(&pos) - count(&neg)).rem_euclid(m);
        }
        assert_eq!(z, 0);
    }
    (pos, neg)
}
#[test]
fn cm19_scalar_recovery() {
    let (a, b) = scalar_recovery();
    assert!(a.iter().all(|i| !b.contains(i)));
}

fn lift_power(k: usize) -> LiftResidues {
    let mut v = [1, 0, 0, 0];
    for _ in 0..k {
        v = std::array::from_fn(|i| 7 * (v[i] + if i == 0 { 0 } else { v[i - 1] }) % 11);
    }
    let [a, b] = orbit_power([0, 1], k as i64);
    [v[0], v[1], v[2], v[3], a, b]
}
fn verify_recovery(pos: &[usize], neg: &[usize]) {
    assert_eq!(pos.len(), neg.len() + 1);
    let degree = *pos.iter().chain(neg).max().unwrap();
    let mut coefficients = vec![0i64; degree + 1];
    for &k in pos {
        coefficients[k] += 1;
    }
    for &k in neg {
        coefficients[k] -= 1;
    }
    let mut poly = coefficients.clone();
    for _ in 0..4 {
        for j in (1..poly.len()).rev() {
            poly[j - 1] = (poly[j - 1] + 7 * poly[j]).rem_euclid(11);
        }
        assert_eq!(poly.remove(0), 0);
    }
    let (f, _) = frobenius_shift();
    for (_, basis) in exceptional_components(&positive_geometric(REAL_WITNESS)) {
        for v in basis {
            let mut w = [0; 20];
            for &c in coefficients.iter().rev() {
                let x = apply_l(&f, w);
                w = std::array::from_fn(|i| residue_l(x[i] + c * v[i]));
            }
            assert_eq!(w, [0; 20]);
        }
    }
}
#[test]
fn cm19_full_recovery() {
    let (a, b) = scalar_recovery();
    let scale = |v: Vec<usize>| v.into_iter().map(|i| 11 * i).collect::<Vec<_>>();
    verify_recovery(&scale(a), &scale(b));
    let powers: Vec<_> = (0..=32).map(lift_power).collect();
    if let Some((x, y)) = lift_search(&powers) {
        verify_recovery(&x, &y);
    }
}

#[test]
fn cm19_three_term_return() {
    let ell_order = (1..EXCEPTIONAL)
        .find(|&i| trace_power(5554, i, EXCEPTIONAL) == 1)
        .unwrap();
    let order = (1..=10 * ell_order)
        .find(|i| i % 10 == 0 && i % ell_order == 0)
        .unwrap();
    let f_order = (1..=11 * ell_order)
        .find(|&k| orbit_power([0, 1], k) == [1, 0])
        .unwrap();
    assert_eq!(f_order, 11 * ell_order);
    for j in 1..=4 {
        let d = (1..=110)
            .find(|&k| lift_power(k)[..j] == [1, 0, 0, 0][..j])
            .unwrap();
        assert_eq!(d, if j == 1 { 10 } else { 110 });
    }
    let mut powers = std::collections::BTreeMap::new();
    let mut t = [1, 1];
    for k in 0..order {
        assert!(powers.insert(t, k).is_none());
        t = [t[0] * 7 % 11, t[1] * 5554 % EXCEPTIONAL];
    }
    assert_eq!(t, [1, 1]);
    let mut options = Vec::new();
    for (&[a, b], &k) in &powers {
        if let Some(&h) = powers.get(&[(1 - a).rem_euclid(11), residue_l(1 - b)]) {
            options.push((k.max(h), [k, h], 0));
        }
        if let Some(&h) = powers.get(&[(1 + a) % 11, residue_l(1 + b)]) {
            options.push((k.max(h), [0, k], h));
        }
    }
    options.sort();
    println!(
        "{}",
        serde_json::json!({"scalar_order":order,"exceptional_f":f_order,"eleven_f":[10,110],"options":options.len(),"first":options.first()})
    );
    if let Some(&(d, a, b)) = options.first() {
        verify_recovery(&a.map(|k| 11 * k as usize), &[11 * b as usize]);
        let table: Vec<_> = (0..=d)
            .map(|k| {
                [
                    trace_power(7, k, 11),
                    0,
                    0,
                    0,
                    trace_power(5554, k, EXCEPTIONAL),
                    0,
                ]
            })
            .collect();
        let (x, y) = lift_search(&table).unwrap();
        assert_eq!(*x.iter().chain(&y).max().unwrap(), d as usize);
        assert_eq!(x.len() + y.len(), 3);
    }
}

#[test]
fn cm19_recovery_frontier() {
    let powers: Vec<_> = (0..=242).map(lift_power).collect();
    for (n, bound) in [(2, 242), (3, 100), (4, 64), (5, 42), (6, 32)] {
        if let Some((x, y)) = lift_range(&powers[..=bound], n..=n) {
            verify_recovery(&x, &y);
            let degree = *x.iter().chain(&y).max().unwrap();
            let cancellation = x.iter().any(|i| y.contains(i));
            println!(
                "{}",
                serde_json::json!({"adds":2*n,"frobenius":degree,"overlap":cancellation})
            );
        }
    }
}

fn graph_form(target: i64, x: [Order; 2], y: [Order; 2]) -> i64 {
    let det = |[a, b]: Order, [c, d]: Order| residue_l(a * d - b * c);
    residue_l(det(x[1], y[1]) - target * det(x[0], y[0]))
}
fn graph_frob(x: [Order; 2]) -> [Order; 2] {
    x.map(|v| extension_product([0, 1], v))
}
#[test]
fn cm19_graph_union() {
    let ell = EXCEPTIONAL;
    let mut histogram = vec![0i64; ell as usize];
    for b in 0..ell {
        for a in 0..ell {
            let v = [[1, 0], [a, b]];
            let value = graph_form(0, v, graph_frob(v));
            assert_eq!(value, extension_norm([a, b]));
            histogram[value as usize] += 1;
        }
    }
    assert_eq!(histogram[0], 1);
    assert!(histogram[1..].iter().all(|&k| k == ell + 1));
    for &target in &FAMILY_NORMS[..5] {
        let pass = |x| graph_form(target, x, graph_frob(x)) == 0;
        assert!(pass([[0, 0]; 2]));
        assert!(!pass([[1, 0], [0, 0]]));
        assert!(!pass([[0, 0], [1, 0]]));
        let words = graph_parameters(target);
        assert_eq!(words.len() as i64, histogram[target as usize]);
        for w in words {
            let v = [[1, 0], w];
            assert!(pass(v));
            assert_eq!(extension_norm(w), target);
            let transformed = [[3, 5], extension_product([3, 5], w)];
            assert!(pass(transformed));
        }
    }
    assert_eq!(ell % 11, 10);
    let inv = trace_power(11, ell - 2, ell);
    assert_eq!(11 * inv % ell, 1);
    let c = (1 - 11 * inv) / ell;
    assert_eq!(11 * inv + ell * c, 1);
    println!(
        "{}",
        serde_json::json!({"projective":ell*ell+1,"accepted":ell+1,"sources":5,"zero":true,"axes":false,"bezout":[inv,c]})
    );
}

#[test]
fn cm19_graph_orthogonality() {
    let ell = EXCEPTIONAL;
    let mu = (1..ell).find(|&k| trace_power(7, k, ell) == 1).unwrap();
    assert_eq!(mu, 3197);
    assert_eq!(orbit_power([0, 1], mu * 11), [1, 0]);
    let mut checked = 0;
    for &target in &FAMILY_NORMS[..5] {
        let words = graph_parameters(target);
        let anchor = [[1, 0], *words.first().unwrap()];
        let mut members = 0;
        let mut half = 0;
        for w in words {
            let u = [[1, 0], w];
            let fu = graph_frob(u);
            assert_eq!(graph_form(target, u, fu), 0);
            let test = |v| [graph_form(target, v, u), graph_form(target, v, fu)];
            let z = [3, 5];
            assert_eq!(test([z, extension_product(z, w)]), [0, 0]);
            let [a, b] = test([[1, 0], [0, 0]]);
            let [c, d] = test([[0, 1], [0, 0]]);
            assert_eq!(residue_l(a * d - b * c), residue_l(target * target));
            assert_eq!(a, 0);
            assert_ne!(b, 0);
            let [x, y] = test(anchor);
            half += i64::from(x == 0);
            members += i64::from(x == 0 && y == 0);
            assert_eq!(x == 0 && y == 0, u == anchor);
            checked += 1;
        }
        assert_eq!(members, 1);
        println!(
            "{}",
            serde_json::json!({"norm":target,"first_only":half,"both":members})
        );
    }
    assert_eq!(checked, 95920);
    println!(
        "{}",
        serde_json::json!({"checked":checked,"value_degree":mu,"point_degree":mu*11,"false_if_drop_one":ell.pow(3)-ell.pow(2)})
    );
}

fn sign_product(x: Cyclo, y: Cyclo) -> Cyclo {
    let mut t = [[0i128; 2]; 11];
    for (i, [a, b]) in x.map(|p| p.map(i128::from)).into_iter().enumerate() {
        for (j, [c, d]) in y.map(|p| p.map(i128::from)).into_iter().enumerate() {
            let u = &mut t[(i + j) % 11];
            u[0] += a * c - 7 * b * d;
            u[1] += a * d + b * c - 3 * b * d;
        }
    }
    t.map(|[a, b]| [a - t[10][0], b - t[10][1]].map(|z| i64::try_from(z).unwrap()))
}
#[test]
fn cm19_unit_signatures() {
    let one = short_unit(1, 1);
    let roots: Vec<_> = (1..19i64)
        .filter(|&r| (1..19).any(|x| x * x % 19 == r))
        .collect();
    let parity = |i: i64, j: i64| -> i64 {
        // Sign of the imaginary coefficient of the centered product.
        1 + roots.iter().sum::<i64>() / 19
            + i * j
            + roots
                .iter()
                .map(|r| (11 * r + 19 * i * j) / 209)
                .sum::<i64>()
    };
    let (a, _) = correcting_units();
    let u = cyclo_product(a, short_unit(9, 5));
    let v: [Cyclo; 6] = std::array::from_fn(|i| if i == 0 { u } else { mixed_unit(i as i64).0 });
    let signatures: [u16; 10] = std::array::from_fn(|k| {
        let mut bits = 0;
        for j in 1..11i64 {
            let bit = match k {
                0 => 1,
                1..=4 => (2 * k as i64 + 1) * j / 11,
                _ => {
                    let i = k as i64 - 5;
                    let first = if i == 0 {
                        i64::from(!(1..11).any(|s| s * s % 11 == j))
                    } else {
                        parity(i, j)
                    };
                    first + parity(i + 1, j)
                }
            };
            bits |= ((bit % 2) as u16) << (j - 1);
        }
        bits
    });
    let mut images = std::collections::BTreeSet::new();
    let mut positive = Vec::new();
    let mut height = 0;
    for mask in 0..1024usize {
        let mut x = one;
        let mut bits = 0;
        let mut odd = [false; 6];
        for (k, &s) in signatures.iter().enumerate() {
            if mask & (1 << k) == 0 {
                continue;
            }
            bits ^= s;
            match k {
                0 => x = x.map(|a| a.map(|b| -b)),
                1..=4 => x = sign_product(x, short_unit(2 * k as i64 + 1, 1)),
                _ => {
                    odd[k - 5] ^= true;
                    odd[k - 4] ^= true;
                }
            }
        }
        let mut bar = false;
        for (hit, y) in odd.into_iter().zip(v) {
            if hit {
                x = sign_product(x, if bar { cyclo_bar(y) } else { y });
                bar = !bar;
            }
        }
        assert!(!bar);
        let real = real_coordinates(x);
        height = height.max(real.into_iter().map(i64::abs).max().unwrap());
        assert!(height < 1_000_000_000_000_000);
        let pass = positive_test(real_form(real)).is_some();
        if pass {
            positive.push(mask);
        }
        assert_eq!(pass, bits == 0, "mask {mask}");
        images.insert(bits);
    }
    assert_eq!(images.len() * positive.len(), 1024);
    println!(
        "{}",
        serde_json::json!({"signatures":signatures,"image":images.len(),"positive":positive,"height":height})
    );
}

#[test]
fn cm19_graph_gluing() {
    let ell = EXCEPTIONAL;
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let mut shift = [[0, 0]; 11];
    shift[1] = [1, 0];
    let rho = graph_ratio(shift, &parts);
    let orbit = orbit_power(rho, ell - 1);
    let key = |w: Order| orbit_power(w, (ell - 1) * 11);
    let mut classes = std::collections::BTreeMap::new();
    let mut ratios = std::collections::BTreeSet::new();
    for v in (0..ell).map(|i| [1, i]).chain([[0, 1]]) {
        let t = orbit_power(v, ell - 1);
        assert!(ratios.insert(t));
        assert_eq!(extension_norm(t), 1);
        let sign = trace_power(extension_norm(v), (ell - 1) / 2, ell);
        assert_eq!(orbit_power(t, (ell + 1) / 2), [sign, 0]);
        let id = key(v);
        assert_eq!(orbit_power(t, 11), id);
        assert_eq!(key(extension_product(v, rho)), id);
        let entry = classes.entry(id).or_insert((sign, 0));
        assert_eq!(entry.0, sign);
        entry.1 += 1;
    }
    assert_eq!(ratios, graph_parameters(1));
    assert_eq!(classes.len(), 1744);
    assert!(classes.values().all(|&(_, n)| n == 11));
    assert_ne!(orbit, [1, 0]);
    assert_eq!(orbit_power(orbit, 11), [1, 0]);
    for &target in &FAMILY_NORMS[..5] {
        let sign = trace_power(target, (ell - 1) / 2, ell);
        let mut eligible = std::collections::BTreeMap::new();
        for w in graph_parameters(target) {
            let id = key(w);
            assert_eq!(classes[&id].0, sign);
            *eligible.entry(id).or_insert(0) += 1;
        }
        assert_eq!(eligible.len(), 872);
        assert!(eligible.values().all(|&n| n == 22));
        assert_eq!(classes.values().filter(|&&(s, _)| s == sign).count(), 872);
        println!(
            "{}",
            serde_json::json!({"target":target,"square_class":sign,"underlying":classes.len(),"represented":eligible.len(),"gluing_index":ell.pow(2)})
        );
    }
}

fn odd_sum(j: usize) -> (i128, [i128; 5]) {
    let conductor = if j == 0 {
        19
    } else if j % 2 == 1 {
        11
    } else {
        209
    };
    let mut s = [0; 5];
    for a in 1..conductor {
        if (j > 0 && a % 11 == 0) || (j.is_multiple_of(2) && a % 19 == 0) {
            continue;
        }
        let exp = if j == 0 {
            0
        } else {
            j * (0..10).find(|&k| 2i128.pow(k) % 11 == a % 11).unwrap() as usize
        };
        let mut sign = if exp % 2 == 1 { -1 } else { 1 };
        if j.is_multiple_of(2) && !(1..19).any(|b| b * b % 19 == a % 19) {
            sign = -sign;
        }
        s[exp % 5] += sign * a;
    }
    (conductor, s)
}
fn fifth_norm(x: [i128; 5]) -> i128 {
    let corr = |k: usize| (0..5).map(|i| x[i] * x[(i + k) % 5]).sum::<i128>();
    let a = corr(0) - corr(2);
    let b = corr(1) - corr(2);
    a * a - a * b - b * b
}
#[test]
fn cm19_relative_class() {
    let mut p = [1i128, 0, 0, 0, 0];
    let mut denom = 1;
    for j in 0..10 {
        let (f, x) = odd_sum(j);
        denom *= 2 * f;
        p = std::array::from_fn(|k| -(0..5).map(|i| p[i] * x[(5 + k - i) % 5]).sum::<i128>());
        println!(
            "{}",
            serde_json::json!({"index":j,"conductor":f,"sum":x.map(|z|z as i64)})
        );
    }
    assert!(p[1..].iter().all(|&z| z == p[1]));
    let numerator = p[0] - p[1];
    assert_eq!(odd_sum(0).1, [-19, 0, 0, 0, 0]);
    assert_eq!(odd_sum(5).1, [-11, 0, 0, 0, 0]);
    let (a, b) = (fifth_norm(odd_sum(1).1), fifth_norm(odd_sum(2).1));
    assert_eq!(numerator, a * b * 11 * 19);
    assert_eq!(44 * a, 2i128.pow(6) * 11i128.pow(4));
    let relative = 44 * numerator / denom;
    assert_eq!(relative * denom, 44 * numerator);
    assert_eq!(relative * 418i128.pow(4), b);
    assert_eq!(relative % 5, 0);
    println!(
        "{}",
        serde_json::json!({"relative":relative.to_string(),"cyclo_norm":a.to_string(),"mixed_norm":b.to_string(),"index":(relative/5).to_string()})
    );
}

fn difference_norm(x: Order, y: Order) -> i64 {
    norm([x[0] - y[0], x[1] - y[1]])
}
fn lift_weil23(
    choices: &[Vec<Order>; 11],
    x: &mut Cyclo,
    k: usize,
    cost: i64,
    stats: &mut [u64; 4],
) {
    stats[0] += 1;
    if k == 11 {
        stats[1] += 1;
        if cost != 5290 {
            return;
        }
        stats[2] += 1;
        if cyclo_product(*x, cyclo_bar(*x)) == short_unit(1, 1).map(|u| mul(u, [529, 0])) {
            stats[3] += 1;
            println!("{}", serde_json::json!({"solution":x}));
        }
        return;
    }
    for &v in &choices[k] {
        let next = cost + x[..k].iter().map(|&u| difference_norm(u, v)).sum::<i64>();
        if 11 * next > 5290 * (k as i64 + 1) {
            continue;
        }
        x[k] = v;
        lift_weil23(choices, x, k + 1, next, stats);
    }
}
fn primes23() -> Vec<Order> {
    let mut primes = Vec::new();
    for p in elliptic_roots(23) {
        for s in 2..23 {
            if trace_power(s, 11, 23) == 1 {
                primes.push([p, s]);
            }
        }
    }
    assert_eq!(primes.len(), 20);
    primes
}
#[test]
fn cm19_norm_one_class() {
    let primes = primes23();
    let fixed = primes
        .iter()
        .filter(|[p, s]| p * s % 23 == 1)
        .copied()
        .collect::<Vec<_>>();
    assert_eq!(fixed, [[9, 18]]);
    for v in [[9, 2], [9, 4], [11, 12], [11, 6]] {
        assert!(primes.contains(&v));
        assert!(!fixed.contains(&v));
    }
    let mut disk = vec![Vec::new(); 529];
    direct_disk(2 * 5290 / 11, |x| {
        let [a, b] = x.map(|v| v.rem_euclid(23));
        disk[(a * 23 + b) as usize].push(x);
    });
    let mut stats = [0; 4];
    for a in 1..23 {
        for b in 1..23 {
            let residues: Cyclo = std::array::from_fn(|i| {
                let at9 = b * (trace_power(4, (11 - i) as i64, 23) - 1);
                let at11 = a * (trace_power(12, (11 - i) as i64, 23) - 1);
                let y = ((at11 - at9) * 12).rem_euclid(23);
                [(at9 - 9 * y).rem_euclid(23), y]
            });
            for &[p, s] in &primes {
                let value = residues
                    .iter()
                    .rev()
                    .fold(0, |t, [u, v]| (t * s + u + v * p) % 23);
                let expected = match [p, s] {
                    [9, 4] => 11 * b % 23,
                    [11, 12] => 11 * a % 23,
                    _ => 0,
                };
                assert_eq!(value, expected);
            }
            let choices = residues.map(|[r, t]| disk[(23 * r + t) as usize].clone());
            lift_weil23(&choices, &mut [[0, 0]; 11], 1, 0, &mut stats);
        }
    }
    println!(
        "{}",
        serde_json::json!({"fixed":fixed,"amplitudes":484,"stats":stats})
    );
}

#[test]
fn cm19_source_cycle() {
    let primes = primes23();
    let roots: Vec<_> = primes
        .iter()
        .filter_map(|&[p, s]| (p == 9).then_some(s))
        .collect();
    assert_eq!(roots.len(), 10);
    let mut histogram = [[0usize; 5]; 2];
    let mut retained_singles = Vec::new();
    for mask in 0..1024usize {
        let mut chosen = std::collections::BTreeSet::new();
        for (k, &s) in roots.iter().enumerate() {
            let x = [9, s];
            let y = [11, trace_power(s, 21, 23)];
            assert!(primes.contains(&y));
            assert!(chosen.insert(if mask & (1 << k) == 0 { y } else { x }));
        }
        assert!(chosen
            .iter()
            .all(|&[a, b]| !chosen.contains(&[20 - a, trace_power(b, 21, 23)])));
        let retained = chosen.iter().all(|[p, s]| p * s % 23 != 1);
        let count = mask.count_ones() as usize;
        histogram[usize::from(retained)][count % 5] += 1;
        if count == 1 && retained {
            retained_singles.push(roots[mask.trailing_zeros() as usize]);
        }
    }
    assert!(retained_singles.contains(&2));
    assert_eq!(retained_singles.len(), 9);
    assert_eq!(histogram[1].iter().sum::<usize>(), 512);
    let norm_c = 7 * trace_power(8, 9, 11) % 11;
    assert_eq!(norm_c, 5);
    let mut states = std::collections::BTreeSet::new();
    for k in 0..55 {
        let residue = trace_power(norm_c, k, 11);
        let j = (0..5)
            .find(|&i| {
                let v = trace_power(6, i, 11);
                v == residue || v == 11 - residue
            })
            .unwrap();
        assert_eq!(j, k % 5);
        assert!(states.insert((j, k % 11)));
    }
    let mut total = 0;
    for &m in &FAMILY_NORMS[..5] {
        let words = graph_parameters(m);
        assert_eq!(words.len(), 19184);
        total += words.len() / 11 * 11;
    }
    assert_eq!(total, 55 * 1744);
    println!(
        "{}",
        serde_json::json!({"classes":states.len(),"residue":norm_c,"primary_histogram":histogram,"retained_singles":retained_singles,"polarized":total,"step_degree":23i64.pow(10)})
    );
}

type BigBasis = Vec<Vec<Z>>;
fn roots55() -> Vec<(Z, Z)> {
    let lift = |r: i64, pi: bool| {
        let mut x = Z::from(r);
        let mut m = Z::from(23);
        for _ in 1..55 {
            let val = if pi {
                &x * &x + &x * 3 + 7
            } else {
                x.pow(11) - 1
            };
            assert_eq!(&val % &m, Z::from(0));
            let d = if pi {
                2 * r + 3
            } else {
                11 * trace_power(r, 10, 23)
            };
            let k = (-i64::try_from((val / &m) % Z::from(23)).unwrap() * trace_power(d, 21, 23))
                .rem_euclid(23);
            x += &m * k;
            m *= 23;
        }
        let val = if pi {
            &x * &x + &x * 3 + 7
        } else {
            x.pow(11) - 1
        };
        assert_eq!(val % m, Z::from(0));
        x
    };
    primes23()
        .into_iter()
        .filter(|&[p, s]| [p, s] == [9, 2] || (p == 11 && s != 12))
        .map(|[p, s]| (lift(p, true), lift(s, false)))
        .collect()
}
fn at_prime(x: &[Z], (p, s): &(Z, Z), m: &Z) -> Z {
    x.as_chunks::<2>()
        .0
        .iter()
        .rev()
        .fold(Z::from(0), |v, t| (v * s + &t[0] + p * &t[1]) % m)
}
fn advance_ideal(b: &BigBasis, roots: &[(Z, Z)], m: &Z) -> BigBasis {
    let next = m * 23;
    let mut pivot = Vec::new();
    let mut a = roots
        .iter()
        .map(|r| {
            b.iter()
                .map(|x| {
                    let v = at_prime(x, r, &next);
                    assert_eq!(&v % m, Z::from(0));
                    i64::try_from(v / m).unwrap().rem_euclid(23)
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    for j in 0..20 {
        let k = pivot.len();
        let Some(i) = (k..10).find(|&h| a[h][j] != 0) else {
            continue;
        };
        pivot.push(j);
        a.swap(k, i);
        let z = trace_power(a[k][j], 21, 23);
        for u in &mut a[k] {
            *u = *u * z % 23;
        }
        let row = a[k].clone();
        for (i, r) in a.iter_mut().enumerate() {
            if i == k {
                continue;
            }
            let z = r[j];
            for (u, &v) in r.iter_mut().zip(&row) {
                *u = (*u - z * v).rem_euclid(23);
            }
        }
    }
    assert_eq!(pivot.len(), 10);
    let mut out = b.clone();
    for (j, v) in out.iter_mut().enumerate() {
        if pivot.contains(&j) {
            for t in v {
                *t *= 23;
            }
        } else {
            for (r, &k) in a.iter().zip(&pivot) {
                let z = if r[j] > 11 { r[j] - 23 } else { r[j] };
                for (u, t) in v.iter_mut().zip(&b[k]) {
                    *u -= t * z;
                }
            }
        }
    }
    out
}
fn trace_metric(b: &BigBasis, m: &Z) -> TorsionMatrix {
    let inner = |x: &[Z], y: &[Z]| -> Z {
        &x[0] * &y[0] * 2 + &x[1] * &y[1] * 14 - (&x[0] * &y[1] + &x[1] * &y[0]) * 3
    };
    let sum = |x: &[Z]| [0, 1].map(|k| x.iter().skip(k).step_by(2).sum::<Z>());
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let z = b[i]
                .as_chunks::<2>()
                .0
                .iter()
                .zip(b[j].as_chunks::<2>().0.iter())
                .map(|(x, y)| inner(x, y))
                .sum::<Z>()
                * 11
                - inner(&sum(&b[i]), &sum(&b[j]));
            assert_eq!(&z % m, Z::from(0));
            i64::try_from(z / m).unwrap()
        })
    })
}
fn reduce_ideal(b: &mut BigBasis, m: &Z) -> i64 {
    let mut g = trace_metric(b, m);
    let mut k = 1;
    let mut loops = 0;
    while k < 20 {
        loops += 1;
        assert!(loops < 50000);
        let mut mu = [[0f64; 20]; 20];
        let mut sq = [0f64; 20];
        for i in 0..=k {
            for j in 0..=i {
                let v = g[i][j] as f64 - (0..j).map(|h| mu[i][h] * mu[j][h] * sq[h]).sum::<f64>();
                if j == i {
                    sq[i] = v;
                    assert!(v > 0.0);
                } else {
                    mu[i][j] = v / sq[j];
                }
            }
        }
        for j in (0..k).rev() {
            let r = mu[k][j].round() as i64;
            if r == 0 {
                continue;
            }
            let row = b[j].clone();
            for (u, v) in b[k].iter_mut().zip(row) {
                *u -= v * r;
            }
            let d = g[k][k] - 2 * r * g[k][j] + r * r * g[j][j];
            let old = g[j];
            for (t, z) in g[k].iter_mut().zip(old) {
                *t -= r * z;
            }
            let col = g[k];
            for (row, z) in g.iter_mut().zip(col) {
                row[k] = z;
            }
            g[k][k] = d;
            let old = mu[j];
            for (t, z) in mu[k][..j].iter_mut().zip(old) {
                *t -= r as f64 * z;
            }
            mu[k][j] -= r as f64;
        }
        if sq[k] < (0.99 - mu[k][k - 1].powi(2)) * sq[k - 1] {
            b.swap(k, k - 1);
            g.swap(k, k - 1);
            for row in &mut g {
                row.swap(k, k - 1);
            }
            k = k.saturating_sub(1).max(1);
        } else {
            k += 1;
        }
    }
    assert_eq!(trace_metric(b, m), g);
    let i = (0..20).min_by_key(|&i| g[i][i]).unwrap();
    b.swap(0, i);
    g[i][i]
}
fn norm55(x: &[Z], m: &Z) {
    let mut v = vec![vec![Z::from(0); 2]; 11];
    for (i, a) in x.as_chunks::<2>().0.iter().enumerate() {
        for (j, b) in x.as_chunks::<2>().0.iter().enumerate() {
            let t = &mut v[(11 + i - j) % 11];
            t[0] += &a[0] * (&b[0] - &b[1] * 3) + &a[1] * &b[1] * 7;
            t[1] += &a[1] * &b[0] - &a[0] * &b[1];
        }
    }
    v[0][0] -= m;
    assert!(v.iter().all(|r| *r == v[0]));
}
fn return55() -> Vec<Z> {
    let roots = roots55();
    assert_eq!(roots.len(), 10);
    let mut b: BigBasis = (0..20)
        .map(|i| (0..20).map(|j| Z::from(i64::from(i == j))).collect())
        .collect();
    let mut m = Z::from(1);
    let mut lengths = Vec::new();
    for _ in 0..55 {
        b = advance_ideal(&b, &roots, &m);
        m *= 23;
        lengths.push(reduce_ideal(&mut b, &m));
    }
    let x = b.remove(0);
    println!(
        "{}",
        serde_json::json!({"lengths":lengths,"generator":x.iter().map(|v|v.to_string()).collect::<Vec<_>>()})
    );
    for r in &roots {
        assert_eq!(at_prime(&x, r, &m), Z::from(0));
    }
    norm55(&x, &m);
    x
}
fn reduce55(x: &[Z], m: i64) -> Cyclo {
    let mut a = [[0, 0]; 11];
    for (i, t) in x.as_chunks::<2>().0.iter().enumerate() {
        for j in 0..2 {
            a[i][j] = i64::try_from(&t[j] % m).unwrap();
        }
    }
    a
}
#[test]
fn cm19_wrap_fifty_five() {
    let x = return55();
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let r = graph_ratio(reduce55(&x, EXCEPTIONAL), &parts);
    assert_eq!(extension_norm(r), 1);
    let order = (1..=19184).find(|&k| orbit_power(r, k) == [1, 0]).unwrap();
    let classes = (1..=1744)
        .find(|&k| orbit_power(r, 11 * k) == [1, 0])
        .unwrap();
    let z = reduce55(&x, TRACE_SIZE);
    let a = cyclo_evaluate(z).rem_euclid(TRACE_SIZE);
    let b = cyclo_evaluate(cyclo_bar(z)).rem_euclid(TRACE_SIZE);
    assert_eq!(a * b % TRACE_SIZE, trace_power(23, 55, TRACE_SIZE));
    assert_eq!(gcd(Z::from(a), Z::from(TRACE_SIZE)), Z::from(1));
    println!(
        "{}",
        serde_json::json!({"ratio":r,"order":order,"class_order":classes,"cycles":1744/classes,"action":a,"period":dual_period(a).0})
    );
}

fn multiply_l(x: Cyclo, y: Cyclo) -> Cyclo {
    cyclo_product(x.map(|v| v.map(residue_l)), y.map(|v| v.map(residue_l)))
        .map(|v| v.map(residue_l))
}
#[test]
fn cm19_combined_cycle() {
    let alpha = return55();
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let ratio = |x| graph_ratio(x, &parts);
    let a = reduce55(&alpha, EXCEPTIONAL);
    let (j, c) = transport_unit();
    assert_eq!(j, 1);
    let z = period_map();
    let b = (0..5).fold(z, |x, _| multiply_l(x, c));
    assert_eq!(ratio(b), [14149, 10122]);
    let mut found = false;
    for n in 0..=20 {
        let sources = 55 / i64::try_from(gcd(Z::from(55), Z::from(1 + 11 * n))).unwrap();
        if sources != 55 {
            continue;
        }
        let r = extension_product(ratio(a), orbit_power(ratio(b), 11 * n));
        assert_eq!(extension_norm(r), 1);
        let combined = (0..11 * n).fold(a, |x, _| multiply_l(x, b));
        assert_eq!(ratio(combined), r);
        let po = (1..=1744)
            .find(|&k| orbit_power(r, k * 11) == [1, 0])
            .unwrap();
        println!(
            "{}",
            serde_json::json!({"n":n,"class_period":55*po,"ratio":r})
        );
        if po != 1744 {
            continue;
        }
        let mut rem = graph_parameters(4745);
        let mut lengths = Vec::new();
        while let Some(&w) = rem.first() {
            let mut v = w;
            let mut k = 0i64;
            loop {
                assert!(rem.remove(&v));
                v = extension_product(v, r);
                k += 1;
                if v == w {
                    break;
                }
            }
            lengths.push(k);
        }
        let k = lengths[0];
        assert!(lengths.iter().all(|&d| d == k));
        let m = TRACE_SIZE;
        let val = |x| cyclo_evaluate(x).rem_euclid(m);
        let action = val(reduce55(&alpha, m))
            * trace_power(val(z) * trace_power(val(c), 5, m) % m, 11 * n, m)
            % m;
        let exact = trace_power(action, k, m);
        println!(
            "{}",
            serde_json::json!({"n":n,"step_degree":(Z::from(23).pow(10)*Z::from(11).pow(n as u32)).to_string(),"orbits":lengths,"graph_period":55*k,"action55":action,"order55":dual_period(action).0,"graph_action":exact,"graph_order":dual_period(exact).0})
        );
        found = true;
        break;
    }
    assert!(found);
}

fn real_eval23(x: RealOrder, s: i64) -> i64 {
    expand_real(x)
        .into_iter()
        .rev()
        .fold(0, |t, [a, b]| (t * s + a + 9 * b).rem_euclid(23))
}
fn small_prime23() -> Option<RealOrder> {
    let emb = std::array::from_fn(|j| {
        std::array::from_fn(|i| {
            let a = std::f64::consts::TAU * ((j + 1) * (1 + i % 5)) as f64 / 11.;
            if i < 5 {
                2. * a.cos()
            } else {
                -3. * a.cos() - 19f64.sqrt() * a.sin()
            }
        })
    });
    let row: RealOrder = std::array::from_fn(|i| real_eval23(real_unit(i), 2));
    let t = trace_power(row[0], 21, 23);
    assert_ne!(t, 0);
    let mut b: Augment = std::array::from_fn(|i| {
        let mut v = real_unit(i);
        v[0] = if i == 0 {
            23
        } else {
            (-row[i] * t).rem_euclid(23)
        };
        v
    });
    reduce_real(&mut b, &emb);
    let base = positive_det(real_form(real_coordinates(short_unit(1, 1))));
    for r in [1i64, 2] {
        let radix = 2 * r + 1;
        for mut code in 0..radix.pow(10) {
            let mut x = [0; 10];
            for v in b {
                let k = code % radix - r;
                code /= radix;
                x = std::array::from_fn(|i| x[i] + k * v[i]);
            }
            let prod = emb
                .iter()
                .map(|&y| real_dot(x.map(|z| z as f64), y))
                .product::<f64>();
            if (prod - 23.).abs() < 0.001 && lattice_volume(real_form(x)) == &base * 23 {
                assert_eq!(real_eval23(x, 2), 0);
                return Some(x);
            }
        }
    }
    None
}
fn positive_prime23(x: RealOrder) -> RealOrder {
    let (a, _) = correcting_units();
    let u = cyclo_product(a, short_unit(9, 5));
    let words: [Cyclo; 6] =
        std::array::from_fn(|k| if k == 0 { u } else { mixed_unit(k as i64).0 });
    let mut best = None;
    for mask in 0..1024usize {
        let mut y = expand_real(x);
        if mask % 2 == 1 {
            y = y.map(|v| v.map(|z| -z));
        }
        for k in 1..=4 {
            if mask & (1 << k) != 0 {
                y = sign_product(y, short_unit(2 * k + 1, 1));
            }
        }
        let mut bar = false;
        for (k, v) in words.into_iter().enumerate() {
            let left = k > 0 && mask & (1 << (4 + k)) != 0;
            let right = k < 5 && mask & (1 << (5 + k)) != 0;
            if left != right {
                y = sign_product(y, if bar { cyclo_bar(v) } else { v });
                bar = !bar;
            }
        }
        let q = real_coordinates(y);
        let height = q.map(i64::abs).into_iter().max().unwrap();
        assert!(height < 1_000_000_000_000_000);
        if positive_test(real_form(q)).is_some() && best.is_none_or(|prev| (height, q) < prev) {
            best = Some((height, q));
        }
    }
    best.unwrap().1
}
#[test]
fn cm19_prime_degree() {
    let Some(x) = small_prime23() else {
        println!("no small generator");
        return;
    };
    let y = positive_prime23(x);
    let base = positive_det(real_form(real_coordinates(short_unit(1, 1))));
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let mut places = std::collections::BTreeSet::new();
    for k in 1..11 {
        let mut v = [[0, 0]; 11];
        for (i, b) in expand_real(y).into_iter().enumerate() {
            v[i * k % 11] = b;
        }
        let z = real_coordinates(v);
        assert_eq!(positive_det(real_form(z)), &base * 23);
        let root = trace_power(
            2,
            (1..11)
                .find(|&j| trace_power(j, 1, 11) * k as i64 % 11 == 1)
                .unwrap(),
            23,
        );
        assert_eq!(real_eval23(z, root), 0);
        assert!(places.insert(root));
        let [r, s] = graph_ratio(v.map(|u| u.map(residue_l)), &parts);
        assert_eq!(s, 0);
        let roots: Vec<_> = (1..EXCEPTIONAL)
            .filter(|&i| residue_l(i * i * r) == 1)
            .collect();
        println!(
            "{}",
            serde_json::json!({"prime":root,"norm_generator":z,"ratio":r,"corrections":roots})
        );
    }
    assert_eq!(places.len(), 10);
}

fn substitute_shift(x: Cyclo, k: usize) -> Cyclo {
    let mut y = [[0, 0]; 11];
    for (i, v) in x.into_iter().enumerate() {
        y[i * k % 11] = v;
    }
    y
}
fn prime_square_ratios() -> Vec<(Order, Order)> {
    let alpha = reduce55(&return55(), EXCEPTIONAL);
    let mut factor = short_unit(1, 1);
    factor[0] = conj([5, 2]);
    let mut out = Vec::new();
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let ratio = |x| graph_ratio(x, &parts);
    let d = expand_real([-5, -37, -46, -30, -20, 10, 5, -5, -6, -2]);
    for k in 1..11 {
        let z = substitute_shift(d, k);
        let root = (2..23)
            .find(|&s| trace_power(s, 11, 23) == 1 && real_eval23(real_coordinates(z), s) == 0)
            .unwrap();
        let [a, b] = ratio(z);
        assert_eq!(b, 0);
        if trace_power(a, (EXCEPTIONAL - 1) / 2, EXCEPTIONAL) != 1 {
            continue;
        }
        assert!([3, 18].contains(&root));
        let num = substitute_shift(alpha, k);
        for (q, x, t) in [
            ([9, root], num, factor),
            (
                [11, trace_power(root, 21, 23)],
                cyclo_bar(num),
                cyclo_bar(factor),
            ),
        ] {
            if q[0] * q[1] % 23 == 1 {
                continue;
            }
            let f = ratio(t);
            assert_eq!(extension_norm(f), 1);
            let r = extension_product(ratio(x), orbit_power(f, 19184 - 55));
            assert_eq!(extension_norm(r), 1);
            out.push((q, r));
        }
    }
    assert_eq!(out.len(), 3);
    out
}
#[test]
fn cm19_prime_cycles() {
    let group = graph_parameters(1);
    for (p, r) in prime_square_ratios() {
        let sq = (1..=1744)
            .find(|&k| orbit_power(r, 11 * k) == [1, 0])
            .unwrap();
        let mut histogram = std::collections::BTreeMap::new();
        for &w in &group {
            if orbit_power(w, 22) == orbit_power(r, 11) {
                let period = (1..=1744)
                    .find(|&k| orbit_power(w, 11 * k) == [1, 0])
                    .unwrap();
                assert_eq!(period / if period % 2 == 0 { 2 } else { 1 }, sq);
                *histogram.entry(period).or_insert(0) += 1;
            }
        }
        assert_eq!(histogram.values().sum::<i64>(), 22);
        println!(
            "{}",
            serde_json::json!({"prime":p,"squared_ratio":r,"squared_order":sq,"class_orders":histogram})
        );
    }
}

#[test]
fn cm19_sharp_transition() {
    let degrees = [2, 3, 5, 7, 13, 17, 19].map(|p| {
        let k = (1..=10).find(|&k| trace_power(p, k, 11) == 1).unwrap();
        assert!(p.pow(k as u32) >= 23);
        (p, k)
    });
    let mut blocks = std::collections::BTreeMap::new();
    for i in 0..55 {
        *blocks.entry(i % 11).or_insert(0) += 1744;
        assert_eq!(i % 11, ((i + 11) % 55) % 11);
        assert_eq!(i % 11, ((i + 44) % 55) % 11);
    }
    assert_eq!(blocks.len(), 11);
    assert!(blocks.values().all(|&n| n == 8720));
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let basis = correction_basis();
    let mut generators = Vec::new();
    for (i, &(x, y)) in basis[..4].iter().enumerate() {
        for (sign, v) in [(1, x), (-1, y)] {
            let [a, b] = graph_ratio(v, &parts);
            assert_eq!(b, 0);
            generators.push((i, sign, a));
        }
    }
    let mut paths = std::collections::BTreeMap::from([(1, [0i64; 4])]);
    let mut queue = std::collections::VecDeque::from([1]);
    while let Some(v) = queue.pop_front() {
        let w = paths[&v];
        for &(i, sign, a) in &generators {
            let next = residue_l(v * a);
            paths.entry(next).or_insert_with(|| {
                queue.push_back(next);
                let mut z = w;
                z[i] += sign;
                z
            });
        }
    }
    let (&h, &word) = paths
        .iter()
        .filter(|(a, _)| residue_l(1327 * **a * **a) == 1)
        .min_by_key(|(_, v)| v.iter().map(|a| a.abs()).sum::<i64>())
        .unwrap();
    let mut unit = short_unit(1, 1);
    for (k, (a, b)) in word.into_iter().zip(basis) {
        for _ in 0..k.abs() {
            unit = multiply_l(unit, if k < 0 { b } else { a });
        }
    }
    assert_eq!(graph_ratio(unit, &parts), [h, 0]);
    let mut next = graph_parameters(residue_l(4745 * inverse_l(1327)));
    for w in graph_parameters(4745) {
        assert!(next.remove(&w.map(|v| residue_l(h * v))));
    }
    assert!(next.is_empty());
    let sq = [10691, 18369];
    let mut periods = std::collections::BTreeSet::new();
    for v in graph_parameters(1) {
        if orbit_power(v, 22) == orbit_power(sq, 11) {
            let k = (1..=1744)
                .find(|&t| orbit_power(v, 11 * t) == [1, 0])
                .unwrap();
            periods.insert(k * 55);
        }
    }
    assert_eq!(periods, std::collections::BTreeSet::from([95920]));
    println!(
        "{}",
        serde_json::json!({"degrees":degrees,"blocks":blocks,"word":word,"ratio":h,"periods":periods})
    );
}

pub(super) fn hb_reduced_unit() -> (i64, Order) {
    let mut u = short_unit(1, 1);
    for n in [3, 5] {
        for _ in 0..5 {
            u = cyclo_product(u, short_unit(n, 1));
        }
    }
    let scalar = cyclo_evaluate(u).rem_euclid(TRACE_SIZE);
    let v = small_representative(scalar);
    assert_eq!(source_scalar(v), scalar);
    assert_eq!(gcd(Z::from(scalar), Z::from(TRACE_SIZE)), Z::from(1));
    (scalar, v)
}

pub(super) fn horizontal_digits() -> Vec<[i64; 10]> {
    let (p, s) = roots55()
        .into_iter()
        .find(|(a, b)| a % 23 == Z::from(11) && b % 23 == Z::from(9))
        .unwrap();
    let b = -Z::from(1) - &p * 2i64;
    assert_eq!(&b % 23, Z::from(0));
    assert_ne!(&b % 529, Z::from(0));
    let modulus = Z::from(23).pow(55);
    let mut power = Z::from(1);
    let mut m = Z::from(1);
    let mut slots: [Z; 10] = std::array::from_fn(|i| Z::from(i64::from(i == 0)));
    let mut rows = Vec::new();
    for _ in 0..55 {
        let next = &m * 23;
        let z = trace_power(i64::try_from((&power / &m) % Z::from(23)).unwrap(), 21, 23);
        let mut r = Z::from(1);
        let digits = std::array::from_fn(|i| {
            let delta = &r - &slots[i];
            assert_eq!(&delta % &m, Z::from(0));
            let v = (i64::try_from((delta / &m) % Z::from(23)).unwrap() * z).rem_euclid(23);
            let d = if v > 11 { v - 23 } else { v };
            slots[i] += &power * d;
            assert_eq!((&slots[i] - &r) % &next, Z::from(0));
            r = (&r * s.pow(10)) % &next;
            d
        });
        let sum = slots.iter().sum::<Z>();
        assert_eq!((&sum + &s) % &next, Z::from(0));
        for pair in slots.windows(2) {
            assert_eq!((&pair[0] + &sum * &pair[1]) % &next, Z::from(0));
        }
        rows.push(digits);
        m = next;
        power = (&power * &b) % &modulus;
    }
    rows
}
#[test]
fn cm19_compatible_horizontal() {
    let rows = horizontal_digits();
    let beta = source_scalar([-1, -2]);
    let (c, _) = hb_reduced_unit();
    let action = c * beta % TRACE_SIZE;
    assert_eq!(gcd(Z::from(beta), Z::from(CYCLIC_SIZE)), Z::from(1));
    let mut total = 0;
    let mut peak = 0;
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row[0], 0);
        let calls = 5 + row[1..]
            .iter()
            .map(|k| {
                if *k == 0 {
                    1
                } else {
                    1 + k.unsigned_abs().ilog2() + k.unsigned_abs().count_ones()
                }
            })
            .sum::<u32>();
        peak = peak.max(calls);
        total += calls;
        println!(
            "{}",
            serde_json::json!({"step":i+1,"digits":row,"direct_add_bound":calls})
        );
    }
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let mut u = short_unit(1, 1);
    for _ in 0..5 {
        for n in [3, 5] {
            u = multiply_l(u, short_unit(n, 1));
        }
    }
    assert_eq!(graph_ratio(u, &parts), [4175, 0]);
    let mut target = 4745;
    for _ in 0..55 {
        let new = residue_l(target * inverse_l(1327));
        assert_eq!(new, residue_l(target * 4175 * 4175));
        target = new;
    }
    println!(
        "{}",
        serde_json::json!({"beta":beta,"corrected":action,"period":dual_period(action).0,"last_coordinate":trace_power(action,55,TRACE_SIZE),"call_bound":total,"peak":peak,"last_target":target})
    );
}

pub(super) fn horizontal_reference() -> Vec<[i64; 10]> {
    let m = TRACE_SIZE;
    let c = hb_reduced_unit().0;
    let b = source_scalar([-1, -2]);
    let mut digits = [0i64; 10];
    let mut t = 1;
    let mut u = 1;
    horizontal_digits()
        .into_iter()
        .map(|v| {
            for (a, w) in digits.iter_mut().zip(v) {
                *a = (*a + t * w).rem_euclid(m);
            }
            t = t * b % m;
            u = u * c % m;
            std::array::from_fn(|i| {
                if i == 0 {
                    t * u % m
                } else {
                    (trace_power(FULL_FROBENIUS, i as i64, m) - digits[i]).rem_euclid(m) * u % m
                }
            })
        })
        .collect()
}

fn cm_product(x: &[Z], y: &[Z]) -> Vec<Z> {
    let mut v = vec![Z::from(0); 22];
    for (i, a) in x.as_chunks::<2>().0.iter().enumerate() {
        for (j, b) in y.as_chunks::<2>().0.iter().enumerate() {
            let k = 2 * ((i + j) % 11);
            v[k] += &a[0] * &b[0] - &a[1] * &b[1] * 7;
            v[k + 1] += &a[0] * &b[1] + &a[1] * &b[0] - &a[1] * &b[1] * 3;
        }
    }
    (0..20).map(|i| &v[i] - &v[20 + i % 2]).collect()
}
fn cm_reflect(x: &[Z], k: usize) -> Vec<Z> {
    let mut v = vec![Z::from(0); 22];
    for (i, a) in x.as_chunks::<2>().0.iter().enumerate() {
        let j = 2 * ((11 - i) * k % 11);
        v[j] = &a[0] - &a[1] * 3;
        v[j + 1] = -&a[1];
    }
    (0..20).map(|i| &v[i] - &v[20 + i % 2]).collect()
}
fn cm_power(x: Cyclo, k: usize) -> Vec<Z> {
    let a = cyclo_product(x, short_unit(1, 1))
        .into_iter()
        .take(10)
        .flatten()
        .map(Z::from)
        .collect::<Vec<_>>();
    let mut one = vec![Z::from(0); 20];
    one[0] = Z::from(1);
    (0..k).fold(one, |w, _| cm_product(&w, &a))
}
fn lift_root(mut x: Z, p: i64, fun: impl Fn(&Z) -> (Z, Z)) -> Z {
    let mut m = Z::from(p);
    for _ in 0..7 {
        let (v, d) = fun(&x);
        assert_eq!(&v % &m, Z::from(0));
        m = &m * &m;
        x = (&x - v * d.modinv(&m).unwrap()) % &m;
    }
    assert_eq!(fun(&x).0 % &m, Z::from(0));
    x
}
fn interpolate_root(square: &[Z], den: &[Z], norm: &[Z]) -> Vec<Z> {
    let p = (67..5000i64)
        .step_by(44)
        .find(|&a| (2..=a.isqrt()).all(|i| a % i != 0) && elliptic_roots(a).len() == 2)
        .unwrap();
    let m = Z::from(p).pow(128);
    let root = (2..p).find(|&i| trace_power(i, 11, p) == 1).unwrap();
    let s = lift_root(Z::from(root), p, |x| (x.pow(11) - 1, x.pow(10) * 11));
    let pi = lift_root(Z::from(elliptic_roots(p)[0]), p, |x| {
        (x * x + 3 * x + 7, 2 * x + 3)
    });
    let bar = -&pi - 3i64;
    let mut eval = Vec::new();
    let mut sign = 1i64;
    for j in 1..=10 {
        let point = (pi.clone(), s.pow(j) % &m);
        let a = at_prime(square, &point, &m) * at_prime(den, &point, &m).modinv(&m).unwrap() % &m;
        let residue = i64::try_from(&a % p).unwrap().rem_euclid(p);
        if j == 1 && trace_power(residue, (p - 1) / 2, p) != 1 {
            sign = -1;
        }
        let seed = trace_power(sign * residue, (p + 1) / 4, p);
        let z = lift_root(Z::from(seed), p, |x| (x * x - &a * sign, 2 * x));
        let y = at_prime(norm, &point, &m) * z.modinv(&m).unwrap() % &m;
        eval.push((z, y));
    }
    let factor = ((&pi - &bar) * 11i64).modinv(&m).unwrap();
    let mut rows = vec![vec![Z::from(0); 20]; 10];
    for (j, (x, y)) in eval.iter().enumerate() {
        for i in 0..10 {
            let weight = |r: usize| s.pow(((11 - i) * r % 11) as u32) - s.pow((r % 11) as u32);
            let a = weight(j + 1) * x;
            let b = weight(10 - j) * y;
            rows[j][2 * i] = (&pi * &b - &bar * &a) * &factor % &m;
            rows[j][2 * i + 1] = (&a - &b) * &factor % &m;
        }
    }
    for mask in 0..512usize {
        let mut x = Vec::new();
        for i in 0..20 {
            let a = rows
                .iter()
                .enumerate()
                .map(|(k, r)| {
                    if mask & (1 << k) == 0 {
                        r[i].clone()
                    } else {
                        -&r[i]
                    }
                })
                .sum::<Z>();
            let v = ((a % &m + &m + (&m >> 1usize)) % &m) - (&m >> 1usize);
            if v.bits() > 500 {
                break;
            }
            x.push(v);
        }
        if x.len() == 20 && cm_product(&x, &cm_reflect(&x, 1)) == norm {
            assert_eq!(
                cm_product(&cm_product(&x, &x), den),
                square.iter().map(|z| z * sign).collect::<Vec<_>>()
            );
            println!(
                "{}",
                serde_json::json!({"p":p,"mask":mask,"sign":sign,"generator":x.iter().map(|z|z.to_string()).collect::<Vec<_>>()})
            );
            return x;
        }
    }
    panic!("no exact norm witness");
}
fn horizontal_return() -> Vec<Z> {
    let d = expand_real([-14, -5, -12, -37, -31, 2, 10, 6, 5, 5]);
    let norm = cm_power(d, 55);
    let mut t = short_unit(1, 1);
    t[0] = [5, 2];
    let den = cm_power(t, 55);
    let square = cm_product(&norm, &cm_reflect(&return55(), 2));
    let z = interpolate_root(&square, &den, &norm);
    let r = roots55()
        .into_iter()
        .find(|(p, s)| p % 23 == Z::from(11) && s % 23 == Z::from(9))
        .unwrap();
    assert_eq!(at_prime(&z, &r, &Z::from(23).pow(55)), Z::from(0));
    z
}
#[test]
fn cm19_normalized_return() {
    let z = horizontal_return();
    let parts = exceptional_components(&positive_geometric(REAL_WITNESS));
    let v = graph_ratio(reduce55(&z, EXCEPTIONAL), &parts);
    let r = extension_product(v, orbit_power([4175, 0], 55));
    assert_eq!(extension_norm(r), 1);
    assert_eq!(orbit_power(r, 2), [10691, 18369]);
    let k = (1..=19184).find(|&i| orbit_power(r, i) == [1, 0]).unwrap();
    let j = (1..=1744)
        .find(|&i| orbit_power(r, 11 * i) == [1, 0])
        .unwrap();
    assert_eq!(j, 1744);
    let m = TRACE_SIZE;
    let action = cyclo_evaluate(reduce55(&z, m)).rem_euclid(m);
    let corrected = action * trace_power(hb_reduced_unit().0, 55, m) % m;
    assert_eq!(gcd(Z::from(corrected), Z::from(m)), Z::from(1));
    let exact = trace_power(corrected, k, m);
    println!(
        "{}",
        serde_json::json!({"return":v,"corrected_ratio":r,"graph_steps":55*k,"class_steps":55*j,"generator_action":action,"corrected_action":corrected,"corrected_order":dual_period(corrected).0,"exact_action":exact,"exact_period":dual_period(exact).0})
    );
}
