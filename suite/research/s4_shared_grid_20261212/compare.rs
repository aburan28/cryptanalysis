//! Finite grid experiment. Only the experiment fixtures below are used.
mod closure;
use cryptanalysis_suite::cryptanalysis::f4_fp::{
    self as gb, addmod, mulmod, with_field_op_counting as counted, F4Options, Ordering, Poly,
};
use std::collections::{BTreeMap, BTreeSet};
const ORDER: Ordering = Ordering::Grevlex;
type Exp = [u32; 3];
type P = BTreeMap<Exp, u64>;
type Point = [u64; 3];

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
fn raw_domain(domain: &[u64], p: u64) -> Vec<Poly> {
    (0..3)
        .map(|i| {
            external(
                &domain
                    .iter()
                    .fold(con(1), |g, &d| mul(&g, &sub(&var(i), &con(d), p), p)),
            )
        })
        .collect()
}
fn hasse(d: u64, p: u64) -> [P; 3] {
    // [T^k] ((d+T)^3-u(d+T)^2+v(d+T)-r), k=0,1,2.
    let [u, v, r] = [var(0), var(1), var(2)];
    let d2 = mulmod(d, d, p);
    [
        sub(
            &sum(
                &sub(&con(mulmod(d2, d, p)), &scale(&u, d2, p), p),
                &scale(&v, d, p),
                p,
            ),
            &r,
            p,
        ),
        sum(
            &sub(&con(mulmod(3, d2, p)), &scale(&u, mulmod(2, d, p), p), p),
            &v,
            p,
        ),
        sub(&con(mulmod(3, d, p)), &u, p),
    ]
}
fn degree(e: &[u32]) -> u32 {
    e.iter().sum()
}
fn multisets(domain: &[u64], p: u64) -> Vec<Poly> {
    let w = domain.len();
    let h: Vec<_> = domain.iter().map(|&d| hasse(d, p)).collect();
    // An unordered pair of indices with w as a dummy encodes |k|<=2.
    // Eliminate previously seen degree-w pivots as each row arrives.
    let mut rows = Vec::new();
    for j in 0..=w {
        for i in 0..=j {
            let mut g = con(1);
            for (s, a) in h.iter().enumerate() {
                g = mul(&g, &a[usize::from(s == i) + usize::from(s == j)], p);
            }
            let rem = gb::reduce(&external(&g), &rows, p, ORDER);
            assert!(!rem.is_empty() && degree(&rem[0].0) == w as u32);
            rows.push(gb::normalise(&rem, p, ORDER));
        }
    }
    let heads = rows.iter().map(|g| &g[0].0).collect::<BTreeSet<_>>();
    assert_eq!(heads.len(), (w + 1) * (w + 2) / 2);
    rows
}
// Enumeration and all other checks run outside the counted regions.
fn eval(g: &Poly, pt: Point, p: u64) -> u64 {
    g.iter().fold(0, |acc, (e, c)| {
        let mut v = *c;
        for (&n, x) in e.iter().zip(pt) {
            for _ in 0..n {
                v = v * x % p;
            }
        }
        (acc + v) % p
    })
}
fn elementary([x, y, z]: Point, p: u64) -> Point {
    [(x + y + z) % p, (x * y + x * z + y * z) % p, x * y * z % p]
}
// Recover a monic cubic's roots, counting repeats by synthetic division.
fn expand(sol: &BTreeSet<Point>, domain: &[u64], p: u64) -> BTreeSet<Point> {
    let mut all = BTreeSet::new();
    for &[u, v, r] in sol {
        let mut h = vec![1, (p - u) % p, v, (p - r) % p];
        let mut roots = Vec::new();
        for &d in domain {
            while h.len() > 1 {
                let mut q = vec![1];
                for &c in &h[1..] {
                    q.push((q.last().unwrap() * d + c) % p);
                }
                if q.pop() != Some(0) {
                    break;
                }
                roots.push(d);
                h = q;
            }
        }
        assert_eq!(h, [1]);
        for i in 0..3 {
            for j in 0..3 {
                if i != j {
                    all.insert([roots[i], roots[j], roots[3 - i - j]]);
                }
            }
        }
    }
    all
}
fn footprint(b: &[Poly], w: u32) -> usize {
    let standard = |e: Exp| !b.iter().any(|f| f[0].0.iter().zip(e).all(|(&a, t)| a <= t));
    for i in 0..3 {
        let mut e = [0; 3];
        e[i] = w;
        assert!(!standard(e));
    }
    let mut n = 0;
    for i in 0..w {
        for j in 0..w {
            for k in 0..w {
                n += usize::from(standard([i, j, k]));
            }
        }
    }
    n
}
fn trial(p: u64, d: &[u64], t: u64, sym: bool, bounded: bool) {
    let w = d.len();
    assert!(w >= 5 && d.windows(2).all(|a| a[0] < a[1]) && d[w - 1] < p);
    assert!(p > 3 && p != 31 && (2..p).all(|v| !p.is_multiple_of(v)));
    let mode = if sym { "multiset" } else { "ordered" };
    let (mut input, setup) = counted(|| {
        if sym {
            multisets(d, p)
        } else {
            raw_domain(d, p)
        }
    });
    let (target, build) = counted(|| {
        let f = s4(t, p);
        external(&if sym { symmetric(f, p) } else { f })
    });
    let raw = external(&s4(t, p));
    assert_eq!(
        raw.iter()
            .filter(|(e, _)| degree(e) >= 12)
            .collect::<Vec<_>>(),
        [&(vec![4, 4, 4], 1)]
    );
    assert_eq!(
        target.iter().map(|(e, _)| degree(e)).max(),
        Some(if sym { 4 } else { 12 })
    );
    let mut solutions = BTreeSet::new();
    let mut orbits = BTreeSet::new();
    let mut ordered_points = BTreeSet::new();
    let mut repeated = 0;
    for &x in d {
        for &y in d {
            for &z in d {
                let pt = [x, y, z];
                let e = elementary(pt, p);
                let value = eval(&raw, pt, p);
                let u = if sym { e } else { pt };
                assert_eq!(value, eval(&target, u, p));
                if x <= y && y <= z {
                    assert!(orbits.insert(e));
                    if sym {
                        assert!(input.iter().all(|f| eval(f, u, p) == 0));
                    }
                }
                if value == 0 {
                    ordered_points.insert(pt);
                    repeated += usize::from(x == y || y == z || x == z);
                    solutions.insert(u);
                }
            }
        }
    }
    assert_eq!(orbits.len(), w * (w + 1) * (w + 2) / 6);
    let ordered = ordered_points.len();
    if sym {
        assert_eq!(expand(&solutions, d, p), ordered_points);
    }
    input.push(target);
    let opts = F4Options::new(ORDER, 4 * (w as u32).max(12));
    let (r, solve) = counted(|| gb::f4(&input, 3, p, &opts));
    assert!(!r.timed_out && r.staircase_at_stop.is_none() && r.pairs_above_bound == 0);
    assert_eq!(r.inconsistent, solutions.is_empty());
    assert!(solutions
        .iter()
        .all(|&pt| r.basis.iter().all(|g| eval(g, pt, p) == 0)));
    assert_eq!(footprint(&r.basis, w as u32), solutions.len());
    if bounded {
        let (q, grid) = input.split_last().unwrap();
        let (cert, ops) = counted(|| closure::compute(grid, q, w as u32, p));
        assert_eq!(cert.basis, r.basis);
        assert_eq!(cert.columns - cert.rank, solutions.len());
        assert_eq!(
            cert.rows_tried,
            grid.len() + 1 + 3 * (orbits.len() - solutions.len())
        );
        let cost = |x: gb::FieldOpCounts| x.field_adds + x.field_muls;
        let prep = cost(setup) + cost(build);
        println!(
            "{p}\t{t}\t{w}\t{ordered}\t{repeated}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{prep}\t{}\t{}",
            solutions.len(),
            cert.columns,
            cert.rank,
            cert.rows_tried,
            ops.field_adds,
            ops.field_muls,
            ops.field_inversions,
            prep + cost(ops),
            prep + cost(solve)
        );
        return;
    }
    let reg = if sym { w } else { 2 * w + 2 };
    let mut total = 0;
    print!(
        "{p}\t{t}\t{w}\t{mode}\t{reg}\t{ordered}\t{repeated}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        solutions.len(),
        input.len(),
        r.solving_degree_max,
        r.degree_reached,
        r.max_rows,
        r.max_cols,
        r.max_cols_to_solution
    );
    for c in [setup, build, solve] {
        print!(
            "\t{}\t{}\t{}",
            c.field_adds, c.field_muls, c.field_inversions
        );
        total += c.field_adds + c.field_muls;
    }
    println!("\t{total}");
}
const DOMAIN: [u64; 14] = [0, 1, 3, 4, 5, 6, 7, 9, 11, 12, 13, 17, 18, 19];

fn main() -> Result<(), String> {
    let mut args = std::env::args().skip(1).peekable();
    let bounded = args.next_if(|arg| arg == "--closure").is_some();
    let args: Vec<_> = args.collect();
    let controls = args == ["controls"];
    let cases = if args.is_empty() {
        vec![5, 6, 7, 8, 9, 10, 12, 14]
    } else if controls {
        Vec::new()
    } else {
        args.iter()
            .map(|arg| {
                arg.parse::<usize>()
                    .ok()
                    .filter(|w| (5..=DOMAIN.len()).contains(w))
                    .ok_or_else(|| {
                        format!("expected controls or a width in 5..=14, received {arg:?}")
                    })
            })
            .collect::<Result<Vec<_>, _>>()?
    };
    if bounded {
        println!("p\tt\tw\tordered\trepeated_ordered\tquotient_dim\tcolumns\trank\trows_tried\tclosure_add\tclosure_mul\tclosure_inv\tprep\tadd_mul_total\tmultiset_f4_total");
    } else {
        println!("p\tt\tw\tmode\ttop_reg\tordered\trepeated_ordered\tquotient_dim\tinputs\tproductive_pair_degree\tmax_pair_degree\tpeak_rows\tpeak_cols\tcols_to_solution\tgrid_add\tgrid_mul\tgrid_inv\ttarget_add\ttarget_mul\ttarget_inv\tf4_add\tf4_mul\tf4_inv\tadd_mul_total");
    }
    if controls {
        for (p, t, w) in [
            (7, 3, 6),
            (11, 4, 7),
            (17, 10, 8),
            (101, 17, 8),
            (1009, 123, 7),
            (1009, 456, 6),
        ] {
            let d: Vec<_> = (0..w).collect();
            if !bounded {
                trial(p, &d, t, false, false);
            }
            trial(p, &d, t, true, bounded);
        }
        return Ok(());
    }
    for w in cases {
        trial(23, &DOMAIN[..w], 0, true, bounded);
        if !bounded {
            trial(23, &DOMAIN[..w], 0, false, false);
        }
    }
    Ok(())
}

#[test]
fn repeated_and_empty_grid_agree_with_f4() {
    trial(23, &DOMAIN[..5], 0, true, true);
    trial(1009, &[0, 1, 2, 3, 4, 5], 456, true, true);
}
