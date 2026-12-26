//! Direct divisibility witness on the fixed CM19 curve over F_(7^11).
use serde_json::json;
const SIZE: i64 = 7i64.pow(11);
type Element = [i64; 11];
type Point = Option<(Element, Element)>;
#[derive(Clone, Copy)]
struct Field {
    a: i64,
    b: i64,
}

fn digits(mut n: i64) -> Element {
    std::array::from_fn(|_| {
        let x = n % 7;
        n /= 7;
        x
    })
}
fn plus(x: Element, y: Element) -> Element {
    charge(1);
    std::array::from_fn(|i| (x[i] + y[i]) % 7)
}
fn scale(n: i64, x: Element) -> Element {
    charge(2);
    x.map(|v| (n * v).rem_euclid(7))
}
impl Field {
    fn mul(self, x: Element, y: Element) -> Element {
        charge(0);
        let mut p = [0; 21];
        for (i, u) in x.iter().enumerate() {
            for (j, v) in y.iter().enumerate() {
                p[i + j] += u * v;
            }
        }
        // X^11 = aX+b. No product has degree above 20.
        for i in 11..=20 {
            p[i - 10] += self.a * p[i];
            p[i - 11] += self.b * p[i];
        }
        std::array::from_fn(|i| p[i] % 7)
    }
    fn pow(self, mut x: Element, mut n: i64) -> Element {
        let mut y = digits(1);
        while n > 0 {
            if n % 2 == 1 {
                y = self.mul(y, x);
            }
            x = self.mul(x, x);
            n /= 2;
        }
        y
    }
    fn irreducible(self) -> bool {
        // Factors of X^(7^11)-X have degree one or eleven.
        self.pow(digits(7), SIZE) == digits(7)
            && (0..7i64).all(|x| (x.pow(11) - self.a * x - self.b) % 7 != 0)
    }
    fn rhs(self, x: Element) -> Element {
        plus(self.pow(x, 3), plus(scale(2, x), digits(6)))
    }
    fn checked(self, x: Element, y: Element) -> Point {
        assert_eq!(self.mul(y, y), self.rhs(x));
        Some((x, y))
    }
    fn pi(self, p: Point) -> Point {
        let (x, y) = p?;
        self.checked(self.seventh(x), self.seventh(y))
    }
    fn add(self, p: Point, q: Point) -> Point {
        charge(3);
        let (Some((x, y)), Some((u, v))) = (p, q) else {
            return p.or(q);
        };
        if x == u && plus(y, v) == digits(0) {
            return None;
        }
        let (n, d) = if x == u {
            assert_eq!(y, v);
            (plus(scale(3, self.mul(x, x)), digits(2)), scale(2, y))
        } else {
            (plus(v, scale(-1, y)), plus(u, scale(-1, x)))
        };
        let slope = self.mul(n, self.denominator_inverse(d));
        assert_eq!(self.mul(slope, d), n);
        let z = plus(self.mul(slope, slope), scale(-1, plus(x, u)));
        self.checked(
            z,
            plus(self.mul(slope, plus(x, scale(-1, z))), scale(-1, y)),
        )
    }
    fn times(self, mut n: i64, mut p: Point) -> Point {
        let mut r = None;
        while n > 0 {
            if n % 2 == 1 {
                r = self.add(r, p);
            }
            p = self.add(p, p);
            n /= 2;
        }
        r
    }
}

#[test]
fn cm19_eleven_obstruction() {
    let f = (1..7)
        .flat_map(|a| (1..7).map(move |b| Field { a, b }))
        .find(|f| f.irreducible())
        .unwrap();
    let (mut prev, mut curr) = (2i64, -3i64);
    for _ in 2..=11 {
        (prev, curr) = (curr, -3 * curr - 7 * prev);
    }
    let order = SIZE + 1 - curr;
    assert_eq!(order % 121, 0);
    let cofactor = order / 121;
    assert_ne!(cofactor % 11, 0);
    let (index, s) = (0..128)
        .find_map(|i| {
            let x = digits(i);
            let r = f.rhs(x);
            let y = f.pow(r, (SIZE + 1) / 4);
            if f.mul(y, y) != r {
                return None;
            }
            let s = f.times(cofactor, f.checked(x, y));
            f.times(11, s).map(|_| (i, s))
        })
        .expect("no witness in fixed range");
    let mut points = vec![None];
    for i in 1..=121 {
        let p = f.add(points[i - 1], s);
        assert_eq!(p.is_none(), i == 121);
        assert_eq!(p, f.times(i as i64, s));
        points.push(p);
    }
    let mut fixed = 0;
    for (i, &p) in points[..121].iter().enumerate() {
        let mut q = p;
        let mut tr = None;
        for _ in 0..11 {
            tr = f.add(tr, q);
            q = f.pi(q);
        }
        assert_eq!(q, p);
        assert_eq!(f.pi(p), points[23 * i % 121]);
        assert_eq!(tr, points[11 * i % 121]);
        assert_eq!(f.pi(p) == p, i % 11 == 0);
        fixed += usize::from(f.pi(p) == p);
    }
    assert_eq!(fixed, 11);
    println!(
        "{}",
        json!({"a":f.a,"b":f.b,"order":order,"cofactor":cofactor,"index":index,"S":s,"eleven_S":points[11],"fixed":fixed,"checked":121})
    );
}

// Companion arithmetic only. The columns are the images of 1 and pi.
type Matrix = [i64; 4];
const ID: Matrix = [1, 0, 0, 1];
const PI: Matrix = [0, -7, 1, -3];

fn product([a, b, c, d]: Matrix, [e, f, g, h]: Matrix, n: i64) -> Matrix {
    [a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h].map(|x| x.rem_euclid(n))
}
fn power(mut a: Matrix, mut k: i64, n: i64) -> Matrix {
    let mut r = ID;
    while k > 0 {
        if k % 2 == 1 {
            r = product(r, a, n);
        }
        a = product(a, a, n);
        k /= 2;
    }
    r
}
fn root(mut r: i64, n: i64) -> i64 {
    let mut m = 11;
    while m < n {
        let lifts: Vec<_> = (0..11)
            .map(|i| r + i * m)
            .filter(|x| (x * x + 3 * x + 7) % (11 * m) == 0)
            .collect();
        assert_eq!(lifts.len(), 1);
        r = lifts[0];
        m *= 11;
    }
    r
}
#[test]
fn cm19_minimum_exponent() {
    for v in 0..=6 {
        let d = 11i64.pow(v);
        let exponent = 11 * d;
        let n = 11 * exponent;
        let g = power(PI, d, n);
        let [a, b, c, h] = g;
        let det = ((a - 1) * (h - 1) - b * c).rem_euclid(n);
        assert_eq!(det % exponent, 0);
        assert_ne!(det, 0);
        let column = |r: i64| [r + 3, 0, 1, 0];
        let l = root(1, n);
        let s = column(l);
        let t = column(root(7, n));
        let reduce = |x: Matrix| x.map(|z| z.rem_euclid(exponent));
        assert_eq!(product(PI, s, n), s.map(|z| z * l % n));
        assert_eq!(product(g, s, exponent), reduce(s));
        assert_ne!(product(g, s, n), s);
        assert_ne!(product(g, t, 11), t.map(|z| z % 11));
        for u in [1, 2, 5, 10, 13] {
            let whole = power(PI, d * u, n);
            assert_eq!(product(whole, s, exponent), reduce(s));
            assert_ne!(product(whole, s, n), s);
            let mut trace = [0; 4];
            for _ in 0..u {
                let next = product(g, trace, n);
                trace = std::array::from_fn(|i| (next[i] + ID[i]) % n);
            }
            let inv = (0..u)
                .map(|i| 1 + i * exponent)
                .find(|x| x % u == 0)
                .unwrap()
                / u;
            let projection = trace.map(|x| x * inv % exponent);
            assert_eq!(product(projection, s, exponent), reduce(s));
            assert_eq!(product(whole, t, 11) == t.map(|x| x % 11), u == 10);
            if u == 10 {
                let other = t.map(|x| x * d % exponent);
                assert_ne!(other, [0; 4]);
                assert_eq!(product(projection, other, exponent), [0; 4]);
            }
        }
        println!(
            "{}",
            json!({"v":v,"degree":d,"exponent":exponent,"det_next_digit":det/exponent,"lift":l,"multipliers":[1,2,5,10,13]})
        );
    }
}

#[test]
fn cm19_intermediate_domains() {
    use std::collections::BTreeSet;
    let l = root(1, 121);
    let r = root(7, 121);
    assert_eq!(power(PI, 110, 121), ID);
    assert_ne!(power(PI, 11, 121), ID);
    // In the quotient by <(11,0)> the kernel of second projection
    // has prime order. Each subgroup is cyclic or includes this kernel.
    let mut domains = BTreeSet::new();
    for i in 0..11 {
        for j in 0..121 {
            let line: BTreeSet<_> = (0..121).map(|t| (t * i % 11, t * j % 121)).collect();
            domains.insert(line);
            let step = if j == 0 {
                121
            } else if j % 11 == 0 {
                11
            } else {
                1
            };
            let full = (0..11)
                .flat_map(|x| (0..121).step_by(step).map(move |y| (x, y)))
                .collect();
            domains.insert(full);
        }
    }
    assert_eq!(domains.len(), 26);
    let mut totals = [[0; 2]; 2];
    let mut max = [0; 2];
    for sub in domains {
        let stable = sub
            .iter()
            .all(|&(x, y)| sub.contains(&(l * x % 11, r * y % 121)));
        let div = sub.iter().find(|&&(x, y)| x == 1 && y % 11 == 0);
        if let Some(&(x, y)) = div {
            assert_eq!((11 * x % 121, 11 * y % 121), (11, 0));
        }
        let slope = (0..11).find(|&k| sub.iter().all(|&(x, y)| (x - k * y) % 11 == 0));
        assert_eq!(slope.is_some(), div.is_none());
        let size = 11 * sub.len();
        if let Some(k) = slope {
            let retract = |x: i64, y: i64| (x - k * y).rem_euclid(121);
            for &(x, y) in &sub {
                for t in 0..11 {
                    let p = x + 11 * t;
                    let z = retract(p, y);
                    assert_eq!(z % 11, 0);
                    assert_eq!(retract(z, 0), z);
                    assert_eq!(retract(11 * t, 0), 11 * t);
                }
            }
            assert!(size <= 1331);
            max[usize::from(stable)] += usize::from(size == 1331);
        }
        totals[usize::from(stable)][usize::from(slope.is_some())] += 1;
        println!(
            "{}",
            json!({"domain_size":size,"stable":stable,"slope":slope,"division":div})
        );
    }
    assert_eq!(totals, [[10, 10], [3, 3]]);
    assert_eq!(max, [10, 1]);
}

type Cost = [u64; 4];
thread_local! {
    static COST: std::cell::Cell<Cost> = const { std::cell::Cell::new([0;4]) };
}
fn charge(i: usize) {
    let mut cost = COST.get();
    cost[i] += 1;
    COST.set(cost);
}
fn take_cost() -> Cost {
    COST.replace([0; 4])
}

fn admission(f: Field, p: Point, k: i64, trace_first: bool) -> Option<Point> {
    if trace_first {
        let mut q = p;
        let mut tr = p;
        for _ in 1..11 {
            q = f.pi(q);
            tr = f.add(tr, q);
        }
        if tr.is_some() {
            return None;
        }
    }
    let z = f.times(k, p);
    let rational = z.is_none_or(|(x, y)| x[1..] == [0; 10] && y[1..] == [0; 10]);
    if trace_first {
        assert!(rational);
    }
    rational.then_some(z)
}

fn coordinate_panel(arm: Arm) -> (u64, Cost, Cost, Cost, Cost) {
    measure_panel(arm, false)
}
fn measure_panel(arm: Arm, fresh: bool) -> (u64, Cost, Cost, Cost, Cost) {
    take_cost();
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let a = 16_341_293;
    let k = a * (1..11).find(|v| v * a % 11 == 1).unwrap();
    let coeff = match arm {
        Arm::ShortQuotient | Arm::Quotient => Some(quotient(a)),
        _ => None,
    };
    let setup = take_cost();
    let (panel, inputs) = panel_inputs(f, fresh);
    let mut totals = [[0; 4]; 2];
    let mut counts = [0; 2];
    for (i, expected, _, input) in inputs {
        let answer = match arm {
            Arm::TreeNine => tree_nine(f, input),
            Arm::TenFirst | Arm::TenSecond => ten_tree(f, input, arm),
            Arm::CachedSeven
            | Arm::Reordered
            | Arm::EqualSeven
            | Arm::EqualQuotient
            | Arm::SharedSeven
            | Arm::SharedTen => cached_seven(f, input, arm),
            Arm::Seven | Arm::TraceSeven => seven_admit(f, input, arm == Arm::TraceSeven),
            Arm::Project if fresh => {
                let z = leading(f, k, input);
                z.is_none_or(|(x, y)| x[1..] == [0; 10] && y[1..] == [0; 10])
                    .then_some(z)
            }
            Arm::Project | Arm::Trace => admission(f, input, k, arm == Arm::Trace),
            _ => short_admit(f, input, k, arm, coeff, fresh),
        };
        let delta = take_cost();
        assert_eq!(answer, (i % 11 == 0).then_some(expected));
        let row = usize::from(answer.is_some());
        counts[row] += 1;
        for (sum, n) in totals[row].iter_mut().zip(delta) {
            *sum += n;
        }
    }
    assert_eq!(counts, if fresh { [330, 33] } else { [220, 22] });
    let total: Cost = std::array::from_fn(|i| setup[i] + panel[i] + totals[0][i] + totals[1][i]);
    println!(
        "{}",
        json!({"fresh":fresh,"arm":format!("{arm:?}"),"coeff":coeff,"k":k,"setup":setup,"fixture":panel,"rejected":totals[0],"accepted":totals[1],"counts":counts,"total":total})
    );
    (total[0], setup, panel, totals[0], totals[1])
}

#[test]
fn cm19_admission() {
    let project = coordinate_panel(Arm::Project);
    let trace = coordinate_panel(Arm::Trace);
    assert_eq!(project, coordinate_panel(Arm::Project));
    assert_eq!((project.1, project.2), (trace.1, trace.2));
    println!(
        "{}",
        json!({"trace_saves_multiplications":trace.0<project.0})
    );
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Arm {
    Project,
    Trace,
    Short,
    ShortQuotient,
    Seven,
    TraceSeven,
    CachedSeven,
    Reordered,
    EqualSeven,
    EqualQuotient,
    SharedSeven,
    SharedTen,
    TreeNine,
    TenFirst,
    TenSecond,
    Quotient,
}

fn quotient(norm: i64) -> [i64; 3] {
    let (mut x, mut y) = (0i64, 0i64);
    for _ in 0..11 {
        (x, y) = (1 - 7 * y, x - 3 * y);
    }
    let b = -(x + y) / 11;
    let a = y + 4 * b;
    assert_eq!((-a - 7 * b, a - 4 * b), (x, y));
    assert_eq!(a * a - 3 * a * b + 7 * b * b, norm);
    let inv = (1..11).find(|i| ((a + b) * i).rem_euclid(11) == 1).unwrap();
    [a, b, inv]
}

fn short_admit(
    f: Field,
    p: Point,
    k: i64,
    arm: Arm,
    coeff: Option<[i64; 3]>,
    fresh: bool,
) -> Option<Point> {
    let pi = f.pi(p);
    if arm != Arm::Quotient {
        let shift = |q, n| (0..n).fold(q, |t, _| f.pi(t));
        let two = f.add(p, pi);
        let four = f.add(two, shift(two, 2));
        let five = f.add(p, f.pi(four));
        let ten = f.add(five, shift(five, 5));
        if f.add(p, f.pi(ten)).is_some() {
            return None;
        }
    }
    let Some([a, b, inv]) = coeff else {
        return Some(if fresh {
            leading(f, k, p)
        } else {
            f.times(k, p)
        });
    };
    let z = apply_quotient(f, p, pi, a, b, fresh);
    if z.is_some_and(|(x, y)| x[1..] != [0; 10] || y[1..] != [0; 10]) {
        assert_eq!(arm, Arm::Quotient);
        return None;
    }
    Some(if fresh {
        assert_eq!(inv, 2);
        f.add(z, z)
    } else {
        f.times(inv, z)
    })
}

fn apply_quotient(f: Field, p: Point, pi: Point, a: i64, b: i64, fresh: bool) -> Point {
    let signed = |q: Point, v: i64| {
        if v < 0 {
            q.map(|(x, y)| (x, scale(-1, y)))
        } else {
            q
        }
    };
    let u = signed(p, a);
    let v = signed(pi, b);
    let table = [None, u, v, f.add(u, v)];
    let width = (a.unsigned_abs() | b.unsigned_abs()).ilog2();
    let mut z = if fresh {
        assert!(a > b && b >= 0 && a >> width == 1 && b >> width == 0);
        u
    } else {
        None
    };
    for i in (0..width + u32::from(!fresh)).rev() {
        z = f.add(z, z);
        let index = ((a.unsigned_abs() >> i) & 1) + 2 * ((b.unsigned_abs() >> i) & 1);
        if index != 0 {
            z = f.add(z, table[index as usize]);
        }
    }
    z
}

#[test]
fn cm19_short_trace() {
    let trace = coordinate_panel(Arm::Trace);
    let short = coordinate_panel(Arm::Short);
    let combined = coordinate_panel(Arm::ShortQuotient);
    let direct = coordinate_panel(Arm::Quotient);
    assert_eq!(short, coordinate_panel(Arm::Short));
    assert_eq!(short.3, combined.3);
    for row in [short, combined, direct] {
        assert_eq!((row.1, row.2), (trace.1, trace.2));
    }
    println!("{}", json!({"short_saves_rejected":short.3[0]<trace.3[0]}));
}

fn leading(f: Field, k: i64, p: Point) -> Point {
    let mut r = p;
    for i in (0..k.ilog2()).rev() {
        r = f.add(r, r);
        if (k >> i) & 1 != 0 {
            r = f.add(r, p);
        }
    }
    r
}

#[test]
fn cm19_fresh_translations() {
    let scalar = measure_panel(Arm::Project, true);
    let trace = measure_panel(Arm::Short, true);
    let combined = measure_panel(Arm::ShortQuotient, true);
    let direct = measure_panel(Arm::Quotient, true);
    assert_eq!(scalar, measure_panel(Arm::Project, true));
    for row in [trace, combined, direct] {
        assert_eq!((scalar.1, scalar.2), (row.1, row.2));
    }
    assert_eq!(trace.3, combined.3);
    println!(
        "{}",
        json!({"direct_lowest_accepted":([scalar,trace,combined].iter().all(|row|row.4[0]>direct.4[0]))})
    );
}

// Arithmetic in Z[pi] modulo n. Here 11^15 is the largest modulus,
// so even the unreduced quadratic products are well within i128.
fn ring_mul([a, b]: [i128; 2], [c, d]: [i128; 2], n: i128) -> [i128; 2] {
    [a * c - 7 * b * d, a * d + b * c - 3 * b * d].map(|x| x.rem_euclid(n))
}
fn ring_power(mut e: i64, n: i128) -> [i128; 2] {
    let mut r = [1, 0];
    let mut x = [0, 1];
    while e > 0 {
        if e % 2 == 1 {
            r = ring_mul(r, x, n);
        }
        x = ring_mul(x, x, n);
        e /= 2;
    }
    r
}
fn divide_delta([x, y]: [i128; 2], n: i128) -> [i128; 2] {
    assert_eq!((x + y) % 11, 0);
    let b = -(x + y) / 11;
    let q = [y + 4 * b, b].map(|z| z.rem_euclid(n / 11));
    assert_eq!(
        ring_mul(q, [-1, 1], n / 11),
        [x, y].map(|z| z.rem_euclid(n / 11))
    );
    q
}

#[test]
fn cm19_extension_quotient() {
    for v in 0..=6 {
        let d = 11i64.pow(v);
        let m = 11 * d;
        let l = root(1, m);
        let r = root(7, m);
        for u in [1, 2, 5, 10, 13] {
            let e = d * u;
            let mut n = 11i128.pow(2 * v + 3);
            let mut q = ring_power(e, n);
            q[0] -= 1;
            let mut single = None;
            for j in 0..=v {
                q = divide_delta(q, n);
                n /= 11;
                if j == 1 {
                    single = Some((q[0] + q[1]) % 11);
                    if v >= 2 {
                        assert_eq!(single, Some(0));
                    }
                }
            }
            if e == 11 {
                assert_eq!(q, [4535 % n, 388 % n]);
            }
            let [a, b] = q.map(|z| (z % m as i128) as i64);
            let unit = (a + b) % 11;
            assert_ne!(unit, 0);
            let inv = (1..11).find(|k| k * unit % 11 == 1).unwrap();
            let col = |x: i64| [x + 3, 0, 1, 0];
            let matrix = [a, -7 * b, b, a - 3 * b];
            let fixed = power(PI, e, m);
            assert_eq!(product(fixed, col(l), m), col(l).map(|z| z % m));
            let image = product(matrix, col(l), m);
            assert_ne!(image[2] % 11, 0);
            for j in 0..=v + 1 {
                let scale = m / 11i64.pow(j);
                let output = image.map(|z| z * scale % m);
                assert_eq!(product(PI, output, m) == output, j <= 1);
                if j <= 1 {
                    assert_eq!(output.map(|z| inv * z % m), col(l).map(|z| z * scale % m));
                }
            }
            let mut level = 0;
            for j in 0..=v + 1 {
                let scale = m / 11i64.pow(j);
                let other = col(r).map(|z| z * scale % m);
                let rational = product(fixed, other, m) == other;
                assert_eq!(product(matrix, other, m) == [0; 4], rational);
                if rational {
                    level = j;
                }
            }
            assert_eq!(level, if u == 10 { v + 1 } else { 0 });
            println!(
                "{}",
                json!({"degree":e,"v":v,"unit":unit,"inverse":inv,"mu_level":level,"single":single.map(|x|x as i64)})
            );
        }
    }
}

#[test]
fn cm19_normalization_degree() {
    use super::elliptic_a::{add_base, mul_base, points};
    let ps = points();
    let [x, y, inv] = quotient(16_341_293);
    assert_eq!(inv, 2);
    let mut cheaper = 0;
    for residue in 1..11 {
        let mut by_norm = Vec::new();
        let mut by_matrix = Vec::new();
        for b in -2i64..=2 {
            for a in -8i64..=8 {
                let norm = a * a - 3 * a * b + 7 * b * b;
                assert_eq!(4 * norm, (2 * a - 3 * b).pow(2) + 19 * b * b);
                if norm <= 25 && (a + b).rem_euclid(11) == residue {
                    by_norm.push((norm, a, b));
                }
            }
        }
        for a in -25i64..=25 {
            for b in -25i64..=25 {
                let [m, n, r, s] = [a, -7 * b, b, a - 3 * b];
                let degree = m * s - n * r;
                if (m + r).rem_euclid(11) != residue {
                    continue;
                }
                if degree <= 25 {
                    by_matrix.push((degree, a, b));
                }
                if degree < 4 {
                    cheaper += 1;
                    for &p in &ps {
                        let q = mul_base(p, ((x + y) % 11) as usize);
                        let z = add_base(
                            mul_base(q, a.rem_euclid(11) as usize),
                            mul_base(q, b.rem_euclid(11) as usize),
                        );
                        assert_eq!(z == p, p.is_none());
                    }
                }
            }
        }
        by_norm.sort();
        by_matrix.sort();
        assert_eq!(by_norm, by_matrix);
        let (minimum, a, b) = by_norm[0];
        let normalizer = (1..11).find(|t| t * residue % 11 == 1).unwrap();
        for &p in &ps {
            let q = mul_base(p, normalizer as usize);
            assert_eq!(
                add_base(
                    mul_base(q, a.rem_euclid(11) as usize),
                    mul_base(q, b.rem_euclid(11) as usize)
                ),
                p
            );
        }
        if residue == inv {
            assert_eq!(minimum, 4);
            assert_eq!(minimum * (x * x - 3 * x * y + 7 * y * y), 65_365_172);
        }
        println!(
            "{}",
            json!({"residue":residue,"minimum":minimum,"a":a,"b":b,"integer":residue.min(11-residue).pow(2)})
        );
    }
    assert_eq!(cheaper, 2);
}

#[test]
fn cm19_product_normalization() {
    use super::elliptic_a::{add_base, mul_base, points};
    let ps = points();
    let norm = |[a, b]: [i64; 2]| a * a - 3 * a * b + 7 * b * b;
    let least = |r: i64| {
        (-2i64..=2)
            .flat_map(|b| (-8i64..=8).map(move |a| [a, b]))
            .filter(|&[a, b]| (a + b).rem_euclid(11) == r)
            .min_by_key(|&x| norm(x))
            .unwrap()
    };
    for r in 1..11i64 {
        let s = (1..11).find(|k| k * r % 11 == 1).unwrap();
        let t = least(r * r % 11);
        let [a, b, c, d] = [
            [r, 0],
            [r * s - 1, 0],
            t.map(|x| x * (1 - r * s)),
            t.map(|x| x * s * (2 - r * s)),
        ];
        let det = [a[0] * d[0] - b[0] * c[0], a[0] * d[1] - b[0] * c[1]];
        assert_eq!(det, t);
        let factor = |z: [i64; 2]| (z[0] + z[1]).rem_euclid(11) as usize;
        assert_eq!([a, b, c, d].map(factor), [r as usize, 0, 0, r as usize]);
        let mut mutations = 0;
        for &p in &ps {
            for &q in &ps {
                let u = mul_base(p, s as usize);
                let v = mul_base(q, s as usize);
                let row = |x, y| add_base(mul_base(u, factor(x)), mul_base(v, factor(y)));
                assert_eq!((row(a, b), row(c, d)), (p, q));
                mutations += usize::from(row(a, [b[0] + 1, 0]) != p);
            }
        }
        assert_eq!(mutations, 110);
        println!(
            "{}",
            json!({"residue":r,"mixed":norm(t),"diagonal":norm(least(r)).pow(2),"matrix":[a,b,c,d],"mutations":mutations})
        );
        if r != 2 {
            continue;
        }
        assert_eq!(norm(t), 7);
        let f = Field { a: 1, b: 1 };
        let x = digits(9);
        let p = f.checked(x, f.pow(f.rhs(x), (SIZE + 1) / 4));
        let shift = f.times(121, p);
        let step = f.times(11, f.times(16_341_293, p));
        let mut samples = Vec::new();
        let mut expected = None;
        for _ in 0..11 {
            for offset in [None, shift] {
                let z = f.add(expected, offset);
                let w = f.add(f.times(4535, z), f.times(388, f.pi(z)));
                assert_eq!(f.pi(w), w);
                samples.push((w, expected));
            }
            expected = f.add(expected, step);
        }
        let upstream = take_cost();
        let apply = |[i, j]: [i64; 2], p: Point| {
            let signed = |v: i64, q| {
                let h = f.times(v.abs(), q);
                if v < 0 {
                    h.map(|(x, y)| (x, scale(-1, y)))
                } else {
                    h
                }
            };
            if j == 0 {
                signed(i, p)
            } else {
                f.add(signed(i, p), signed(j, f.pi(p)))
            }
        };
        let mut diagonal = [0; 4];
        let mut mixed = [0; 4];
        for &(u, p) in &samples {
            for &(v, q) in &samples {
                assert_eq!((f.add(u, u), f.add(v, v)), (p, q));
                for (sum, k) in diagonal.iter_mut().zip(take_cost()) {
                    *sum += k;
                }
                let row = |x, y| f.add(apply(x, u), apply(y, v));
                assert_eq!((row(a, b), row(c, d)), (p, q));
                for (sum, k) in mixed.iter_mut().zip(take_cost()) {
                    *sum += k;
                }
            }
        }
        println!(
            "{}",
            json!({"common":upstream,"literal":mixed,"doubling":diagonal,"pairs":samples.len().pow(2)})
        );
    }
}

#[derive(Copy, Clone, Debug, PartialEq)]
enum Order {
    Before,
    After,
    Fast,
}

fn ordered(
    f: Field,
    input: [Point; 2],
    word: &str,
    order: Order,
    coeff: [i64; 3],
) -> Option<[Point; 2]> {
    let fast = order == Order::Fast;
    let project = |p: Point| {
        if fast && p.is_none_or(|(x, y)| x[1..] == [0; 10] && y[1..] == [0; 10]) {
            Some(p)
        } else {
            short_admit(f, p, 16_341_293, Arm::Quotient, Some(coeff), true)
        }
    };
    let both = |[p, q]: [Point; 2]| project(p).zip(project(q)).map(|(x, y)| [x, y]);
    let pair = if order == Order::After {
        input
    } else {
        both(input)?
    };
    let pair = raw_history(f, pair, word, fast);
    if order == Order::After {
        both(pair)
    } else {
        Some(pair)
    }
}

fn raw_history(f: Field, mut pair: [Point; 2], word: &str, fast: bool) -> [Point; 2] {
    for bit in word.bytes() {
        let [p, q] = pair;
        let x = if bit == b'0' { q } else { p };
        let pi = if fast { x } else { f.pi(x) };
        let twice = f.add(x, x);
        let triple = f.add(twice, x);
        let v = if bit == b'0' { twice } else { x };
        let neg = f.add(pi, v).map(|(a, b)| (a, scale(-1, b)));
        pair = match bit {
            b'0' => [f.add(p, neg), triple],
            b'1' => [triple, f.add(q, neg)],
            _ => unreachable!(),
        };
    }
    pair
}

fn order_panel(order: Order) -> Vec<Cost> {
    use super::elliptic_a::{add_base, mul_base, points, EP};
    let embed = |p: EP| p.map(|(x, y)| (digits(i64::from(x)), digits(i64::from(y))));
    let oracle = |word: &str, mut p: EP, mut q: EP| {
        for bit in word.bytes() {
            (p, q) = match bit {
                b'0' => (add_base(p, mul_base(q, 8)), mul_base(q, 3)),
                b'1' => (mul_base(p, 3), add_base(q, mul_base(p, 9))),
                _ => unreachable!(),
            };
        }
        [embed(p), embed(q)]
    };
    take_cost();
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let coeff = quotient(16_341_293);
    let setup = take_cost();
    let x = digits(9);
    let seed = f.checked(x, f.pow(f.rhs(x), (SIZE + 1) / 4));
    let s = f.times(16_341_293, seed);
    let t = f.times(121, seed);
    let two = f.add(t, t);
    let st = f.add(s, t);
    let offsets = [[None, None], [t, two], [st, two], [st, f.add(s, two)]];
    let ps = points();
    assert_eq!(ps.len(), 11);
    let mut panels = Vec::new();
    for [i, j] in offsets {
        let mut inputs = Vec::new();
        for &p in &ps {
            for &q in &ps {
                inputs.push(([f.add(embed(p), i), f.add(embed(q), j)], p, q));
            }
        }
        panels.push(inputs);
    }
    let fixture = take_cost();
    let mut costs = vec![setup, fixture];
    println!(
        "{}",
        json!({"order":format!("{order:?}"),"setup":setup,"fixture":fixture})
    );
    for word in ["0", "1", "01", "10", "01010", "10101"] {
        for (index, inputs) in panels.iter().enumerate() {
            let mut counts = [0; 4];
            for &(pair, p, q) in inputs {
                let result = ordered(f, pair, word, order, coeff);
                for (sum, value) in counts.iter_mut().zip(take_cost()) {
                    *sum += value;
                }
                let expected = (index < 2).then(|| oracle(word, p, q));
                assert_eq!(result, expected);
                if word == "10101" {
                    assert_eq!(expected, (index < 2).then(|| oracle("01010", p, q)));
                }
                take_cost();
            }
            costs.push(counts);
            println!(
                "{}",
                json!({"order":format!("{order:?}"),"word":word,"panel":index,"calls":inputs.len(),"cost":counts})
            );
        }
    }
    costs
}

#[test]
fn cm19_chain_order() {
    let early = order_panel(Order::Before);
    let late = order_panel(Order::After);
    let fast = order_panel(Order::Fast);
    assert_eq!(early, order_panel(Order::Before));
    assert_eq!(&early[..2], &late[..2]);
    assert_eq!(&early[..2], &fast[..2]);
    for i in 0..6 {
        for j in [2, 3] {
            let k = 2 + 4 * i + j;
            assert_eq!(early[k], fast[k]);
            println!(
                "{}",
                json!({"index":i,"rejected":j,"early_cheaper":early[k][0]<late[k][0]})
            );
        }
    }
}

#[test]
fn cm19_erased_difference() {
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let x = digits(9);
    let seed = f.checked(x, f.pow(f.rhs(x), (SIZE + 1) / 4));
    let s = f.times(16_341_293, seed);
    let t = f.times(121, seed);
    let two = f.add(t, t);
    let st = f.add(s, t);
    let offsets = [[None, None], [t, two], [st, two], [st, f.add(s, two)]];
    let coeff = quotient(16_341_293);
    let gate = |p| short_admit(f, p, 16_341_293, Arm::Quotient, Some(coeff), true);
    let project = |[p, q]: [Point; 2]| gate(p).zip(gate(q));
    let neg = |p: Point| p.map(|(x, y)| (x, scale(-1, y)));
    let points: Vec<_> = super::elliptic_a::points()
        .into_iter()
        .map(|p| p.map(|(x, y)| (digits(i64::from(x)), digits(i64::from(y)))))
        .collect();
    for (panel, [i, j]) in offsets.into_iter().enumerate() {
        let (mut raw, mut projected, mut erased, mut rejected) = (0, 0, 0, 0);
        for &u in &points {
            for &v in &points {
                let p = f.add(u, i);
                let q = f.add(v, j);
                let a = raw_history(f, [p, q], "01010", false);
                let b = raw_history(f, [p, q], "10101", false);
                let diff = [f.add(a[0], neg(b[0])), f.add(a[1], neg(b[1]))];
                let sum = f.add(p, q);
                let double = f.add(sum, sum);
                let predicted = [
                    f.times(11, f.add(double, f.pi(q))),
                    f.times(11, neg(f.add(f.add(sum, q), f.pi(p)))),
                ];
                assert_eq!(diff, predicted);
                assert_eq!(a == b, panel == 0);
                raw += usize::from(a == b);
                match (project(a), project(b)) {
                    (Some(left), Some(right)) => {
                        assert!(panel < 2);
                        assert_eq!(left, right);
                        assert_eq!(project(diff), Some((None, None)));
                        projected += 1;
                        erased += usize::from(a != b);
                    }
                    (None, None) => {
                        assert!(panel >= 2);
                        rejected += 1;
                    }
                    _ => panic!("asymmetric admission"),
                }
            }
        }
        assert_eq!(projected + rejected, 121);
        assert_eq!(erased, if panel == 1 { 121 } else { 0 });
        println!(
            "{}",
            json!({"panel":panel,"raw":raw,"projected":projected,"erased":erased,"rejected":rejected})
        );
    }
}

const COMPLEMENT: i64 = 16_341_293;

fn complement_basis(f: Field) -> [Point; 2] {
    assert!(f.irreducible());
    let mut rem = COMPLEMENT;
    let mut primes = Vec::new();
    let mut d = 2;
    while d * d <= rem {
        if rem % d == 0 {
            primes.push(d);
            while rem % d == 0 {
                rem /= d;
            }
        }
        d += 1;
    }
    if rem > 1 {
        primes.push(rem);
    }
    for i in std::iter::once(9).chain((0..128).filter(|&n| n != 9)) {
        let x = digits(i);
        let rhs = f.rhs(x);
        let y = f.pow(rhs, (SIZE + 1) / 4);
        if f.mul(y, y) != rhs {
            continue;
        }
        let t = f.times(121, f.checked(x, y));
        assert_eq!(f.times(COMPLEMENT, t), None);
        if primes.iter().any(|p| f.times(COMPLEMENT / p, t).is_none()) {
            continue;
        }
        let w = f.add(f.pi(t), f.add(t, t));
        assert!(primes.iter().all(|p| f.times(COMPLEMENT / p, w).is_some()));
        println!(
            "{}",
            json!({"index":i,"primes":primes,"generator":t,"w_generator":w})
        );
        return [w, t];
    }
    panic!("no verified generator")
}

fn gcd(mut x: i64, mut y: i64) -> i64 {
    while y != 0 {
        (x, y) = (y, x % y);
    }
    x.abs()
}

fn kernel_size([a, b, c, d]: Matrix, n: i64) -> i64 {
    let det = a * d - b * c;
    let first = [a, b, c, d].into_iter().fold(0, gcd);
    let smith = if first == 0 {
        n * n
    } else {
        gcd(n, first) * gcd(n, det / first)
    };
    let columns = [[a, c], [b, d], [n, 0], [0, n]];
    let mut index = 0;
    for (i, &[x, y]) in columns.iter().enumerate() {
        for &[u, v] in &columns[..i] {
            index = gcd(index, x * v - y * u);
        }
    }
    assert_eq!(index, smith);
    smith
}

fn successors([a, b, c, d]: Matrix) -> [Matrix; 2] {
    [
        [a - c, b - d, 3 * c, 3 * d],
        [3 * a, 3 * b, 5 * a + c, 5 * b + d],
    ]
}

#[test]
fn cm19_complementary_action() {
    use std::collections::BTreeMap;
    let f = Field { a: 1, b: 1 };
    let [w, t] = complement_basis(f);
    let mut actual = vec![[[w, None], [None, t]]];
    let mut front = vec![ID];
    let mut first = None;
    for depth in 1..=13 {
        front = front.into_iter().flat_map(successors).collect();
        if depth <= 9 {
            actual = actual
                .into_iter()
                .flat_map(|pair| {
                    ["0", "1"].map(|word| pair.map(|col| raw_history(f, col, word, false)))
                })
                .collect();
            assert_eq!(actual.len(), front.len());
            let mut coordinates = BTreeMap::new();
            let mut residues = BTreeMap::new();
            for (i, (&cols, &mat)) in actual.iter().zip(&front).enumerate() {
                let [a, b, c, d] = mat.map(|z| z.rem_euclid(COMPLEMENT));
                assert_eq!(
                    cols,
                    [
                        [f.times(a, w), f.times(c, t)],
                        [f.times(b, w), f.times(d, t)]
                    ]
                );
                assert_eq!(
                    coordinates.insert(cols, i),
                    residues.insert([a, b, c, d], i)
                );
            }
        }
        let mut classes = BTreeMap::new();
        for (i, m) in front.iter().enumerate() {
            classes
                .entry(m.map(|x| x.rem_euclid(11)))
                .or_insert_with(Vec::new)
                .push(i);
        }
        let mut hist = BTreeMap::new();
        for words in classes.values() {
            for (k, &j) in words.iter().enumerate() {
                for &i in &words[..k] {
                    let diff = std::array::from_fn(|u| front[i][u] - front[j][u]);
                    let size = kernel_size(diff, COMPLEMENT);
                    *hist.entry(size).or_insert(0u64) += 1;
                    if size > 1 && first.is_none() {
                        first = Some((depth, i, j, size, diff));
                    }
                }
            }
        }
        println!(
            "{}",
            json!({"depth":depth,"words":front.len(),"classes":classes.len(),"agreements":hist,"first":first})
        );
    }
}

fn pair_steps(f: Field, gen: Point, n: usize) -> [Vec<usize>; 2] {
    let mut pts = vec![None];
    for i in 1..n {
        let point = f.add(pts[i - 1], gen);
        assert!(!pts.contains(&point));
        pts.push(point);
    }
    assert_eq!(f.add(pts[n - 1], gen), None);
    let locate = |x| pts.iter().position(|&p| p == x).unwrap();
    ["0", "1"].map(|bit| {
        let mut perm = Vec::new();
        for &p in &pts {
            for &q in &pts {
                let [u, v] = raw_history(f, [p, q], bit, false);
                perm.push(n * locate(u) + locate(v));
            }
        }
        let mut sorted = perm.clone();
        sorted.sort_unstable();
        assert!(sorted.into_iter().eq(0..n * n));
        perm
    })
}

#[test]
fn cm19_coordinate_collisions() {
    use std::collections::BTreeMap;
    let f = Field { a: 1, b: 1 };
    let [w, t] = complement_basis(f);
    let v = f.times(710491, t);
    let steps = [
        pair_steps(f, Some((digits(1), digits(3))), 11),
        pair_steps(f, v, 23),
    ];
    let mut front = vec![[(0..121).collect::<Vec<usize>>(), (0..529).collect()]];
    let mut matrices = vec![ID];
    let line: Vec<_> = (0..529)
        .filter(|i| {
            let p = f.times(i / 23, v);
            let q = f.times(i % 23, v);
            let wq = f.add(f.pi(q), f.add(q, q));
            f.add(p, f.add(wq, wq)).is_none()
        })
        .map(|i| i as usize)
        .collect();
    assert_eq!(line.len(), 23);
    let mut complete = Vec::new();
    let mut partial = false;
    for depth in 1..=13 {
        let mut next = Vec::new();
        for pair in front {
            for (rational, small) in steps[0].iter().zip(&steps[1]) {
                let step = [rational, small];
                let images: [Vec<usize>; 2] =
                    std::array::from_fn(|k| pair[k].iter().map(|&x| step[k][x]).collect());
                next.push(images);
            }
        }
        front = next;
        matrices = matrices.into_iter().flat_map(successors).collect();
        let mut groups = BTreeMap::new();
        for (i, pair) in front.iter().enumerate() {
            groups.entry(&pair[0]).or_insert_with(Vec::new).push(i);
        }
        let mut counts = BTreeMap::new();
        for words in groups.values() {
            for (k, &j) in words.iter().enumerate() {
                for &i in &words[..k] {
                    let same: Vec<_> = (0..529)
                        .filter(|&z| front[i][1][z] == front[j][1][z])
                        .collect();
                    let diff = std::array::from_fn(|l| matrices[i][l] - matrices[j][l]);
                    assert_eq!(kernel_size(diff, COMPLEMENT), same.len() as i64);
                    *counts.entry(same.len()).or_insert(0usize) += 1;
                    if (depth, i, j) == (9, 87, 258) {
                        assert_eq!(same, line);
                        partial = true;
                    }
                    if depth == 10 && same.len() == 529 {
                        let words = [i, j].map(|n| format!("{n:010b}"));
                        let outputs = words.each_ref().map(|word| {
                            [[f.times(23, w), None], [None, f.times(23, t)]]
                                .map(|p| raw_history(f, p, word, false))
                        });
                        assert_ne!(outputs[0], outputs[1]);
                        assert_eq!(kernel_size(diff, 710491), 1);
                        complete.push(words);
                    }
                }
            }
        }
        println!(
            "{}",
            json!({"depth":depth,"rational_classes":groups.len(),"matches":counts})
        );
    }
    assert!(partial);
    assert_eq!(complete.len(), 2);
    println!("{}", json!({"line_indices":line,"complete":complete}));
}

fn block_depth(steps: [Vec<usize>; 2], p: i64, len: i64, period: i64) -> i64 {
    use std::collections::BTreeSet;
    let blocks = steps.map(|perm| {
        let [a, c] = [perm[p as usize] as i64 / p, perm[p as usize] as i64 % p];
        let [b, d] = [perm[1] as i64 / p, perm[1] as i64 % p];
        let g = [a, b, c, d];
        assert_eq!((a * d - b * c).rem_euclid(p), 3);
        assert_ne!(g, ID);
        assert_eq!(power(g, period, p), ID);
        let block = power(g, len, p);
        for (i, &image) in perm.iter().enumerate() {
            let apply = |[u, v, w, z]: Matrix| {
                let (x, y) = (i as i64 / p, i as i64 % p);
                (((u * x + v * y) % p) * p + (w * x + z * y) % p) as usize
            };
            assert_eq!(apply(g), image);
            assert_eq!(apply(block), (0..len).fold(i, |j, _| perm[j]));
            assert_eq!((0..period).fold(i, |j, _| perm[j]), i);
        }
        block
    });
    let mut front = BTreeSet::from([ID]);
    let mut det = 1;
    let factor = power([3, 0, 0, 1], len, p)[0];
    let target = (p * (p * p - 1)) as usize;
    let mut counts = Vec::new();
    for depth in 1..=40 {
        det = det * factor % p;
        let mut next = BTreeSet::new();
        for m in front {
            for b in blocks {
                next.insert(product(b, m, p));
            }
        }
        for &[a, b, c, d] in &next {
            assert_eq!((a * d - b * c).rem_euclid(p), det);
        }
        counts.push(next.len());
        if next.len() == target {
            println!(
                "{}",
                json!({"prime":p,"blocks":blocks,"length":len,"depth":depth,"counts":counts,"det":det})
            );
            return depth;
        }
        front = next;
    }
    panic!("no saturation for {p}: {counts:?}")
}

#[test]
fn cm19_separate_blocks() {
    let f = Field { a: 1, b: 1 };
    let [_, t] = complement_basis(f);
    let first = block_depth(pair_steps(f, Some((digits(1), digits(3))), 11), 11, 11, 5);
    let second = block_depth(pair_steps(f, f.times(710491, t), 23), 23, 5, 11);
    let minimum = 11 * first + 5 * second;
    let bound = minimum + 40;
    let mut witnesses = Vec::new();
    for n in bound..bound + 5 {
        let i = (0..5).find(|x| (n - minimum - 11 * x) % 5 == 0).unwrap();
        let j = (n - minimum - 11 * i) / 5;
        assert!(j >= 0);
        assert_eq!(11 * (first + i) + 5 * (second + j), n);
        witnesses.push([n, first + i, second + j]);
    }
    println!(
        "{}",
        json!({"sufficient":bound,"witnesses":witnesses,"joint_slice":1320*12144,"union":1320*12144*55})
    );
}

fn slice(p: i64, depth: i64) -> Vec<Matrix> {
    let det = power([3, 0, 0, 1], depth, p)[0];
    let mut all = Vec::new();
    for a in 0..p {
        for b in 0..p {
            for c in 0..p {
                for d in 0..p {
                    if (a * d - b * c).rem_euclid(p) == det {
                        all.push([a, b, c, d]);
                    }
                }
            }
        }
    }
    assert_eq!(all.len() as i64, p * (p * p - 1));
    all
}

fn transitions(p: i64, depth: i64, g: [Matrix; 2]) -> Vec<[usize; 4]> {
    let prev = slice(p, depth - 1);
    let next = slice(p, depth);
    let edges: Vec<[usize; 4]> = prev
        .into_iter()
        .map(|m| {
            std::array::from_fn(|k| {
                let target = if k < 2 {
                    product(g[k], m, p)
                } else {
                    product(m, g[k - 2], p)
                };
                next.binary_search(&target).unwrap()
            })
        })
        .collect();
    for k in 0..4 {
        let mut seen = vec![false; edges.len()];
        for row in &edges {
            assert!(!std::mem::replace(&mut seen[row[k]], true));
        }
    }
    edges
}

fn matrices_from_points(f: Field, t: Point, p: i64) -> [Matrix; 2] {
    pair_steps(f, t, p as usize).map(|perm| {
        let x = perm[p as usize] as i64;
        let y = perm[1] as i64;
        let m = [x / p, y / p, x % p, y % p];
        for (i, &out) in perm.iter().enumerate() {
            let [a, _, c, _] = product(m, [i as i64 / p, 0, i as i64 % p, 0], p);
            assert_eq!((a * p + c) as usize, out);
        }
        m
    })
}

#[test]
fn cm19_joint_saturation() {
    let f = Field { a: 1, b: 1 };
    let [_, t] = complement_basis(f);
    let left = matrices_from_points(f, Some((digits(1), digits(3))), 11);
    let right = matrices_from_points(f, f.times(710491, t), 23);
    let width = 12144;
    let mut front = vec![0u8; 1320 * width];
    let id = |p| slice(p, 0).binary_search(&ID).unwrap();
    front[id(11) * width + id(23)] = 3;
    let mut first_missing = None;
    for depth in 1..=40 {
        let x = transitions(11, depth, left);
        let y = transitions(23, depth, right);
        let mut next = vec![0u8; front.len()];
        for (row, a) in front.chunks_exact(width).zip(x) {
            let offsets = a.map(|i| i * width);
            for (&reachable, b) in row.iter().zip(&y) {
                if reachable == 0 {
                    continue;
                }
                for k in 0..4 {
                    next[offsets[k] + b[k]] |= if k < 2 { 1 } else { 2 };
                }
            }
        }
        assert!(next.iter().all(|&v| v == 0 || v == 3));
        let count = next.iter().filter(|&&v| v == 3).count();
        println!("{}", json!({"depth":depth,"size":count}));
        if count == next.len() {
            println!(
                "{}",
                json!({"first_full":depth,"missing_previous":first_missing,"generators":[left,right]})
            );
            return;
        }
        let j = next.iter().position(|&v| v == 0).unwrap();
        first_missing = Some([slice(11, depth)[j / width], slice(23, depth)[j % width]]);
        front = next;
    }
    panic!("no full slice through 40")
}

fn halves(n: usize) -> Vec<(Matrix, usize)> {
    (0..1usize << n)
        .map(|code| {
            let m = (0..n).rev().fold(ID, |m, i| successors(m)[(code >> i) & 1]);
            (m.map(|x| x.rem_euclid(253)), code)
        })
        .collect()
}

#[test]
fn cm19_last_scalar() {
    let mut det = 1;
    let mut degrees = Vec::new();
    let mut required = 0;
    for depth in 0..=86 {
        if depth == 31 {
            required = det;
        }
        if det % 11 == 25 % 11 && det % 23 == 225 % 23 {
            degrees.push(depth);
        }
        assert_eq!(det == 1, depth % 55 == 0);
        det = 3 * det % 253;
    }
    assert_eq!(degrees, [31, 86]);
    let mut targets = Vec::new();
    for x in 0..253i64 {
        if x * x % 253 == required {
            targets.push(([x, 0, 0, x], 31usize));
        }
    }
    assert_eq!(targets.len(), 4);
    let missing = targets
        .iter()
        .find(|([x, _, _, _], _)| x % 11 == 5 && x % 23 == 15)
        .unwrap()
        .0;
    targets.extend(successors(missing).map(|a| (a.map(|x| x.rem_euclid(253)), 32)));
    let f = Field { a: 1, b: 1 };
    let [_, t] = complement_basis(f);
    let bases = [(11, Some((digits(1), digits(3)))), (23, f.times(710491, t))];
    let mut prefixes = [halves(15), halves(16)];
    for v in &mut prefixes {
        v.sort_unstable();
    }
    let suffixes = halves(16);
    for (target, n) in targets {
        let prefix = &prefixes[n - 31];
        let mut count = 0;
        let mut witness = None;
        for &(m @ [a, b, c, d], code) in &suffixes {
            let determinant = (a * d - b * c).rem_euclid(253);
            let inv = (1..253).find(|z| z * determinant % 253 == 1).unwrap();
            let inverse = [d, -b, -c, a].map(|x| (x * inv).rem_euclid(253));
            assert_eq!(product(m, inverse, 253), ID);
            let need = product(inverse, target, 253);
            let lo = prefix.partition_point(|&(p, _)| p < need);
            let hi = prefix.partition_point(|&(p, _)| p <= need);
            count += hi - lo;
            if lo < hi && witness.is_none() {
                let path = (prefix[lo].1 << 16) | code;
                let word = format!("{path:0n$b}");
                let [a, b, c, d] = target;
                for (order, g) in bases {
                    let w = f.add(f.pi(g), f.add(g, g));
                    for (pair, x, y) in [([w, None], a, c), ([None, g], b, d)] {
                        assert_eq!(
                            raw_history(f, pair, &word, false),
                            [f.times(x % order, w), f.times(y % order, g)]
                        );
                    }
                }
                witness = Some(word);
            }
        }
        assert_eq!(count == 0, target == missing);
        println!(
            "{}",
            json!({"length":n,"matrix":target,"count":count,"word":witness})
        );
    }
}

const LARGE: i64 = 710491;
fn lcm(x: i64, y: i64) -> i64 {
    x / gcd(x, y) * y
}

fn period_three(p: i64) -> i64 {
    let mut x = 1;
    for k in 1..p {
        x = x * 3 % p;
        if x == 1 {
            for letter in successors(ID) {
                assert_eq!(power(letter, k, p), ID);
            }
            return k;
        }
    }
    panic!("no period")
}

fn repeated_root() -> (i64, i64, Matrix) {
    let [a, b] = successors(ID);
    let mut left = ID;
    for i in 1..=4096 {
        left = product(left, a, LARGE);
        let mut m = left;
        for j in 1..=4096 {
            m = product(b, m, LARGE);
            let [x, y, z, t] = m;
            if ((x - t) * (x - t) + 4 * y * z) % LARGE == 0 && (x != t || y != 0 || z != 0) {
                return (i, j, m);
            }
        }
    }
    panic!("box exhausted")
}

fn nilpotent(m: Matrix) -> Matrix {
    let n = std::array::from_fn(|i| (m[i] - ID[i]).rem_euclid(LARGE));
    assert_ne!(n, [0; 4]);
    assert_eq!(product(n, n, LARGE), [0; 4]);
    n
}

fn fixed_column([a, b, c, d]: Matrix) -> [i64; 2] {
    if a != 0 || c != 0 {
        [a, c]
    } else {
        [b, d]
    }
}

#[test]
fn cm19_large_component() {
    let p = LARGE;
    for d in 2..p {
        if d * d > p {
            break;
        }
        assert_ne!(p % d, 0);
    }
    let periods = [11, 23, p].map(period_three);
    let period = lcm(55, periods[2]);
    let (i, j, m) = repeated_root();
    let [a, b] = successors(ID);
    let word = |q| product(power(b, j, q), power(a, i, q), q);
    assert_eq!(word(p), m);
    let lambda = ((m[0] + m[3]) * (p + 1) / 2) % p;
    let e = lcm(lcm(1320, 12144), p - 1);
    assert_eq!(gcd(e, p), 1);
    for q in [11, 23] {
        assert_eq!(power(word(q), e, q), ID);
    }
    let u = power(m, e, p);
    let n = nilpotent(u);
    let [x, y] = fixed_column(n);
    let (bit, g, v, det) = [a, b]
        .into_iter()
        .enumerate()
        .find_map(|(bit, g)| {
            let v = product(product(g, u, p), power(g, period - 1, p), p);
            let [z, t] = fixed_column(nilpotent(v));
            let det = (x * t - y * z).rem_euclid(p);
            (det != 0).then_some((bit, g, v, det))
        })
        .unwrap();
    assert_eq!(power(u, p, p), ID);
    assert_eq!(power(v, p, p), ID);
    let f = Field { a: 1, b: 1 };
    let [wt, t] = complement_basis(f).map(|r| f.times(23, r));
    let path = format!("{}{}", "0".repeat(i as usize), "1".repeat(j as usize));
    assert!(path.len() <= 10000);
    let scale = |z: i64, point| f.times(z.rem_euclid(p), point);
    let column = |h: Matrix, k: usize| [scale(h[k], wt), scale(h[2 + k], t)];
    let inv = power([lambda, 0, 0, lambda], p - 2, p)[0];
    assert_eq!(lambda * inv % p, 1);
    for (k, input) in [[wt, None], [None, t]].into_iter().enumerate() {
        let output = raw_history(f, input, &path, false);
        assert_eq!(output, column(m, k));
        // (lambda I+H)^e = I + e/lambda H because H^2=0.
        let coeff = e % p * inv % p;
        let image = std::array::from_fn(|z| f.add(scale(1 - e, input[z]), scale(coeff, output[z])));
        assert_eq!(image, column(u, k));
        let after = raw_history(f, image, if bit == 0 { "0" } else { "1" }, false);
        let combine = |z| {
            f.add(
                scale(g[k], column(v, 0)[z]),
                scale(g[k + 2], column(v, 1)[z]),
            )
        };
        assert_eq!(after, [combine(0), combine(1)]);
    }
    println!(
        "{}",
        json!({"periods":periods,"period":period,"i":i,"j":j,"matrix":m,"lambda":lambda,"power":e,"u":u,"bit":bit,"v":v,"line_det":det})
    );
}

type Runs = Vec<(usize, i64)>;

fn evaluate_runs(path: &Runs, p: i64) -> Matrix {
    let letters = successors(ID);
    path.iter().fold(ID, |m, &(b, n)| {
        assert!(n >= 0);
        product(power(letters[b], n, p), m, p)
    })
}

fn reverse_runs(path: &Runs) -> Runs {
    path.iter()
        .rev()
        .map(|&(b, n)| (b, (-n).rem_euclid(LARGE - 1)))
        .collect()
}

fn conjugate_runs(path: &Runs, bit: usize, k: i64) -> Runs {
    let mut out = vec![(bit, (-k).rem_euclid(LARGE - 1))];
    out.extend_from_slice(path);
    out.push((bit, k));
    out
}

fn shear(bit: usize, x: i64) -> Matrix {
    let mut out = ID;
    out[1 + bit] = x.rem_euclid(LARGE);
    out
}

fn isolated_paths() -> [Runs; 2] {
    let p = LARGE;
    let (i, j, m) = repeated_root();
    let lambda = (m[0] + m[3]) * (p + 1) / 2 % p;
    let [x, y] = fixed_column([m[0] - lambda, m[1], m[2], m[3] - lambda]);
    [0, 1].map(|bit| {
        let step = successors(ID)[1 - bit];
        let mut line = [x, 0, y, 0];
        let k = (0..p - 1)
            .find(|_| {
                if line[2 - 2 * bit] == 0 {
                    return true;
                }
                line = product(step, line, p);
                false
            })
            .expect("axis not reached");
        let h = conjugate_runs(&vec![(0, i), (1, j)], 1 - bit, k);
        let g = evaluate_runs(&h, p);
        assert_eq!((g[0], g[3], g[2 - bit]), (lambda, lambda, 0));
        assert_ne!(g[1 + bit], 0);
        let mut path = reverse_runs(&h);
        path.extend(conjugate_runs(&h, bit, 55));
        let result = evaluate_runs(&path, p);
        assert_ne!(result, ID);
        assert_eq!(result, shear(bit, result[1 + bit]));
        for q in [11, 23] {
            assert_eq!(evaluate_runs(&path, q), ID);
        }
        path
    })
}

fn scaled_path(base: &Runs, bit: usize, x: i64) -> Runs {
    let p = LARGE;
    if x.rem_euclid(p) == 0 {
        return Vec::new();
    }
    let mut value = x.rem_euclid(p);
    let target = evaluate_runs(base, p)[1 + bit];
    let k = (0..p - 1)
        .find(|_| {
            if value == target {
                return true;
            }
            value = 3 * value % p;
            false
        })
        .unwrap();
    conjugate_runs(base, bit, k)
}

#[test]
fn cm19_isolated_shears() {
    for (bit, base) in isolated_paths().iter().enumerate() {
        println!(
            "{}",
            json!({"axis":bit,"base":base,"matrix":evaluate_runs(base,LARGE)})
        );
        for x in [0, 1, 2, -1, 17] {
            let path = scaled_path(base, bit, x);
            assert_eq!(evaluate_runs(&path, LARGE), shear(bit, x));
            for q in [11, 23] {
                assert_eq!(evaluate_runs(&path, q), ID);
            }
            let length = path.iter().map(|&(_, n)| n).sum::<i64>();
            assert_eq!(length % (LARGE - 1), 0);
            assert!(length <= 6 * (LARGE - 1));
            println!(
                "{}",
                json!({"axis":bit,"coefficient":x,"length":length,"runs":path})
            );
        }
    }
}

fn compress(path: &Runs) -> Runs {
    let mut out: Runs = Vec::new();
    for &(bit, n) in path {
        let mut r = n % (LARGE - 1);
        if r == 0 {
            continue;
        }
        if out.last().is_some_and(|&(b, _)| b == bit) {
            r = (r + out.pop().unwrap().1) % (LARGE - 1);
        }
        if r != 0 {
            out.push((bit, r));
        }
    }
    out
}
fn word_length(path: &Runs) -> i64 {
    path.iter().map(|&(_, k)| k).sum()
}

fn shear_factors(m: Matrix) -> Runs {
    let p = LARGE;
    let pivot = m[2] == 0;
    let [a, _, c, d] = if pivot { product(shear(1, 1), m, p) } else { m };
    assert_ne!(c, 0);
    let inv = power([c, 0, 0, c], p - 2, p)[0];
    let mut path = vec![(0, (d - 1) * inv % p), (1, c), (0, (a - 1) * inv % p)];
    if pivot {
        path.push((1, -1));
    }
    let built = path
        .iter()
        .fold(ID, |v, &(bit, x)| product(shear(bit, x), v, p));
    assert_eq!(built, m);
    path
}

#[test]
fn cm19_padded_synthesis() {
    use std::collections::BTreeMap;
    let p = LARGE;
    let period = p - 1;
    let base = isolated_paths().map(|path| compress(&path));
    for (bit, h) in base.iter().enumerate() {
        assert_eq!(word_length(h), 4 * period);
        let mut x = evaluate_runs(h, p)[bit + 1];
        let mut counts = BTreeMap::new();
        let mut seen = vec![false; p as usize];
        for k in 0..period {
            let path = conjugate_runs(h, bit, k);
            let reduced = compress(&path);
            let n = word_length(&reduced);
            assert!(n <= 5 * period);
            assert_eq!(n % period, 0);
            *counts.entry(n).or_insert(0usize) += 1;
            assert!(!std::mem::replace(&mut seen[x as usize], true));
            if k % 997 == 0 || k == 1 || k == period - 1 {
                for q in [11, 23, p] {
                    let result = evaluate_runs(&reduced, q);
                    assert_eq!(result, evaluate_runs(&path, q));
                    assert_eq!(result, if q == p { shear(bit, x) } else { ID });
                }
            }
            x = x * ((2 * p + 1) / 3) % p;
        }
        assert!(!seen[0] && seen[1..].iter().all(|&b| b));
        println!("{}", json!({"bit":bit,"lengths":counts,"compressed":h}));
    }
    let targets = synthesis_grid();
    let mut lengths = BTreeMap::new();
    let mut cases = [0; 2];
    for &target in &targets {
        let mut runs = Vec::new();
        cases[usize::from(target[2] == 0)] += 1;
        for (bit, x) in shear_factors(target) {
            runs.extend(compress(&scaled_path(&base[bit], bit, x)));
        }
        let n = word_length(&runs);
        *lengths.entry(n).or_insert(0usize) += 1;
        assert!(n <= 20 * period);
        let pad = 20 * period - n;
        assert_eq!(pad % period, 0);
        runs.push((0, pad));
        assert_eq!(word_length(&runs), 20 * period);
        for q in [11, 23, p] {
            assert_eq!(evaluate_runs(&runs, q), if q == p { target } else { ID });
        }
    }
    println!(
        "{}",
        json!({"cases":cases,"targets":targets.len(),"lengths":lengths,"pad_to":20*period,"sufficient":20*period+32})
    );
}

fn rotated(seed: &Runs, k: i64, bit: usize) -> Runs {
    let mut path = vec![(bit, k)];
    path.extend(seed.iter().map(|&(b, n)| (b ^ bit, n)));
    path.last_mut().unwrap().1 -= k;
    assert_eq!(word_length(&path), LARGE - 1);
    path
}

fn period_cover() -> (Vec<Runs>, Vec<(usize, i64)>) {
    let p = LARGE;
    let l = p - 1;
    let mut logs = vec![-1; p as usize];
    let mut powers = Vec::new();
    let mut a = 1;
    for i in 0..l {
        assert_eq!(logs[a as usize], -1);
        logs[a as usize] = i;
        powers.push(a);
        a = a * 3 % p;
    }
    let inverse = |u: i64| powers[((l - logs[u as usize]) % l) as usize];
    let [aa, bb] = successors(ID).map(|m| {
        (1..=512)
            .map(|i| (55 * i, power(m, 55 * i, p)))
            .collect::<Vec<_>>()
    });
    let mut witnesses = vec![(usize::MAX, 0); p as usize];
    let mut seeds = Vec::new();
    let (mut tried, mut accepted, mut covered, mut rotations, mut sampled) = (0, 0, 0, 0i64, 0);
    'search: for &(x, bx) in &bb {
        for &(y, ay) in &aa {
            let prefix = product(ay, bx, p);
            for &(z, bz) in &bb {
                if tried == 5_000_000 {
                    break 'search;
                }
                tried += 1;
                let [r, _, s, _] = product(bz, prefix, p);
                if s == 0 {
                    continue;
                }
                let scale = (5 * (2 * r + s - 2) * inverse(9 * s % p)).rem_euclid(p);
                let w = logs[scale as usize];
                if w % 55 != 0 {
                    continue;
                }
                let rr = (r + (1 - scale) * s % p * ((p + 1) / 2)).rem_euclid(p);
                if rr == 0 {
                    continue;
                }
                let v = logs[inverse(rr) as usize];
                let t = l - x - y - z - w - v;
                if v % 55 != 0 || t <= 0 {
                    continue;
                }
                let seed = vec![(1, x), (0, y), (1, z), (0, w), (1, v), (0, t)];
                let mut coeff = evaluate_runs(&seed, p)[1];
                assert_eq!(evaluate_runs(&seed, p), shear(0, coeff));
                if coeff == 0 {
                    continue;
                }
                accepted += 1;
                let before = covered;
                for k in 0..=t {
                    if k % 997 == 0 || k == t {
                        sampled += 1;
                        for bit in 0..2 {
                            let path = rotated(&seed, k, bit);
                            for q in [11, 23, p] {
                                let expected = if q == p {
                                    shear(bit, if bit == 0 { coeff } else { -5 * coeff })
                                } else {
                                    ID
                                };
                                assert_eq!(evaluate_runs(&path, q), expected);
                            }
                        }
                    }
                    let entry = &mut witnesses[coeff as usize];
                    if entry.0 == usize::MAX {
                        *entry = (seeds.len(), k);
                        covered += 1;
                    }
                    rotations += 1;
                    coeff = coeff * 3 % p;
                }
                if before != covered {
                    println!("{}", json!({"seed":seed,"covered":covered,"tried":tried}));
                    seeds.push(seed);
                }
                if covered == l {
                    break 'search;
                }
            }
        }
    }
    println!(
        "{}",
        json!({"covered":covered,"tried":tried,"accepted":accepted,"useful":seeds.len(),"rotations":rotations,"sampled":sampled})
    );
    (seeds, witnesses)
}

#[test]
fn cm19_single_period() {
    let (_, witnesses) = period_cover();
    assert!(witnesses[1..].iter().all(|v| v.0 != usize::MAX));
}

fn synthesis_grid() -> std::collections::BTreeSet<Matrix> {
    use std::collections::BTreeSet;
    let p = LARGE;
    let grid = [0, 1, 2, -1, 17];
    let mut targets = BTreeSet::new();
    for i in grid {
        for j in grid {
            for k in grid {
                targets.insert(product(
                    shear(0, i),
                    product(shear(1, j), shear(0, k), p),
                    p,
                ));
            }
            if i != 0 {
                let a = i.rem_euclid(p);
                targets.insert([a, j.rem_euclid(p), 0, power([a, 0, 0, a], p - 2, p)[0]]);
            }
        }
    }
    targets
}

#[test]
fn cm19_three_periods() {
    let p = LARGE;
    let l = p - 1;
    let mut logs = vec![-1; p as usize];
    let mut a = 1;
    for k in 0..l {
        assert_eq!(logs[a as usize], -1);
        logs[a as usize] = k;
        a = 3 * a % p;
    }
    let mut intervals = Vec::new();
    for counts in [
        [55, 1375, 440, 153615, 393580, 161425],
        [55, 3685, 2200, 424435, 69850, 210265],
        [55, 4125, 25080, 27720, 3795, 649715],
        [55, 4950, 12980, 404855, 252010, 35640],
        [55, 8525, 17710, 59510, 348315, 276375],
        [55, 8965, 20350, 151910, 104555, 424655],
    ] {
        let seed: Runs = counts
            .into_iter()
            .enumerate()
            .map(|(i, n)| (1 - i % 2, n))
            .collect();
        let start = logs[evaluate_runs(&seed, p)[1] as usize];
        assert!(start >= 0);
        for k in [0, counts[5]] {
            let x = power([3, 0, 0, 3], start + k, p)[0];
            for bit in 0..2 {
                let path = rotated(&seed, k, bit);
                assert_eq!(
                    evaluate_runs(&path, p),
                    shear(bit, if bit == 0 { x } else { -5 * x })
                );
                for q in [11, 23] {
                    assert_eq!(evaluate_runs(&path, q), ID);
                }
            }
        }
        intervals.push((start, counts[5], seed));
    }
    intervals.sort();
    let arcs: Vec<_> = intervals.iter().map(|(a, t, _)| (*a, *t)).collect();
    println!("{}", json!({"arcs":arcs}));
    let locate = |e: i64| {
        intervals
            .iter()
            .find(|(a, t, _)| (e - a).rem_euclid(l) <= *t)
            .unwrap()
    };
    for e in 0..l {
        locate(e);
    }
    let tails = ["0001001110", "1000110111"].map(|s| {
        s.bytes()
            .map(|c| (usize::from(c - b'0'), 1))
            .collect::<Runs>()
    });
    for q in [11, 23] {
        assert_eq!(evaluate_runs(&tails[0], q), evaluate_runs(&tails[1], q));
    }
    let [u, v] = tails.each_ref().map(|t| evaluate_runs(t, p));
    let cross = (u[0] * v[2] - v[0] * u[2]).rem_euclid(p);
    assert_ne!(cross, 0);
    let mut chosen = [0; 2];
    for m in synthesis_grid() {
        for tail in &tails {
            let end = product(evaluate_runs(tail, p), m, p);
            let (i, correction) = tails
                .iter()
                .enumerate()
                .map(|(i, t)| (i, product(evaluate_runs(&reverse_runs(t), p), end, p)))
                .find(|(_, c)| c[2] != 0)
                .unwrap();
            chosen[i] += 1;
            let mut path = vec![(0, 32)];
            for (bit, x) in shear_factors(correction) {
                if x == 0 {
                    path.push((0, l));
                    continue;
                }
                let e = (logs[x.rem_euclid(p) as usize]
                    - if bit == 1 { logs[(p - 5) as usize] } else { 0 })
                .rem_euclid(l);
                let (start, _, seed) = locate(e);
                path.extend(rotated(seed, (e - start).rem_euclid(l), bit));
            }
            path.extend(&tails[i]);
            assert_eq!(word_length(&path), 3 * l + 42);
            for q in [11, 23, p] {
                let target = if q == p { end } else { evaluate_runs(tail, q) };
                assert_eq!(
                    evaluate_runs(&path, q),
                    product(target, power(successors(ID)[0], 32, q), q)
                );
            }
        }
    }
    assert!(chosen[1] > 0);
    println!(
        "{}",
        json!({"cross":cross,"tails":chosen,"sufficient":3*l+42})
    );
}

const STABLE_N: i64 = 11 * COMPLEMENT;

fn run_action(f: Field, [z, q]: [Point; 2], &(bit, n): &(usize, i64)) -> [Point; 2] {
    let modulus = STABLE_N;
    let m = ((power([3, 0, 0, 3], n, modulus)[0] - 1) * ((modulus + 1) / 2)).rem_euclid(modulus);
    if m == 0 {
        return [z, q];
    }
    let u = leading(f, m, if bit == 0 { q } else { z });
    let twice = f.add(u, u);
    if bit == 0 {
        [f.add(z, u.map(|(x, y)| (x, scale(-1, y)))), f.add(q, twice)]
    } else {
        [f.add(z, twice), f.add(q, f.add(f.add(twice, twice), u))]
    }
}

#[test]
fn cm19_run_cost() {
    let p = LARGE;
    let l = p - 1;
    let seeds = [
        (326089, [55, 4125, 25080, 27720, 3795, 649715]),
        (242433, [55, 8965, 20350, 151910, 104555, 424655]),
    ]
    .map(|(start, ns)| {
        let path: Runs = ns
            .into_iter()
            .enumerate()
            .map(|(i, n)| (1 - i % 2, n))
            .collect();
        for k in [0, ns[5]] {
            assert_eq!(
                evaluate_runs(&rotated(&path, k, 0), p),
                shear(0, power([3, 0, 0, 3], start + k, p)[0])
            );
        }
        (start, ns[5], path)
    });
    let mut logs = vec![-1; p as usize];
    let mut y = 1;
    for e in 0..l {
        assert!(seeds.iter().any(|(a, t, _)| (e - a).rem_euclid(l) <= *t));
        assert_eq!(logs[y as usize], -1);
        logs[y as usize] = e;
        y = y * 3 % p;
    }
    take_cost();
    let f = Field { a: 1, b: 1 };
    let [_, t] = complement_basis(f);
    let g = f.add(t, f.checked(digits(1), digits(3)));
    assert_eq!(f.times(STABLE_N, g), None);
    for q in [11, 23, p] {
        assert!(f.times(STABLE_N / q, g).is_some());
    }
    let setup = take_cost();
    let pts = [1, 2, 7].map(|i| leading(f, i, g));
    let panel: Vec<_> = pts.iter().flat_map(|&z| pts.map(|q| [z, q])).collect();
    println!(
        "{}",
        json!({"setup":setup,"generation":take_cost(),"size":panel.len()})
    );
    let lift = 253 * power([253, 0, 0, 253], p - 2, p)[0];
    for bit in 0..2 {
        for x in [1i64, 2, -1, 17, 355245] {
            let e = (logs[x.rem_euclid(p) as usize]
                - if bit == 1 { logs[(p - 5) as usize] } else { 0 })
            .rem_euclid(l);
            let (a, _, seed) = seeds
                .iter()
                .find(|(a, t, _)| (e - a).rem_euclid(l) <= *t)
                .unwrap();
            let path = rotated(seed, (e - a).rem_euclid(l), bit);
            let k = (lift * x).rem_euclid(STABLE_N);
            let matrix = evaluate_runs(&path, STABLE_N);
            let mut want = ID;
            want[bit + 1] = k;
            assert_eq!(matrix, want);
            let run = || {
                panel
                    .iter()
                    .map(|&pair| path.iter().fold(pair, |v, r| run_action(f, v, r)))
                    .collect::<Vec<_>>()
            };
            let actual = run();
            let runs = take_cost();
            for (mut pair, &expected) in panel.iter().copied().zip(&actual) {
                pair[bit] = f.add(pair[bit], leading(f, k, pair[1 - bit]));
                assert_eq!(pair, expected);
            }
            let direct = take_cost();
            for (&[z, q], &expected) in panel.iter().zip(&actual) {
                let row = |i: usize| f.add(f.times(matrix[i], z), f.times(matrix[i + 1], q));
                assert_eq!([row(0), row(2)], expected);
            }
            let oracle = take_cost();
            assert_eq!(run(), actual);
            assert_eq!(take_cost(), runs);
            println!(
                "{}",
                json!({"bit":bit,"x":x,"runs":runs,"direct":direct,"oracle":oracle,"lift":k})
            );
        }
    }
}

// Canonical row directions (1,b), then (0,1). Keep the full lift of the
// earliest representative, since reducing modulo 11 changes some readouts.
fn row_chains() -> Vec<(usize, usize, Matrix)> {
    let mut rows = vec![None; 12];
    for n in 0..=17 {
        for code in 0..1usize << n {
            let m = (0..n).rev().fold(ID, |m, i| successors(m)[(code >> i) & 1]);
            let i = if m[0] % 11 == 0 {
                assert_ne!(m[1] % 11, 0);
                11
            } else {
                (0..11).find(|&j| (m[0] * j - m[1]) % 11 == 0).unwrap() as usize
            };
            rows[i].get_or_insert((n, code, m));
        }
        if rows.iter().all(Option::is_some) {
            break;
        }
    }
    rows.into_iter().map(Option::unwrap).collect()
}

fn primary_table(f: Field) -> (Vec<Point>, Point) {
    let x = digits(9);
    let seed = f.checked(x, f.pow(f.rhs(x), (SIZE + 1) / 4));
    let s = f.times(COMPLEMENT, seed);
    let t = f.times(121, seed);
    assert!(t.is_some() && f.times(COMPLEMENT, t).is_none());
    let mut table = vec![None];
    for i in 0..121 {
        let next = f.add(table[i], s);
        assert_eq!(next.is_none(), i == 120);
        table.push(next);
    }
    assert_eq!(table[11], Some((digits(1), digits(3))));
    (table, t)
}

#[test]
fn cm19_single_row() {
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let (table, t) = primary_table(f);
    let tt = f.add(t, t);
    assert!(tt.is_some() && tt != t);
    let coeff = quotient(COMPLEMENT);
    let mut multiplicities = [0; 121];
    let mut domains = Vec::new();
    for (index, (n, code, [a, b, _, _])) in row_chains().into_iter().enumerate() {
        let mut domain = Vec::new();
        let mut count = 0;
        let mut witnesses = 0;
        for x in 0..11i64 {
            for y in 0..11i64 {
                let r = (a * x + b * y).rem_euclid(121);
                let admitted = r % 11 == 0;
                if admitted {
                    domain.push(11 * x + y);
                    multiplicities[(11 * x + y) as usize] += 1;
                } else {
                    // Multiplication by 11 maps this preimage to a rational
                    // pair with prescribed nonzero output, impossible in R.
                    assert!(table[(11 * r % 121) as usize].is_some());
                    witnesses += 1;
                }
                for i in 0..11 {
                    for j in 0..11 {
                        let z = (a * (x + 11 * i) + b * (y + 11 * j)).rem_euclid(121);
                        assert_eq!(z % 11 == 0, admitted);
                        if admitted {
                            assert_eq!(z / 11, (r / 11 + a * i + b * j).rem_euclid(11));
                            count += 1;
                        }
                    }
                }
                let mut pair = [f.add(table[x as usize], t), f.add(table[y as usize], tt)];
                for i in (0..n).rev() {
                    pair = run_action(f, pair, &((code >> i) & 1, 1));
                }
                let projected = short_admit(f, pair[0], 0, Arm::Quotient, Some(coeff), true);
                assert_eq!(projected, admitted.then_some(table[r as usize]));
            }
        }
        let lost: Vec<_> = (0..12)
            .filter(|&h| {
                if h == 11 {
                    b % 11 == 0
                } else {
                    (a + b * h) % 11 == 0
                }
            })
            .collect();
        assert_eq!(lost.len(), 1);
        assert_eq!((domain.len(), count, witnesses), (11, 1331, 110));
        println!(
            "{}",
            json!({"row":index,"length":n,"code":code,"lift":[a,b],"lost":lost,"accepted":count,"obstructions":witnesses})
        );
        domains.push(domain);
    }
    for (i, d) in domains.iter().enumerate() {
        for e in &domains[..i] {
            assert_eq!(d.iter().filter(|v| e.contains(v)).count(), 1);
        }
    }
    assert_eq!(multiplicities[0], 12);
    assert!(multiplicities[1..].iter().all(|&m| m == 1));
}

fn normalize_row([a, b]: [i64; 2]) -> ([i64; 2], i64) {
    let pivot = if a % 11 != 0 { a } else { b };
    let inv = (1..121)
        .find(|&k| (k * pivot).rem_euclid(121) == 1)
        .unwrap();
    ([a, b].map(|x| (x * inv).rem_euclid(121)), inv)
}

#[test]
fn cm19_readout_lifts() {
    use std::collections::{BTreeMap, BTreeSet, VecDeque};
    let mut shortest = BTreeMap::from([([1, 0], 0usize)]);
    let mut queue = VecDeque::from([[1, 0]]);
    while let Some(row @ [a, b]) = queue.pop_front() {
        let depth = shortest[&row];
        for child in [[a, 3 * b - a], [3 * a + 5 * b, b]] {
            let next = normalize_row(child).0;
            shortest.entry(next).or_insert_with(|| {
                queue.push_back(next);
                depth + 1
            });
        }
    }
    let diameter = *shortest.values().max().unwrap();
    let mut words = BTreeMap::new();
    let mut counts = Vec::new();
    for n in 0..=diameter.min(17) {
        let before = words.len();
        for code in 0..1usize << n {
            let [a, b, _, _] = (0..n).rev().fold(ID, |m, i| successors(m)[(code >> i) & 1]);
            let (row, inv) = normalize_row([a, b]);
            words.entry(row).or_insert((n, code, inv));
        }
        counts.push(words.len() - before);
    }
    println!(
        "{}",
        json!({"reached":shortest.len(),"diameter":diameter,"new":counts})
    );
    assert_eq!(words.len(), 132);
    assert_eq!(words.len(), shortest.len());
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let (table, t) = primary_table(f);
    let tt = f.add(t, t);
    let coeff = quotient(COMPLEMENT);
    let mut results = BTreeMap::<_, BTreeSet<_>>::new();
    for ([a, b], (n, code, inv)) in words {
        assert_eq!(n, shortest[&[a, b]]);
        let base = [a % 11, b % 11];
        let x = (-base[1]).rem_euclid(11);
        let y = base[0];
        let value = (a * x + b * y) % 121;
        assert_eq!(value % 11, 0);
        assert!(results.entry(base).or_default().insert(value / 11));
        for (u, v) in [(x, y), (11, 0), (0, 11)] {
            let mut pair = [f.add(table[u as usize], t), f.add(table[v as usize], tt)];
            for i in (0..n).rev() {
                pair = run_action(f, pair, &((code >> i) & 1, 1));
            }
            let out = short_admit(f, pair[0], 0, Arm::Quotient, Some(coeff), true).unwrap();
            assert_eq!(
                leading(f, inv % 11, out),
                table[((a * u + b * v) % 121) as usize]
            );
        }
    }
    assert_eq!(results.len(), 12);
    for (row, outputs) in results {
        assert_eq!(outputs.len(), 11);
        println!("{}", json!({"base":row,"outputs":outputs}));
    }
}

#[derive(Clone, Copy)]
enum Readout {
    Polarized([[i64; 2]; 4]),
    Joint,
    Integer,
    Trace,
    Frobenius,
}

fn paired_readout(
    f: Field,
    [z, q]: [Point; 2],
    b: i64,
    coeff: [i64; 3],
    arm: Readout,
) -> Option<[Point; 2]> {
    let w = if b == 0 {
        z
    } else {
        f.add(z, leading(f, b, q))
    };
    if matches!(arm, Readout::Joint | Readout::Polarized(_)) {
        let apply = |p| apply_quotient(f, p, f.pi(p), coeff[0], coeff[1], true);
        let x = apply(w);
        if x.is_some_and(|(x, y)| x[1..] != [0; 10] || y[1..] != [0; 10]) {
            return None;
        }
        let neg = |q: Point| q.map(|(x, y)| (x, scale(-1, y)));
        let u = apply(q);
        if let Readout::Polarized([a, b, c, d]) = arm {
            let signed = |p, n: i64| {
                if n == 0 {
                    None
                } else if n > 0 {
                    leading(f, n, p)
                } else {
                    neg(leading(f, -n, p))
                }
            };
            let pi = f.pi(u);
            let eval = |[i, j]: [i64; 2], [k, l]: [i64; 2]| {
                // x is rational. Use its Frobenius eigenvalue one.
                let left = signed(x, i + j);
                if k == 0 && l == 0 {
                    return left;
                }
                f.add(left, f.add(signed(u, k), signed(pi, l)))
            };
            return Some([eval(a, b), eval(c, d)]);
        }
        let diff = f.add(f.pi(u), neg(u));
        let y = f.add(diff, diff);
        let first = f.add(f.add(x, x), leading(f, 11, y));
        let change = neg(f.add(leading(f, 11, x), leading(f, 60, y)));
        return Some([first, f.add(first, change)]);
    }
    let project = |p| short_admit(f, p, 0, Arm::Quotient, Some(coeff), true);
    let first = project(w)?;
    let second = match arm {
        Readout::Joint | Readout::Polarized(_) => unreachable!(),
        Readout::Trace => {
            let shift = |p, n| (0..n).fold(p, |r, _| f.pi(r));
            let two = f.add(q, f.pi(q));
            let four = f.add(two, shift(two, 2));
            let five = f.add(q, f.pi(four));
            let ten = f.add(five, shift(five, 5));
            f.add(first, f.add(q, f.pi(ten)))
        }
        Readout::Integer => project(f.add(w, leading(f, 11, q))).unwrap(),
        Readout::Frobenius => {
            let delta = f.add(f.pi(q), q.map(|(x, y)| (x, scale(-1, y))));
            let raw = project(f.add(w, delta)).unwrap();
            // On R, six is the inverse of two.
            leading(f, 6, f.add(first, raw))
        }
    };
    Some([first, second])
}

#[test]
fn cm19_paired_readout() {
    readout_panel(false, false);
}

#[test]
fn cm19_frobenius_readout() {
    readout_panel(true, false);
}

fn readout_panel(geometric: bool, joint: bool) {
    readout_comparison(geometric, joint, &[]);
}

pub(super) fn polarized_costs(matrices: [[[i64; 2]; 4]; 2]) {
    readout_comparison(false, false, &matrices);
}

fn readout_comparison(geometric: bool, joint: bool, matrices: &[[[i64; 2]; 4]]) {
    use std::collections::BTreeSet;
    take_cost();
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let (table, t) = primary_table(f);
    let tt = f.add(t, t);
    let coeff = quotient(COMPLEMENT);
    let setup = take_cost();
    let mut panel = Vec::new();
    for x in 0..11 {
        for y in 0..11 {
            let i = x + 11 * y;
            let j = y + 11 * x;
            panel.push(([i, j], [f.add(table[i], t), f.add(table[j], tt)]));
        }
    }
    println!("{}", json!({"setup":setup,"generation":take_cost()}));
    for index in 0..12 {
        let b = index % 11;
        let mut kernel = BTreeSet::new();
        let mut multiples = BTreeSet::new();
        let mut image = BTreeSet::new();
        for i in 0..121 {
            for j in 0..121 {
                let r = (i + b * j) % 121;
                if r % 11 != 0 {
                    continue;
                }
                let s = (r + 11 * j) % 121;
                image.insert((r, s));
                multiples.insert((11 * i % 121, 11 * j % 121));
                if (r, s) == (0, 0) {
                    kernel.insert((i, j));
                }
            }
        }
        assert_eq!(kernel, multiples);
        assert_eq!((kernel.len(), image.len()), (11, 121));
        if geometric {
            let mut lines = 0;
            for i in 0..11 {
                for j in 0..11 {
                    let z = table[11 * i];
                    let q = table[11 * j];
                    let w = f.add(z, f.times(b as i64, q));
                    assert_eq!(f.pi(q), q);
                    assert_eq!(f.times(11, q), None);
                    assert_eq!(w.is_none(), (i + b * j) % 11 == 0);
                    lines += usize::from(w.is_none());
                }
            }
            assert_eq!(lines, 11);
            for j in 0..121 {
                let q = table[j];
                let delta = f.add(f.pi(q), q.map(|(x, y)| (x, scale(-1, y))));
                assert_eq!(delta, table[22 * j % 121]);
                assert_eq!(delta.is_none(), j % 11 == 0);
            }
            println!(
                "{}",
                json!({"row":index,"rational_kernel":lines,"verification":take_cost()})
            );
        }
        let measure = |shared| {
            let mut costs = [[0; 4]; 2];
            let mut count = [0; 2];
            for &(mut ij, mut pair) in &panel {
                if index == 11 {
                    ij.swap(0, 1);
                    pair.swap(0, 1);
                }
                let [i, j] = ij;
                let r = (i + b * j) % 121;
                let want = (r % 11 == 0).then_some([table[r], table[(r + 11 * j) % 121]]);
                let cell = usize::from(want.is_some());
                assert_eq!(paired_readout(f, pair, b as i64, coeff, shared), want);
                count[cell] += 1;
                for (sum, delta) in costs[cell].iter_mut().zip(take_cost()) {
                    *sum += delta;
                }
            }
            assert_eq!(count, [110, 11]);
            costs
        };
        let frobenius = geometric.then(|| measure(Readout::Frobenius));
        let mixed = joint.then(|| measure(Readout::Joint));
        let independent = measure(Readout::Integer);
        let shared = measure(Readout::Trace);
        for &m in matrices {
            let cost = measure(Readout::Polarized(m));
            assert_eq!(cost, measure(Readout::Polarized(m)));
            assert_eq!(cost[0], shared[0]);
            println!("{}", json!({"row":index,"matrix":m,"accepted":cost[1]}));
        }
        if let Some(cost) = mixed {
            assert_eq!(measure(Readout::Joint), cost);
            assert_eq!(cost[0], shared[0]);
            println!("{}", json!({"row":index,"joint":cost[1]}));
        }
        if let Some(cost) = frobenius {
            assert_eq!(measure(Readout::Frobenius), cost);
            assert_eq!(cost[0], independent[0]);
            println!("{}", json!({"row":index,"frobenius":cost[1]}));
        } else {
            assert_eq!(measure(Readout::Integer), independent);
        }
        assert_eq!(independent[0], shared[0]);
        println!(
            "{}",
            json!({"row":index,"rejected":shared[0],"independent":independent[1],"shared":shared[1],"kernel":kernel.len(),"image":image.len()})
        );
    }
}

#[test]
fn cm19_exact_basis() {
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let (table, t) = primary_table(f);
    let coeff = quotient(COMPLEMENT);
    let signed = |n: i64, q: Point| {
        let v = f.times(n.abs(), q);
        if n < 0 {
            v.map(|(x, y)| (x, scale(-1, y)))
        } else {
            v
        }
    };
    // The numerator of four times the norm bounds |b| by 5 and
    // |2a-3b| by 22. Consequently |a| is at most 18.
    for k in 1..11i64 {
        let mut candidates = Vec::new();
        for a in -18..=18i64 {
            for b in -5..=5i64 {
                let norm = a * a - 3 * a * b + 7 * b * b;
                assert_eq!(4 * norm, (2 * a - 3 * b).pow(2) + 19 * b * b);
                if norm <= 121 && (a + 23 * b).rem_euclid(121) == 11 * k {
                    candidates.push((norm, [a, b]));
                }
            }
        }
        candidates.sort();
        let degree = candidates[0].0;
        let best: Vec<_> = candidates
            .iter()
            .filter_map(|&(n, d)| (n == degree).then_some(d))
            .collect();
        println!(
            "{}",
            json!({"k":k,"degree":degree,"minimizers":best,"in_disk":candidates.len()})
        );
        if k == 1 {
            assert_eq!(degree, 121);
        }
        if k == 2 {
            assert_eq!(degree, 11);
        }
        for [a, b] in best {
            for j in 0..121 {
                let w = table[11 * ((j + 3) % 11)];
                let q = f.add(table[j], t);
                let diff = f.add(signed(a, q), signed(b, f.pi(q)));
                let target = f.add(w, table[11 * (k as usize * j % 11)]);
                let project = |p| short_admit(f, p, 0, Arm::Quotient, Some(coeff), true);
                let first = f.add(w, t);
                assert_eq!(project(first), Some(w));
                assert_eq!(project(f.add(first, diff)), Some(target));
            }
        }
    }
}

fn norm_disk(limit: i128, lambda: i128, e: i128) -> [i128; 11] {
    let mut minima = [limit + 1; 11];
    let r = (4 * limit).isqrt();
    let width = (4 * limit / 19).isqrt();
    for b in -width..=width {
        let bound = (r + 3 * b.abs()) / 2;
        for a in -bound..=bound {
            let n = a * a - 3 * a * b + 7 * b * b;
            if n == 0 || n > limit {
                continue;
            }
            let val = (a + b * lambda).rem_euclid(11 * e);
            if val % e == 0 {
                let i = (val / e) as usize;
                minima[i] = minima[i].min(n);
            }
        }
    }
    minima
}

fn sum_powers(x: i128, n: i128, m: i128) -> (i128, i128) {
    if n == 0 {
        return (1, 0);
    }
    let (u, s) = sum_powers(x, n / 2, m);
    let square = u * u % m;
    let sum = s * (1 + u) % m;
    if n % 2 == 0 {
        (square, sum)
    } else {
        (square * x % m, (sum + square) % m)
    }
}

#[test]
fn cm19_degree_tower() {
    let (mut lambda, mut e) = (1i128, 1i128);
    let mut delta = [1i128, 0i128];
    let mut factor = 1;
    let small = norm_disk(11, 1, 1);
    for v in 1..=10 {
        e *= 11;
        let modulus = 11 * e;
        let roots: Vec<_> = (0..11)
            .map(|j| lambda + e * j)
            .filter(|&x| (x * x + 3 * x + 7) % modulus == 0)
            .collect();
        assert_eq!(roots.len(), 1);
        lambda = roots[0];
        assert_eq!(sum_powers(lambda, e, modulus), (1, e));
        let [a, b] = delta;
        delta = [-a - 7 * b, a - 4 * b];
        factor = 2 * factor % 11;
        let [c, d] = delta;
        assert_eq!(c * c - 3 * c * d + 7 * d * d, e);
        assert_eq!((c + d * lambda).rem_euclid(modulus), factor * e);
        let mut degrees = [0i128; 11];
        for k in 1..11i128 {
            let r = (1..11).find(|&j| j * factor % 11 == k).unwrap();
            let best = small[r as usize];
            assert!(best <= 11);
            let mut hits = 0;
            for u in -6..=6i128 {
                for w in -1..=1i128 {
                    if (u + w).rem_euclid(11) != r || u * u - 3 * u * w + 7 * w * w != best {
                        continue;
                    }
                    let x = c * u - 7 * d * w;
                    let y = c * w + d * u - 3 * d * w;
                    assert_eq!((x + y * lambda).rem_euclid(modulus), e * k);
                    assert_eq!(x * x - 3 * x * y + 7 * y * y, e * best);
                    hits += 1;
                }
            }
            assert!(hits > 0);
            degrees[k as usize] = e * best;
        }
        if v <= 4 {
            assert_eq!(norm_disk(modulus, lambda, e)[1..], degrees[1..]);
        }
        assert_eq!(degrees[1..].iter().min(), Some(&e));
        println!(
            "{}",
            json!({"v":v,"e":e,"lambda":lambda,"factor":factor,"degrees":&degrees[1..],"direct_disk":v<=4})
        );
    }
}

#[test]
fn cm19_joint_descent() {
    let small = norm_disk(11, 1, 1);
    let mut comparisons = [0usize; 3];
    for v in 1..=6 {
        let h = 11i128.pow(v);
        let m = 11 * h;
        let lambda = i128::from(root(1, m as i64));
        for u in [1, 2, 5, 10, 13] {
            let e = h * u;
            let mut n = 11i128.pow(2 * v + 3);
            let mut z = ring_power(e as i64, n);
            z[0] -= 1;
            for _ in 0..=v {
                z = divide_delta(z, n);
                n /= 11;
            }
            let unit = (z[0] + z[1] * lambda) % m;
            let s = unit % 11;
            let r = (1..11).find(|&r| r * s % 11 == 1).unwrap();
            assert_eq!(r * u % 11, 2i128.pow(v) % 11);
            assert_eq!(sum_powers(lambda, e, m), (1, e % m));
            for k in 1..11 {
                let residue = k * r % 11;
                let best = small[residue as usize];
                let (a, b) = (-6..=6i128)
                    .flat_map(|a| (-1..=1i128).map(move |b| (a, b)))
                    .find(|&(a, b)| {
                        (a + b).rem_euclid(11) == residue && a * a - 3 * a * b + 7 * b * b == best
                    })
                    .unwrap();
                let mut det = (a + b * lambda).rem_euclid(m);
                for _ in 0..v {
                    det = det * (lambda - 1) % m;
                }
                let [aa, bb, cc, dd] = [r, (r * s - 1) * det, 1 - r * s, s * (2 - r * s) * det];
                assert_eq!(aa * dd - bb * cc, det);
                let cols = [aa * h, bb, (aa + cc) * h, bb + dd].map(|x| (x * unit).rem_euclid(m));
                assert_eq!(cols, [h, 0, h, k * e % m]);
                let inv = (1..11).find(|&j| j * 2i128.pow(v) % 11 == 1).unwrap();
                let staged = small[(r * r % 11) as usize] * small[(k * u * inv % 11) as usize];
                comparisons[if best < staged {
                    0
                } else if best == staged {
                    1
                } else {
                    2
                }] += 1;
                if e == 11 && k == 1 {
                    assert_eq!((r, s, a, b, best, staged), (2, 6, 2, 0, 4, 77));
                }
            }
        }
    }
    println!("{}", json!({"lower_equal_higher":comparisons}));
    assert_eq!(comparisons[2], 0);
    readout_panel(false, true);
}

// Compare in the invertible output basis (first, second minus first).
// Columns are (2X, -11X) and (Y,22Y,-120Y) for X=UW and Y=TQ.
fn compare_minimizers<P: Copy + Eq + std::fmt::Debug>(
    points: &[P],
    zero: P,
    add: impl Fn(P, P) -> P,
    pi: impl Fn(P) -> P,
    expected: impl Fn(usize, usize) -> bool,
) -> [usize; 4] {
    let mul = |k: i64, p: P| {
        let mut z = zero;
        for i in (0..=k.ilog2()).rev() {
            z = add(z, z);
            if k >> i & 1 == 1 {
                z = add(z, p);
            }
        }
        z
    };
    let columns: Vec<_> = points
        .iter()
        .map(|&p| {
            let x = add(mul(4535, p), mul(388, pi(p)));
            let px = pi(x);
            // Keep the negative contributions on the opposite side of
            // each equality, avoiding an order assumption.
            [
                mul(2, x),
                mul(11, x),
                px,
                x,
                mul(22, px),
                mul(22, x),
                mul(120, px),
                mul(120, x),
            ]
        })
        .collect();
    let mut counts = [0; 4];
    for (i, &[xx, c, ..]) in columns.iter().enumerate() {
        for (j, &[_, _, px, x, h, g, r, s]) in columns.iter().enumerate() {
            let same = h == g && add(px, add(c, r)) == add(x, s);
            let direct = xx == zero && px == x;
            let mixed = add(xx, h) == g && add(c, r) == s;
            assert_eq!(same, expected(i, j));
            if !same && counts[0] == i * points.len() + j {
                println!("separated {:?} {:?}", points[i], points[j]);
            }
            for (n, ok) in counts
                .iter_mut()
                .zip([same, direct, mixed, direct && mixed])
            {
                *n += usize::from(ok);
            }
        }
    }
    counts
}

#[test]
fn cm19_distinct_minimizers() {
    use super::elliptic_a::{add, valid, EK};
    use super::field49_a::{BASE, K};
    BASE.validate();
    let mut points = vec![None];
    let elements: Vec<_> = (0..49).map(|i| K([i % 7, i / 7])).collect();
    for &x in &elements {
        for &y in &elements {
            if valid(BASE, Some((x, y))) {
                points.push(Some((x, y)));
            }
        }
    }
    assert_eq!(points.len(), 55);
    let pi = |p: EK| p.map(|(x, y)| (BASE.conjugate(x), BASE.conjugate(y)));
    let quad = compare_minimizers(
        &points,
        None,
        |p, q| add(BASE, p, q),
        pi,
        |i, j| [i, j].into_iter().all(|k| pi(points[k]) == points[k]),
    );
    assert_eq!(quad, [121, 11, 11, 11]);

    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let (table, t) = primary_table(f);
    let panel: Vec<_> = table[..121].iter().map(|&p| f.add(p, t)).collect();
    let ext = compare_minimizers(
        &panel,
        None,
        |p, q| f.add(p, q),
        |p| f.pi(p),
        |i, _| i % 11 == 0,
    );
    assert_eq!(ext, [1331, 11, 11, 11]);

    // No rational root, so Frobenius cycles the three nonidentity
    // two-torsion points. Their sum is zero, represented by XOR.
    assert!((0..7).all(|x| (x * x * x + 2 * x + 6) % 7 != 0));
    let two = compare_minimizers(
        &[0u8, 1, 2, 3],
        0,
        |x, y| x ^ y,
        |x| [0, 2, 3, 1][x as usize],
        |i, j| i == (j ^ [0, 2, 3, 1][j]),
    );
    assert_eq!(two, [4, 4, 4, 1]);
    println!(
        "{}",
        json!({"quadratic":quad,"translated_primary":ext,"two_torsion":two})
    );
}

#[test]
fn cm19_residual_kernels() {
    use std::collections::{BTreeMap, BTreeSet};
    type O = [i64; 2];
    let add = |[a, b]: O, [c, d]: O| [a + c, b + d];
    let mul = |[a, b]: O, [c, d]: O| [a * c - 7 * b * d, a * d + b * c - 3 * b * d];
    let norm = |[a, b]: O| a * a - 3 * a * b + 7 * b * b;
    let rational = |[a, b]: O| (a + b).rem_euclid(11);
    let delta = [-1, 1];
    let mut totals = BTreeMap::new();
    for r in 1..11 {
        let s = (1..11).find(|&s| s * r % 11 == 1).unwrap();
        for k in 1..11 {
            let mut disk: Vec<_> = (-6..=6)
                .flat_map(|a| (-1..=1).map(move |b| [a, b]))
                .filter(|&x| rational(x) == r * k % 11 && norm(x) <= 11)
                .collect();
            disk.sort_by_key(|&x| norm(x));
            let alpha @ [u, v] = disk[0];
            let m = norm(alpha);
            assert_eq!(disk.iter().filter(|&&x| norm(x) == m).count(), 1);
            assert_ne!(u % 7, 0);
            let rem = |x| mul(x, [u - 3 * v, -v]).map(|z| z.rem_euclid(m));
            let mut reps = BTreeMap::new();
            for a in 0..m {
                for b in 0..m {
                    reps.entry(rem([a, b])).or_insert([a, b]);
                }
            }
            let elements: Vec<_> = reps.into_values().collect();
            assert_eq!(elements.len(), m as usize);
            let zero = rem([0, 0]);
            let unit = rem([1, 0]);
            for &x in &elements {
                if rem(x) != zero {
                    assert!(elements.iter().any(|&y| rem(mul(x, y)) == unit));
                }
            }
            let shifts: Vec<_> = elements.iter().map(|&x| mul(delta, x)).collect();
            assert_eq!(
                shifts
                    .iter()
                    .map(|&x| rem(x))
                    .collect::<BTreeSet<_>>()
                    .len(),
                elements.len()
            );
            let a = [r, 0];
            let b = mul([r * s - 1, 0], alpha);
            let c = [1 - r * s, 0];
            let d = mul([s * (2 - r * s), 0], alpha);
            let mut kernels = BTreeSet::new();
            for &x in &shifts {
                for &y in &shifts {
                    // Right multiplication by upper then lower reaches both charts.
                    let bb = add(b, mul(a, x));
                    let dd = add(d, mul(c, x));
                    let aa = add(a, mul(bb, y));
                    let cc = add(c, mul(dd, y));
                    assert_eq!(add(mul(aa, dd), mul([-1, 0], mul(bb, cc))), alpha);
                    assert_eq!([aa, bb, cc, dd].map(rational), [r, 0, 0, k]);
                    let mut line = BTreeSet::new();
                    for &i in &elements {
                        for &j in &elements {
                            if rem(add(mul(aa, i), mul(bb, j))) == zero
                                && rem(add(mul(cc, i), mul(dd, j))) == zero
                            {
                                line.insert((i, j));
                            }
                        }
                    }
                    assert_eq!(line.len(), elements.len());
                    kernels.insert(line);
                }
            }
            let count = if m == 1 { 1 } else { m + 1 };
            assert_eq!(kernels.len(), count as usize);
            for (i, line) in kernels.iter().enumerate() {
                for other in kernels.iter().take(i) {
                    assert_eq!(line.intersection(other).count(), 1);
                }
            }
            if (r, k) == (2, 1) {
                assert_eq!(alpha, [2, 0]);
                for axis in [0, 1] {
                    assert!(kernels
                        .iter()
                        .any(|line| line.iter().all(|&(i, j)| [i, j][axis] == [0, 0])));
                }
            }
            *totals.entry((m, count)).or_insert(0usize) += 1;
        }
    }
    println!("residual (norm, kernels) and case counts {totals:?}");
    assert_eq!(totals.len(), 5);
    assert!(totals.values().all(|&v| v == 20));
}

#[test]
fn cm19_splitting_fields() {
    use num_bigint::BigInt as Z;
    type O = [Z; 2];
    let multiply = |[a, b]: &O, [c, d]: &O| [a * c - b * d * 7, a * d + b * c - b * d * 3];
    let divide = |x: &O, [a, b]: &O| {
        let denominator = a * a - a * b * 3 + b * b * 7;
        let z = multiply(x, &[a - b * 3, -b]);
        z.iter()
            .all(|v| v % &denominator == Z::from(0))
            .then(|| z.map(|v| v / &denominator))
    };
    let delta = [Z::from(-1), Z::from(1)];
    let numerator = |n: i64| {
        let mut p = [Z::from(1), Z::from(0)];
        for _ in 0..n {
            let [a, b] = p;
            p = [-&b * 7, a - b * 3];
        }
        p[0] -= 1;
        p
    };
    for e in [11, 22, 33, 44, 55, 66, 110, 121] {
        let z = numerator(e);
        let trace = divide(&z, &delta).unwrap();
        let mut quotient = divide(&trace, &delta).unwrap();
        if e == 121 {
            quotient = divide(&quotient, &delta).unwrap();
        }
        let mut degrees = Vec::new();
        for residue in 1..11 {
            let norm = |[a, b]: [i128; 2]| a * a - 3 * a * b + 7 * b * b;
            let alpha @ [a, b] = (-6..=6i128)
                .flat_map(|i| (-1..=1i128).map(move |j| [i, j]))
                .filter(|[i, j]| (i + j).rem_euclid(11) == residue)
                .min_by_key(|&x| norm(x))
                .unwrap();
            let m = norm(alpha);
            let zero = |x| ring_mul(x, [a - 3 * b, -b], m) == [0, 0];
            let times = if m == 1 {
                1
            } else {
                let t = (1..=10)
                    .find(|&n| {
                        let [x, y] = ring_power(n, m);
                        zero([x - 1, y])
                    })
                    .unwrap();
                let characteristic = if m == 4 { 2 } else { m as i64 };
                if e % t == 0 {
                    characteristic
                } else {
                    t / gcd(e, t)
                }
            };
            let factor = alpha.map(Z::from);
            let left = multiply(&quotient, &factor);
            let right = multiply(&trace, &factor);
            let mut sum = [0, 0];
            for j in 1..=times {
                let power = ring_power(e * (j - 1), m);
                sum = [sum[0] + power[0], sum[1] + power[1]];
                let target = numerator(e * j);
                let split = j == times;
                assert_eq!(zero(sum), split);
                assert_eq!(divide(&target, &left).is_some(), split);
                assert_eq!(divide(&target, &right).is_some(), split);
            }
            degrees.push(e * times);
        }
        if e == 11 {
            assert_eq!(degrees[1], 33);
        }
        println!("{}", json!({"degree":e,"splitting":degrees}));
    }
}

type RingMatrix = [[i64; 2]; 4];

fn ring_action(f: Field, [p, q]: [Point; 2], [a, b, c, d]: RingMatrix) -> [Point; 2] {
    let pi = |p, s: [i64; 2], t: [i64; 2]| {
        if s[1] != 0 || t[1] != 0 {
            f.pi(p)
        } else {
            None
        }
    };
    let fp = pi(p, a, c);
    let fq = pi(q, b, d);
    let row = |[i, j]: [i64; 2], [k, l]: [i64; 2]| {
        let mut terms = [(i, p), (j, fp), (k, q), (l, fq)]
            .into_iter()
            .filter(|&(n, _)| n != 0)
            .map(|(n, x): (i64, Point)| {
                let t = leading(f, n.abs(), x);
                if n < 0 {
                    t.map(|(x, y)| (x, scale(-1, y)))
                } else {
                    t
                }
            });
        let first = terms.next().unwrap();
        terms.fold(first, |x, y| f.add(x, y))
    };
    [row(a, b), row(c, d)]
}

pub(super) fn measure_polar_chain(steps: &[RingMatrix], matrix: RingMatrix, prefixes: &[Matrix]) {
    take_cost();
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let (table, t) = primary_table(f);
    let tt = f.add(t, t);
    let coeff = quotient(COMPLEMENT);
    let apply = |p| apply_quotient(f, p, f.pi(p), coeff[0], coeff[1], true);
    let setup = take_cost();
    let mut panel = Vec::new();
    for x in 0..11 {
        for y in 0..11 {
            let i = x + 11 * y;
            let j = y + 11 * x;
            panel.push(([i, j], [f.add(table[i], t), f.add(table[j], tt)]));
        }
    }
    println!("{}", json!({"setup":setup,"generation":take_cost()}));
    let scalar = (coeff[0] + 23 * coeff[1]) % 121;
    for index in 0..12 {
        let b = index % 11;
        let mut totals = [[[0; 4]; 2]; 4];
        let mut counts = [0; 2];
        let mut checks = [0; 4];
        for &(mut ij, mut pair) in &panel {
            if index == 11 {
                ij.swap(0, 1);
                pair.swap(0, 1);
            }
            let [i, j] = ij;
            let r = (i + b * j) % 121;
            let want = (r % 11 == 0).then_some([table[r], table[(r + 11 * j) % 121]]);
            let cell = usize::from(want.is_some());
            counts[cell] += 1;
            let [z, q] = pair;
            let prepare = || {
                let w = if b == 0 {
                    z
                } else {
                    f.add(z, leading(f, b as i64, q))
                };
                let x = apply(w);
                if x.is_some_and(|(a, b)| a[1..] != [0; 10] || b[1..] != [0; 10]) {
                    return None;
                }
                Some([x, apply(q)])
            };
            let literal = || prepare().map(|v| steps.iter().fold(v, |x, &m| ring_action(f, x, m)));
            assert_eq!(literal(), want);
            let raw = take_cost();
            assert_eq!(prepare().map(|v| ring_action(f, v, matrix)), want);
            let collapsed = take_cost();
            assert_eq!(
                prepare().map(|[x, y]| {
                    let first = f.add(x, x);
                    [first, f.add(first, leading(f, 22, y))]
                }),
                want
            );
            let reduced = take_cost();
            assert_eq!(
                paired_readout(f, pair, b as i64, coeff, Readout::Trace),
                want
            );
            let shared = take_cost();
            assert_eq!(literal(), want);
            assert_eq!(take_cost(), raw);
            for (sum, cost) in totals.iter_mut().zip([raw, collapsed, reduced, shared]) {
                if cell == 0 {
                    assert_eq!(cost, raw);
                }
                for (a, v) in sum[cell].iter_mut().zip(cost) {
                    *a += v;
                }
            }
            if let Some(mut v) = prepare() {
                for (&step, &[a, b, c, d]) in steps.iter().zip(prefixes) {
                    v = ring_action(f, v, step);
                    let at = |x: i64, y: i64| {
                        table[((x * r as i64 + y * j as i64) * scalar % 121) as usize]
                    };
                    assert_eq!(v, [at(a, b), at(c, d)]);
                }
            }
            for (a, v) in checks.iter_mut().zip(take_cost()) {
                *a += v;
            }
        }
        assert_eq!(counts, [110, 11]);
        println!(
            "{}",
            json!({"row":index,"counts":counts,"verification":checks,"rejected":totals[0][0],"accepted":totals.map(|x|x[1])})
        );
    }
}

pub(super) fn measure_complete_actions(cases: &[(i64, RingMatrix, [i64; 4])]) {
    take_cost();
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let (table, t) = primary_table(f);
    let tt = f.add(t, t);
    let coeff = quotient(COMPLEMENT);
    assert_eq!([coeff[0], coeff[1]], [4535, 388]);
    let apply = |p| apply_quotient(f, p, f.pi(p), coeff[0], coeff[1], true);
    let neg = |p: Point| p.map(|(x, y)| (x, scale(-1, y)));
    let small = |p, n: i64| match n.rem_euclid(11) {
        0 => None,
        v @ 1..=5 => leading(f, v, p),
        v => neg(leading(f, 11 - v, p)),
    };
    let setup = take_cost();
    for (i, j) in [(1, 0), (0, 1), (1, 4), (11, 1)] {
        let w = f.add(table[i], t);
        let q = f.add(table[j], tt);
        let generation = take_cost();
        let mut totals = [[0; 4]; 3];
        let mut wins = [0; 3];
        for &(k, m, [a, b, c, d]) in cases {
            assert_eq!([a % 11, b, c % 11, d], [2, 0, 2, 22 * k % 121]);
            let at = |s: i64, r: i64| table[((s * i as i64 + r * j as i64) * 28 % 121) as usize];
            let want = [at(a, b), at(c, d)];
            let evaluate = |arm| {
                let x = apply(w);
                match arm {
                    0 => ring_action(f, [x, apply(q)], m),
                    1 => {
                        let y = apply(q);
                        [leading(f, a, x), f.add(leading(f, c, x), leading(f, d, y))]
                    }
                    _ => {
                        let rho = f.add(x, x);
                        let tw = f.add(f.pi(x), neg(x));
                        let shift = |p, n| (0..n).fold(p, |r, _| f.pi(r));
                        let two = f.add(q, f.pi(q));
                        let four = f.add(two, shift(two, 2));
                        let five = f.add(q, f.pi(four));
                        let ten = f.add(five, shift(five, 5));
                        let tq = f.add(q, f.pi(ten));
                        let adjust = |s| f.add(rho, small(tw, (28 * s - 56) / 11));
                        [adjust(a), f.add(adjust(c), small(tq, k))]
                    }
                }
            };
            let mut costs = [0; 3];
            for (arm, total) in totals.iter_mut().enumerate() {
                assert_eq!(evaluate(arm), want);
                let cost = take_cost();
                assert_eq!(evaluate(arm), want);
                assert_eq!(cost, take_cost());
                costs[arm] = cost[0];
                for (sum, v) in total.iter_mut().zip(cost) {
                    *sum += v;
                }
            }
            let least = *costs.iter().min().unwrap();
            for (n, v) in wins.iter_mut().zip(costs) {
                *n += usize::from(v == least);
            }
        }
        println!(
            "{}",
            json!({"shared_setup":setup,"input":[i,j],"generation":generation,"totals":totals,"min_mul_including_ties":wins})
        );
    }
}

pub(super) fn measure_full_word(
    k: i64,
    steps: &[RingMatrix],
    m: RingMatrix,
    prefixes: &[[i64; 4]],
) {
    take_cost();
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let (table, t) = primary_table(f);
    let tt = f.add(t, t);
    let [a, b, _] = quotient(COMPLEMENT);
    let apply = |p| apply_quotient(f, p, f.pi(p), a, b, true);
    let setup = take_cost();
    let mut totals = [[0; 4]; 4];
    let mut checks = [0; 4];
    let mut generation = [0; 4];
    let mut minima = [0; 4];
    let accumulate = |out: &mut Cost, v: Cost| {
        for (x, y) in out.iter_mut().zip(v) {
            *x += y;
        }
    };
    for (i, j) in [(1, 0), (0, 1), (1, 4), (11, 1)] {
        let w = f.add(table[i], t);
        let q = f.add(table[j], tt);
        accumulate(&mut generation, take_cost());
        let at = |r: i64, s: i64| table[((r * i as i64 + s * j as i64) * 28 % 121) as usize];
        let want = [at(2, 0), at(2, 22 * k)];
        let evaluate = |arm| {
            let x = apply(w);
            match arm {
                0 => steps
                    .iter()
                    .fold([x, apply(q)], |v, &step| ring_action(f, v, step)),
                1 => ring_action(f, [x, apply(q)], m),
                2 => {
                    let first = f.add(x, x);
                    [first, f.add(first, leading(f, 22 * k % 121, apply(q)))]
                }
                _ => {
                    let first = f.add(x, x);
                    let shift = |p, n| (0..n).fold(p, |r, _| f.pi(r));
                    let two = f.add(q, f.pi(q));
                    let four = f.add(two, shift(two, 2));
                    let five = f.add(q, f.pi(four));
                    let ten = f.add(five, shift(five, 5));
                    let trace = f.add(q, f.pi(ten));
                    let delta = if k <= 5 {
                        leading(f, k, trace)
                    } else {
                        leading(f, 11 - k, trace).map(|(x, y)| (x, scale(-1, y)))
                    };
                    [first, f.add(first, delta)]
                }
            }
        };
        let mut costs = [0; 4];
        for (arm, total) in totals.iter_mut().enumerate() {
            assert_eq!(evaluate(arm), want);
            let cost = take_cost();
            assert_eq!(evaluate(arm), want);
            assert_eq!(take_cost(), cost);
            costs[arm] = cost[0];
            accumulate(total, cost);
        }
        let min = *costs.iter().min().unwrap();
        for (v, c) in minima.iter_mut().zip(costs) {
            *v += usize::from(c == min);
        }
        let mut v = [apply(w), apply(q)];
        assert_eq!(prefixes.len(), steps.len());
        for (&step, &[r, s, u, z]) in steps.iter().zip(prefixes) {
            v = ring_action(f, v, step);
            assert_eq!(v, [at(r, s), at(u, z)]);
        }
        accumulate(&mut checks, take_cost());
    }
    println!(
        "{}",
        json!({"k":k,"prefixes":steps.len()*4,"setup":setup,"generation":generation,"verification":checks,"totals":totals,"min_mul_including_ties":minima})
    );
}

const SEVEN: [(usize, usize, i64); 7] = [
    (0, 3, 1),
    (1, 2, -1),
    (1, 0, 1),
    (0, 1, -1),
    (3, 2, -1),
    (4, 1, -1),
    (5, 2, -1),
];
fn negate_point(p: Point) -> Point {
    p.map(|(x, y)| (x, scale(-1, y)))
}
fn seven_steps(f: Field, p: Point) -> [Point; 8] {
    let mut v = [None; 8];
    v[0] = p;
    for (i, (j, k, s)) in SEVEN.into_iter().enumerate() {
        let t = (0..k).fold(v[j], |q, _| f.pi(q));
        v[i + 1] = f.add(v[i], if s < 0 { negate_point(t) } else { t });
    }
    v
}
fn seven_admit(f: Field, p: Point, trace_first: bool) -> Option<Point> {
    if trace_first {
        let shift = |x, n| (0..n).fold(x, |q, _| f.pi(q));
        let two = f.add(p, f.pi(p));
        let four = f.add(two, shift(two, 2));
        let five = f.add(p, f.pi(four));
        let ten = f.add(five, shift(five, 5));
        if f.add(p, f.pi(ten)).is_some() {
            return None;
        }
    }
    let z = negate_point(seven_steps(f, p)[7]);
    z.is_none_or(|(x, y)| x[1..] == [0; 10] && y[1..] == [0; 10])
        .then_some(z)
}

pub(super) fn replay_seven() {
    let direct = measure_panel(Arm::Quotient, true);
    let short = measure_panel(Arm::ShortQuotient, true);
    let seven = measure_panel(Arm::Seven, true);
    let guard = measure_panel(Arm::TraceSeven, true);
    assert_eq!(direct.0, 474408);
    assert_eq!(short.0, 241725);
    for (arm, cost) in [
        (Arm::Quotient, direct),
        (Arm::ShortQuotient, short),
        (Arm::Seven, seven),
        (Arm::TraceSeven, guard),
    ] {
        assert_eq!(cost, measure_panel(arm, true));
        assert_eq!((cost.1, cost.2), (direct.1, direct.2));
    }
    let mut coeff = vec![[1, 0]];
    for (j, k, s) in SEVEN {
        let [a, b] = *coeff.last().unwrap();
        let [x, y] = (0..k).fold(coeff[j], |[x, y], _| [-7 * y, x - 3 * y]);
        coeff.push([a + s * x, b + s * y]);
    }
    println!("{}", json!({"coeff":coeff}));
    take_cost();
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let (table, t) = primary_table(f);
    let offsets = [2, 3, 5].map(|n| f.times(n, t));
    let setup = take_cost();
    let mut checks = 0;
    for z in offsets {
        for (i, &base) in table[..121].iter().enumerate() {
            let p = f.add(base, z);
            let pi = f.pi(p);
            let v = seven_steps(f, p);
            let signed = |n: i64, q| {
                if n < 0 {
                    negate_point(f.times(-n, q))
                } else {
                    f.times(n, q)
                }
            };
            for (&[a, b], &q) in coeff.iter().zip(&v).skip(1) {
                assert_eq!(f.add(signed(a, p), signed(b, pi)), q);
                checks += 1;
            }
            assert_eq!(negate_point(v[7]), table[56 * i % 121]);
        }
    }
    println!(
        "{}",
        json!({"oracle_setup":setup,"prefix_checks":checks,"oracle":take_cost()})
    );
}

fn cached_seven(f: Field, p: Point, arm: Arm) -> Option<Point> {
    let out = cached_word(f, p, arm)?;
    out.is_none_or(|(x, y)| x[1..] == [0; 10] && y[1..] == [0; 10])
        .then_some(out)
}
fn cached_word(f: Field, p: Point, arm: Arm) -> Option<Point> {
    let shift = |x, n| (0..n).fold(x, |q, _| f.pi(q));
    let pi = f.pi(p);
    if matches!(arm, Arm::EqualQuotient | Arm::EqualSeven) {
        let two = f.add(p, pi);
        let four = f.add(two, shift(two, 2));
        let five = f.add(p, f.pi(four));
        let ten = f.add(five, shift(five, 5));
        if f.pi(ten) != negate_point(p) {
            return None;
        }
        if arm == Arm::EqualQuotient {
            let [a, b, _] = quotient(COMPLEMENT);
            let u = apply_quotient(f, p, pi, a, b, true);
            let out = f.add(u, u);
            return out
                .is_none_or(|(x, y)| x[1..] == [0; 10] && y[1..] == [0; 10])
                .then_some(out);
        }
    }
    let x1 = f.add(p, shift(pi, 2));
    let z = f.pi(x1);
    let zz = f.pi(z);
    if matches!(arm, Arm::SharedSeven | Arm::SharedTen) {
        let six = f.add(f.add(x1, z), zz);
        let pass = if arm == Arm::SharedTen {
            let tail = f.add(six, negate_point(p));
            six == negate_point(shift(tail, 5))
        } else {
            f.add(six, shift(six, 6)) == p
        };
        if !pass {
            return None;
        }
    }
    let x2 = f.add(x1, negate_point(zz));
    let x3 = f.add(x2, x1);
    let x4 = f.add(x3, negate_point(pi));
    let x5 = f.add(x4, negate_point(shift(x3, 2)));
    if arm == Arm::Reordered {
        let y = f.add(f.pi(x5), x4);
        return Some(f.add(f.pi(y), negate_point(x5)));
    }
    let x6 = f.add(x5, negate_point(f.pi(x4)));
    let x7 = f.add(x6, negate_point(shift(x5, 2)));
    Some(negate_point(x7))
}

#[test]
fn cm19_shared_admission() {
    let baseline = measure_panel(Arm::TraceSeven, true);
    assert_eq!(baseline.0, 220389);
    for arm in [
        Arm::TraceSeven,
        Arm::CachedSeven,
        Arm::EqualQuotient,
        Arm::EqualSeven,
        Arm::SharedSeven,
    ] {
        let costs = measure_panel(arm, true);
        assert_eq!(costs, measure_panel(arm, true));
        assert_eq!((costs.1, costs.2), (baseline.1, baseline.2));
    }
}

#[test]
fn cm19_shared_ten() {
    for fresh in [true, false] {
        let baseline = measure_panel(Arm::Quotient, fresh);
        for arm in [
            Arm::Quotient,
            Arm::CachedSeven,
            Arm::EqualQuotient,
            Arm::EqualSeven,
            Arm::SharedSeven,
            Arm::SharedTen,
        ] {
            let cost = measure_panel(arm, fresh);
            assert_eq!((cost.1, cost.2), (baseline.1, baseline.2));
            assert_eq!(cost, measure_panel(arm, fresh));
        }
    }
}

fn tree_nine(f: Field, p: Point) -> Option<Point> {
    let shift = |x, n| (0..n).fold(x, |q, _| f.pi(q));
    let w1 = f.add(p, f.pi(p));
    let w2 = f.add(shift(w1, 4), p);
    let z = shift(w2, 2);
    let w3 = f.add(z, w1);
    let u = shift(w3, 3);
    let w4 = f.add(u, p);
    let v = shift(u, 3);
    if w4 != negate_point(v) {
        return None;
    }
    let a = f.add(z, v);
    let b = f.add(shift(a, 3), negate_point(w1));
    let c = f.add(b, shift(b, 2));
    let d = f.add(b, u);
    let out = f.add(shift(c, 2), negate_point(d));
    out.is_none_or(|(x, y)| x[1..] == [0; 10] && y[1..] == [0; 10])
        .then_some(out)
}

#[test]
fn cm19_tree_nine() {
    for fresh in [true, false] {
        let baseline = measure_panel(Arm::Quotient, fresh);
        for arm in [
            Arm::Quotient,
            Arm::CachedSeven,
            Arm::SharedTen,
            Arm::TreeNine,
        ] {
            let cost = measure_panel(arm, fresh);
            assert_eq!((cost.1, cost.2), (baseline.1, baseline.2));
            assert_eq!(cost, measure_panel(arm, fresh));
        }
    }
}
type PanelInput = (usize, Point, Point, Point);
fn panel_inputs(f: Field, fresh: bool) -> (Cost, Vec<PanelInput>) {
    let a = 16_341_293;
    let x = digits(9);
    let p = f.checked(x, f.pow(f.rhs(x), (SIZE + 1) / 4));
    let s = f.times(a, p);
    let t = f.times(121, p);
    assert!(t.is_some());
    assert_eq!(f.times(a, t), None);
    let mut cyclic = vec![None];
    for i in 1..=121 {
        cyclic.push(f.add(cyclic[i - 1], s));
    }
    assert_eq!(cyclic[121], None);
    assert_eq!(cyclic[11], Some((digits(1), digits(3))));
    let shifts = if fresh {
        let values = [2, 3, 5].map(|n| f.times(n, t));
        for (j, q) in values.iter().enumerate() {
            assert!(q.is_some() && !values[..j].contains(q));
        }
        values.to_vec()
    } else {
        vec![None, t]
    };
    let fixture = take_cost();
    let mut inputs = Vec::new();
    let mut panel = fixture;
    for shift in shifts {
        for (i, &expected) in cyclic[..121].iter().enumerate() {
            let input = f.add(expected, shift);
            let build = take_cost();
            for j in 0..4 {
                panel[j] += build[j];
            }
            inputs.push((i, expected, shift, input));
        }
    }
    (panel, inputs)
}

#[derive(Debug, Clone, Copy)]
enum SplitMethod {
    Reordered,
    PrimaryPair,
    OtherPair,
    Rotated,
    Scalar,
    Cofactor,
}

fn split_cost(method: SplitMethod, fresh: bool) -> (Cost, Cost, Cost) {
    take_cost();
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let m = 16_341_293;
    let inv = (1..121).find(|j| j * m % 121 == 1).unwrap();
    let setup = take_cost();
    let (panel, inputs) = panel_inputs(f, fresh);
    let mut eval = [0; 4];
    for (_, expected, shift, p) in inputs {
        let first = match method {
            SplitMethod::PrimaryPair => joint_pair(f, p, 3, 6, 922, 388),
            SplitMethod::OtherPair => joint_pair(f, p, 8, 9, 1798, 3757),
            SplitMethod::Rotated | SplitMethod::Reordered => {
                let arm = if matches!(method, SplitMethod::Reordered) {
                    Arm::Reordered
                } else {
                    Arm::CachedSeven
                };
                let y = cached_word(f, p, arm).unwrap();
                f.pi(f.pi(f.pi(y)))
            }
            SplitMethod::Scalar => leading(f, m * inv, p),
            SplitMethod::Cofactor => leading(f, inv, leading(f, m, p)),
        };
        let (primary, other) = if matches!(method, SplitMethod::OtherPair) {
            (f.add(p, first), negate_point(first))
        } else {
            (first, f.add(p, negate_point(first)))
        };
        assert_eq!(f.add(primary, other), p);
        let delta = take_cost();
        for j in 0..4 {
            eval[j] += delta[j];
        }
        assert_eq!((primary, other), (expected, shift));
    }
    let total: Cost = std::array::from_fn(|i| setup[i] + panel[i] + eval[i]);
    println!(
        "{}",
        json!({"method":format!("{method:?}"),"fresh":fresh,"inverse":inv,"setup":setup,"panel":panel,"eval":eval,"total":total})
    );
    (setup, panel, eval)
}

pub(super) fn primary_panels() {
    for fresh in [true, false] {
        let baseline = measure_panel(Arm::CachedSeven, fresh);
        for method in [
            SplitMethod::Rotated,
            SplitMethod::Scalar,
            SplitMethod::Cofactor,
        ] {
            let result = split_cost(method, fresh);
            assert_eq!((result.0, result.1), (baseline.1, baseline.2));
            assert_eq!(result, split_cost(method, fresh));
        }
    }
}

fn ten_tree(f: Field, p: Point, arm: Arm) -> Option<Point> {
    let shift = |x, n| (0..n).fold(x, |q, _| f.pi(q));
    let out = if arm == Arm::TenFirst {
        let w1 = f.add(p, f.pi(p));
        let u = shift(w1, 3);
        let w2 = f.add(shift(u, 4), p);
        let w3 = f.add(w2, u);
        let w4 = f.add(f.pi(w3), p);
        if f.pi(w4) != negate_point(w3) {
            return None;
        }
        let v = negate_point(shift(w2, 4));
        let a = f.add(negate_point(w4), v);
        let b = f.add(a, v);
        let c = f.add(b, negate_point(f.pi(a)));
        let d = f.add(b, v);
        f.add(shift(c, 2), negate_point(d))
    } else {
        assert_eq!(arm, Arm::TenSecond);
        let pi2 = shift(p, 2);
        let w1 = f.add(p, f.pi(pi2));
        let u = shift(w1, 4);
        let w2 = f.add(shift(u, 2), w1);
        let w3 = f.add(w2, pi2);
        let w4 = f.add(w2, u);
        let neg = negate_point(w3);
        if f.pi(w4) != neg {
            return None;
        }
        let a = f.add(neg, negate_point(p));
        let b = f.add(a, f.pi(w3));
        let v = shift(a, 4);
        let c = f.add(b, negate_point(v));
        let d = f.add(b, v);
        f.add(c, negate_point(shift(d, 4)))
    };
    out.is_none_or(|(x, y)| x[1..] == [0; 10] && y[1..] == [0; 10])
        .then_some(out)
}

#[test]
fn cm19_ten_trees() {
    for fresh in [true, false] {
        let baseline = measure_panel(Arm::SharedTen, fresh);
        for arm in [
            Arm::CachedSeven,
            Arm::SharedTen,
            Arm::TreeNine,
            Arm::TenFirst,
            Arm::TenSecond,
        ] {
            let cost = measure_panel(arm, fresh);
            assert_eq!((cost.1, cost.2), (baseline.1, baseline.2));
            assert_eq!(cost, measure_panel(arm, fresh));
        }
    }
}

fn class_cost(f: Field, p: Point, arm: Arm) -> (Option<Point>, Cost) {
    take_cost();
    let out = match arm {
        Arm::TenFirst | Arm::TenSecond => ten_tree(f, p, arm),
        Arm::SharedTen | Arm::CachedSeven | Arm::Reordered => cached_seven(f, p, arm),
        _ => unreachable!(),
    };
    (out, take_cost())
}

#[test]
fn cm19_order_mixture() {
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let x = digits(9);
    let generator = f.checked(x, f.pow(f.rhs(x), (SIZE + 1) / 4));
    let n = 121 * COMPLEMENT;
    assert_eq!(COMPLEMENT, 23 * LARGE);
    assert_eq!(f.times(n, generator), None);
    for p in [11, 23, LARGE] {
        assert!((2..).take_while(|i| i * i <= p).all(|i| p % i != 0));
        assert!(f.times(n / p, generator).is_some());
    }
    let arms = [
        Arm::SharedTen,
        Arm::TenFirst,
        Arm::TenSecond,
        Arm::CachedSeven,
    ];
    let mut totals = [[[[0u64; 4]; 4]; 2]; 3];
    let mut sizes = [[0u64; 2]; 3];
    for (a, phi) in [(1, 1u64), (11, 10), (121, 110)] {
        for b in [1, 23, LARGE, COMPLEMENT] {
            let d = a * b;
            let p = f.times(n / d, generator);
            let twice = f.add(p, p);
            let expected = (a != 121).then(|| f.times(COMPLEMENT, p));
            let other = expected.map(|x| f.add(x, x));
            let costs = arms.map(|arm| {
                let (out, c) = class_cost(f, p, arm);
                assert_eq!(out, expected);
                assert_eq!(class_cost(f, twice, arm), (other, c));
                c
            });
            let mut mult = phi;
            for prime in [23, LARGE] {
                if b % prime == 0 {
                    mult *= (prime - 1) as u64;
                }
            }
            let weights = [
                if b == 1 || b == COMPLEMENT { phi } else { 0 },
                if b == COMPLEMENT { 3 * phi } else { 0 },
                mult,
            ];
            let row = usize::from(expected.is_some());
            for (j, w) in weights.into_iter().enumerate() {
                sizes[j][row] += w;
                for (total, cost) in totals[j][row].iter_mut().zip(costs) {
                    for (v, k) in total.iter_mut().zip(cost) {
                        *v += w * k;
                    }
                }
            }
            println!(
                "{}",
                json!({"order":d,"primary":a,"complement":b,"weights":weights,"costs":costs})
            );
        }
    }
    assert_eq!(
        sizes,
        [
            [220, 22],
            [330, 33],
            [110 * COMPLEMENT as u64, 11 * COMPLEMENT as u64]
        ]
    );
    for (i, arm) in arms.into_iter().enumerate() {
        for (j, fresh) in [false, true].into_iter().enumerate() {
            let (_, _, _, no, yes) = measure_panel(arm, fresh);
            assert_eq!((no, yes), (totals[j][0][i], totals[j][1][i]));
        }
    }
    println!(
        "{}",
        json!({"arms":format!("{arms:?}"),"sizes":sizes,"totals":totals})
    );
}

fn screened_cost(f: Field, p: Point, arm: Arm) -> (Option<Point>, Cost, [u64; 2]) {
    let Some((x, y)) = p else {
        return (Some(None), [0; 4], [1, 0]);
    };
    let mut constant = true;
    let mut compared = 0;
    for &c in x[1..].iter().chain(&y[1..]) {
        constant &= c == 0;
        compared += 1;
    }
    let (out, cost) = if constant {
        (Some(p), [0; 4])
    } else {
        class_cost(f, p, arm)
    };
    (out, cost, [1, compared])
}

#[test]
fn cm19_rational_shortcut() {
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let x = digits(9);
    let g = f.checked(x, f.pow(f.rhs(x), (SIZE + 1) / 4));
    let arms = [
        Arm::SharedTen,
        Arm::TenFirst,
        Arm::TenSecond,
        Arm::CachedSeven,
    ];
    let mut rows = std::collections::BTreeMap::new();
    for a in [1, 11, 121] {
        for b in [1, 23, LARGE, COMPLEMENT] {
            let d = a * b;
            let p = f.times(121 * COMPLEMENT / d, g);
            let expected = (a != 121).then(|| f.times(COMPLEMENT, p));
            let costs = arms.map(|arm| {
                let (out, base) = class_cost(f, p, arm);
                let (check, cost, scan) = screened_cost(f, p, arm);
                assert_eq!(out, expected);
                assert_eq!(check, expected);
                assert_eq!(scan, [1, if d == 1 { 0 } else { 20 }]);
                assert_eq!(cost, if 11 % d == 0 { [0; 4] } else { base });
                cost
            });
            assert!(costs[1][0] <= costs[0][0]);
            rows.insert(d, costs);
            println!("{}", json!({"order":d,"costs":costs}));
        }
    }
    for fresh in [false, true] {
        for (index, arm) in arms.into_iter().enumerate() {
            let (base, setup, fixture, _, _) = measure_panel(arm, fresh);
            take_cost();
            assert!(f.irreducible());
            assert_eq!(take_cost(), setup);
            let (panel, inputs) = panel_inputs(f, fresh);
            assert_eq!(panel, fixture);
            let mut scan = [0u64; 2];
            let mut totals = [[0u64; 4]; 2];
            let mut predicted = [[0u64; 4]; 2];
            for (i, y, z, p) in inputs {
                let (out, cost, checks) = screened_cost(f, p, arm);
                assert_eq!(out, (i % 11 == 0).then_some(y));
                let a = if i == 0 {
                    1
                } else if i % 11 == 0 {
                    11
                } else {
                    121
                };
                let b = if z.is_some() { COMPLEMENT } else { 1 };
                let row = usize::from(out.is_some());
                for (v, n) in scan.iter_mut().zip(checks) {
                    *v += n;
                }
                for (v, n) in totals[row].iter_mut().zip(cost) {
                    *v += n;
                }
                for (v, n) in predicted[row].iter_mut().zip(rows[&(a * b)][index]) {
                    *v += n;
                }
            }
            assert_eq!(totals, predicted);
            let total = setup[0] + panel[0] + totals[0][0] + totals[1][0];
            println!(
                "{}",
                json!({"arm":format!("{arm:?}"),"fresh":fresh,"scan":scan,"base":base,"total":total,"totals":totals})
            );
        }
    }
}

fn joint_pair(f: Field, p: Point, i: usize, j: usize, a: u64, b: u64) -> Point {
    let u = (0..i).fold(p, |q, _| f.pi(q));
    let v = (i..j).fold(u, |q, _| f.pi(q));
    let table = [None, u, v, if a & b != 0 { f.add(u, v) } else { None }];
    let column = |k: u32| table[(((a >> k) & 1) + 2 * ((b >> k) & 1)) as usize];
    let top = (a | b).ilog2();
    let mut z = column(top);
    for k in (0..top).rev() {
        z = f.add(z, z);
        if ((a | b) >> k) & 1 != 0 {
            z = f.add(z, column(k));
        }
    }
    z
}

#[test]
fn cm19_pair_controls() {
    for fresh in [true, false] {
        let baseline = split_cost(SplitMethod::Rotated, fresh);
        for method in [
            SplitMethod::Rotated,
            SplitMethod::PrimaryPair,
            SplitMethod::OtherPair,
            SplitMethod::Scalar,
        ] {
            let r = split_cost(method, fresh);
            assert_eq!((r.0, r.1), (baseline.0, baseline.1));
            assert_eq!(r, split_cost(method, fresh));
        }
    }
}

thread_local! {
    static LINEAR: std::cell::RefCell<Option<[Element;11]>> = const {std::cell::RefCell::new(None)};
    static APPLIED:std::cell::Cell<u64> = const {std::cell::Cell::new(0)};
}
fn apply_columns(columns: &[Element; 11], x: Element) -> Element {
    let mut result = [0; 11];
    for (col, a) in columns.iter().zip(x) {
        for (r, b) in result.iter_mut().zip(col) {
            *r += a * b;
        }
    }
    result.map(|v| v % 7)
}
impl Field {
    fn seventh(self, x: Element) -> Element {
        LINEAR.with_borrow(|matrix| {
            if let Some(cols) = matrix {
                assert_eq!((self.a, self.b), (1, 1));
                APPLIED.set(APPLIED.get() + 1);
                apply_columns(cols, x)
            } else {
                self.pow(x, 7)
            }
        })
    }
    fn columns(self) -> [Element; 11] {
        let mut c = [[0; 11]; 11];
        c[0][0] = 1;
        c[1][7] = 1;
        for i in 2..11 {
            c[i] = self.mul(c[i - 1], c[1]);
        }
        c
    }
}
struct ResetLinear;
impl Drop for ResetLinear {
    fn drop(&mut self) {
        LINEAR.set(None);
        USE_NORM.set(false);
    }
}
fn base_counts([m, a, s, _]: Cost, calls: u64) -> [u64; 2] {
    [
        141 * m + 11 * s + 121 * calls,
        141 * m + 11 * a + 121 * calls,
    ]
}
fn matrix_pair(name: &str, fresh: bool, baseline: u64, run: impl Fn() -> Cost) {
    APPLIED.set(0);
    let before = run();
    assert_eq!(before[0], baseline);
    assert_eq!(APPLIED.get(), 0);
    let f = Field { a: 1, b: 1 };
    take_cost();
    let cols = f.columns();
    let init = take_cost();
    assert_eq!(init, [9, 0, 0, 0]);
    assert!(LINEAR.replace(Some(cols)).is_none());
    let reset = ResetLinear;
    let after = run();
    drop(reset);
    let calls = APPLIED.get();
    assert_eq!(before[0], after[0] + 6 * calls);
    assert_eq!(before[1..], after[1..]);
    let charged = std::array::from_fn(|i| after[i] + init[i]);
    println!(
        "{}",
        json!({"name":name,"fresh":fresh,"calls":calls,"before":before,"after":charged,"power_base":base_counts(before,0),"linear_base":base_counts(charged,calls),"warm_base":base_counts(after,calls)})
    );
}

#[test]
fn cm19_linear_shift() {
    let f = Field { a: 1, b: 1 };
    let cols = f.columns();
    for (i, &col) in cols.iter().enumerate() {
        let mut x = [0; 11];
        x[i] = 1;
        assert_eq!(f.pow(x, 7), col);
        assert_eq!(apply_columns(&cols, x), col);
        assert_eq!((0..11).fold(x, |v, _| apply_columns(&cols, v)), x);
    }
    for fresh in [false, true] {
        for (arm, base) in [
            (Arm::TenFirst, [125711, 194781]),
            (Arm::SharedTen, [125076, 195606]),
            (Arm::CachedSeven, [158504, 245370]),
        ] {
            matrix_pair(&format!("{arm:?}"), fresh, base[usize::from(fresh)], || {
                let (_, s, p, a, b) = measure_panel(arm, fresh);
                std::array::from_fn(|i| s[i] + p[i] + a[i] + b[i])
            });
        }
        for (method, base) in [
            (SplitMethod::Rotated, [184904, 306210]),
            (SplitMethod::PrimaryPair, [287536, 459006]),
            (SplitMethod::OtherPair, [343083, 585687]),
            (SplitMethod::Scalar, [519208, 855582]),
        ] {
            matrix_pair(
                &format!("{method:?}"),
                fresh,
                base[usize::from(fresh)],
                || {
                    let (s, p, e) = split_cost(method, fresh);
                    std::array::from_fn(|i| s[i] + p[i] + e[i])
                },
            );
        }
    }
}

thread_local! {
    static USE_NORM:std::cell::Cell<bool>=const {std::cell::Cell::new(false)};
    static INVERSES:std::cell::Cell<u64>=const {std::cell::Cell::new(0)};
}

impl Field {
    fn denominator_inverse(self, x: Element) -> Element {
        if !USE_NORM.get() {
            return self.pow(x, SIZE - 2);
        }
        INVERSES.set(INVERSES.get() + 1);
        let shift = |y, n| (0..n).fold(y, |v, _| self.seventh(v));
        let two = self.mul(x, self.seventh(x));
        let four = self.mul(two, shift(two, 2));
        let five = self.mul(x, self.seventh(four));
        let ten = self.mul(five, shift(five, 5));
        let t = self.seventh(ten);
        let norm = self.mul(x, t);
        assert_eq!(norm[1..], [0; 10]);
        assert_ne!(norm[0], 0);
        let v = norm[0];
        let square = v * v % 7;
        let fourth = square * square % 7;
        scale(fourth * v % 7, t)
    }
}

fn inversion_pair(name: &str, fresh: bool, run: impl Fn() -> Cost) {
    let mut records = Vec::new();
    for enabled in [false, true] {
        let f = Field { a: 1, b: 1 };
        take_cost();
        let cols = f.columns();
        let init = take_cost();
        assert_eq!(init, [9, 0, 0, 0]);
        assert!(LINEAR.replace(Some(cols)).is_none());
        let reset = ResetLinear;
        APPLIED.set(0);
        INVERSES.set(0);
        USE_NORM.set(enabled);
        let cost = run();
        let charged: Cost = std::array::from_fn(|i| cost[i] + init[i]);
        drop(reset);
        let mut base = base_counts(charged, APPLIED.get());
        base[0] += 3 * INVERSES.get();
        records.push((charged, APPLIED.get(), INVERSES.get(), base));
    }
    let (a, ca, zero, _) = records[0];
    let (b, cb, n, _) = records[1];
    let power = u64::from((SIZE - 2).ilog2() + 1 + (SIZE - 2).count_ones());
    assert_eq!(zero, 0);
    assert_eq!(a[0], b[0] + n * (power - 5));
    assert_eq!((a[1], a[2] + n, a[3]), (b[1], b[2], b[3]));
    assert_eq!(ca + 10 * n, cb);
    println!(
        "{}",
        json!({"name":name,"fresh":fresh,"power":power,"records":records})
    );
}

#[test]
fn cm19_norm_cost() {
    let f = Field { a: 1, b: 1 };
    assert!(LINEAR.replace(Some(f.columns())).is_none());
    let reset = ResetLinear;
    USE_NORM.set(true);
    for i in 1..=121 {
        for x in [digits(i), digits(SIZE - i)] {
            let y = f.denominator_inverse(x);
            assert_eq!(y, f.pow(x, SIZE - 2));
            assert_eq!(f.mul(x, y), digits(1));
        }
    }
    drop(reset);
    for fresh in [false, true] {
        for arm in [Arm::TenFirst, Arm::SharedTen, Arm::CachedSeven] {
            inversion_pair(&format!("{arm:?}"), fresh, || {
                let (_, s, p, a, b) = measure_panel(arm, fresh);
                std::array::from_fn(|i| s[i] + p[i] + a[i] + b[i])
            });
        }
        for method in [
            SplitMethod::Rotated,
            SplitMethod::PrimaryPair,
            SplitMethod::OtherPair,
            SplitMethod::Scalar,
        ] {
            inversion_pair(&format!("{method:?}"), fresh, || {
                let (s, p, e) = split_cost(method, fresh);
                std::array::from_fn(|i| s[i] + p[i] + e[i])
            });
        }
    }
}

fn arithmetic_cost(mode: usize, setup: bool, run: impl FnOnce() -> Cost) -> (Cost, [u64; 2]) {
    let f = Field { a: 1, b: 1 };
    take_cost();
    if mode > 0 {
        assert!(LINEAR.replace(Some(f.columns())).is_none());
    }
    let init = take_cost();
    let reset = ResetLinear;
    APPLIED.set(0);
    INVERSES.set(0);
    USE_NORM.set(mode == 2);
    let mut total = run();
    if setup {
        for (v, n) in total.iter_mut().zip(init) {
            *v += n;
        }
    }
    drop(reset);
    let mut base = base_counts(total, APPLIED.get());
    base[0] += 3 * INVERSES.get();
    (total, base)
}

#[test]
fn cm19_reordered() {
    let f = Field { a: 1, b: 1 };
    assert!(f.irreducible());
    let x = digits(9);
    let g = f.checked(x, f.pow(f.rhs(x), (SIZE + 1) / 4));
    for a in [1, 11, 121] {
        for b in [1, 23, LARGE, COMPLEMENT] {
            let d = a * b;
            let p = f.times(121 * COMPLEMENT / d, g);
            let primary = f.times(COMPLEMENT, p);
            let other = f.add(p, negate_point(primary));
            for mode in 0..3 {
                let direct = [Arm::TenFirst, Arm::CachedSeven, Arm::Reordered].map(|arm| {
                    arithmetic_cost(mode, false, || {
                        let (out, cost) = class_cost(f, p, arm);
                        assert_eq!(out, (a != 121).then_some(primary));
                        cost
                    })
                });
                let split = [Arm::CachedSeven, Arm::Reordered].map(|arm| {
                    arithmetic_cost(mode, false, || {
                        let z = cached_word(f, p, arm).unwrap();
                        let y = f.pi(f.pi(f.pi(z)));
                        let t = f.add(p, negate_point(y));
                        assert_eq!((y, t), (primary, other));
                        assert_eq!(f.add(y, t), p);
                        take_cost()
                    })
                });
                println!(
                    "{}",
                    json!({"d":d,"mode":mode,"direct":direct,"split":split})
                );
            }
        }
    }
    for fresh in [false, true] {
        for mode in 0..3 {
            let direct = [Arm::TenFirst, Arm::CachedSeven, Arm::Reordered].map(|arm| {
                arithmetic_cost(mode, true, || {
                    let (_, s, p, a, b) = measure_panel(arm, fresh);
                    std::array::from_fn(|i| s[i] + p[i] + a[i] + b[i])
                })
            });
            let split = [SplitMethod::Rotated, SplitMethod::Reordered].map(|method| {
                arithmetic_cost(mode, true, || {
                    let (s, p, e) = split_cost(method, fresh);
                    std::array::from_fn(|i| s[i] + p[i] + e[i])
                })
            });
            println!(
                "{}",
                json!({"fresh":fresh,"mode":mode,"direct":direct,"split":split})
            );
        }
    }
}

fn trace_multiple(f: Field, q: Point, k: i64) -> Point {
    let shift = |p, n| (0..n).fold(p, |r, _| f.pi(r));
    let two = f.add(q, f.pi(q));
    let four = f.add(two, shift(two, 2));
    let five = f.add(q, f.pi(four));
    let ten = f.add(five, shift(five, 5));
    let trace = f.add(q, f.pi(ten));
    let z = leading(f, k.min(11 - k), trace);
    if k <= 5 {
        z
    } else {
        negate_point(z)
    }
}

fn chain_result(
    f: Field,
    [w, q]: [Point; 2],
    k: i64,
    steps: &[RingMatrix],
    m: RingMatrix,
    arm: usize,
) -> [Point; 2] {
    let [a, b, _] = quotient(COMPLEMENT);
    let apply = |p| apply_quotient(f, p, f.pi(p), a, b, true);
    let rho = |p| cached_word(f, p, Arm::Reordered).unwrap();
    if arm < 2 {
        let pair = [apply(w), apply(q)];
        if arm == 0 {
            return steps.iter().fold(pair, |v, &step| ring_action(f, v, step));
        }
        return ring_action(f, pair, m);
    }
    let first = if arm <= 3 {
        let u = apply(w);
        f.add(u, u)
    } else {
        rho(w)
    };
    let delta = match arm {
        2 => leading(f, 22 * k % 121, apply(q)),
        3 | 4 => trace_multiple(f, q, k),
        5 => {
            let r = 6 * k % 11;
            let z = rho(q);
            let y = (0..r.min(11 - r)).fold(z, |v, _| f.pi(v));
            if r <= 5 {
                f.add(y, negate_point(z))
            } else {
                f.add(z, negate_point(y))
            }
        }
        _ => unreachable!(),
    };
    [first, f.add(first, delta)]
}

pub(super) fn matched_chains(k: i64, steps: &[RingMatrix], m: RingMatrix) {
    for mode in [0, 2] {
        let mut common = None;
        let mut totals = Vec::new();
        let mut evals = Vec::new();
        for arm in 0..6 {
            let mut row = Vec::new();
            let total = arithmetic_cost(mode, true, || {
                let f = Field { a: 1, b: 1 };
                assert!(f.irreducible());
                let (table, t) = primary_table(f);
                let tt = f.add(t, t);
                let pairs = [(1usize, 0usize), (0, 1), (1, 4), (11, 1)].map(|(i, j)| {
                    let w = f.add(table[i], t);
                    let q = f.add(table[j], tt);
                    let first = 56 * i % 121;
                    let second = (first + 11 * k as usize * j) % 121;
                    ([w, q], [table[first], table[second]])
                });
                let mut cost = take_cost();
                let setup = (cost, APPLIED.get(), INVERSES.get());
                assert_eq!(*common.get_or_insert(setup), setup);
                for (input, want) in pairs {
                    let c = APPLIED.get();
                    let n = INVERSES.get();
                    assert_eq!(chain_result(f, input, k, steps, m, arm), want);
                    let res = take_cost();
                    let mut base = base_counts(res, APPLIED.get() - c);
                    base[0] += 3 * (INVERSES.get() - n);
                    row.push([res[0], base[0], base[1]]);
                    for (x, y) in cost.iter_mut().zip(res) {
                        *x += y;
                    }
                }
                cost
            });
            totals.push(total);
            evals.push(row);
        }
        println!(
            "{}",
            json!({"k":k,"mode":mode,"setup_fixture":common,"eval":evals,"totals":totals})
        );
    }
}

pub(super) fn polar_trace_pair(blocks: &[(Vec<RingMatrix>, RingMatrix); 3]) {
    run_trace_panel(4, |f, [w, q], arm| {
        if arm == 3 {
            let a = trace_multiple(f, q, 1);
            let b = trace_multiple(f, w, 1);
            [a, f.add(a, b)]
        } else {
            let algorithm = [0, 1, 4][arm];
            let first = chain_result(f, [w, q], 2, &blocks[0].0, blocks[0].1, algorithm);
            let mid = if arm == 0 {
                blocks[1].0.iter().fold(first, |v, &m| ring_action(f, v, m))
            } else {
                ring_action(f, first, blocks[1].1)
            };
            chain_result(f, mid, 5, &blocks[2].0, blocks[2].1, algorithm)
        }
    });
}

fn run_trace_panel(arms: usize, evaluate: impl Fn(Field, [Point; 2], usize) -> [Point; 2]) {
    for offset in [0usize, 11] {
        let mut common = None;
        for arm in 0..arms {
            let mut fixture = None;
            let total = arithmetic_cost(2, true, || {
                let f = Field { a: 1, b: 1 };
                assert!(f.irreducible());
                let (table, t) = primary_table(f);
                let tt = f.add(t, t);
                let mut pairs = Vec::new();
                for i in 0..11 {
                    for j in 0..11 {
                        let w = f.add(table[i + offset], t);
                        let q = f.add(table[j + 2 * offset], tt);
                        pairs.push(([w, q], i, j));
                    }
                }
                let mut cost = take_cost();
                let stats = (cost, APPLIED.get(), INVERSES.get());
                fixture = Some(stats);
                assert_eq!(*common.get_or_insert(stats), stats);
                let mut outputs = std::collections::BTreeSet::new();
                for ([w, q], i, j) in pairs {
                    let result = evaluate(f, [w, q], arm);
                    assert!(outputs.insert(result));
                    assert_eq!(result, [table[11 * j], table[11 * ((i + j) % 11)]]);
                    assert_eq!(f.add(result[1], negate_point(result[0])), table[11 * i]);
                    let delta = take_cost();
                    for (v, n) in cost.iter_mut().zip(delta) {
                        *v += n;
                    }
                }
                assert_eq!(outputs.len(), 121);
                cost
            });
            println!(
                "{}",
                json!({"offset":offset,"arm":arm,"fixture":fixture,"total":total})
            );
        }
    }
}

pub(super) fn minimum_pair_cost(
    blocks: &[(Vec<RingMatrix>, RingMatrix)],
    bridge: RingMatrix,
    residual: [RingMatrix; 2],
    full: [RingMatrix; 2],
) {
    run_trace_panel(7, |f, [w, q], arm| match arm {
        0 | 1 => {
            let head = chain_result(f, [w, q], 5, &blocks[0].0, blocks[0].1, arm);
            let mid = ring_action(f, head, bridge);
            chain_result(f, mid, 2, &blocks[1].0, blocks[1].1, arm)
        }
        2 | 3 => ring_action(f, [w, q], full[arm - 2]),
        _ => {
            let a = trace_multiple(f, w, 1);
            let b = trace_multiple(f, q, 1);
            if arm < 6 {
                ring_action(f, [a, b], residual[arm - 4])
            } else {
                [b, f.add(a, b)]
            }
        }
    });
}

pub(super) fn proper_path_cost(paths: &[Vec<RingMatrix>; 3], products: [RingMatrix; 3]) {
    run_trace_panel(7, |f, [w, q], arm| {
        let a = trace_multiple(f, w, 1);
        let b = trace_multiple(f, q, 1);
        match arm {
            0..=2 => paths[arm].iter().fold([a, b], |v, &m| ring_action(f, v, m)),
            3..=5 => ring_action(f, [a, b], products[arm - 3]),
            _ => [b, f.add(a, b)],
        }
    });
}

pub(super) fn exact_return_cost(cases: &[[[RingMatrix; 2]; 2]]) {
    let reference = std::cell::RefCell::new(std::collections::BTreeMap::new());
    run_trace_panel(2 * cases.len() + 1, |f, input, arm| {
        let [x, y] = input;
        let (mid, end) = if arm == 0 {
            let sum = f.add(x, y);
            ([y, sum], [f.add(sum, negate_point(y)), y])
        } else {
            let i = (arm - 1) / 2;
            let mode = (arm - 1) % 2;
            let [a, b] = cases[i][mode];
            let mid = ring_action(f, input, a);
            if mode == 0 {
                assert!(reference.borrow_mut().insert((i, input), mid).is_none());
            } else {
                assert_eq!(reference.borrow_mut().remove(&(i, input)), Some(mid));
            }
            (mid, ring_action(f, mid, b))
        };
        assert_eq!(end, input);
        mid.map(|p| trace_multiple(f, p, 1))
    });
    assert!(reference.into_inner().is_empty());
}

fn fused_twenty_one(f: Field, [x, y]: [Point; 2], back: bool) -> [Point; 2] {
    let delta = f.add(y, negate_point(x));
    let z = f.add(x, f.pi(delta));
    let d = leading(f, 3, f.add(leading(f, 3, x), f.pi(x)));
    let w = f.add(z, d);
    if back {
        [f.add(z, negate_point(x)), f.add(w, negate_point(y))]
    } else {
        [z, w]
    }
}
pub(super) fn relation_return_cost(a: RingMatrix, b: RingMatrix, correction: i64) {
    let reference = std::cell::RefCell::new(std::collections::BTreeMap::new());
    run_trace_panel(5, |f, input, arm| {
        let expected = input.map(|p| negate_point(leading(f, 21, p)));
        let [x, y] = input;
        let (mid, end) = match arm {
            0 => {
                let sum = f.add(x, y);
                ([y, sum], [f.add(sum, negate_point(y)), y])
            }
            1 | 3 => {
                let mid = ring_action(f, input, a);
                let end = ring_action(f, mid, b);
                assert!(reference.borrow_mut().insert(input, mid).is_none());
                (mid, end)
            }
            _ => {
                let mid = fused_twenty_one(f, input, false);
                assert_eq!(reference.borrow_mut().remove(&input), Some(mid));
                (mid, fused_twenty_one(f, mid, true))
            }
        };
        if arm == 0 {
            assert_eq!(end, input);
        } else {
            assert_eq!(end, expected);
            if arm >= 3 {
                assert_eq!(end.map(|p| leading(f, correction, p)), input);
            }
        }
        mid.map(|p| trace_multiple(f, p, 1))
    });
    assert!(reference.into_inner().is_empty());
}

pub(super) fn correction_cost(options: [[i64; 2]; 3]) {
    run_trace_panel(7, |f, input, arm| {
        let expected = input.map(|p| negate_point(leading(f, 21, p)));
        let [x, y] = input;
        let (mid, end) = if arm == 0 {
            let sum = f.add(x, y);
            ([y, sum], [f.add(sum, negate_point(y)), y])
        } else {
            let c = options[(arm - 1) % 3];
            let correct = |p| ring_action(f, p, [c, [0, 0], [0, 0], c]);
            let mid = fused_twenty_one(f, input, false);
            let end = if arm <= 3 {
                let raw = fused_twenty_one(f, mid, true);
                assert_eq!(raw, expected);
                correct(raw)
            } else {
                let scaled = correct(mid);
                fused_twenty_one(f, scaled, true)
            };
            (mid, end)
        };
        assert_eq!(end, input);
        mid.map(|p| trace_multiple(f, p, 1))
    });
}

pub(super) fn quotient_source_cost(options: &[[[i64; 2]; 2]]) {
    let mut reference = std::collections::BTreeMap::new();
    for stride in [1, 13] {
        let mut common = None;
        for (arm, &[forward, back]) in options.iter().enumerate() {
            let mut fixture = None;
            let mut bwd = [0u64; 2];
            let total = arithmetic_cost(2, true, || {
                let f = Field { a: 1, b: 1 };
                assert!(f.irreducible());
                let (table, t) = primary_table(f);
                let g = f.times(stride, t);
                let small = f.times(710491, g);
                let large = f.times(23, g);
                assert!(small.is_some() && large.is_some());
                let mut panel = Vec::new();
                for i in 0..11 {
                    for j in 0..11 {
                        panel.push(f.add(table[11 * i], f.times(j, g)));
                    }
                }
                panel.extend([small, large, table[1]]);
                let mut cost = take_cost();
                let stats = (cost, APPLIED.get(), INVERSES.get());
                assert_eq!(*common.get_or_insert(stats), stats);
                fixture = Some(stats);
                let eval = |p, [a, b]: [i64; 2]| {
                    if b == 0 {
                        let q = leading(f, a.abs(), p);
                        if a < 0 {
                            negate_point(q)
                        } else {
                            q
                        }
                    } else {
                        apply_quotient(f, p, f.pi(p), a, b, false)
                    }
                };
                let mut outputs = std::collections::BTreeSet::new();
                for (i, p) in panel.into_iter().enumerate() {
                    if trace_multiple(f, p, 1).is_some() {
                        assert_eq!(i, 123);
                        continue;
                    }
                    assert!(i < 123);
                    let q = eval(p, forward);
                    assert!(outputs.insert(q));
                    assert_eq!(*reference.entry((stride, i)).or_insert(q), q);
                    let before = take_cost();
                    let calls = APPLIED.get();
                    let inversions = INVERSES.get();
                    assert_eq!(eval(q, back), p);
                    let after = take_cost();
                    let mut counts = base_counts(after, APPLIED.get() - calls);
                    counts[0] += 3 * (INVERSES.get() - inversions);
                    for j in 0..2 {
                        bwd[j] += counts[j];
                    }
                    for j in 0..4 {
                        cost[j] += before[j] + after[j];
                    }
                }
                assert_eq!(outputs.len(), 123);
                let rejection = take_cost();
                for j in 0..4 {
                    cost[j] += rejection[j];
                }
                cost
            });
            println!(
                "{}",
                json!({"stride":stride,"arm":arm,"fixture":fixture,"total":total,"inverse":bwd,"through_forward":total.1[0]-bwd[0]})
            );
        }
    }
}

const BASE11: Field = Field { a: 1, b: 1 };
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Tower([Element; 10]);
type TowerPoint = Option<(Tower, Tower)>;
type TowerTuple = [TowerPoint; 11];
impl Tower {
    fn base(x: Element) -> Self {
        let mut v = [[0; 11]; 10];
        v[0] = x;
        Self(v)
    }
    fn small(a: i64) -> Self {
        Self::base(digits(a))
    }
    fn normalize(v: [Element; 11]) -> Self {
        let z = scale(-1, v[10]);
        Self(std::array::from_fn(|i| plus(v[i], z)))
    }
    fn plus(self, y: Self) -> Self {
        Self(std::array::from_fn(|i| plus(self.0[i], y.0[i])))
    }
    fn scale(self, n: i64) -> Self {
        Self(self.0.map(|v| scale(n, v)))
    }
    fn minus(self, y: Self) -> Self {
        self.plus(y.scale(-1))
    }
    fn times(self, y: Self) -> Self {
        let mut v = [[0; 11]; 11];
        for (i, x) in self.0.into_iter().enumerate() {
            for (j, z) in y.0.into_iter().enumerate() {
                let k = (i + j) % 11;
                v[k] = plus(v[k], BASE11.mul(x, z));
            }
        }
        Self::normalize(v)
    }
    fn power(self, mut k: i64) -> Self {
        let mut a = self;
        let mut b = Self::small(1);
        while k > 0 {
            if k % 2 == 1 {
                b = b.times(a);
            }
            a = a.times(a);
            k /= 2;
        }
        b
    }
    fn rotate(self, k: usize) -> Self {
        let mut t = [[0; 11]; 11];
        for (i, v) in self.0.into_iter().enumerate() {
            t[i * k % 11] = v;
        }
        Self::normalize(t)
    }
    fn seventh(self) -> Self {
        Self(self.0.map(|v| BASE11.seventh(v))).rotate(7)
    }
    fn inverse(self) -> Self {
        let mut other = self.rotate(2);
        for k in 3..=10 {
            other = other.times(self.rotate(k));
        }
        let n = self.times(other);
        assert_eq!(n, Self::base(n.0[0]));
        let r = other.times(Self::base(BASE11.pow(n.0[0], SIZE - 2)));
        assert_eq!(self.times(r), Self::small(1));
        r
    }
    fn rhs(self) -> Self {
        self.times(self)
            .plus(Self::small(2))
            .times(self)
            .plus(Self::small(6))
    }
}
fn tower_pi(p: TowerPoint) -> TowerPoint {
    p.map(|(x, y)| (x.seventh(), y.seventh()))
}
fn tower_sum(p: TowerPoint, q: TowerPoint) -> TowerPoint {
    charge(3);
    let (Some((x, y)), Some((a, b))) = (p, q) else {
        return p.or(q);
    };
    if x == a && y.plus(b) == Tower::small(0) {
        return None;
    }
    let slope = if x == a {
        assert_eq!(y, b);
        x.times(x)
            .scale(3)
            .plus(Tower::small(2))
            .times(y.scale(2).inverse())
    } else {
        b.minus(y).times(a.minus(x).inverse())
    };
    let u = slope.times(slope).minus(x).minus(a);
    let v = slope.times(x.minus(u)).minus(y);
    assert_eq!(v.times(v), u.rhs());
    Some((u, v))
}
fn tower_multiple(mut k: i64, mut p: TowerPoint) -> TowerPoint {
    let mut q = None;
    while k > 0 {
        if k % 2 == 1 {
            q = tower_sum(q, p);
        }
        p = tower_sum(p, p);
        k /= 2;
    }
    q
}
fn eigen_seven() -> TowerPoint {
    assert!(BASE11.irreducible());
    let mut t = Tower::small(0);
    t.0[1] = digits(1);
    assert_eq!(t.power(11), Tower::small(1));
    assert_eq!(t.seventh(), t.power(7));
    let inv = t.rotate(10);
    let d = t.minus(inv);
    let back = d.times(d).inverse();
    let mut tr = (2, -3);
    for _ in 2..=5 {
        tr = (tr.1, -3 * tr.1 - 7 * tr.0);
    }
    let q = 7i64.pow(5);
    let order = q + 1 + tr.1;
    assert_eq!(order, 16775);
    for k in 1..=6 {
        for a in 0..7 {
            let x = t.plus(inv).scale(k).plus(Tower::small(a));
            let h = x.rhs().times(back);
            assert_eq!(h.power(q), h);
            let y = d.times(h.power((q + 1) / 4));
            if y.times(y) != x.rhs() {
                continue;
            }
            assert_eq!(y.power(q), y.scale(-1));
            let p = tower_multiple(order / 11, Some((x, y)));
            if p.is_some() {
                assert_eq!(tower_multiple(11, p), None);
                assert_eq!(tower_pi(p), tower_multiple(7, p));
                println!("{}", json!({"twist":order,"cofactor":order/11,"k":k,"a":a}));
                return p;
            }
        }
    }
    panic!("no primary fixture");
}
fn tower_frob(v: &TowerTuple) -> TowerTuple {
    std::array::from_fn(|i| tower_pi(v[(i + 10) % 11]))
}
fn tower_diff(v: &TowerTuple, w: &TowerTuple) -> TowerTuple {
    std::array::from_fn(|i| tower_sum(v[i], w[i].map(|(x, y)| (x, y.scale(-1)))))
}
fn tower_fixture() -> (TowerTuple, Vec<TowerTuple>) {
    let e = eigen_seven();
    let (tab, g) = primary_table(BASE11);
    let p = BASE11.add(tab[11], g);
    let mut z = p;
    let rational = std::array::from_fn(|_| {
        let r = z.map(|(x, y)| (Tower::base(x), Tower::base(y)));
        z = BASE11.pi(z);
        r
    });
    assert_eq!(tower_frob(&rational), rational);
    let mut lifts = vec![rational];
    let mut row = [1; 11];
    for _ in 1..=4 {
        lifts.push(std::array::from_fn(|i| {
            tower_sum(rational[i], tower_multiple(row[i], e))
        }));
        let mut sum = 0;
        row = row.map(|v| {
            let old = sum;
            sum = (sum + v) % 11;
            old
        });
    }
    (rational, lifts)
}
#[test]
fn cm19_primary_lifts() {
    let (p, rows) = tower_fixture();
    for (j, q) in rows.into_iter().enumerate() {
        assert_eq!(q.into_iter().fold(None, tower_sum), None);
        let mut u = tower_diff(&q, &p);
        for _ in 0..j {
            assert_ne!(u, [None; 11]);
            let mut w = u;
            w.rotate_right(1);
            u = tower_diff(&w, &u);
        }
        assert_eq!(u, [None; 11]);
        let mut v = q;
        let degree = (1..=110)
            .find(|_| {
                v = tower_frob(&v);
                v == q
            })
            .unwrap();
        assert_eq!(degree, [1, 10, 110, 110, 110][j]);
        println!("{}", json!({"level":j,"degree":degree}));
    }
}

fn tower_recover(q: &TowerTuple, word: &[(usize, i64)]) -> TowerTuple {
    let mut v = *q;
    let mut out = [None; 11];
    let mut k = 0;
    for &(j, sign) in word {
        assert!(k <= j);
        while k < j {
            v = tower_frob(&v);
            k += 1;
        }
        for (r, p) in out.iter_mut().zip(v) {
            *r = tower_sum(*r, p.map(|(x, y)| (x, y.scale(sign))));
        }
    }
    out
}
#[test]
fn cm19_tower_recovery() {
    let _ = take_cost();
    let (p, lifts) = tower_fixture();
    let setup = take_cost();
    println!("{}", json!({"setup":setup}));
    let words: &[&[(usize, i64)]] = &[
        &[(0, 1), (110, 1), (121, 1), (176, -1), (242, -1)],
        &[(0, -1), (3542, 1), (3861, 1)],
        &[(0, 1), (0, 1), (33, -1)],
    ];
    for (arm, word) in words.iter().enumerate() {
        for (j, q) in lifts.iter().enumerate() {
            let _ = take_cost();
            let result = tower_recover(q, word);
            let cost = take_cost();
            assert_eq!(result, p);
            println!("{}", json!({"arm":arm,"level":j,"counts":cost}));
        }
    }
    let invalid = lifts[2];
    let r = tower_recover(&invalid, words[0]);
    assert_eq!(tower_frob(&r), r);
    let diff = tower_diff(&invalid, &r);
    let mut shifted = diff;
    shifted.rotate_right(1);
    assert_ne!(diff, shifted);
    assert_ne!((2i64 - 5554i64.pow(3)).rem_euclid(19183), 0);
    println!(
        "{}",
        json!({"rejected_for_level":1,"actual_level":2,"primary_exceptional_residue":(2i64-5554i64.pow(3)).rem_euclid(19183)})
    );
}

fn tower_direct(q: &TowerTuple, word: &[(usize, i64)]) -> TowerTuple {
    let mut out = [None; 11];
    for &(j, sign) in word {
        assert!(j.is_multiple_of(11));
        let k = (0..j / 11 % 10).fold(1, |r, _| 7 * r % 11);
        for (r, p) in out.iter_mut().zip(q) {
            *r = tower_sum(*r, p.map(|(x, y)| (x.rotate(k), y.rotate(k).scale(sign))));
        }
    }
    out
}
#[test]
fn cm19_direct_tower() {
    let _ = take_cost();
    let (p, lifts) = tower_fixture();
    println!("{}", json!({"setup":take_cost()}));
    let words: &[&[(usize, i64)]] = &[
        &[(0, 1), (110, 1), (121, 1), (176, -1), (242, -1)],
        &[(0, -1), (3542, 1), (3861, 1)],
        &[(0, 1), (0, 1), (33, -1)],
    ];
    for (j, q) in lifts.iter().enumerate() {
        let mut products = Vec::new();
        for (arm, word) in words.iter().enumerate() {
            let seq = tower_recover(q, word);
            let before = take_cost();
            let result = tower_direct(q, word);
            let after = take_cost();
            assert_eq!(seq, result);
            assert_eq!(result, p);
            assert_eq!(before[3], after[3]);
            products.push([before[0], after[0]]);
            println!(
                "{}",
                json!({"arm":arm,"level":j,"sequential":before,"direct":after})
            );
        }
        println!(
            "{}",
            json!({"level":j,"reversal":products[0][0]<products[1][0]&&products[0][1]>products[1][1]})
        );
    }
}

fn primary_member(mut v: TowerTuple, level: usize) -> bool {
    if v == [None; 11] {
        return true;
    }
    if level == 0 {
        return false;
    }
    for (x, y) in v.into_iter().flatten() {
        if x.rotate(10) != x || y.rotate(10) != y.scale(-1) {
            return false;
        }
    }
    for _ in 0..level {
        let mut w = v;
        w.rotate_right(1);
        v = tower_diff(&w, &v);
        if v == [None; 11] {
            return true;
        }
    }
    false
}
fn tower_admit(q: &TowerTuple, level: usize, first: bool) -> Option<TowerTuple> {
    if q.iter().copied().fold(None, tower_sum).is_some() {
        return None;
    }
    if first && !primary_member(tower_diff(&tower_frob(q), q), level) {
        return None;
    }
    let p = tower_direct(q, &[(0, -1), (3542, 1), (3861, 1)]);
    if !first && (tower_frob(&p) != p || !primary_member(tower_diff(q, &p), level)) {
        return None;
    }
    Some(p)
}
fn admission_fixtures() -> (TowerTuple, Vec<TowerTuple>) {
    let (p, mut lifts) = tower_fixture();
    let r = Some((Tower::small(1), Tower::small(3)));
    let wrong = std::array::from_fn(|i| tower_sum(p[i], tower_multiple(i as i64, r)));
    assert_ne!(tower_frob(&wrong), wrong);
    assert_eq!(wrong.into_iter().fold(None, tower_sum), None);
    lifts.push(wrong);
    let mut bad = p;
    bad[0] = tower_sum(bad[0], r);
    assert_eq!(bad.into_iter().fold(None, tower_sum), r);
    lifts.push(bad);
    (p, lifts)
}
#[test]
fn cm19_lift_admission() {
    for first in [true, false] {
        let _ = take_cost();
        let (p, lifts) = admission_fixtures();
        let setup = take_cost();
        let mut totals = [[0; 4]; 2];
        let mut accepted = 0;
        for claimed in 0..=4 {
            for (level, q) in lifts.iter().enumerate() {
                let got = tower_admit(q, claimed, first);
                let cost = take_cost();
                assert_eq!(got, (level <= claimed).then_some(p));
                let ok = usize::from(got.is_some());
                accepted += ok;
                for (v, w) in totals[ok].iter_mut().zip(cost) {
                    *v += w;
                }
                println!(
                    "{}",
                    json!({"admit_first":first,"claimed":claimed,"fixture":level,"accepted":ok,"counts":cost})
                );
            }
        }
        assert_eq!(accepted, 15);
        println!(
            "{}",
            json!({"admit_first":first,"setup":setup,"accepted":totals[1],"rejected":totals[0]})
        );
    }
}

fn eigen_table() -> TowerTuple {
    let e = eigen_seven();
    let mut row = [None; 11];
    for j in 1..11 {
        row[j] = tower_sum(row[j - 1], e);
    }
    assert_eq!(tower_sum(row[10], e), None);
    row
}
fn affine_slot(q: TowerPoint, p: TowerPoint, table: &TowerTuple) -> Option<usize> {
    let diff = tower_sum(q, p.map(|(x, y)| (x, y.scale(-1))));
    table.iter().position(|&w| w == diff)
}
type SlotTest = fn(TowerPoint, TowerPoint, &TowerTuple) -> Option<usize>;
fn slot_admit(
    q: &TowerTuple,
    level: usize,
    table: &TowerTuple,
    test: SlotTest,
) -> Option<TowerTuple> {
    let mut v = None;
    for (k, sign) in [(1, -1), (5, 1), (7, 1)] {
        v = tower_sum(v, q[0].map(|(x, y)| (x.rotate(k), y.rotate(k).scale(sign))));
    }
    let mut b = None;
    if let Some((x, y)) = v {
        if x != Tower::base(x.0[0]) || y != Tower::base(y.0[0]) {
            return None;
        }
        b = BASE11.checked(x.0[0], y.0[0]);
    }
    let mut tr = None;
    let p = std::array::from_fn(|_| {
        tr = BASE11.add(tr, b);
        let r = b.map(|(x, y)| (Tower::base(x), Tower::base(y)));
        b = BASE11.pi(b);
        r
    });
    if tr.is_some() {
        return None;
    }
    let mut a = [0usize; 11];
    for (j, z) in a.iter_mut().enumerate() {
        *z = test(q[j], p[j], table)?;
    }
    for _ in 0..level {
        a = std::array::from_fn(|i| (a[(i + 10) % 11] + 11 - a[i]) % 11);
    }
    (a == [0; 11]).then_some(p)
}
fn slot_panel(test: SlotTest) {
    let _ = take_cost();
    let (p, lifts) = admission_fixtures();
    let fixture = take_cost();
    let table = eigen_table();
    let setup = take_cost();
    let mut totals = [[0; 4]; 2];
    for claimed in 0..=4 {
        for (level, q) in lifts.iter().enumerate() {
            let got = slot_admit(q, claimed, &table, test);
            let counts = take_cost();
            assert_eq!(got, (level <= claimed).then_some(p));
            let old = tower_admit(q, claimed, true);
            let control = take_cost();
            assert_eq!(old, got);
            let ok = usize::from(got.is_some());
            for (v, w) in totals[ok].iter_mut().zip(counts) {
                *v += w;
            }
            println!(
                "{}",
                json!({"claimed":claimed,"level":level,"accepted":ok,"counts":counts,"control":control})
            );
        }
    }
    println!(
        "{}",
        json!({"setup":setup,"fixture":fixture,"positive":totals[1],"negative":totals[0],"all_products":fixture[0]+setup[0]+totals[0][0]+totals[1][0]})
    );
}
#[test]
fn cm19_slot_admission() {
    slot_panel(affine_slot);
}

fn numerator_slot(q: TowerPoint, p: TowerPoint, table: &TowerTuple) -> Option<usize> {
    if p == q {
        return Some(0);
    }
    let (Some((x, y)), Some((a, b))) = (q, p) else {
        let t = q.or_else(|| p.map(|(u, v)| (u, v.scale(-1))));
        return table.iter().position(|&w| w == t);
    };
    let (n, d) = if x == a {
        assert_eq!(y, b.scale(-1));
        (x.times(x).scale(3).plus(Tower::small(2)), y.scale(2))
    } else {
        (y.plus(b), x.minus(a))
    };
    assert_ne!(d, Tower::small(0));
    let d2 = d.times(d);
    let d3 = d2.times(d);
    let u = n.times(n).minus(x.plus(a).times(d2));
    let v = n.times(x.times(d2).minus(u)).minus(y.times(d3));
    table
        .iter()
        .position(|t| t.is_some_and(|(s, r)| s.times(d2) == u && r.times(d3) == v))
}
#[test]
fn cm19_numerator_admission() {
    slot_panel(numerator_slot);
    let _ = take_cost();
    let table = eigen_table();
    let (p, mut rows) = admission_fixtures();
    rows.extend([
        [None; 11],
        [table[1]; 11],
        p.map(|r| r.map(|(x, y)| (x, y.scale(-1)))),
    ]);
    let mut bad = [None; 11];
    bad[3] = table[1];
    rows.push(bad);
    let mut points = table.to_vec();
    points.extend([p[0], p[0].map(|(x, y)| (x, y.scale(-1))), rows[1][0]]);
    let extra_setup = take_cost();
    let mut costs = [0; 2];
    for &q in &points {
        for &r in &points {
            let expected = affine_slot(q, r, &table);
            costs[0] += take_cost()[0];
            assert_eq!(numerator_slot(q, r, &table), expected);
            costs[1] += take_cost()[0];
        }
    }
    let mut panel = [0; 3];
    for j in 0..=4 {
        for q in &rows {
            let expected = tower_admit(q, j, true);
            panel[0] += take_cost()[0];
            assert_eq!(slot_admit(q, j, &table, affine_slot), expected);
            panel[1] += take_cost()[0];
            assert_eq!(slot_admit(q, j, &table, numerator_slot), expected);
            panel[2] += take_cost()[0];
        }
    }
    println!(
        "{}",
        json!({"extra_setup":extra_setup,"pairs":points.len().pow(2),"pair_costs":costs,"panel":panel,"cases":rows.len()*5})
    );
}

fn small_convolution(x: Tower, h: Tower) -> Tower {
    let mut w = [[0; 11]; 11];
    for (i, s) in h.0.into_iter().enumerate() {
        assert_eq!(s, digits(s[0]));
        for (j, u) in x.0.into_iter().enumerate() {
            let k = (i + j) % 11;
            w[k] = plus(w[k], scale(s[0], u));
        }
    }
    Tower::normalize(w)
}
fn line_slot(q: TowerPoint, p: TowerPoint, table: &TowerTuple) -> Option<usize> {
    line_compare(q, p, table, false)
}
fn line_compare(q: TowerPoint, p: TowerPoint, table: &TowerTuple, filter: bool) -> Option<usize> {
    if q == p {
        return Some(0);
    }
    let Some((a, b)) = p else {
        return table.iter().position(|&w| w == q);
    };
    let (x, y) = q?;
    assert_eq!(a, Tower::base(a.0[0]));
    assert_eq!(b, Tower::base(b.0[0]));
    let neg = (x, y.scale(-1));
    if (a, b) == neg {
        return None;
    }
    let lhs = Tower(std::array::from_fn(|i| {
        plus(BASE11.mul(a.0[0], y.0[i]), BASE11.mul(b.0[0], x.0[i]))
    }));
    let u = y.plus(b);
    let v = x.minus(a);
    table.iter().position(|t| {
        t.is_some_and(|(h, r)| {
            (h, r) != neg
                && (!filter || plus(first_coefficient(u, h), first_coefficient(v, r)) == lhs.0[0])
                && small_convolution(u, h).plus(small_convolution(v, r)) == lhs
        })
    })
}
fn subfield_comparison(tests: &[SlotTest]) {
    let _ = take_cost();
    let (p, rows) = admission_fixtures();
    let fixture = take_cost();
    let table = eigen_table();
    let setup = take_cost();
    let mut totals = vec![[0; 4]; tests.len()];
    for j in 0..5 {
        for (level, q) in rows.iter().enumerate() {
            for (&method, total) in tests.iter().zip(&mut totals) {
                assert_eq!(slot_admit(q, j, &table, method), (level <= j).then_some(p));
                for (x, y) in total.iter_mut().zip(take_cost()) {
                    *x += y;
                }
            }
        }
    }
    for (i, counts) in totals.into_iter().enumerate() {
        let all = std::array::from_fn(|j| counts[j] + setup[j] + fixture[j]);
        println!(
            "{}",
            json!({"arm":i,"setup":setup,"fixture":fixture,"counts":counts,"base":base_counts(counts,0),"all":base_counts(all,0)})
        );
    }
    let mut pairs = 0;
    for a in [None, p[0], p[1], Some((Tower::small(1), Tower::small(3)))] {
        let mut candidates = vec![None, a, a.map(|(x, y)| (x, y.scale(-1)))];
        candidates.extend(table);
        for t in table {
            let q = tower_sum(a, t);
            candidates.extend([q, q.map(|(x, y)| (x, y.scale(-1)))]);
        }
        for q in candidates {
            let expected = affine_slot(q, a, &table);
            for method in tests {
                assert_eq!(method(q, a, &table), expected);
            }
            pairs += 1;
        }
    }
    println!("{}", json!({"extra_pairs":pairs}));
}
#[test]
fn cm19_subfield_line() {
    subfield_comparison(&[numerator_slot, line_slot]);
}

fn first_coefficient(x: Tower, h: Tower) -> Element {
    let mut value = digits(0);
    for (i, s) in h.0.into_iter().enumerate() {
        assert_eq!(s, digits(s[0]));
        let j = (11 - i) % 11;
        if j < 10 {
            value = plus(value, scale(s[0], x.0[j]));
        }
        if i > 0 {
            value = plus(value, scale(-s[0], x.0[10 - i]));
        }
    }
    value
}
fn filtered_slot(q: TowerPoint, p: TowerPoint, table: &TowerTuple) -> Option<usize> {
    line_compare(q, p, table, true)
}
#[test]
fn cm19_filtered_line() {
    let tests: [SlotTest; 3] = [numerator_slot, line_slot, filtered_slot];
    subfield_comparison(&tests);
    let _ = take_cost();
    let (p, rows) = tower_fixture();
    let table = eigen_table();
    let mut panel = Vec::new();
    for k in [1, 13] {
        let base = p.map(|v| tower_multiple(k, v));
        for (j, q) in rows.iter().enumerate() {
            let diff = tower_diff(q, &p);
            for sign in [1, -1] {
                let v = std::array::from_fn(|i| {
                    tower_sum(base[i], diff[i].map(|(x, y)| (x, y.scale(sign))))
                });
                panel.push((k, j, sign, v, base));
            }
        }
    }
    let setup = take_cost();
    let mut totals = [[0; 4]; 3];
    let mut regressions = 0;
    for (k, j, sign, q, expected) in panel {
        let mut costs = [[0; 2]; 3];
        for (i, method) in tests.into_iter().enumerate() {
            assert_eq!(slot_admit(&q, j, &table, method), Some(expected));
            let cost = take_cost();
            for (a, b) in totals[i].iter_mut().zip(cost) {
                *a += b;
            }
            costs[i] = base_counts(cost, 0);
        }
        if costs[2][0] > costs[1][0] {
            regressions += 1;
        }
        println!("{}", json!({"anchor":k,"level":j,"sign":sign,"base":costs}));
    }
    println!(
        "{}",
        json!({"panel_setup":setup,"expanded":totals.map(|c|base_counts(c,0)),"regressions":regressions})
    );
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Quad22(Element, Element);
type Point22 = Option<(Quad22, Quad22)>;
type Tuple22 = [Point22; 11];
impl Quad22 {
    fn base(x: Element) -> Self {
        Self(x, digits(0))
    }
    fn add(self, v: Self) -> Self {
        Self(plus(self.0, v.0), plus(self.1, v.1))
    }
    fn scale(self, a: i64) -> Self {
        Self(scale(a, self.0), scale(a, self.1))
    }
    fn sub(self, v: Self) -> Self {
        self.add(v.scale(-1))
    }
    fn mul(self, v: Self) -> Self {
        let f = BASE11;
        Self(
            plus(f.mul(self.0, v.0), scale(-1, f.mul(self.1, v.1))),
            plus(f.mul(self.0, v.1), f.mul(self.1, v.0)),
        )
    }
    fn inverse(self) -> Self {
        let f = BASE11;
        let m = plus(f.mul(self.0, self.0), f.mul(self.1, self.1));
        let n = f.denominator_inverse(m);
        let r = Self(f.mul(n, self.0), scale(-1, f.mul(n, self.1)));
        assert_eq!(self.mul(r), Self::base(digits(1)));
        r
    }
    fn pi(self) -> Self {
        Self(BASE11.seventh(self.0), scale(-1, BASE11.seventh(self.1)))
    }
    fn rhs(self) -> Self {
        self.mul(self)
            .add(Self::base(digits(2)))
            .mul(self)
            .add(Self::base(digits(6)))
    }
}
fn add22(p: Point22, q: Point22) -> Point22 {
    charge(3);
    let (Some((x, y)), Some((a, b))) = (p, q) else {
        return p.or(q);
    };
    if x == a && y == b.scale(-1) {
        return None;
    }
    let s = if x == a {
        assert_eq!(y, b);
        x.mul(x)
            .scale(3)
            .add(Quad22::base(digits(2)))
            .mul(y.scale(2).inverse())
    } else {
        y.sub(b).mul(x.sub(a).inverse())
    };
    let u = s.mul(s).sub(x).sub(a);
    let v = s.mul(x.sub(u)).sub(y);
    assert_eq!(v.mul(v), u.rhs());
    Some((u, v))
}
fn times22(mut p: Point22, mut n: i64) -> Point22 {
    let mut v = None;
    while n > 0 {
        if n % 2 == 1 {
            v = add22(v, p);
        }
        p = add22(p, p);
        n /= 2;
    }
    v
}
fn pi22(p: Point22) -> Point22 {
    p.map(|(x, y)| (x.pi(), y.pi()))
}
fn frob22(v: &Tuple22) -> Tuple22 {
    std::array::from_fn(|i| pi22(v[(i + 10) % 11]))
}
fn kernel23() -> Tuple22 {
    let f = BASE11;
    assert!(f.irreducible());
    assert_eq!(SIZE % 4, 3);
    let mut tr = (2, -3);
    for _ in 2..=11 {
        tr = (tr.1, -3 * tr.1 - 7 * tr.0);
    }
    let twist = SIZE + 1 + tr.1;
    assert_eq!(tr.1, 30291);
    assert_eq!(twist % 23, 0);
    for index in 7..77 {
        let x = digits(index);
        let y = f.pow(scale(-1, f.rhs(x)), (SIZE + 1) / 4);
        let a = Quad22::base(x);
        let b = Quad22(digits(0), y);
        if b.mul(b) != a.rhs() {
            continue;
        }
        let e = times22(Some((a, b)), twist / 23);
        if e.is_none() {
            continue;
        }
        assert_eq!(times22(e, 23), None);
        assert_eq!(pi22(e), times22(e, 11));
        println!(
            "{}",
            json!({"index":index,"twist":twist,"cofactor":twist/23,"x":e.unwrap().0.0,"y_imaginary":e.unwrap().1.1})
        );
        let mut r = 1;
        return std::array::from_fn(|_| {
            let p = times22(e, r);
            r = r * 18 % 23;
            p
        });
    }
    panic!("no twist witness")
}
fn hb_unit22(mut v: Tuple22) -> Tuple22 {
    for n in [3, 5] {
        for _ in 0..5 {
            v = std::array::from_fn(|i| {
                (0..n).fold(None, |a, j| add22(a, v[(i + 11 + n / 2 - j) % 11]))
            });
        }
    }
    v
}
#[test]
fn cm19_affine_prime_kernel() {
    let _ = take_cost();
    let v = kernel23();
    let setup = take_cost();
    assert_eq!(v.into_iter().fold(None, add22), None);
    let mut shift = v;
    shift.rotate_right(1);
    assert_eq!(shift, v.map(|p| times22(p, 9)));
    assert_eq!(frob22(&v), v.map(|p| times22(p, 7)));
    let mut x = v;
    let degree = (1..=22)
        .find(|_| {
            x = frob22(&x);
            x == v
        })
        .unwrap();
    assert_eq!(degree, 22);
    let w = hb_unit22(v);
    let scalar = (1..23).find(|&i| times22(v[0], i) == w[0]).unwrap();
    assert_eq!(w, v.map(|p| times22(p, scalar)));
    for i in 1..23 {
        assert_ne!(times22(v[0], i), times22(v[0], i * 7 % 23));
    }
    println!(
        "{}",
        json!({"degree":degree,"unit":scalar,"setup":setup,"verification":take_cost()})
    );
}

fn minus22(p: Point22) -> Point22 {
    p.map(|(x, y)| (x, y.scale(-1)))
}
fn expand22(mut p: Point) -> Tuple22 {
    std::array::from_fn(|_| {
        let u = p.map(|(x, y)| (Quad22::base(x), Quad22::base(y)));
        p = BASE11.pi(p);
        u
    })
}
fn admit22(q: &Tuple22, table: &[Tuple22]) -> Option<Tuple22> {
    if q.iter().copied().fold(None, add22).is_some() {
        return None;
    }
    let f = frob22(q);
    let defect: Tuple22 = std::array::from_fn(|i| add22(f[i], minus22(q[i])));
    if !table.contains(&defect) {
        return None;
    }
    let twice = frob22(&f);
    let triple = frob22(&twice);
    Some(std::array::from_fn(|i| {
        add22(add22(twice[i], triple[i]), minus22(q[i]))
    }))
}
#[test]
fn cm19_horizontal_step() {
    let _ = take_cost();
    let (a, [b, c]) = super::kernels::hb_reduced_unit();
    let k = kernel23();
    let mut table = vec![[None; 11]];
    for i in 0..22 {
        table.push(std::array::from_fn(|j| add22(table[i][j], k[j])));
    }
    let (primary, g) = primary_table(BASE11);
    let p = BASE11.add(primary[11], g);
    let source = expand22(p);
    assert_eq!(source.into_iter().fold(None, add22), None);
    let setup = take_cost();
    let reference = expand22(BASE11.times(a, p));
    let control = take_cost();
    let literal = hb_unit22(source);
    let raw = take_cost();
    let reduced = expand22(apply_quotient(BASE11, p, BASE11.pi(p), b, c, false));
    let compact = take_cost();
    assert_eq!(literal, reference);
    assert_eq!(reduced, reference);
    assert_ne!(reference, [None; 11]);
    println!(
        "{}",
        json!({"setup":setup,"scalar":a,"pair":[b,c],"control":control,"literal":raw,"reduced":compact})
    );
    let mut costs = [0u64; 4];
    for t in &table {
        let v = std::array::from_fn(|i| add22(reference[i], t[i]));
        let fixture = take_cost();
        assert_eq!(admit22(&v, &table), Some(reference));
        let counts = take_cost();
        for (x, y) in costs.iter_mut().zip(counts) {
            *x += y;
        }
        println!("{}", json!({"fixture":fixture,"cost":counts}));
    }
    let mut swapped = k;
    swapped.swap(0, 1);
    let mut bad = reference;
    bad[0] = add22(bad[0], k[0]);
    let off = std::array::from_fn(|i| add22(reference[i], swapped[i]));
    assert_eq!(off.into_iter().fold(None, add22), None);
    let extra = take_cost();
    assert_eq!(admit22(&off, &table), None);
    assert_eq!(admit22(&bad, &table), None);
    println!(
        "{}",
        json!({"admitted":costs,"negative_setup":extra,"rejected":take_cost()})
    );
}

type Product22 = [Point22; 10];
fn signed22(p: Point22, k: i64) -> Point22 {
    times22(if k < 0 { minus22(p) } else { p }, k.abs())
}
fn elliptic22(p: Point22, a: i64, b: i64) -> Point22 {
    add22(signed22(p, a), signed22(pi22(p), b))
}
fn prime_digits() -> [i64; 10] {
    let mut a = 1;
    std::array::from_fn(|_| {
        let b = a;
        a = a * 18 % 23;
        if b > 11 {
            b - 23
        } else {
            b
        }
    })
}
fn horizontal_coordinates(x: &Tuple22) -> Product22 {
    let c = prime_digits();
    std::array::from_fn(|i| {
        if i == 0 {
            elliptic22(x[0], -1, -2)
        } else {
            add22(x[i], signed22(x[0], -c[i]))
        }
    })
}
fn horizontal_shift(y: &Product22) -> Product22 {
    let c = prime_digits();
    let s = c.iter().sum::<i64>();
    let t = y[1..].iter().copied().fold(None, add22);
    std::array::from_fn(|i| {
        if i == 0 {
            return add22(signed22(y[0], -s), elliptic22(t, 1, 2));
        }
        let w = c[i - 1] + c[i] * s;
        assert_eq!(w % 23, 0);
        let r = elliptic22(y[0], 5 * (w / 23), 2 * (w / 23));
        let prev = if i == 1 { None } else { y[i - 1] };
        add22(prev, add22(r, signed22(t, c[i])))
    })
}
fn invert_horizontal(v: Point22) -> Point {
    let (x, y) = v?;
    assert_eq!(x.1, digits(0));
    assert_eq!(y.1, digits(0));
    let p = BASE11.checked(x.0, y.0);
    let order = SIZE + 1 - 30291;
    let (r, s) = (-13628i64, -19183i64);
    let (a, b) = (5 * r - 14 * s, 2 * r - s);
    assert_eq!(a % 23, 0);
    assert_eq!(b % 23, 0);
    let t = apply_quotient(BASE11, p, BASE11.pi(p), a / 23, b / 23, false);
    BASE11.times((order + 1) / 2, t)
}
#[test]
fn cm19_horizontal_coordinates() {
    let _ = take_cost();
    let k = kernel23();
    let (table, g) = primary_table(BASE11);
    let p = BASE11.add(table[11], g);
    let v = expand22(p);
    let setup = take_cost();
    let y = horizontal_coordinates(&v);
    let forward = take_cost();
    assert_eq!(invert_horizontal(y[0]), p);
    let back = take_cost();
    assert_eq!(horizontal_shift(&y.map(pi22)), y);
    let mut w = [None; 11];
    for _ in 0..23 {
        let q = std::array::from_fn(|i| add22(v[i], w[i]));
        assert_eq!(horizontal_coordinates(&q), y);
        assert_eq!(horizontal_coordinates(&w), [None; 10]);
        w = std::array::from_fn(|i| add22(w[i], k[i]));
    }
    assert_eq!(w, [None; 11]);
    let mut q = k;
    q.swap(1, 2);
    let off = horizontal_coordinates(&q);
    assert_ne!(off, [None; 10]);
    assert_eq!(
        horizontal_shift(&off.map(pi22)),
        horizontal_coordinates(&frob22(&q))
    );
    assert_ne!(horizontal_shift(&off.map(pi22)), off);
    for x in [
        None,
        g,
        table[11],
        BASE11.times(13, p),
        BASE11.times(23, p),
        BASE11.times(710491, p),
    ] {
        let z = horizontal_coordinates(&expand22(x));
        assert_eq!(invert_horizontal(z[0]), x);
        assert_eq!(horizontal_shift(&z.map(pi22)), z);
    }
    println!(
        "{}",
        json!({"digits":prime_digits(),"setup":setup,"forward":forward,"inverse":back,"checks":take_cost()})
    );
}

#[test]
fn cm19_horizontal_replay() {
    let rows = super::kernels::horizontal_digits();
    let check = super::kernels::horizontal_reference();
    let (_, [u, v]) = super::kernels::hb_reduced_unit();
    let _ = take_cost();
    let f = BASE11;
    let (tab, g) = primary_table(f);
    let seed = f.add(g, tab[11]);
    let mut t = seed;
    let mut points: [Point; 10] = std::array::from_fn(|_| {
        let p = t;
        t = f.pi(t);
        p
    });
    let mut single = seed;
    let setup = take_cost();
    let mut counts = [[0u64; 4]; 4];
    let mut seen = std::collections::BTreeSet::new();
    for (j, (row, control)) in rows.into_iter().zip(check).enumerate() {
        points = points.map(|p| apply_quotient(f, p, f.pi(p), u, v, false));
        let correction = take_cost();
        let base = points[0];
        points[0] = negate_point(f.add(base, f.times(2, f.pi(base))));
        for (z, &d) in points[1..].iter_mut().zip(&row[1..]) {
            let r = f.times(d.abs(), base);
            *z = f.add(*z, if d < 0 { r } else { negate_point(r) });
        }
        let step = take_cost();
        single = f.times(66_859_097, single);
        let scalar = take_cost();
        assert_eq!(points[0], single);
        assert!(seen.insert(single));
        assert_eq!(points, control.map(|k| f.times(k, seed)));
        let reference = take_cost();
        let costs = [correction, step, scalar, reference];
        for (sum, part) in counts.iter_mut().zip(costs) {
            for (a, b) in sum.iter_mut().zip(part) {
                *a += b;
            }
        }
        println!("{}", json!({"step":j+1,"counts":costs,"first":single}));
    }
    assert_eq!(seen.len(), 55);
    assert_eq!(single, f.times(168_920_971, seed));
    println!(
        "{}",
        json!({"setup":setup,"counts":counts,"base":counts.map(|c|base_counts(c,0))})
    );
}
