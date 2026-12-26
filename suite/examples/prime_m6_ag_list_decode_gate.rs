//! Exact support and list-radius screen for six-point elliptic-code relations.
//! This is a component diagnostic: it does not implement a list decoder or DLP.
use std::collections::HashSet;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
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
    expected_support: usize,
}
#[derive(Clone, Copy, Default)]
struct Ops {
    m: u64,
    s: u64,
    a: u64,
    i: u64,
    leg: u64,
    sqrt: u64,
    rejected: u64,
    ga: u64,
}
impl Ops {
    fn fp(self) -> u64 {
        self.m + self.s + self.a
    }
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
        if e & 1 == 1 {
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
fn neg(q: Point, p: u64) -> Point {
    match q {
        Point::O => Point::O,
        Point::P(x, 0) => Point::P(x, 0),
        Point::P(x, y) => Point::P(x, p - y),
    }
}
fn point_at_x(c: Curve, x: u64, o: &mut Ops) -> Option<Point> {
    let x2 = sqrf(x, c.p, o);
    let x3 = mulf(x2, x, c.p, o);
    let ax = mulf(c.a, x, c.p, o);
    let rhs = addf(addf(x3, ax, c.p, o), c.b, c.p, o);
    if rhs == 0 {
        return Some(Point::P(x, 0));
    }
    o.leg += 1;
    if pow(rhs, (c.p - 1) / 2, c.p, o) != 1 {
        return None;
    }
    o.sqrt += 1;
    let mut y = pow(rhs, (c.p + 1) / 4, c.p, o);
    assert_eq!(sqrf(y, c.p, o), rhs);
    if y & 1 == 1 {
        y = c.p - y;
    }
    Some(Point::P(x, y))
}
fn ec_add(c: Curve, q: Point, r: Point, o: &mut Ops) -> Point {
    o.ga += 1;
    match (q, r) {
        (Point::O, z) | (z, Point::O) => z,
        (Point::P(x1, y1), Point::P(x2, y2)) => {
            if x1 == x2 && (y1 + y2) % c.p == 0 {
                return Point::O;
            }
            let slope = if x1 == x2 {
                let x1s = sqrf(x1, c.p, o);
                let num = addf(mulf(3, x1s, c.p, o), c.a, c.p, o);
                let den = mulf(2, y1, c.p, o);
                mulf(num, inv(den, c.p, o), c.p, o)
            } else {
                let num = subf(y2, y1, c.p, o);
                let den = subf(x2, x1, c.p, o);
                mulf(num, inv(den, c.p, o), c.p, o)
            };
            let x3 = subf(subf(sqrf(slope, c.p, o), x1, c.p, o), x2, c.p, o);
            let y3 = subf(mulf(slope, subf(x1, x3, c.p, o), c.p, o), y1, c.p, o);
            Point::P(x3, y3)
        }
    }
}
fn scalar(c: Curve, mut k: u64, mut q: Point, o: &mut Ops) -> Point {
    let mut z = Point::O;
    while k > 0 {
        if k & 1 == 1 {
            z = ec_add(c, z, q, o);
        }
        k >>= 1;
        if k > 0 {
            q = ec_add(c, q, q, o);
        }
    }
    z
}
fn select(c: Curve, o: &mut Ops) -> (Point, Vec<Point>, Point) {
    assert_eq!(c.p % 4, 3);
    let g = (0..c.p).find_map(|x| point_at_x(c, x, o)).unwrap();
    let mut f = Vec::new();
    for x in 0..c.p / 3 {
        if f.len() == c.n {
            break;
        }
        match point_at_x(c, x, o) {
            Some(q) if q != g => f.push(q),
            _ => o.rejected += 1,
        }
    }
    assert_eq!(f.len(), c.n);
    let q = (2 * c.p / 3..c.p)
        .find_map(|x| point_at_x(c, x, o))
        .unwrap();
    assert!(!f.contains(&q));
    (g, f, q)
}
fn chart_guard(f: &[Point], r: Point, p: u64) -> Result<(), &'static str> {
    if r == Point::O {
        return Err("projective infinity");
    }
    let mut xs = HashSet::new();
    for &point in f {
        let Point::P(x, _) = point else {
            return Err("base infinity");
        };
        if !xs.insert(x) {
            return Err("repeated abscissa");
        }
    }
    if f.contains(&neg(r, p)) {
        return Err("coincident target");
    }
    Ok(())
}
fn basis(q: Point, p: u64, o: &mut Ops) -> [u64; 7] {
    let Point::P(x, y) = q else {
        panic!("evaluation at infinity requires a different chart")
    };
    let x2 = sqrf(x, p, o);
    let x3 = mulf(x2, x, p, o);
    let xy = mulf(x, y, p, o);
    let x2y = mulf(x2, y, p, o);
    [1, x, y, x2, xy, x3, x2y]
}
fn rref(mut a: Vec<[u64; 7]>, p: u64, o: &mut Ops) -> (usize, Vec<[u64; 7]>, Vec<usize>) {
    let mut pivots = Vec::new();
    let mut rank = 0;
    for col in 0..7 {
        let Some(pivot) = (rank..a.len()).find(|&i| a[i][col] != 0) else {
            continue;
        };
        a.swap(rank, pivot);
        let inverse = inv(a[rank][col], p, o);
        for j in col..7 {
            a[rank][j] = mulf(a[rank][j], inverse, p, o);
        }
        for i in 0..a.len() {
            if i != rank && a[i][col] != 0 {
                let factor = a[i][col];
                for j in col..7 {
                    let d = mulf(factor, a[rank][j], p, o);
                    a[i][j] = subf(a[i][j], d, p, o);
                }
            }
        }
        pivots.push(col);
        rank += 1;
        if rank == a.len() {
            break;
        }
    }
    (rank, a, pivots)
}
fn kernel(rows: Vec<[u64; 7]>, p: u64, o: &mut Ops) -> [u64; 7] {
    let (rank, a, pivots) = rref(rows, p, o);
    assert_eq!(rank, 6);
    let free = (0..7).find(|j| !pivots.contains(j)).unwrap();
    let mut v = [0u64; 7];
    v[free] = 1;
    for i in (0..rank).rev() {
        let col = pivots[i];
        let mut z = 0;
        for (j, &vj) in v.iter().enumerate().skip(col + 1) {
            z = addf(z, mulf(a[i][j], vj, p, o), p, o);
        }
        v[col] = if z == 0 { 0 } else { p - z };
    }
    v
}
fn dot(a: &[u64; 7], b: &[u64; 7], p: u64, o: &mut Ops) -> u64 {
    let mut z = mulf(a[0], b[0], p, o);
    for j in 1..7 {
        z = addf(z, mulf(a[j], b[j], p, o), p, o);
    }
    z
}
fn support(c: Curve, f: &[Point], o: &mut Ops) -> (usize, usize) {
    fn visit(
        c: Curve,
        f: &[Point],
        start: usize,
        depth: usize,
        sum: Point,
        seen: &mut HashSet<Point>,
        count: &mut usize,
        o: &mut Ops,
    ) {
        if depth == 6 {
            seen.insert(sum);
            *count += 1;
            return;
        }
        for i in start..f.len() - (6 - depth) + 1 {
            visit(
                c,
                f,
                i + 1,
                depth + 1,
                ec_add(c, sum, f[i], o),
                seen,
                count,
                o,
            );
        }
    }
    let mut seen = HashSet::new();
    let mut count = 0;
    visit(c, f, 0, 0, Point::O, &mut seen, &mut count, o);
    (count, seen.len())
}
fn choose(n: usize, k: usize) -> u64 {
    (0..k).fold(1u64, |z, j| z * (n - j) as u64 / (j + 1) as u64)
}
fn ceil_sqrt(x: usize) -> usize {
    let mut h = 0;
    while h * h < x {
        h += 1;
    }
    h
}
fn beta(p: u64, n: usize, h: usize) -> f64 {
    let one = 1.0 / (p as f64);
    let miss = 1.0 - one;
    (h..=n)
        .map(|j| choose(n, j) as f64 * one.powi(j as i32) * miss.powi((n - j) as i32))
        .sum()
}
fn projection(rows: &[[u64; 7]], p: u64, o: &mut Ops) -> [u64; 7] {
    let mut syndrome = [0u64; 7];
    for j in 0..7 {
        let mut sum = mulf(1, rows[0][j], p, o);
        for (i, row) in rows.iter().enumerate().skip(1) {
            sum = addf(sum, mulf((i + 1) as u64, row[j], p, o), p, o);
        }
        syndrome[j] = sum;
    }
    syndrome
}
fn planted_control(c: Curve, f: &[Point], o: &mut Ops) -> (usize, bool, bool) {
    for start in 0..=f.len() - 6 {
        let six = &f[start..start + 6];
        let r = six
            .iter()
            .copied()
            .fold(Point::O, |z, x| ec_add(c, z, x, o));
        let nr = neg(r, c.p);
        if nr == Point::O || f.contains(&nr) || f.contains(&r) {
            continue;
        }
        let mut zeros: Vec<[u64; 7]> = six.iter().map(|&x| basis(x, c.p, o)).collect();
        zeros.push(basis(nr, c.p, o));
        let coeff = kernel(zeros, c.p, o);
        let all: Vec<[u64; 7]> = f
            .iter()
            .copied()
            .chain(std::iter::once(nr))
            .map(|x| basis(x, c.p, o))
            .collect();
        let nzeros = all.iter().filter(|x| dot(x, &coeff, c.p, o) == 0).count();
        let wrong_sign = dot(&basis(r, c.p, o), &coeff, c.p, o) != 0;
        let wrong_map = all
            .iter()
            .enumerate()
            .filter(|(i, _)| !((start..start + 6).contains(i) || *i == f.len()))
            .all(|(_, x)| dot(x, &coeff, c.p, o) != 0);
        return (nzeros, wrong_sign, wrong_map);
    }
    panic!("no generic planted control")
}
fn panel() -> [Curve; 4] {
    [
        Curve {
            p: 4099,
            a: 3368,
            b: 1303,
            r: 4073,
            n: 9,
            expected_support: 84,
        },
        Curve {
            p: 65519,
            a: 35217,
            b: 65113,
            r: 65831,
            n: 14,
            expected_support: 2926,
        },
        Curve {
            p: 131071,
            a: 35095,
            b: 108302,
            r: 131009,
            n: 15,
            expected_support: 4972,
        },
        Curve {
            p: 524287,
            a: 45093,
            b: 323012,
            r: 524497,
            n: 19,
            expected_support: 26007,
        },
    ]
}
fn main() {
    println!("p,r,n_base,n_code,k,subset_count,support,p_rel,h,radius,relation_weight,beta,cap_bound,cap_given_support_bound,log2_opt_fp_for_nplus1,log2_sqrt_r,setup_fp,setup_leg,setup_sqrt,setup_rejected,basis_m,basis_s,rank,rank_fp,probe_m,probe_a,probe_fp,peak_field_cells,diagnostic_fp,planted_zeros,wrong_sign_rejected,wrong_map_rejected");
    for c in panel() {
        let mut setup = Ops::default();
        let (g, f, q) = select(c, &mut setup);
        assert_eq!(chart_guard(&f, q, c.p), Ok(()));
        let mut diag = Ops::default();
        assert_eq!(scalar(c, c.r, g, &mut diag), Point::O);
        let (subsets, sup) = support(c, &f, &mut diag);
        assert_eq!(subsets, choose(c.n, 6) as usize);
        assert_eq!(sup, c.expected_support);
        let (planted_zeros, wrong_sign, wrong_map) = planted_control(c, &f, &mut diag);
        assert_eq!(planted_zeros, 7);
        assert!(wrong_sign && wrong_map);
        let mut basop = Ops::default();
        let rows: Vec<[u64; 7]> = f
            .iter()
            .copied()
            .chain(std::iter::once(neg(q, c.p)))
            .map(|x| basis(x, c.p, &mut basop))
            .collect();
        let mut rankop = Ops::default();
        let (rk, _, _) = rref(rows.clone(), c.p, &mut rankop);
        assert_eq!(rk, 7);
        let mut probeop = Ops::default();
        let _ = projection(&rows, c.p, &mut probeop);
        let n = c.n + 1;
        let h = ceil_sqrt(7 * n);
        let t = n - h;
        let w = n - 7;
        assert!(w > t);
        let b = beta(c.p, n, h);
        let p_rel = sup as f64 / c.r as f64;
        let cap = ((subsets as f64) * (c.p - 1) as f64 * b / c.r as f64).min(1.0);
        let cond = ((subsets as f64) * (c.p - 1) as f64 * b / sup as f64).min(1.0);
        let log2_cost = ((c.n + 1) as f64).log2() - cap.log2();
        let peak = 2 * c.n + 7 * n + n + 7;
        println!("{},{},{},{},7,{},{},{:.9},{},{},{},{:.6e},{:.6e},{:.6e},{:.3},{:.3},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",c.p,c.r,c.n,n,subsets,sup,p_rel,h,t,w,b,cap,cond,log2_cost,(c.r as f64).log2()/2.0,setup.fp(),setup.leg,setup.sqrt,setup.rejected,basop.m,basop.s,rk,rankop.fp(),probeop.m,probeop.a,probeop.fp(),peak,diag.fp(),planted_zeros,wrong_sign,wrong_map);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn panel_orders_fit_hasse_and_are_non_anomalous() {
        for c in panel() {
            let trace = c.r.abs_diff(c.p + 1);
            assert!(trace * trace <= 4 * c.p);
            assert_ne!(c.r, c.p);
            assert_ne!(c.r, c.p + 1);
        }
    }
    #[test]
    fn radius_excludes_seven_zero_codewords() {
        for c in panel() {
            let n = c.n + 1;
            assert!(n - 7 > n - ceil_sqrt(7 * n));
        }
    }
    #[test]
    fn two_torsion_and_exceptional_target_guards() {
        let c = Curve {
            p: 5,
            a: 0,
            b: 1,
            r: 0,
            n: 0,
            expected_support: 0,
        };
        let mut o = Ops::default();
        let t = Point::P(4, 0);
        assert_eq!(ec_add(c, t, t, &mut o), Point::O);
        assert_eq!(neg(Point::O, 5), Point::O);
        assert_eq!(neg(t, 5), t);
        let distinct = [Point::P(1, 1), Point::P(2, 2)];
        assert_eq!(
            chart_guard(&distinct, Point::O, 5),
            Err("projective infinity")
        );
        assert_eq!(
            chart_guard(&distinct, Point::P(1, 4), 5),
            Err("coincident target")
        );
        assert_eq!(
            chart_guard(&[Point::P(1, 1), Point::P(1, 4)], Point::P(3, 1), 5),
            Err("repeated abscissa")
        );
        assert_eq!(
            chart_guard(&[Point::P(1, 1); 6], Point::P(3, 1), 5),
            Err("repeated abscissa")
        );
    }
    #[test]
    fn uniform_word_tail_is_between_zero_and_one() {
        for c in panel() {
            let n = c.n + 1;
            let b = beta(c.p, n, ceil_sqrt(7 * n));
            assert!(b > 0.0 && b < 1.0);
        }
    }
    #[test]
    fn small_binomial_tail_matches_exact_fraction() {
        assert_eq!(choose(5, 2), 10);
        assert!((beta(5, 2, 1) - 9.0 / 25.0).abs() < 1e-15);
    }
}
