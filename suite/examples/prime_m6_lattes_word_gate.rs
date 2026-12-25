//! Multiplication-pullback received-word gate for six-point relations.
//! Component diagnostic only: no list decoder or DLP solver is implemented.
use std::collections::{HashMap, HashSet};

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
fn support(c: Curve, f: &[Point], o: &mut Ops) -> (usize, HashSet<Point>) {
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
    (count, seen)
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
fn pullback_word(c: Curve, f: &[Point], mf: &[Point], r: Point, m: u64, o: &mut Ops) -> Vec<u64> {
    chart_guard(f, r, c.p).unwrap();
    assert_eq!(f.len(), mf.len());
    let minus_r = neg(r, c.p);
    let mut word: Vec<u64> = mf.iter().copied().map(|point| {
        match ec_add(c, point, minus_r, o) {
            Point::P(x, _) => x,
            Point::O => panic!("pullback pole at base point"),
        }
    }).collect();
    match scalar(c, m + 1, r, o) {
        Point::P(x, _) => word.push(x),
        Point::O => panic!("pullback pole at target evaluation point"),
    }
    word
}
fn exceptional_sources(f: &[Point], mf: &[Point], p: u64) -> HashSet<Point> {
    std::iter::once(Point::O)
        .chain(f.iter().copied().map(|q| neg(q, p)))
        .chain(mf.iter().copied())
        .collect()
}
fn arm_capture(c: Curve, f: &[Point], mf: &[Point], m: u64, o: &mut Ops) -> (usize, usize, usize, usize) {
    fn visit(
        c: Curve,
        f: &[Point],
        mf: &[Point],
        m: u64,
        exceptional: &HashSet<Point>,
        indices: &mut Vec<usize>,
        start: usize,
        sources: &mut HashSet<Point>,
        tested: &mut usize,
        skipped: &mut usize,
        max_seen: &mut usize,
        o: &mut Ops,
    ) {
        if indices.len() != 6 {
            for i in start..f.len() - (6 - indices.len()) + 1 {
                indices.push(i);
                visit(c, f, mf, m, exceptional, indices, i + 1, sources, tested, skipped, max_seen, o);
                indices.pop();
            }
            return;
        }
        let r = indices.iter().fold(Point::O, |z, &i| ec_add(c, z, f[i], o));
        if exceptional.contains(&r) {
            *skipped += 1;
            return;
        }
        assert_eq!(chart_guard(f, r, c.p), Ok(()));
        *tested += 1;
        let nr = neg(r, c.p);
        let mut rows: Vec<[u64; 7]> = indices.iter().map(|&i| basis(f[i], c.p, o)).collect();
        rows.push(basis(nr, c.p, o));
        let coeff = kernel(rows, c.p, o);
        let word = pullback_word(c, f, mf, r, m, o);
        let mut frequency = HashMap::<u64, usize>::new();
        let mut common_zero = 0;
        for (point, received) in f.iter().copied().chain(std::iter::once(nr)).zip(word) {
            let value = dot(&basis(point, c.p, o), &coeff, c.p, o);
            match (value, received) {
                (0, 0) => common_zero += 1,
                (0, _) | (_, 0) => {}
                (v, g) => {
                    let ratio = mulf(g, inv(v, c.p, o), c.p, o);
                    *frequency.entry(ratio).or_default() += 1;
                }
            }
        }
        let matches = common_zero + frequency.values().copied().max().unwrap_or(0);
        *max_seen = (*max_seen).max(matches);
        if matches >= ceil_sqrt(7 * (f.len() + 1)) {
            sources.insert(r);
        }
    }
    let exceptional = exceptional_sources(f, mf, c.p);
    let mut sources = HashSet::new();
    let mut tested = 0;
    let mut skipped = 0;
    let mut max_seen = 0;
    visit(c, f, mf, m, &exceptional, &mut Vec::new(), 0, &mut sources, &mut tested, &mut skipped, &mut max_seen, o);
    (sources.len(), tested, skipped, max_seen)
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
    println!("p,r,n_base,n_code,m,subsets,support,collisions,generic_support,exceptional_support,p_rel,p_rel_generic,h,radius,pole_degree,match_ceiling,precompute_m,precompute_s,precompute_a,precompute_i,precompute_fp,word_m,word_s,word_a,word_i,word_ga,word_fp,setup_fp,setup_leg,setup_sqrt,setup_rejected,basis_fp,rank_fp,rank,captured_sources,generic_witnesses,skipped_witnesses,max_witness_matches,diagnostic_fp,word_peak_cells,diagnostic_peak_cells,planted_zeros,wrong_sign_rejected,wrong_map_rejected");
    for c in panel() {
        let mut setup = Ops::default();
        let (g, f, q) = select(c, &mut setup);
        assert_eq!(chart_guard(&f, q, c.p), Ok(()));
        let mut common_diag = Ops::default();
        assert_eq!(scalar(c, c.r, g, &mut common_diag), Point::O);
        let (subsets, sources) = support(c, &f, &mut common_diag);
        assert_eq!(subsets, choose(c.n, 6) as usize);
        assert_eq!(sources.len(), c.expected_support);
        let (planted_zeros, wrong_sign, wrong_map) = planted_control(c, &f, &mut common_diag);
        assert_eq!(planted_zeros, 7);
        assert!(wrong_sign && wrong_map);
        let n = c.n + 1;
        let h = ceil_sqrt(7 * n);
        let mut m0 = 2u64;
        while 7 + 2 * m0 * m0 < h as u64 {
            m0 += 1;
        }
        let mut basis_ops = Ops::default();
        let rows: Vec<[u64; 7]> = f.iter().copied()
            .chain(std::iter::once(neg(q, c.p)))
            .map(|point| basis(point, c.p, &mut basis_ops)).collect();
        let mut rank_ops = Ops::default();
        let (rank, _, _) = rref(rows, c.p, &mut rank_ops);
        assert_eq!(rank, 7);
        for m in [m0, m0 + 1] {
            assert!(c.p % m != 0);
            let mut precompute = Ops::default();
            let mf: Vec<Point> = f.iter().copied().map(|point| scalar(c, m, point, &mut precompute)).collect();
            let exceptional = exceptional_sources(&f, &mf, c.p);
            let generic = sources.difference(&exceptional).count();
            assert!(!exceptional.contains(&q));
            let mut word_ops = Ops::default();
            let word = pullback_word(c, &f, &mf, q, m, &mut word_ops);
            assert_eq!(word.len(), n);
            let mut diag = Ops::default();
            let (captured, generic_witnesses, skipped_witnesses, max_matches) = arm_capture(c, &f, &mf, m, &mut diag);
            assert_eq!(generic_witnesses + skipped_witnesses, subsets);
            assert!(captured <= generic);
            assert!(max_matches <= (7 + 2 * m * m) as usize);
            let word_peak = 4 * c.n + n + 4;
            let diagnostic_peak = word_peak + 4 * sources.len() + 7 * n + 7 + n;
            let fields = vec![
                c.p.to_string(),c.r.to_string(),c.n.to_string(),n.to_string(),m.to_string(),
                subsets.to_string(),sources.len().to_string(),(subsets-sources.len()).to_string(),
                generic.to_string(),(sources.len()-generic).to_string(),
                format!("{:.9}",sources.len() as f64/c.r as f64),format!("{:.9}",generic as f64/c.r as f64),
                h.to_string(),(n-h).to_string(),(2*m*m).to_string(),(7+2*m*m).to_string(),
                precompute.m.to_string(),precompute.s.to_string(),precompute.a.to_string(),precompute.i.to_string(),precompute.fp().to_string(),
                word_ops.m.to_string(),word_ops.s.to_string(),word_ops.a.to_string(),word_ops.i.to_string(),word_ops.ga.to_string(),word_ops.fp().to_string(),
                setup.fp().to_string(),setup.leg.to_string(),setup.sqrt.to_string(),setup.rejected.to_string(),
                basis_ops.fp().to_string(),rank_ops.fp().to_string(),rank.to_string(),
                captured.to_string(),generic_witnesses.to_string(),skipped_witnesses.to_string(),max_matches.to_string(),
                (common_diag.fp()+diag.fp()).to_string(),word_peak.to_string(),diagnostic_peak.to_string(),
                planted_zeros.to_string(),wrong_sign.to_string(),wrong_map.to_string(),
            ];
            println!("{}",fields.join(","));
        }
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
    fn multiplication_degree_clears_registered_bound() {
        for c in panel() {
            let h = ceil_sqrt(7 * (c.n + 1));
            let mut m = 2u64;
            while 7 + 2 * m * m < h as u64 { m += 1; }
            assert_eq!(m, 2);
            assert!(7 + 2 * m * m >= h as u64);
        }
    }
    #[test]
    fn multiplication_and_exceptional_guards() {
        for c in panel() {
            let mut o = Ops::default();
            let (g, f, _) = select(c, &mut o);
            let two = scalar(c, 2, g, &mut o);
            assert_eq!(two, ec_add(c, g, g, &mut o));
            let mf: Vec<Point> = f.iter().copied().map(|q| scalar(c, 2, q, &mut o)).collect();
            let exceptional = exceptional_sources(&f, &mf, c.p);
            assert!(exceptional.contains(&Point::O));
            assert!(exceptional.contains(&neg(f[0], c.p)));
            assert!(exceptional.contains(&mf[0]));
        }
        let c = Curve { p: 5, a: 0, b: 1, r: 0, n: 0, expected_support: 0 };
        let mut o = Ops::default();
        let t = Point::P(4, 0);
        assert_eq!(ec_add(c, t, t, &mut o), Point::O);
        assert_eq!(neg(t, 5), t);
        let distinct = [Point::P(1, 1), Point::P(2, 2)];
        assert_eq!(chart_guard(&distinct, Point::O, 5), Err("projective infinity"));
        assert_eq!(chart_guard(&distinct, Point::P(1, 4), 5), Err("coincident target"));
        assert_eq!(chart_guard(&[Point::P(1, 1), Point::P(1, 4)], Point::P(3, 1), 5), Err("repeated abscissa"));
        assert_eq!(chart_guard(&[Point::P(1, 1); 6], Point::P(3, 1), 5), Err("repeated abscissa"));
    }
    #[test]
    fn scalar_ratio_match_count() {
        let f = [0u64, 3, 4, 7];
        let g = [0u64, 6, 8, 5];
        let mut counts = HashMap::new();
        let mut common_zero = 0;
        for (&v, &received) in f.iter().zip(g.iter()) {
            if v == 0 && received == 0 { common_zero += 1; }
            else if v != 0 && received != 0 {
                let mut o = Ops::default();
                let ratio = mulf(received, inv(v, 11, &mut o), 11, &mut o);
                *counts.entry(ratio).or_insert(0) += 1;
            }
        }
        assert_eq!(common_zero + counts.values().copied().max().unwrap(), 3);
    }
}
