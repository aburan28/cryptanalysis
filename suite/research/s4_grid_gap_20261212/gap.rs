//! Deterministic controls for the quartic gap theorem. No third-party crates.
//! A field element is a polynomial encoded by little-endian base-p digits.
type E = u8;
type Poly = [E; 125]; // index i+5j+25k is u^i v^j r^k
const U: usize = 1;
const V: usize = 5;
const R: usize = 25;

struct Field {
    p: usize,
    q: usize,
    add: Vec<Vec<E>>,
    mul: Vec<Vec<E>>,
    neg: Vec<E>,
}
impl Field {
    fn new(p: usize, modulus: &[usize]) -> Self {
        let k = modulus.len(); // monic, leading coefficient omitted
        let q = p.pow(k as u32);
        assert!(k > 0 && q <= 255 && modulus.iter().all(|&a| a < p));
        let mut add = vec![vec![0; q]; q];
        let mut mul = add.clone();
        let digits = |mut x: usize| {
            (0..k)
                .map(|_| {
                    let a = x % p;
                    x /= p;
                    a
                })
                .collect::<Vec<_>>()
        };
        let pack = |ds: &[usize]| ds.iter().rev().fold(0, |v, &c| v * p + c % p) as E;
        for x in 0..q {
            let a = digits(x);
            for y in 0..q {
                let b = digits(y);
                add[x][y] = pack(&(0..k).map(|i| a[i] + b[i]).collect::<Vec<_>>());
                let mut c = vec![0; 2 * k - 1];
                for i in 0..k {
                    for j in 0..k {
                        c[i + j] += a[i] * b[j];
                    }
                }
                for i in (k..c.len()).rev() {
                    for j in 0..k {
                        c[i - k + j] += (p - c[i] % p) * modulus[j];
                    }
                }
                mul[x][y] = pack(&c[..k]);
            }
        }
        let neg = add
            .iter()
            .map(|row| row.iter().position(|&v| v == 0).unwrap() as E)
            .collect();
        for row in &mul[1..] {
            assert!(row.contains(&1), "non-field modulus");
        }
        Self {
            p,
            q,
            add,
            mul,
            neg,
        }
    }
    fn a(&self, x: E, y: E) -> E {
        self.add[x as usize][y as usize]
    }
    fn m(&self, x: E, y: E) -> E {
        self.mul[x as usize][y as usize]
    }
    fn n(&self, x: E) -> E {
        self.neg[x as usize]
    }
    fn prime(&self, x: i32) -> E {
        x.rem_euclid(self.p as i32) as E
    }
    fn domain(&self) -> Vec<E> {
        (0..self.q as E).collect()
    }

    fn product(&self, x: &Poly, y: &Poly) -> Poly {
        let mut z = [0; 125];
        for (i, b) in terms(x) {
            for (j, c) in terms(y) {
                assert!(degree(i) + degree(j) <= 4);
                z[i + j] = self.a(z[i + j], self.m(b, c));
            }
        }
        z
    }
    fn root(&self, d: E) -> Poly {
        let s = self.m(d, d);
        poly(&[(0, self.n(self.m(s, d))), (U, s), (V, self.n(d)), (R, 1)])
    }
    fn roots(&self, ds: &[E]) -> Poly {
        ds.iter()
            .fold(poly(&[(0, 1)]), |p, &d| self.product(&p, &self.root(d)))
    }
    // Substitute r = d^3 - d^2 u + d v symbolically. Process largest r first.
    fn has_root_factor(&self, mut q: Poly, d: E) -> bool {
        let s = self.m(d, d);
        let tail = [(0, self.m(s, d)), (U, self.n(s)), (V, d)];
        for i in (R..125).rev() {
            if q[i] != 0 {
                for (j, x) in tail {
                    q[i - R + j] = self.a(q[i - R + j], self.m(q[i], x));
                }
            }
        }
        q[..R].iter().all(|&x| x == 0)
    }
    fn pattern(&self, q: &Poly, domain: &[E]) -> bool {
        let marks = domain
            .iter()
            .copied()
            .filter(|&d| self.has_root_factor(*q, d))
            .collect::<Vec<_>>();
        assert!(marks.len() <= 4);
        if marks.len() == 4 {
            return true;
        }
        if self.p != 2 || marks.len() != 2 {
            return false;
        }
        let repeated = poly(&[(U + V, 1), (R, 1)]);
        let want = self.product(&self.roots(&marks), &repeated);
        let lead = q[2 * R + U + V];
        lead != 0 && (0..125).all(|i| q[i] == self.m(lead, want[i]))
    }
}
fn degree(i: usize) -> usize {
    i % 5 + i / 5 % 5 + i / 25
}
fn poly(t: &[(usize, E)]) -> Poly {
    let mut a = [0; 125];
    for &(i, x) in t {
        a[i] = x
    }
    a
}
fn terms(a: &Poly) -> impl Iterator<Item = (usize, E)> + '_ {
    a.iter().copied().enumerate().filter(|&(_, x)| x != 0)
}

struct Grid<'a> {
    f: &'a Field,
    domain: Vec<E>,
    values: Vec<Poly>,
}
impl<'a> Grid<'a> {
    fn new(f: &'a Field, domain: Vec<E>) -> Self {
        let w = domain.len();
        assert!(w >= 5);
        let mut values = Vec::new();
        for (i, &x) in domain.iter().enumerate() {
            assert!(!domain[..i].contains(&x));
            for j in i..w {
                let y = domain[j];
                for &z in &domain[j..] {
                    let mut v = [0; 125];
                    v[0] = 1;
                    v[U] = f.a(f.a(x, y), z);
                    v[V] = f.a(f.m(x, y), f.m(f.a(x, y), z));
                    v[R] = f.m(f.m(x, y), z);
                    for e in 1..125 {
                        if (2..=4).contains(&degree(e)) {
                            let axis = if e >= R {
                                R
                            } else if e >= V {
                                V
                            } else {
                                U
                            };
                            v[e] = f.m(v[e - axis], v[axis]);
                        }
                    }
                    values.push(v);
                }
            }
        }
        assert_eq!(values.len(), size(w));
        Self { f, domain, values }
    }
    fn check(&self, q: &Poly) -> usize {
        let f = self.f;
        let w = self.domain.len();
        let sparse: Vec<_> = terms(q).collect();
        assert_eq!(sparse.iter().map(|&(i, _)| degree(i)).max(), Some(4));
        let s = self
            .values
            .iter()
            .filter(|v| sparse.iter().fold(0, |sum, &(i, c)| f.a(sum, f.m(c, v[i]))) == 0)
            .count();
        let max = size(w) - size(w - 4);
        assert!(s <= max, "q={sparse:?}, s={s}, w={w}");
        let defect = max - s;
        let form = f.pattern(q, &self.domain);
        if form {
            assert_eq!(defect, 0);
        }
        if w >= 13 {
            assert_eq!(form, defect == 0, "q={sparse:?}, w={w}");
            assert!(
                form || 3 * defect >= w * (w - 12),
                "q={sparse:?}, w={w}, s={s}"
            );
        }
        defect
    }
}
fn size(n: usize) -> usize {
    n * (n + 1) * (n + 2) / 6
}
fn fields() -> [Field; 5] {
    [
        Field::new(2, &[1, 1, 0]),
        Field::new(3, &[1, 0]),
        Field::new(13, &[0]),
        Field::new(2, &[1, 1, 0, 0]),
        Field::new(3, &[1, 2, 0]),
    ]
}

#[test]
fn all_sparse_quartics() {
    for f in fields() {
        let g = Grid::new(&f, f.domain());
        let mut checked = 0;
        for i in (0..125).filter(|&i| degree(i) == 4) {
            g.check(&poly(&[(i, 1)]));
            checked += 1;
            for j in (0..125).filter(|&j| degree(j) < 4 || (degree(j) == 4 && j < i)) {
                for c in 1..f.q as E {
                    g.check(&poly(&[(i, 1), (j, c)]));
                    checked += 1;
                }
            }
        }
        assert_eq!(checked, 15 + 405 * (f.q - 1));
    }
}

// A separate ordered fiber count. For each x,y, solve a linear equation
// in z, then count the transposition and 3-cycle fixed tuples explicitly.
fn linear_count(f: &Field, domain: &[E], a: &Poly) -> usize {
    let mut inv = vec![0; f.q];
    let mut member = vec![false; f.q];
    for &x in domain {
        member[x as usize] = true;
    }
    for i in 1..f.q {
        inv[i] = f.mul[i].iter().position(|&v| v == 1).unwrap() as E;
    }
    let n = domain.len();
    let (mut total, mut pairs, mut triples) = (0, 0, 0);
    for &x in domain {
        for &y in domain {
            let s = f.a(x, y);
            let p = f.m(x, y);
            let c = f.a(a[0], f.a(f.m(a[U], s), f.m(a[V], p)));
            let b = f.a(a[U], f.a(f.m(a[V], s), f.m(a[R], p)));
            let z = if b == 0 {
                if c == 0 {
                    n
                } else {
                    0
                }
            } else {
                usize::from(member[f.m(f.n(c), inv[b as usize]) as usize])
            };
            total += z;
            if x == y {
                pairs += z;
                triples += usize::from(f.a(c, f.m(b, x)) == 0);
            }
        }
    }
    if domain.iter().any(|&d| f.has_root_factor(*a, d)) {
        // A fourth distinct domain factor is the maximal case. Its root
        // must be peeled before applying the linear fiber estimate.
        assert_eq!(
            (total, pairs, triples),
            (n.pow(3) - (n - 1).pow(3), 2 * n - 1, 1)
        );
    } else {
        assert!(total <= n * n + 2 * (n - 1) && pairs <= 3 * n && triples <= n);
    }
    let orbits = total + 3 * pairs + 2 * triples;
    assert_eq!(orbits % 6, 0);
    orbits / 6
}
#[test]
fn every_linear_residual() {
    for f in fields() {
        let ds = f.domain();
        let g = Grid::new(&f, ds.clone());
        let marks = f.roots(&ds[..3]);
        let mut checked = 0;
        for (j, &first) in [U, V, R].iter().enumerate() {
            for mut code in 0..f.q.pow(3 - j as u32) {
                let mut a = poly(&[(first, 1)]);
                for &e in &[U, V, R, 0][j + 1..] {
                    a[e] = (code % f.q) as E;
                    code /= f.q;
                }
                let deficit = g.check(&f.product(&marks, &a));
                let n = ds.len() - 3;
                assert_eq!(deficit + linear_count(&f, &ds[3..], &a), n * (n + 1) / 2);
                checked += 1;
            }
        }
        assert_eq!(checked, f.q.pow(3) + f.q.pow(2) + f.q);
    }
}
#[test]
fn all_mark_multiplicities() {
    for f in fields().into_iter().take(2) {
        let g = Grid::new(&f, f.domain());
        for i in 0..f.q {
            for j in i..f.q {
                for k in j..f.q {
                    for l in k..f.q {
                        let ds = [i, j, k, l].map(|d| d as E);
                        let h = 1 + ds.windows(2).filter(|p| p[0] != p[1]).count();
                        assert_eq!(g.check(&f.roots(&ds)), size(f.q - h) - size(f.q - 4));
                    }
                }
            }
        }
    }
}
#[test]
fn repeated_root_and_restricted_domains() {
    for f in fields() {
        let ds = f.domain();
        let g = Grid::new(&f, ds.clone());
        let disc = poly(&[
            (2 * U + 2 * V, 1),
            (3 * V, f.prime(-4)),
            (3 * U + R, f.prime(-4)),
            (2 * R, f.prime(-27)),
            (U + V + R, f.prime(18)),
        ]);
        let max = size(f.q) - size(f.q - 4);
        assert_eq!(g.check(&disc), max - f.q * f.q);
        if f.p == 2 {
            let delta = poly(&[(U + V, 1), (R, 1)]);
            assert_eq!(f.product(&delta, &delta), disc);
            let linear = poly(&[(0, 1), (V, 1)]);
            g.check(&f.product(&delta, &f.product(&f.root(ds[0]), &linear)));
            for i in 0..ds.len() {
                for &b in &ds[i..] {
                    let q = f.product(&delta, &f.roots(&[ds[i], b]));
                    let scaled = f.product(&q, &poly(&[(0, ds[3])]));
                    assert_eq!(g.check(&scaled) == 0, ds[i] != b);
                }
            }
        }
        let sub = Grid::new(&f, ds[1..].iter().rev().copied().collect());
        let d = sub.check(&f.roots(&ds[..4]));
        assert_eq!(d, size(f.q - 4) - size(f.q - 5));
        assert_eq!(sub.check(&f.roots(&ds[1..5])), 0);
    }
}
#[test]
fn matching_prime_family() {
    for p in [7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61] {
        let f = Field::new(p, &[0]);
        let g = Grid::new(&f, f.domain());
        let q = f.product(&f.roots(&[0, 1, 2]), &poly(&[(U, 1)]));
        assert_eq!(6 * g.check(&q), 2 * p * p - 9 * p + 7);
    }
}
