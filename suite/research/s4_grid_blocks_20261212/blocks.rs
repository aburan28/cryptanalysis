//! Degree-block displacement elimination. Auxiliary pivots select rows,
//! while the original grevlex pivots come from the small diagonal products.
use super::*;
use matrix::{Field, Mat, Profile};
use std::ops::Range;

fn axpy(v: &mut u64, x: u64, c: u64, p: u64) {
    if x == 0 || c == 0 {
        return;
    }
    let y = if c == 1 { x } else { mulmod(x, c, p) };
    *v = if *v == 0 { y } else { addmod(*v, y, p) };
}

// u=t, v=y+a*t, r=z+b*t. The coefficient of t^4 is Q4(1,a,b).
fn shear(q: &P, p: u64) -> (u64, u64, P) {
    for a in 0..5 {
        for b in 0..5 {
            let vars = [
                var(0),
                sum(&var(1), &scale(&var(0), a, p), p),
                sum(&var(2), &scale(&var(0), b, p), p),
            ];
            let mut g = P::new();
            for (e, &c) in q {
                let mut h = con(c);
                for (&d, v) in e.iter().zip(&vars) {
                    for _ in 0..d {
                        h = mul(&h, v, p);
                    }
                }
                g = sum(&g, &h, p);
            }
            if let Some(lead) = g.remove(&[4, 0, 0]) {
                return (a, b, scale(&g, neg(gb::invmod(lead, p), p), p));
            }
        }
    }
    unreachable!("a nonzero bivariate quartic cannot vanish on a 5 by 5 grid")
}

fn ranges(cols: &[Exp], w: usize) -> Vec<Range<usize>> {
    let mut pos = 0;
    let ranges = (0..=w)
        .map(|d| {
            let start = pos;
            while pos < cols.len() && degree(&cols[pos]) == d as u32 {
                pos += 1;
            }
            start..pos
        })
        .collect();
    assert_eq!(pos, cols.len());
    ranges
}

struct Change {
    c: Mat,
    aux: Vec<Exp>,
    index: BTreeMap<Exp, usize>,
    a: u64,
    b: u64,
}
impl Change {
    fn new(q: &P, p: u64, w: usize, cols: &[Exp]) -> Self {
        let (a, b, tail) = shear(q, p);
        let mut aux = evaluation::columns(w, &vec![(vec![4, 0, 0], 1)]);
        aux.retain(|m| m[0] < 4);
        let index: BTreeMap<_, _> = aux.iter().enumerate().map(|(j, &e)| (e, j)).collect();
        let src: BTreeMap<_, _> = cols.iter().enumerate().map(|(j, &e)| (e, j)).collect();
        let mut c = Mat::zeros(aux.len(), cols.len());
        c[(0, 0)] = 1;
        for (j, &m) in cols.iter().enumerate().skip(1) {
            let axis = m.iter().position(|&e| e != 0).unwrap();
            let mut parent = m;
            parent[axis] -= 1;
            let prev = src[&parent];
            assert!(prev < j);
            for (i, &e) in aux.iter().enumerate() {
                let x = c[(i, prev)];
                if x == 0 {
                    continue;
                }
                // The substitution for a variable is t or a sum of at most two terms.
                if axis != 0 {
                    let mut u = e;
                    u[axis] += 1;
                    axpy(&mut c[(index[&u], j)], x, 1, p);
                }
                let scalar = [1, a, b][axis];
                if scalar == 0 {
                    continue;
                }
                let mut t = e;
                t[0] += 1;
                if t[0] < 4 {
                    axpy(&mut c[(index[&t], j)], x, scalar, p);
                } else {
                    let y = if scalar == 1 { x } else { mulmod(x, scalar, p) };
                    for (&h, &v) in &tail {
                        let u = [h[0], h[1] + e[1], h[2] + e[2]];
                        axpy(&mut c[(index[&u], j)], y, v, p);
                    }
                }
            }
        }
        Self {
            c,
            aux,
            index,
            a,
            b,
        }
    }
}

struct Gen {
    g: Mat,
    h: Mat,
    d: Vec<u64>,
    shift: Vec<Option<usize>>,
}
impl Gen {
    fn new(change: &Change, pts: &[Point], p: u64, w: usize) -> Self {
        let chain: Vec<_> = change.aux.iter().filter(|m| m[2] == 0).collect();
        let k = chain.len();
        assert_eq!(k, 4 * w - 2);
        let mut g = Mat::zeros(pts.len(), k);
        let mut d = Vec::new();
        for (i, &[t, v, r]) in pts.iter().enumerate() {
            let y = addmod(v, neg(mulmod(change.a, t, p), p), p);
            d.push(addmod(r, neg(mulmod(change.b, t, p), p), p));
            let mut tp = [1; 4];
            let mut yp = vec![1; w + 1];
            for j in 1..4 {
                tp[j] = mulmod(tp[j - 1], t, p);
            }
            for j in 1..=w {
                yp[j] = mulmod(yp[j - 1], y, p);
            }
            for (j, &&[l, m, _]) in chain.iter().enumerate() {
                g[(i, j)] = mulmod(tp[l as usize], yp[m as usize], p);
            }
        }
        let mut h = Mat::zeros(k, change.aux.len());
        let mut pos = 0;
        let shift = change
            .aux
            .iter()
            .enumerate()
            .map(|(j, &[i, l, m])| {
                if m == 0 {
                    h[(pos, j)] = 1;
                    pos += 1;
                    None
                } else {
                    Some(change.index[&[i, l, m - 1]])
                }
            })
            .collect();
        Self { g, h, d, shift }
    }
}

// Exactly invertible square system. The k x k profile solves have
// no assumption about leading principal minors.
fn inverse(a: &Mat, f: &mut Field) -> Mat {
    assert_eq!(a.m, a.n);
    let fact = Profile::factor(a, f);
    assert_eq!(fact.pivots.len(), a.n);
    fact.coefficients(&Mat::from_fn(a.m, a.n, |i, j| u64::from(i == j)), f)
}
fn put(dst: &mut Mat, i: usize, j: usize, m: &Mat) {
    for a in 0..m.m {
        for b in 0..m.n {
            dst[(i + a, j + b)] = m[(a, b)];
        }
    }
}
fn transpose(a: &Mat) -> Mat {
    Mat::from_fn(a.n, a.m, |i, j| a[(j, i)])
}

impl Gen {
    // H holds the full width, with stale columns before deg.start.
    // The skipped prefix is treated as zero by every shift.
    fn remove(&mut self, deg: Range<usize>, f: &mut Field) -> Mat {
        let (m, k, n) = (self.g.m, self.g.n, self.h.n);
        let start = deg.start;
        let end = deg.end;
        if m == 0 {
            return Mat::zeros(0, n - start);
        }
        let h0 = self.h.part(0, start, k, deg.len());
        let first = f.product(&self.g, &h0);
        let fact = Profile::factor(&first, f);
        let rank = fact.pivots.len();
        if rank == 0 {
            return Mat::zeros(0, n - start);
        }
        let (top, bot) = fact.rows.split_at(rank);
        let all: Vec<_> = (0..k).collect();
        let gt = self.g.select(top, &all);
        let mut u = f.product(&gt, &self.h.part(0, start, k, n - start));
        for i in 0..rank {
            for j in start..n {
                if let Some(parent) = self.shift[j].filter(|&c| c >= start) {
                    let x = u[(i, parent - start)];
                    axpy(&mut u[(i, j - start)], x, self.d[top[i]], f.p);
                }
            }
        }
        if rank == m {
            self.g = Mat::zeros(0, k);
            self.d.clear();
            return u;
        }
        let block = first.select(top, &fact.pivots);
        let inv = inverse(&block, f);
        let l = f.product(&first.select(bot, &fact.pivots), &inv);
        let cleared = f.product(&l, &gt);
        let mut g = f.minus(&self.g.select(bot, &all), &cleared);
        let y = h0.select(&all, &fact.pivots);
        // Independent rows of Y identify exactly the slots we may reuse.
        let slots = Profile::factor(&transpose(&y), f).pivots;
        assert_eq!(slots.len(), rank);
        let tail: Vec<_> = (end..n).collect();
        let core = y.select(&slots, &(0..rank).collect::<Vec<_>>());
        let inv = inverse(&core, f);
        let t = f.product(&inv, &self.h.select(&slots, &tail));
        let corr = f.product(&y, &t);
        for i in 0..k {
            for j in end..n {
                self.h[(i, j)] = f.sub(self.h[(i, j)], corr[(i, j - end)]);
            }
        }
        for (i, &slot) in slots.iter().enumerate() {
            for (j, &row) in bot.iter().enumerate() {
                let factor = f.sub(self.d[row], self.d[top[i]]);
                g[(j, slot)] = mulmod(factor, l[(j, i)], f.p);
            }
            for j in end..n {
                self.h[(slot, j)] = self.shift[j]
                    .filter(|&col| col >= start)
                    .map_or(0, |c| u[(i, c - start)]);
            }
        }
        self.d = bot.iter().map(|&i| self.d[i]).collect();
        self.g = g;
        u
    }
}

struct Layer {
    orig: Range<usize>,
    aux: Range<usize>,
    rows: Range<usize>,
    prof: Profile,
}

fn forward(
    change: &Change,
    mut gen: Gen,
    orig: &[Exp],
    w: usize,
    s: usize,
    f: &mut Field,
) -> (Mat, Vec<Layer>, Vec<usize>) {
    let mut u = Mat::zeros(s, change.c.m);
    let mut offset = 0;
    let mut piv = Vec::new();
    let mut layers = Vec::new();
    for (a, o) in ranges(&change.aux, w).into_iter().zip(ranges(orig, w)) {
        let top = gen.remove(a.clone(), f);
        put(&mut u, offset, a.start, &top);
        let rows = offset..offset + top.m;
        let diag = f.product(
            &top.part(0, 0, top.m, a.len()),
            &change.c.part(a.start, o.start, a.len(), o.len()),
        );
        let prof = Profile::factor(&diag, f);
        assert_eq!(prof.pivots.len(), top.m);
        piv.extend(prof.pivots.iter().map(|j| o.start + j));
        layers.push(Layer {
            orig: o,
            aux: a,
            rows,
            prof,
        });
        offset += top.m;
    }
    assert_eq!(offset, s);
    (u, layers, piv)
}

fn recover(c: &Mat, u: &Mat, layers: &[Layer], hs: &[usize], f: &mut Field) -> Mat {
    let g = hs.len();
    let mut t = Mat::zeros(c.n, g);
    for (j, &head) in hs.iter().enumerate() {
        t[(head, j)] = 1;
    }
    let mut x = Mat::zeros(c.m, g);
    for layer in layers.iter().rev() {
        let (a, o, r) = (&layer.aux, &layer.orig, &layer.rows);
        let mut xd = f.product(
            &c.part(a.start, o.start, a.len(), c.n - o.start),
            &t.part(o.start, 0, c.n - o.start, g),
        );
        if !r.is_empty() {
            put(&mut x, a.start, 0, &xd);
            let b = f.product(
                &u.part(r.start, a.start, r.len(), u.n - a.start),
                &x.part(a.start, 0, c.m - a.start, g),
            );
            let minus = Mat::from_fn(b.m, b.n, |i, j| neg(b[(i, j)], f.p));
            let v = layer.prof.coefficients(&minus, f);
            for (i, &j) in layer.prof.pivots.iter().enumerate() {
                for l in 0..g {
                    t[(o.start + j, l)] = v[(i, l)];
                }
            }
            let bp = Mat::from_fn(a.len(), r.len(), |i, j| {
                c[(a.start + i, o.start + layer.prof.pivots[j])]
            });
            let adj = f.product(&bp, &v);
            for i in 0..a.len() {
                for j in 0..g {
                    axpy(&mut xd[(i, j)], adj[(i, j)], 1, f.p);
                }
            }
        }
        put(&mut x, a.start, 0, &xd);
    }
    t
}

pub fn solve(pts: &[Point], q: &P, w: usize, p: u64, cols: &[Exp], cost: &mut Stages) -> Vec<Poly> {
    if pts.is_empty() {
        cost.record("emit");
        return vec![vec![(vec![0; 3], 1)]];
    }
    let mut f = Field::new(p, 32);
    let ch = Change::new(q, p, w, cols);
    cost.record("coordinates");
    let gen = Gen::new(&ch, pts, p, w);
    cost.record("generators");
    let (u, layers, pivots) = forward(&ch, gen, cols, w, pts.len(), &mut f);
    cost.record("profile");
    let hs = heads(cols, &pivots);
    let t = recover(&ch.c, &u, &layers, &hs, &mut f);
    cost.record("recover");
    cost.1 = f.splits;
    let out = hs
        .iter()
        .enumerate()
        .map(|(l, &head)| {
            let mut row = vec![(cols[head].to_vec(), 1)];
            assert_eq!(t[(head, l)], 1);
            for &j in pivots.iter().rev() {
                let x = t[(j, l)];
                if x != 0 {
                    assert!(j < head);
                    row.push((cols[j].to_vec(), x));
                }
            }
            row
        })
        .collect();
    cost.record("emit");
    out
}

#[cfg(test)]
pub(super) fn verify(pts: &[Point], q: &P, w: usize, p: u64, cols: &[Exp]) {
    let mut f = Field::new(p, 2);
    let ch = Change::new(q, p, w, cols);
    let gen = Gen::new(&ch, pts, p, w);
    let transformed: Vec<_> = pts
        .iter()
        .map(|&[t, v, r]| [t, (v + p * p - ch.a * t) % p, (r + p * p - ch.b * t) % p])
        .collect();
    let z = evaluation::matrix(&transformed, w, &ch.aux, p);
    let aligned = Mat::from_fn(pts.len(), ch.aux.len(), |i, j| z[j][i]);
    let mut rebuilt = f.product(&gen.g, &gen.h);
    for i in 0..pts.len() {
        for (j, parent) in gen.shift.iter().enumerate() {
            if let Some(prev) = parent {
                rebuilt[(i, j)] = (rebuilt[(i, j)] + gen.d[i] * rebuilt[(i, *prev)]) % p;
            }
        }
    }
    assert_eq!(aligned, rebuilt);
    let raw = evaluation::matrix(pts, w, cols, p);
    let original = Mat::from_fn(pts.len(), cols.len(), |i, j| raw[j][i]);
    assert_eq!(f.product(&aligned, &ch.c), original);
    let (u, layers, pivots) = forward(&ch, gen, cols, w, pts.len(), &mut f);
    let reference = Profile::factor(&original, &mut f);
    assert_eq!(pivots, reference.pivots);
    let hs = heads(cols, &pivots);
    let t = recover(&ch.c, &u, &layers, &hs, &mut f);
    assert_eq!(f.product(&original, &t), Mat::zeros(pts.len(), hs.len()));
    // The dense product is for this small control only.
    let product = f.product(&u, &ch.c);
    assert_eq!(Profile::factor(&product, &mut f).pivots, pivots);
    assert_eq!(f.product(&product, &t), Mat::zeros(pts.len(), hs.len()));
    assert_eq!(
        solve(pts, q, w, p, cols, &mut Stages::default()),
        evaluation::eliminate(cols, raw, p).0
    );
}
