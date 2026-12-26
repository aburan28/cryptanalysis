//! A - D A Z = G H, with diagonal D and strictly upper triangular Z.
//! The action of Z is evaluated by straight-line recurrences, never by
//! constructing a dense w² by w² matrix.
use super::*;

fn axpy(x: &mut u64, c: u64, y: u64, p: u64) {
    if c == 0 || y == 0 {
        return;
    }
    let a = if c == 1 { y } else { mulmod(c, y, p) };
    *x = if *x == 0 { a } else { addmod(*x, a, p) };
}
fn dot(x: &[u64], y: &[u64], p: u64) -> u64 {
    let mut a = 0;
    for (&u, &v) in x.iter().zip(y) {
        axpy(&mut a, u, v, p);
    }
    a
}

fn index([i, j, k]: Exp) -> usize {
    let d = (i + j + k) as usize;
    let l = (i + j) as usize;
    d * (d + 1) * (d + 2) / 6 + l * (l + 1) / 2 + i as usize
}
fn plus(m: Exp, n: Exp) -> Exp {
    std::array::from_fn(|i| m[i] + n[i])
}
fn minus(m: Exp, n: Exp) -> Exp {
    std::array::from_fn(|i| m[i] - n[i])
}
fn rule(q: &P, p: u64) -> (Exp, P, u64) {
    let mut t = q.clone();
    let m = *q.keys().max_by_key(|e| order(e)).unwrap();
    let inv = gb::invmod(t.remove(&m).unwrap(), p);
    let n = neg(inv, p);
    (m, scale(&t, n, p), n)
}
// Q = q0(v,r) + (u-cv) q1. Pick c so q0 still has degree four.
fn shear(q: &P, p: u64) -> (u64, P, P) {
    for c in 0..5 {
        let mut a = P::new();
        let mut b = P::new();
        for (&[i, j, k], &x) in q {
            let mut t = x;
            for l in 0..i {
                accum(&mut b, [i - 1 - l, j + l, k], t, p);
                t = mulmod(t, c, p);
            }
            accum(&mut a, [0, j + i, k], t, p);
        }
        if a.keys().any(|e| degree(e) == 4) {
            return (c, a, b);
        }
    }
    unreachable!("at most four different linear factors")
}

// Each instruction computes the value on a quotient z_m and then the
// functional on the normal form of m. Both depend only on earlier slots.
#[derive(Default)]
struct Step {
    col: Option<usize>,
    from_z: Vec<(usize, u64)>,
    from_value: Vec<(usize, u64)>,
    reduce: Option<Vec<(usize, u64)>>,
}
struct Plan {
    steps: Vec<Step>,
    h: Vec<Vec<u64>>, // stored by columns
    g: Vec<Vec<u64>>,
    d: Vec<u64>,
    p: u64,
}

impl Plan {
    fn build(pts: &[Point], q: &P, p: u64, w: usize, cols: &[Exp]) -> Self {
        let (c, q0, q1) = shear(q, p);
        let (lm, tail, _) = rule(q, p);
        let (lead, binary, n) = rule(&q0, p);
        let div = scale(&q1, n, p);
        let mut basis = Vec::new();
        for deg in 0..=w as u32 {
            for j in 0..=deg {
                let m = [0, j, deg - j];
                if !divides(lead, m) {
                    basis.push(m);
                }
            }
        }
        let k = basis.len();
        assert_eq!(k, 4 * w - 2);
        let mut g = Vec::new();
        let mut diag = Vec::new();
        for &[u, v, r] in pts {
            diag.push(addmod(u, neg(mulmod(c, v, p), p), p));
            let mut vp = vec![1; w + 1];
            let mut rp = vp.clone();
            for j in 1..=w {
                vp[j] = mulmod(vp[j - 1], v, p);
                rp[j] = mulmod(rp[j - 1], r, p);
            }
            g.push(
                basis
                    .iter()
                    .map(|&[_, j, l]| mulmod(vp[j as usize], rp[l as usize], p))
                    .collect(),
            );
        }
        let mut rem = BTreeMap::<Exp, Vec<u64>>::new();
        let mut steps = Vec::new();
        let mut h = Vec::new();
        let mut unit = 0;
        let mut powers = vec![1; w + 1];
        for i in 1..=w {
            powers[i] = mulmod(c, powers[i - 1], p);
        }
        for deg in 0..=w as u32 {
            for l in 0..=deg {
                for i in 0..=l {
                    let m = [i, l - i, deg - l];
                    assert_eq!(index(m), steps.len());
                    let mut step = Step::default();
                    if i == 0 {
                        let mut row = vec![0; k];
                        if divides(lead, m) {
                            let t = minus(m, lead);
                            for (&e, &a) in &binary {
                                let b = plus(t, e);
                                step.from_z.push((index(b), a));
                                for (x, &y) in row.iter_mut().zip(&rem[&b]) {
                                    axpy(x, a, y, p);
                                }
                            }
                            for (&e, &a) in &div {
                                step.from_value.push((index(plus(t, e)), a));
                            }
                        } else {
                            assert_eq!(basis[unit], m);
                            row[unit] = 1;
                            unit += 1;
                        }
                        rem.insert(m, row);
                    } else {
                        step.from_value.push((index(minus(m, [1, 0, 0])), 1));
                        if c != 0 {
                            step.from_z.push((index([i - 1, l - i + 1, deg - l]), c));
                        }
                    }
                    if divides(lm, m) {
                        let t = minus(m, lm);
                        step.reduce =
                            Some(tail.iter().map(|(&e, &a)| (index(plus(t, e)), a)).collect());
                    }
                    if cols.get(h.len()) == Some(&m) {
                        step.col = Some(h.len());
                        let mut col = vec![0; k];
                        for (x, &y) in col.iter_mut().zip(&rem[&[0, l, deg - l]]) {
                            axpy(x, powers[i as usize], y, p);
                        }
                        h.push(col);
                    }
                    debug_assert!(step
                        .from_z
                        .iter()
                        .chain(&step.from_value)
                        .chain(step.reduce.iter().flatten())
                        .all(|&(j, _)| j < steps.len()));
                    steps.push(step);
                }
            }
        }
        assert_eq!(h.len(), cols.len());
        Self {
            steps,
            g,
            h,
            d: diag,
            p,
        }
    }
    // Given an active generator row, solve b - d b Z = g H forward,
    // treating removed coordinates as zero. Return b and b Z on the suffix.
    fn row(&self, start: usize, pivot: usize) -> (Vec<u64>, Vec<u64>) {
        let p = self.p;
        let mut b = vec![0; self.h.len()];
        let mut shifted = b.clone();
        let mut z = vec![0; self.steps.len()];
        let mut phi = z.clone();
        for (t, step) in self.steps.iter().enumerate() {
            let mut s = 0;
            for &(i, a) in &step.from_z {
                axpy(&mut s, a, z[i], p);
            }
            for &(i, a) in &step.from_value {
                axpy(&mut s, a, phi[i], p);
            }
            z[t] = s;
            let mut val = 0;
            if let Some(j) = step.col {
                if j >= start {
                    shifted[j] = s;
                    val = dot(&self.g[pivot], &self.h[j], p);
                    axpy(&mut val, self.d[pivot], s, p);
                    b[j] = val;
                }
            }
            if let Some(rule) = &step.reduce {
                val = 0;
                for &(i, a) in rule {
                    axpy(&mut val, a, phi[i], p);
                }
            }
            phi[t] = val;
        }
        (b, shifted)
    }

    fn factor(mut self) -> Vec<Pivot> {
        let p = self.p;
        let mut pivots = Vec::new();
        for j in 0..self.h.len() {
            if self.g.is_empty() {
                break;
            }
            let h0 = &self.h[j];
            let column: Vec<_> = self.g.iter().map(|g| dot(g, h0, p)).collect();
            let Some(i) = column.iter().position(|&x| x != 0) else {
                continue;
            };
            let a = column[i];
            let inv = gb::invmod(a, p);
            let (row, bz) = self.row(j, i);
            assert_eq!(row[j], a);
            assert_eq!(bz[j], 0);
            let r = h0.iter().position(|&x| x != 0).unwrap();
            let alpha = neg(gb::invmod(h0[r], p), p);
            let factors: Vec<_> = h0
                .iter()
                .map(|&c| if c == 0 { 0 } else { mulmod(alpha, c, p) })
                .collect();
            let mut col = column;
            col.swap_remove(i);
            let g0 = self.g.swap_remove(i);
            let d0 = self.d.swap_remove(i);
            let minus = neg(d0, p);
            for ((g, &d), x) in self.g.iter_mut().zip(&self.d).zip(col) {
                let l = if x == 0 { 0 } else { mulmod(x, inv, p) };
                let f = neg(l, p);
                if l != 0 {
                    for (v, &u) in g.iter_mut().zip(&g0) {
                        axpy(v, u, f, p);
                    }
                }
                // After clearing this column (G-l*g0) annihilates h0.
                // Reuse coordinate r for the rank-one Schur correction.
                g[r] = if l == 0 {
                    0
                } else {
                    mulmod(addmod(d, minus, p), l, p)
                };
            }
            for (h, &shift) in self.h.iter_mut().zip(&bz).skip(j + 1) {
                let v = h[r];
                if v != 0 {
                    for (x, &f) in h.iter_mut().zip(&factors) {
                        axpy(x, v, f, p);
                    }
                }
                h[r] = shift;
            }
            pivots.push(Pivot { j, inv, row });
        }
        assert!(self.g.is_empty());
        pivots
    }
}
struct Pivot {
    j: usize,
    inv: u64,
    row: Vec<u64>,
}

pub fn solve(pts: &[Point], q: &P, p: u64, w: usize, cols: &[Exp], cost: &mut Stages) -> Vec<Poly> {
    if pts.is_empty() {
        cost.record("emit");
        return vec![vec![(vec![0; 3], 1)]];
    }
    let plan = Plan::build(pts, q, p, w, cols);
    cost.record("generators");
    let pivots = plan.factor();
    cost.record("profile");
    let js: Vec<_> = pivots.iter().map(|b| b.j).collect();
    let hs = heads(cols, &js);
    let mut answers = Vec::new();
    for &head in &hs {
        let mut coeff = Vec::new();
        // Solve directly for the negative coefficients used in the output.
        for pivot in pivots.iter().rev() {
            if pivot.j > head {
                continue;
            }
            let mut v = pivot.row[head];
            for &(j, c) in &coeff {
                axpy(&mut v, c, pivot.row[j], p);
            }
            if v != 0 {
                coeff.push((pivot.j, neg(mulmod(v, pivot.inv, p), p)));
            }
        }
        answers.push(coeff);
    }
    cost.record("recover");
    let out = hs
        .into_iter()
        .zip(answers)
        .map(|(j, z)| {
            let mut poly = vec![(cols[j].to_vec(), 1)];
            poly.extend(z.into_iter().map(|(i, c)| (cols[i].to_vec(), c)));
            poly
        })
        .collect();
    cost.record("emit");
    out
}

#[cfg(test)]
pub(super) fn check_rows(pts: &[Point], q: &P, p: u64, w: usize, cols: &[Exp]) {
    let plan = Plan::build(pts, q, p, w, cols);
    let raw = evaluation::matrix(pts, w, cols, p);
    for i in 0..pts.len() {
        let row = plan.row(0, i).0;
        for (j, v) in row.iter().enumerate() {
            assert_eq!(*v, raw[j][i]);
        }
    }
}
